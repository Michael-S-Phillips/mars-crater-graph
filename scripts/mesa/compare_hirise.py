"""MESA vs HiRISE depths for catalog craters inside released HiRISE DTMs.

  python scripts/mesa/compare_hirise.py --overlap work/hirise/crater_dtm_overlap.csv \
      --work work --out outputs/mesa

DTM windows are read over HTTP from the public UA HiRISE site (nothing is saved but the
gridded windows in work/hirise/grids). Both DEMs are put on one azimuthal-equidistant
grid (80 cells per diameter, +/-2.3 r) and measured with mcgraph.depth on the cells that
the DTM covers, about the center fitted to the HiRISE rim. Also measured: MESA about the
catalog center, about its own fitted center, and over its full window.
"""
import argparse, os, sys
import numpy as np
import pandas as pd
import rasterio
from concurrent.futures import ThreadPoolExecutor
from pyproj import CRS, Transformer
from rasterio.windows import Window
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", ".."))
from mcgraph.mesa import MesaDEM, ENV, aeqd_grid, level_for
from mcgraph.depth import measure, recenter, shift_limit

ap = argparse.ArgumentParser()
ap.add_argument("--overlap", required=True); ap.add_argument("--work", required=True); ap.add_argument("--out", required=True)
ap.add_argument("--min-rim", type=float, default=0.75)
ap.add_argument("--jobs", type=int, default=8)
a = ap.parse_args()
G = os.path.join(a.work, "hirise", "grids"); os.makedirs(G, exist_ok=True); os.makedirs(a.out, exist_ok=True)
K, NA = 2.3, 80


class HiriseWindow:
    """Bilinear sampler on the part of one DTM around a crater, averaged to ~D/160."""

    def __init__(self, url, lat, lon, D_km, k):
        with rasterio.Env(**ENV, GDAL_HTTP_TIMEOUT=120), rasterio.open(url) as s:
            geo = CRS.from_wkt(s.crs.to_wkt()).geodetic_crs
            self.T = Transformer.from_crs(geo, CRS.from_wkt(s.crs.to_wkt()), always_xy=True)
            px = abs(s.transform.a)
            x, y = self.T.transform((lon + 180) % 360 - 180, lat)
            c, r = ~s.transform * (x, y)
            # some DTMs use a 0-360 longitude frame: shift by one revolution if off the raster
            if not -s.width < c < 2 * s.width:
                x, y = self.T.transform(lon % 360, lat); c, r = ~s.transform * (x, y)
            self.lonwrap = (lambda q: (q + 180) % 360 - 180) if -s.width < (~s.transform * self.T.transform((lon + 180) % 360 - 180, lat))[0] < 2 * s.width else (lambda q: q % 360)
            h = k * D_km * 500 / px * 1.05 + 4
            r0, r1, c0, c1 = [int(v) for v in (max(r - h, 0), min(r + h, s.height), max(c - h, 0), min(c + h, s.width))]
            if r1 - r0 < 10 or c1 - c0 < 10:
                raise ValueError(f"crater off the raster (row {r:.0f} col {c:.0f} of {s.height}x{s.width})")
            f = max(1, int(D_km * 1000 / 320 / px))
            w = Window(c0, r0, c1 - c0, r1 - r0)
            z = s.read(1, window=w, out_shape=((r1 - r0) // f, (c1 - c0) // f)).astype(float)
            nd = s.nodata
        z[(z < -20000) | (z > 30000) | ((z == nd) if nd is not None else False)] = np.nan
        z = z[:z.shape[0] // 2 * 2, :z.shape[1] // 2 * 2]
        z = z.reshape(z.shape[0] // 2, 2, -1, 2).mean((1, 3))
        self.z, self.t = z, s.transform
        self.sy, self.sx = (r1 - r0) / ((r1 - r0) // f) * 2, (c1 - c0) / ((c1 - c0) // f) * 2
        self.r0, self.c0 = r0, c0

    def sample(self, lat, lon):
        x, y = self.T.transform(self.lonwrap(np.asarray(lon)), np.asarray(lat))
        c, r = ~self.t * (x, y)
        r = (r - self.r0) / self.sy - 0.5; c = (c - self.c0) / self.sx - 0.5
        h, w = self.z.shape
        bad = (r < 0) | (c < 0) | (r > h - 1.001) | (c > w - 1.001)
        r = np.clip(r, 0, h - 1.001); c = np.clip(c, 0, w - 1.001)
        i, j = r.astype(int), c.astype(int); fr, fc = r - i, c - j; z = self.z
        v = (1 - fr) * ((1 - fc) * z[i, j] + fc * z[i, j + 1]) + fr * ((1 - fc) * z[i + 1, j] + fc * z[i + 1, j + 1])
        return np.where(bad, np.nan, v)


o = pd.read_csv(a.overlap)
o = o[o.rim_in >= a.min_rim].sort_values(["node", "rim_in"], ascending=[True, False]).drop_duplicates("node")
mesa = MesaDEM(mask_path=os.path.join(a.work, "mesa", "mesa_mars_dem_18m_v1_mask.tif"),
               cache_dir=os.path.join(a.work, "mesa", "tiles"), local_l3=os.path.join(a.work, "mesa", "mesa_L3_144m_tiles.f4"))


def run(c):
    rec = dict(node=c.node, pid=c.pid)
    f = os.path.join(G, f"{c.node}.npz")
    try:
        if os.path.exists(f):
            q = np.load(f); h, m, x, y = q["h"], q["m"], q["x"], q["y"]
        else:
            h, x, y = aeqd_grid(HiriseWindow("/vsicurl/https://www.uahirise.org/PDS/" + c.file, c.lat, c.lon, c.D_km, K), c.lat, c.lon, c.D_km, K, NA)
            m, _, _ = aeqd_grid(mesa, c.lat, c.lon, c.D_km, K, NA, level=0)
            np.savez_compressed(f, h=h.astype("f4"), m=m, x=x, y=y)
    except Exception as e:
        return {**rec, "err": str(e)[:120]}
    r = c.D_km * 500
    both = np.isfinite(h) & np.isfinite(m)
    mh = np.where(both, m, np.nan); hh = np.where(both, h, np.nan)
    cx, cy, rf, rms, ok = recenter(hh, x, y, r, shift_limit(c.D_km))
    mx, my, mr, mrms, mok = recenter(m, x, y, r, shift_limit(c.D_km))
    H, M = measure(hh, x, y, r, cx, cy), measure(mh, x, y, r, cx, cy)
    d = (mh - hh)[both]
    return {**rec, "h_depth": H["depth_m"], "m_depth": M["depth_m"], "h_cover": H["cover"],
            "h_rimheight": H["rim_height_m"], "m_rimheight": M["rim_height_m"],
            "m_depth_catcenter": measure(m, x, y, r)["depth_m"], "m_depth_own": measure(m, x, y, r, mx, my)["depth_m"],
            "h_shift": np.hypot(cx, cy) / r, "h_ok": ok, "h_rfit": rf / r, "m_shift": np.hypot(mx, my) / r, "m_ok": mok,
            "center_diff": np.hypot(cx - mx, cy - my) / r, "dz_sd": float(np.std(d - np.median(d))) if d.size else np.nan,
            "dz_corr": float(np.corrcoef(mh[both], hh[both])[0, 1]) if d.size > 50 else np.nan}


with ThreadPoolExecutor(a.jobs) as ex:
    R = pd.DataFrame(list(ex.map(run, o.itertuples())))
T = o.merge(R.drop(columns="pid"), on="node")
T.to_csv(os.path.join(a.out, "hirise_depths.csv"), index=False)
print(len(T), "craters;", T.err.notna().sum() if "err" in T else 0, "failed;", T.h_depth.notna().sum(), "with HiRISE depth")
if "err" in T:
    print(T.err.value_counts().head(8).to_string())
T["ratio"] = T.m_depth / T.h_depth; T["own"] = T.m_depth_own / T.h_depth
g = T[T.ratio.notna()].groupby(pd.cut(T.D_km, [1, 1.25, 1.5, 2, 3, 5, 10]), observed=True)
print(g.agg(n=("ratio", "size"), ratio=("ratio", "median"), p16=("ratio", lambda v: v.quantile(.16)), p84=("ratio", lambda v: v.quantile(.84)),
            h=("h_depth", "median"), m=("m_depth", "median"), corr=("dz_corr", "median"), sd=("dz_sd", "median"), hshift=("h_shift", "median"),
            cdiff=("center_diff", "median"), own=("own", "median"), h_ok=("h_ok", "mean"), m_ok=("m_ok", "mean")).round(3).to_string())
