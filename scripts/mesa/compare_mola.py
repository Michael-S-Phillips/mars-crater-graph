"""One depth algorithm on MOLA, MESA, and MESA smoothed to MOLA resolution, craters >= 5 km.

  python scripts/mesa/compare_mola.py --work work --graph outputs --out outputs/mesa

For every crater with a Robbins (2012) MOLA depth: depths about the catalog center and
about the center fitted to the MESA rim, on the same azimuthal-equidistant grid.
  mola    MEGDR 128 ppd
  mesa    level 3 overview (144 m, local copy)
  smooth  the mesa grid averaged over a 463 m disk, so mesa/smooth is the resolution
          effect and smooth/mola is what remains (elevation differences and the gridding
          and interpolation of the MOLA tracks)
Writes mola_mesa_depths.parquet.
"""
import argparse, os, sys, time
import numpy as np
import pandas as pd
from concurrent.futures import ProcessPoolExecutor
from scipy.ndimage import convolve
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", ".."))
from mcgraph.mesa import MesaDEM, aeqd_grid
from mcgraph.dem import MolaDEM
from mcgraph.depth import measure, recenter, shift_limit

ap = argparse.ArgumentParser()
ap.add_argument("--work", required=True); ap.add_argument("--graph", required=True); ap.add_argument("--out", required=True)
ap.add_argument("--dmin", type=float, default=5.0); ap.add_argument("--dmax", type=float, default=150.0)
ap.add_argument("--limit", type=int, default=0); ap.add_argument("--jobs", type=int, default=12)
ap.add_argument("--level", type=int, default=3); ap.add_argument("--tag", default="mola_mesa_depths")
a = ap.parse_args()
DEM = {}


def smooth(z, cell):
    n = int(np.ceil(231.5 / cell)); v = np.arange(-n, n + 1) * cell
    k = (np.hypot(*np.meshgrid(v, v)) <= 231.5).astype(float)
    ok = np.isfinite(z)
    with np.errstate(invalid="ignore", divide="ignore"):
        s = convolve(np.where(ok, z, 0), k, mode="nearest") / convolve(ok.astype(float), k, mode="nearest")
    return np.where(ok, s, np.nan)


def run(c):
    if not DEM:
        DEM["mola"] = MolaDEM(os.path.join(a.work, "mola128_global.i2"))
        DEM["mesa"] = MesaDEM(mask_path=os.path.join(a.work, "mesa", "mesa_mars_dem_18m_v1_mask.tif"),
                              cache_dir=os.path.join(a.work, "mesa", "tiles"), local_l3=os.path.join(a.work, "mesa", "mesa_L3_144m_tiles.f4"))
    node, lat, lon, D = c
    r = D * 500
    try:
        z, x, y = aeqd_grid(DEM["mesa"], lat, lon, D, 2.0, 80, level=a.level)
    except Exception as e:
        return dict(node=node, err=str(e)[:80])
    cell = x[0, 1] - x[0, 0]
    G = {"mesa": z, "smooth": smooth(z, cell)}
    if abs(lat) < 87:
        m = aeqd_grid(DEM["mola"], lat, lon, D, 2.0, 80)[0]
        G["mola"] = np.where(np.isfinite(z), m, np.nan)
    cx, cy, rf, rms, ok = recenter(z, x, y, r, shift_limit(D))
    rec = dict(node=node, shift_e_km=cx / 1000, shift_n_km=cy / 1000, r_fit=rf / r, fit_rms=rms, fit_ok=ok)
    for k, g in G.items():
        q = measure(g, x, y, r, cx, cy)
        rec[k], rec[k + "_cat"] = q["depth_m"] / 1000, measure(g, x, y, r)["depth_m"] / 1000
        if k == "mesa":
            rec["rim_height"] = q["rim_height_m"] / 1000; rec["cover"] = q["cover"]
    return rec


if __name__ == "__main__":
    os.makedirs(a.out, exist_ok=True)
    d = pd.read_parquet(os.path.join(a.graph, "crater_depths_matched.parquet"))
    n = pd.read_csv(os.path.join(a.graph, "nodes.csv.gz"), low_memory=False, usecols=["node", "lat", "lon", "D_km", "DEG_RIM", "unit_period"])
    s = n.merge(d[["node", "depth_km"]], on="node")
    s = s[(s.D_km >= a.dmin) & (s.D_km < a.dmax) & s.depth_km.notna()]
    if a.limit:
        s = s.sample(min(a.limit, len(s)), random_state=2)
    t = time.time()
    with ProcessPoolExecutor(a.jobs) as ex:
        R = pd.DataFrame(list(ex.map(run, s[["node", "lat", "lon", "D_km"]].itertuples(index=False, name=None), chunksize=50)))
    T = s.merge(R, on="node"); T.to_parquet(os.path.join(a.out, a.tag + ".parquet"))
    print(len(T), "craters", round(time.time() - t), "s; fit ok", round(T.fit_ok.mean(), 3))
    T["D"] = pd.cut(T.D_km, [5, 10, 20, 50, 150], right=False)
    for k, (p, q) in {"mesa/robbins (catalog center)": ("mesa_cat", "depth_km"), "mola/robbins (catalog center)": ("mola_cat", "depth_km"),
                      "mesa/mola": ("mesa", "mola"), "mesa/smooth": ("mesa", "smooth"), "smooth/mola": ("smooth", "mola"), "mesa/mesa_cat": ("mesa", "mesa_cat")}.items():
        ok = (T[p] > 0) & (T[q] > 0.02)
        T["v"] = T[p] / T[q]
        print(k, T[ok].groupby("D", observed=True).v.median().round(3).tolist(), "by class", T[ok].groupby("DEG_RIM").v.median().round(3).tolist())
