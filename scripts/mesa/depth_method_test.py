"""Which depth measurement suits overlapping craters? Masked remeasurement and a test with known truth.

  python scripts/mesa/depth_method_test.py --work work --graph outputs --mesa outputs/mesa

Rim-overlap pairs with both craters 5-100 km on Noachian units, MOLA and MESA (144 m).
  plain    mcgraph.depth.measure, as used for mesa_depths.parquet
  masked   the same, but the larger crater is measured without the cells within 1.25 r of
           the smaller crater, and the smaller without the larger crater's rim (0.8-1.2 r).
           The rule uses sizes only, never the relative age.
Both are about catalog centers. Floors are the 5th percentile (p5) or median (p50) within 0.5 r.

Synthetic truth: an isolated real crater (the older) receives an analytic younger crater at
the geometry of a real pair; its depth before the stamp, and the stamp's depth on flat ground, are known. Both craters
are then measured on the stamped terrain.
Writes MESA/depth_method_pairs.parquet and MESA/depth_method_synthetic.parquet.
"""
import argparse, os, sys, time
import numpy as np
import pandas as pd
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", ".."))
from mcgraph.mesa import MesaDEM, aeqd_grid, aeqd_to_latlon
from mcgraph.dem import MolaDEM
from mcgraph.depth import _rim_crest

ap = argparse.ArgumentParser()
ap.add_argument("--work", required=True); ap.add_argument("--graph", required=True); ap.add_argument("--mesa", required=True)
ap.add_argument("--dmin", type=float, default=3.0); ap.add_argument("--dmax", type=float, default=100.0)
ap.add_argument("--jobs", type=int, default=10); ap.add_argument("--limit", type=int, default=0)
a = ap.parse_args()
S = {}


def dems():
    if not S:
        S["mola"] = MolaDEM(os.path.join(a.work, "mola128_global.i2"))
        S["mesa"] = MesaDEM(mask_path=os.path.join(a.work, "mesa", "mesa_mars_dem_18m_v1_mask.tif"),
                            cache_dir=os.path.join(a.work, "mesa", "tiles"), local_l3=os.path.join(a.work, "mesa", "mesa_L3_144m_tiles.f4"))
    return S


def grids(lat, lon, D):
    d = dems()
    z, x, y = aeqd_grid(d["mesa"], lat, lon, D, 2.0, 80, level=3)
    m = aeqd_grid(d["mola"], lat, lon, D, 2.0, 80)[0]
    return {"mesa": z, "mola": np.where(np.isfinite(z), m, np.nan)}, x, y


def depths(z, x, y, r, drop=None):
    """(rim - p5 floor, rim - median floor) in m; NaN when <40% of rim azimuths or <20% of the floor is left."""
    g = z if drop is None else np.where(drop, np.nan, z)
    d = np.hypot(x, y) / r; core = d < 0.5; fl = core & np.isfinite(g)
    c = _rim_crest(g, x, y, 0.0, 0.0, r, 0.8, 1.25)[:, 0]
    if np.isfinite(c).mean() < 0.4 or fl.sum() < 0.2 * core.sum():
        return np.nan, np.nan
    rim = np.nanmedian(c); q = np.percentile(g[fl], [5, 50])
    return rim - q[0], rim - q[1]


def partner_xy(la, lo, lb, lob):
    """Offset of b from a in m (east, north)."""
    R = 3389500.0; p, l, q, m = map(np.radians, (la, lo, lb, lob))
    c = np.arccos(np.clip(np.sin(p) * np.sin(q) + np.cos(p) * np.cos(q) * np.cos(m - l), -1, 1))
    az = np.arctan2(np.cos(q) * np.sin(m - l), np.cos(p) * np.sin(q) - np.sin(p) * np.cos(q) * np.cos(m - l))
    return R * c * np.sin(az), R * c * np.cos(az)


def one(job):
    i, a1, o1, D1, a2, o2, D2 = job           # 1 = larger, 2 = smaller
    rec = dict(pair=i)
    for tag, (la, lo, D, lb, lob, Db, rule) in {"big": (a1, o1, D1, a2, o2, D2, "disk"), "small": (a2, o2, D2, a1, o1, D1, "rim")}.items():
        try:
            G, x, y = grids(la, lo, D)
        except Exception:
            continue
        bx, by = partner_xy(la, lo, lb, lob); q = np.hypot(x - bx, y - by) / (Db * 500)
        drop = q < 1.25 if rule == "disk" else (q > 0.8) & (q < 1.2)
        for k, z in G.items():
            p = depths(z, x, y, D * 500); m = depths(z, x, y, D * 500, drop)
            rec.update({f"{k}_{tag}_plain_p5": p[0], f"{k}_{tag}_plain_p50": p[1], f"{k}_{tag}_masked_p5": m[0], f"{k}_{tag}_masked_p50": m[1]})
    return rec


def stamp(z, x, y, bx, by, r, depth, height):
    """Replace the terrain inside r by a bowl below the mean pre-impact surface; add a rim that decays as (q)^-3 outside."""
    q = np.hypot(x - bx, y - by) / r; ring = (q < 1.0) & np.isfinite(z)
    if ring.sum() < 20:
        return None
    A = np.c_[x[ring], y[ring], np.ones(ring.sum())]; p, *_ = np.linalg.lstsq(A, z[ring], rcond=None)
    base = p[0] * x + p[1] * y + p[2]
    bowl = height - depth * (1 - np.clip((q - 0.5) / 0.5, 0, 1) ** 2)
    out = np.where(q < 1, base + bowl, z + height * np.clip(q, 1, None) ** -3.0)
    return np.where(np.isfinite(z), out, np.nan)


def synth(job):
    i, la, lo, D, s, sep, az, rel = job       # host crater; younger/older diameter ratio, separation in host radii, azimuth, relative depth
    try:
        G, x, y = grids(la, lo, D)
    except Exception:
        return dict(i=i)
    r = D * 500; Db = D * s; rb = Db * 500; bx, by = sep * r * np.sin(az), sep * r * np.cos(az)
    d0 = min(0.2 * Db, 0.354 * Db ** 0.518) * 1000; dep = rel * d0; rec = dict(i=i, true_young=dep)
    q = np.hypot(x - bx, y - by) / rb
    small_is_young = s <= 1
    drop = q < 1.25 if small_is_young else (q > 0.8) & (q < 1.2)
    for k, z in G.items():
        t = depths(z, x, y, r); n = stamp(z, x, y, bx, by, rb, dep, 0.2 * dep)
        if n is None:
            return rec
        p, m = depths(n, x, y, r), depths(n, x, y, r, drop)
        rec.update({f"{k}_true_p5": t[0], f"{k}_true_p50": t[1], f"{k}_plain_p5": p[0], f"{k}_plain_p50": p[1], f"{k}_masked_p5": m[0], f"{k}_masked_p50": m[1]})
    # the younger crater, measured on its own grid over the host's terrain
    lb, lob = aeqd_to_latlon(la, lo, bx, by)
    try:
        G, x, y = grids(float(lb), float(lob) % 360, Db)
    except Exception:
        return rec
    hx, hy = partner_xy(float(lb), float(lob), la, lo); q = np.hypot(x - hx, y - hy) / r
    drop = (q > 0.8) & (q < 1.2) if small_is_young else q < 1.25
    flat = depths(stamp(np.zeros_like(x), x, y, 0.0, 0.0, rb, dep, 0.2 * dep), x, y, rb)
    rec["young_true_p5"], rec["young_true_p50"] = flat
    for k, z in G.items():
        n = stamp(z, x, y, 0.0, 0.0, rb, dep, 0.2 * dep)
        if n is None:
            continue
        p, m = depths(n, x, y, rb), depths(n, x, y, rb, drop)
        rec.update({f"{k}_young_plain_p5": p[0], f"{k}_young_plain_p50": p[1], f"{k}_young_masked_p5": m[0], f"{k}_young_masked_p50": m[1]})
    return rec


def hirise(job):
    """This method on MOLA and MESA for the HiRISE comparison craters."""
    i, la, lo, D = job; G, x, y = grids(la, lo, D); rec = dict(node=i)
    for k, z in G.items():
        rec[f"{k}_p5"], rec[f"{k}_p50"] = depths(z, x, y, D * 500)
    return rec


if __name__ == "__main__":
    n = pd.read_csv(os.path.join(a.graph, "nodes.csv.gz"), low_memory=False)
    e = pd.read_csv(os.path.join(a.graph, "edges.csv")); e = e[e.kept & e.method.isin(["arc", "topo+arc"])].reset_index(drop=True)
    D, per, lat, lon = n.D_km.to_numpy(), n.unit_period.to_numpy(), n.lat.to_numpy(), n.lon.to_numpy()
    o, y = e.older.to_numpy(), e.younger.to_numpy()
    k = (per[o] == "N") & (per[y] == "N") & (np.minimum(D[o], D[y]) >= a.dmin) & (np.maximum(D[o], D[y]) < a.dmax)
    e = e[k].reset_index(drop=True); o, y = o[k], y[k]
    e["big"] = np.where(D[o] >= D[y], o, y); e["small"] = np.where(D[o] >= D[y], y, o)
    if a.limit:
        e = e.iloc[:a.limit]
    t0 = time.time(); B, s = e.big.to_numpy(), e.small.to_numpy()
    jobs = list(zip(range(len(e)), lat[B], lon[B], D[B], lat[s], lon[s], D[s]))
    P = pd.read_parquet(os.path.join(a.graph, "pairs_evidence.parquet"), columns=["big", "small", "kind"]); P = P[P.kind.isin(["overlap", "contain"])]
    P = P[D[P.small] >= 0.1 * D[P.big]]
    busy = np.zeros(len(n), bool); busy[P.big] = True; busy[P.small] = True
    host = np.flatnonzero(~busy & (D >= 10) & (D < a.dmax) & (per == "N")); rng = np.random.default_rng(3)
    g = e.iloc[rng.integers(0, len(e), 4000)]
    ho = rng.choice(host, 4000); go, gy = g.older.to_numpy(), g.younger.to_numpy()
    sj = list(zip(range(4000), lat[ho], lon[ho], D[ho], D[gy] / D[go], g.d_km.to_numpy() / (D[go] / 2), rng.uniform(0, 2 * np.pi, 4000), rng.uniform(0.1, 1.0, 4000)))
    with ProcessPoolExecutor(a.jobs) as ex:
        R = pd.DataFrame(list(ex.map(one, jobs, chunksize=20))); Q = pd.DataFrame(list(ex.map(synth, sj, chunksize=20)))
    h = pd.read_csv(os.path.join(a.mesa, "hirise_depths.csv")); h = h[h.D_km >= 3]
    pd.DataFrame([hirise(j) for j in h[["node", "lat", "lon", "D_km"]].itertuples(index=False, name=None)]).to_csv(os.path.join(a.mesa, "depth_method_hirise.csv"), index=False)
    e["pair"] = range(len(e)); e.merge(R, on="pair").to_parquet(os.path.join(a.mesa, "depth_method_pairs.parquet"))
    Q["host"] = ho; Q["D_km"] = D[ho]; Q["ratio"], Q["sep"] = [j[4] for j in sj], [j[5] for j in sj]; Q["deg"] = n.DEG_RIM.to_numpy()[ho]
    Q.to_parquet(os.path.join(a.mesa, "depth_method_synthetic.parquet"))
    print(len(e), "pairs,", len(Q), "synthetic,", round(time.time() - t0), "s")
