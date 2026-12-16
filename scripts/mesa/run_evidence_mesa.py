"""Rim-continuity test (E1) on MESA, merged with the unchanged rim-arc test (E2).

  python scripts/mesa/run_evidence_mesa.py --work work --graph outputs --rundir work/mesa/run

Same test and thresholds as scripts/run_evidence.py, with two changes: elevations come
from MESA at the overview level that keeps >= 50 pixels on each crater's diameter, and
rim profiles use centers and radii fitted to the MESA rim (mcgraph.depth.recenter), since
catalog centers are off by 0.2-0.5 km. Pair geometry (kind, overlap fractions) stays as
cataloged. Every overlap pair is tested down to 1 km; the resolution limit is set later
from agreement by size (--min-small-km).

Writes RUNDIR/crater_fits.parquet, pairs_e1_all.parquet (votes with no size limit, for
catalog and fitted centers) and pairs_evidence.parquet, which build_graph.py and
validate.py read with --work RUNDIR.
"""
import argparse, os, pickle, sys, time
import numpy as np
import pandas as pd
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", ".."))
from mcgraph.catalog import load_robbins  # noqa: F401  (documents the catalog columns used)
from mcgraph.mesa import MesaDEM, aeqd_grid, aeqd_to_latlon, level_for, PIXEL_M, TILE
from mcgraph.depth import measure, recenter, shift_limit
from mcgraph.evidence import rim_profiles, topo_test, combine

ap = argparse.ArgumentParser()
ap.add_argument("--work", required=True); ap.add_argument("--graph", required=True); ap.add_argument("--rundir", required=True)
ap.add_argument("--min-small-km", type=float, default=3.0)
ap.add_argument("--jobs", type=int, default=12); ap.add_argument("--fetch-threads", type=int, default=24)
ap.add_argument("--no-fetch", action="store_true")
ap.add_argument("--centers", choices=["offset", "catalog", "fitted"], default="offset", help="crater centers for the votes that enter pairs_evidence")
ap.add_argument("--offset-km", default="-0.21,-0.17", help="east, north shift of every catalog center; the median rim shift of class 3-4 craters 3-20 km")
a = ap.parse_args()
KW = dict(mask_path=os.path.join(a.work, "mesa", "mesa_mars_dem_18m_v1_mask.tif"), cache_dir=os.path.join(a.work, "mesa", "tiles"),
          local_l3=os.path.join(a.work, "mesa", "mesa_L3_144m_tiles.f4"))
PX = 50.0
S = {}


def tiles_for(dem, lat, lon, D, k, px=PX):
    """(level, row, col) of the remote tiles that windows of k radii touch."""
    out = set()
    for la, lo, d in zip(lat, lon, D):
        L = level_for(d, px)
        if L >= 3:
            continue
        h, w = dem.shape(L); pm = PIXEL_M * 2 ** L; lo = (lo + 180) % 360 - 180
        hy = k * d * 500 / pm + 2; hx = hy / max(np.cos(np.radians(min(abs(la) + hy * pm / 59274, 89.5))), 0.02)
        cy, cx = (90 - la) / 180 * h, (lo + 180) / 360 * w
        for i in range(int(max(cy - hy, 0)) // TILE, int(min(cy + hy, h - 1)) // TILE + 1):
            for c in range(int(np.floor((cx - hx) / TILE)), int((cx + hx) // TILE) + 1):
                out.add((L, i, c % (-(-w // TILE))))
    return out


def fetch(dem, tiles, threads):
    todo = [t for t in sorted(tiles) if not os.path.exists(os.path.join(dem.cache_dir, f"L{t[0]}", str(t[1]), f"{t[2]}.tif"))]
    print(f"tiles: {len(tiles)} needed, {len(todo)} to fetch", flush=True)
    t0 = time.time(); n = 0
    with ThreadPoolExecutor(threads) as ex:
        for _ in ex.map(lambda t: dem._tile("dem", *t) is None, todo):
            n += 1
            if n % 5000 == 0:
                print(f"  {n}/{len(todo)} {time.time() - t0:.0f}s", flush=True)
    print(f"fetched {len(todo)} tiles in {time.time() - t0:.0f}s", flush=True)


def one(job):
    if "dem" not in S:
        S["dem"] = MesaDEM(**KW, mem_tiles=60)
    node, lat, lon, D = job
    dem = S["dem"]; L = min(level_for(D, PX), 3); r = D * 500    # level 3 is local
    try:
        z, x, y = aeqd_grid(dem, lat, lon, D, 2.0, 80, level=L)
    except Exception as e:
        return node, {"err": str(e)[:80]}, None, None
    cx, cy, rf, rms, ok = recenter(z, x, y, r, shift_limit(D))
    la, lo = aeqd_to_latlon(lat, lon, cx, cy)
    m = measure(z, x, y, r, cx, cy)
    rec = dict(lat_fit=float(la), lon_fit=float(lo) % 360, r_fit_km=rf / 1000, shift_e_km=cx / 1000, shift_n_km=cy / 1000,
               fit_rms=rms, fit_ok=ok, depth_km=m["depth_m"] / 1000, rim_height_km=m["rim_height_m"] / 1000, cover=m["cover"])
    prof = []
    for la0, lo0, r0 in ((lat, lon, D / 2), (rec["lat_fit"], rec["lon_fit"], rec["r_fit_km"])):
        df = pd.DataFrame({"lat": [la0], "lon": [lo0], "r_km": [r0]})
        p = rim_profiles(df, [0], dem.at_level(L), px_km=PIXEL_M * 2 ** L / 1000).get(0)
        if p is not None:
            # NaN samples (masked cells) would poison the medians in _arc_stats
            g = np.isfinite(p["prom"]); p = {k: v[g] for k, v in p.items()}
        prof.append(p)
    return node, rec, prof[0], prof[1]


def one_offset(job):
    """Rim profile about the catalog center moved by the constant registration offset."""
    if "dem" not in S:
        S["dem"] = MesaDEM(**KW, mem_tiles=60)
    node, lat, lon, D = job
    L = min(level_for(D, PX), 3); ex, ny = (float(v) * 1000 for v in a.offset_km.split(","))
    la, lo = aeqd_to_latlon(lat, lon, ex, ny)
    df = pd.DataFrame({"lat": [float(la)], "lon": [float(lo) % 360], "r_km": [D / 2]})
    p = rim_profiles(df, [0], S["dem"].at_level(L), px_km=PIXEL_M * 2 ** L / 1000).get(0)
    if p is not None:
        g = np.isfinite(p["prom"]); p = {k: v[g] for k, v in p.items()}
    return node, p


def in_parts(fn, jobs, parts, t0):
    """Map fn over jobs, saving every 2,000 results so a stopped run resumes."""
    os.makedirs(parts, exist_ok=True); res = []
    with ProcessPoolExecutor(a.jobs) as ex:
        for k in range(0, len(jobs), 2000):
            f = os.path.join(parts, f"{k:06d}.pkl")
            if os.path.exists(f):
                with open(f, "rb") as fh:
                    res += pickle.load(fh)
                continue
            q = list(ex.map(fn, jobs[k:k + 2000], chunksize=20))
            with open(f + ".tmp", "wb") as fh:
                pickle.dump(q, fh)
            os.replace(f + ".tmp", f); res += q
            print(f"  {len(res)}/{len(jobs)} craters, {time.time() - t0:.0f}s", flush=True)
    return res


if __name__ == "__main__":
    os.makedirs(a.rundir, exist_ok=True)
    cat = pd.read_parquet(os.path.join(a.work, "catalog.parquet"))
    pairs = pd.read_parquet(os.path.join(a.graph, "pairs_evidence.parquet"))
    ov = pairs[pairs.kind == "overlap"]
    nodes = np.union1d(ov.big, ov.small); c = cat.loc[nodes]
    if not a.no_fetch:
        dem = MesaDEM(**KW)
        fetch(dem, tiles_for(dem, c.lat, c.lon, c.D_km, 2.05), a.fetch_threads)
    t0 = time.time()
    o = np.lexsort(((c.lon.to_numpy() + 180) % 360, c.lat.to_numpy() // 0.62))    # bands of tile rows, then longitude: each tile is read about once
    jobs = list(zip(nodes[o], c.lat.to_numpy()[o], c.lon.to_numpy()[o], c.D_km.to_numpy()[o]))
    res = in_parts(one, jobs, os.path.join(a.rundir, "e1_parts"), t0)
    fits = pd.DataFrame([r[1] for r in res], index=pd.Index([r[0] for r in res], name="node")).sort_index()
    fits.to_parquet(os.path.join(a.rundir, "crater_fits.parquet"))
    print(f"{len(fits)} craters, fit ok {fits.fit_ok.fillna(False).mean():.3f} ({time.time() - t0:.0f}s)", flush=True)
    P0 = {r[0]: r[2] for r in res if r[2] is not None}; P1 = {r[0]: r[3] for r in res if r[3] is not None}
    moved = cat[["lat", "lon", "r_km"]].copy()
    ok = fits.index[fits.fit_ok.fillna(False).astype(bool)]
    moved.loc[ok, "lat"], moved.loc[ok, "lon"], moved.loc[ok, "r_km"] = fits.lat_fit[ok], fits.lon_fit[ok], fits.r_fit_km[ok]
    T0 = topo_test(ov, cat, P0, min_small_D_km=0.0)
    T1 = topo_test(ov, moved, P1, min_small_D_km=0.0)
    P2 = {n: p for n, p in in_parts(one_offset, jobs, os.path.join(a.rundir, "e1_offset_parts"), t0) if p is not None}
    off = cat[["lat", "lon", "r_km"]].copy()
    ex, ny = (float(v) * 1000 for v in a.offset_km.split(","))
    off["lat"], off["lon"] = aeqd_to_latlon(cat.lat.to_numpy(), cat.lon.to_numpy(), ex, ny); off["lon"] %= 360
    T2 = topo_test(ov, off, P2, min_small_D_km=0.0)
    allv = ov[["big", "small", "r_big", "r_small", "arc_vote", "arc_score", "topo_vote", "P_big", "P_small", "deg_vote", "vote", "confidence"]].rename(
        columns={"topo_vote": "topo_mola", "P_big": "P_big_mola", "P_small": "P_small_mola", "vote": "vote_mola", "confidence": "confidence_mola"})
    allv = allv.join(T0.add_suffix("_cat")).join(T1.add_suffix("_fit")).join(T2.add_suffix("_off"))
    allv.to_parquet(os.path.join(a.rundir, "pairs_e1_all.parquet"))
    t = {"offset": T2, "catalog": T0, "fitted": T1}[a.centers].copy()
    small = 2 * ov.r_small < a.min_small_km
    t.loc[small, "topo_vote"] = 0; t.loc[small, "topo_conflict"] = False
    new = ov.drop(columns=[k for k in [*t.columns, "vote", "confidence", "method"] if k in ov.columns]).join(t)
    new = pd.concat([new, combine(new)], axis=1)
    out = pairs.copy()
    for k in [*t.columns, "vote", "confidence", "method"]:
        out.loc[ov.index, k] = new[k]
    out.to_parquet(os.path.join(a.rundir, "pairs_evidence.parquet"))
    dst = os.path.join(a.rundir, "catalog.parquet")
    if not os.path.lexists(dst):
        os.symlink(os.path.abspath(os.path.join(a.work, "catalog.parquet")), dst)
    print(new.confidence.value_counts().to_dict())
