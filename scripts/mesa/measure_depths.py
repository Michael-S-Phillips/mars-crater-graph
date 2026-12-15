"""Depths and recentered positions from MESA for every cataloged crater in a diameter range.

  python scripts/mesa/measure_depths.py --work work --out outputs/mesa --dmin 3 --level 3

--level fixes the overview level (3 = 144 m, local copy); without it each crater gets the
level that puts --px pixels on its diameter, capped at 3. --nodes takes a parquet or CSV
with a `node` column and restricts the run to those craters. --cached-only skips craters
whose tiles would need the network. Writes mesa_depths[_TAG].parquet, one row per crater:
depth about the fitted center (depth_km) and about the catalog center (depth_cat_km), rim
height, shift east and north, fitted radius over catalog radius, fit quality, and the
fraction of cells inside 1.25 r with MESA data.
"""
import argparse, os, sys, time
import numpy as np
import pandas as pd
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", ".."))
from mcgraph.mesa import MesaDEM, aeqd_grid, level_for
from mcgraph.depth import measure, recenter, shift_limit

ap = argparse.ArgumentParser()
ap.add_argument("--work", required=True); ap.add_argument("--out", required=True)
ap.add_argument("--dmin", type=float, default=3.0); ap.add_argument("--dmax", type=float, default=600.0)
ap.add_argument("--level", type=int, default=None); ap.add_argument("--px", type=float, default=50.0)
ap.add_argument("--nodes", default=None); ap.add_argument("--cached-only", action="store_true")
ap.add_argument("--jobs", type=int, default=12); ap.add_argument("--tag", default="")
a = ap.parse_args()
S = {}


def run(c):
    if not S:
        S["dem"] = MesaDEM(mask_path=os.path.join(a.work, "mesa", "mesa_mars_dem_18m_v1_mask.tif"),
                           cache_dir=os.path.join(a.work, "mesa", "tiles"),
                           local_l3=os.path.join(a.work, "mesa", "mesa_L3_144m_tiles.f4"), mem_tiles=60)
        if a.cached_only:
            def no_network(which, level, _f=S["dem"]._ds):
                if which == "dem":
                    raise LookupError("not cached")
                return _f(which, level)
            S["dem"]._ds = no_network
            import mcgraph.mesa as M
            M.time = type("T", (), {"sleep": staticmethod(lambda s: None)})
    node, lat, lon, D = c
    L = a.level if a.level is not None else min(level_for(D, a.px), 3)
    r = D * 500
    try:
        z, x, y = aeqd_grid(S["dem"], lat, lon, D, 2.0, 80, level=L)
    except Exception as e:
        return dict(node=node, level=L, err=f"{type(e).__name__}: {e}"[:80])
    cx, cy, rf, rms, ok = recenter(z, x, y, r, shift_limit(D))
    m, m0 = measure(z, x, y, r, cx, cy), measure(z, x, y, r)
    return dict(node=node, level=L, depth_km=m["depth_m"] / 1000, depth_cat_km=m0["depth_m"] / 1000,
                rim_height_km=m["rim_height_m"] / 1000, shift_e_km=cx / 1000, shift_n_km=cy / 1000,
                r_fit=rf / r, fit_rms=rms, fit_ok=bool(ok), cover=m["cover"], rim_cover=m["rim_cover"])


if __name__ == "__main__":
    os.makedirs(a.out, exist_ok=True)
    c = pd.read_parquet(os.path.join(a.work, "catalog.parquet"))[["lat", "lon", "D_km"]]
    c = c[(c.D_km >= a.dmin) & (c.D_km < a.dmax)]
    if a.nodes:
        n = (pd.read_parquet if a.nodes.endswith(".parquet") else pd.read_csv)(a.nodes)
        c = c[c.index.isin(n.node)]
    # rows of tiles, then longitude: neighbors together, so each tile is read about once
    c = c.assign(row=(c.lat // 1.12).astype(int), lo=(c.lon + 180) % 360).sort_values(["row", "lo"])
    t = time.time()
    with ProcessPoolExecutor(a.jobs) as ex:
        R = pd.DataFrame(list(ex.map(run, zip(c.index, c.lat, c.lon, c.D_km), chunksize=100)))
    R = R.merge(c[["D_km"]], left_on="node", right_index=True).sort_values("node")
    R.to_parquet(os.path.join(a.out, f"mesa_depths{'_' + a.tag if a.tag else ''}.parquet"), index=False)
    print(f"{len(R)} craters in {time.time() - t:.0f} s; measured {R.depth_km.notna().mean():.3f}, fit ok {R.fit_ok.eq(True).mean():.3f}")
