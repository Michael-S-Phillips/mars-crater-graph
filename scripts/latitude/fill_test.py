"""Is the shallowing poleward of 30 degrees floor fill or erosion? Compare the loss of depth with the loss of rim height.

  python scripts/latitude/fill_test.py --graph outputs --mesa outputs/mesa --out outputs/latitude

MESA depths and rim heights, Noachian units. Diffusion lowers depth and rim height together, fill lowers depth only.
"""
import argparse, json
import numpy as np, pandas as pd
ap = argparse.ArgumentParser(); [ap.add_argument(k, required=True) for k in ("--graph", "--mesa", "--out")]; a = ap.parse_args(); rng = np.random.default_rng(0); R = {}
n = pd.read_csv(f"{a.graph}/nodes.csv.gz", low_memory=False, usecols=["node", "lat", "D_km", "unit_period", "DEG_RIM"]).merge(pd.read_parquet(f"{a.mesa}/mesa_depths.parquet").query("cover > .9")[["node", "depth_km", "rim_height_km"]], on="node")
n = n[(n.unit_period == "N") & (n.depth_km > 0) & n.rim_height_km.notna()]; al = n.lat.abs()
for nm, k in (("all", np.ones(len(n), bool)), ("rim class 3-4", (n.DEG_RIM >= 3).to_numpy())):
    for lo, hi in ((3, 5), (5, 10), (10, 20), (20, 50)):
        ref = None
        for u, v in ((0, 30), (30, 40), (40, 50), (50, 90)):
            x = n[k & (n.D_km >= lo) & (n.D_km < hi) & (al >= u) & (al < v)][["depth_km", "rim_height_km"]].to_numpy() * 1e3; bs = np.array([np.median(x[rng.integers(0, len(x), len(x))], axis=0) for _ in range(500)]); m = np.median(x, axis=0)
            if ref is None: ref = (m, bs)
            r, rb = m / ref[0], bs / ref[1]
            R[f"{nm} {lo}-{hi} km {u}-{v}"] = {"n": len(x), "depth_m": round(m[0]), "rim_m": round(m[1]), "depth_lost_m": round(ref[0][0] - m[0]), "rim_lost_m": round(ref[0][1] - m[1]), "depth_ratio": round(r[0], 2), "rim_ratio": round(r[1], 2), "rim_minus_depth_ratio_ci95": np.quantile(rb[:, 1] - rb[:, 0], [.025, .975]).round(2).tolist()}
json.dump(R, open(f"{a.out}/fill_test.json", "w"), indent=1); [print(k, v) for k, v in R.items()]
