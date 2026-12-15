"""Fresh-crater depth envelope from rim-degradation-class 4 craters.

  python scripts/mesa/fresh_envelope.py --graph outputs --mesa outputs/mesa/mesa_depths.parquet --out outputs/mesa

Quantile regression of ln(depth) on ln(D) at the 90th percentile and the median, for
MOLA depths (Robbins and Hynek, 2012) and MESA depths of the same craters. The envelope in
the degradation model is d0 = min(0.2 D, 0.28 D^0.51), described there as the 90th
percentile of class 4 depths. Craters below the simple-complex transition are reported as
d/D in diameter bins. Intervals are 95% bootstrap intervals over craters.
"""
import argparse, json, os
import numpy as np
import pandas as pd
from scipy.optimize import linprog

ap = argparse.ArgumentParser()
ap.add_argument("--graph", required=True); ap.add_argument("--mesa", required=True); ap.add_argument("--out", required=True)
ap.add_argument("--dmin", type=float, default=8.0); ap.add_argument("--dmax", type=float, default=100.0)
a = ap.parse_args()


def qreg(x, y, tau):
    """(intercept, slope) of the tau-quantile line, by linear programming."""
    n = len(x); X = np.c_[np.ones(n), x]
    c = np.r_[np.zeros(4), np.full(n, tau), np.full(n, 1 - tau)]
    A = np.hstack([X, -X, np.eye(n), -np.eye(n)])
    b = linprog(c, A_eq=A, b_eq=y, bounds=(0, None), method="highs").x
    return b[0] - b[2], b[1] - b[3]


def fit(D, d, tau, nb=200, seed=0):
    x, y = np.log(D), np.log(d); rng = np.random.default_rng(seed)
    b0, b1 = qreg(x, y, tau)
    bs = np.array([qreg(x[i], y[i], tau) for i in (rng.integers(0, len(x), len(x)) for _ in range(nb))])
    q = lambda v: [round(float(u), 4) for u in np.quantile(v, [.025, .975])]
    return {"A": round(float(np.exp(b0)), 4), "A_ci": q(np.exp(bs[:, 0])), "B": round(float(b1), 4), "B_ci": q(bs[:, 1]), "n": len(x)}


n = pd.read_csv(os.path.join(a.graph, "nodes.csv.gz"), low_memory=False, usecols=["node", "D_km", "DEG_RIM"])
t = n[n.DEG_RIM == 4].merge(pd.read_parquet(os.path.join(a.graph, "crater_depths_matched.parquet"))[["node", "depth_km"]].rename(columns={"depth_km": "mola"}), on="node", how="left")
t = t.merge(pd.read_parquet(a.mesa)[["node", "depth_km"]].rename(columns={"depth_km": "mesa"}), on="node", how="left")
out = {"fit_range_km": [a.dmin, a.dmax], "class4": int(len(t))}
big = t[(t.D_km >= a.dmin) & (t.D_km < a.dmax) & (t.mola > 0) & (t.mesa > 0)]
for k in ("mola", "mesa"):
    out[k] = {f"p{round(100 * tau)}": fit(big.D_km.to_numpy(), big[k].to_numpy(), tau) for tau in (0.5, 0.9)}
bins = [3, 4, 5, 6, 8, 12, 20, 40, 100]; env = lambda D: np.minimum(0.2 * D, 0.28 * D ** 0.51)
out["bins"] = []
for lo, hi in zip(bins[:-1], bins[1:]):
    s = t[(t.D_km >= lo) & (t.D_km < hi)]; row = {"D": [lo, hi]}
    for k in ("mola", "mesa"):
        v = s[s[k] > 0]
        if len(v) > 10:
            row[k] = {"n": int(len(v)), "dD_p50": round(float((v[k] / v.D_km).median()), 4), "dD_p90": round(float((v[k] / v.D_km).quantile(.9)), 4),
                      "over_env_p50": round(float((v[k] / env(v.D_km)).median()), 3), "over_env_p90": round(float((v[k] / env(v.D_km)).quantile(.9)), 3)}
    out["bins"].append(row)
json.dump(out, open(os.path.join(a.out, "fresh_envelope.json"), "w"), indent=1)
print(json.dumps({k: v for k, v in out.items() if k != "bins"}, indent=1)); print(pd.json_normalize(out["bins"]).to_string())
