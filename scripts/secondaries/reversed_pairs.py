"""Pairs whose 1-2 km craters reverse the superposition order, with a matched control group.

  python scripts/secondaries/reversed_pairs.py --out outputs --flags outputs/secondaries/secondary_flags.csv.gz --dest work/reversed

Reversed: the younger interior is denser in 1-2 km craters (conditional binomial p < 0.1) while the
craters >= 2 km on the same two interiors do not reverse the order at p < 0.1. Control: the older
interior is denser (p < 0.1), matched one to one on edge type and on the sizes of both craters.
"""
import argparse, json, os, sys
import numpy as np, pandas as pd
from scipy.stats import binom
sys.path.insert(0, os.path.dirname(__file__)); from reversal_bootstrap import load
ap = argparse.ArgumentParser(); ap.add_argument("--out", required=True); ap.add_argument("--flags"); ap.add_argument("--dest", required=True); a = ap.parse_args()
E = load(a.out); n = pd.read_csv(f"{a.out}/nodes.csv.gz", low_memory=False); D = n.D_km.to_numpy()
def p(ko, ky, Lo, Ly):
    K = ko + ky; q = Lo / (Lo + Ly); ok = (K > 0) & (Lo > 0) & (Ly > 0); return np.where(ok, binom.cdf(ko, K, q), 1), np.where(ok, binom.sf(ko - 1, K, q), 1)
E["p_rev"], E["p_ord"] = p(E.kso, E.ksy, E.Lso, E.Lsy); E["p_rev_large"], _ = p(E.k2o, E.k2y, E.L2o, E.L2y)
E["ratio_small"] = (E.kso / E.Lso) / (E.ksy / E.Lsy); E["D_old"], E["D_young"] = D[E.older], D[E.younger]
rv = E[(E.p_rev < .1) & (E.p_rev_large >= .1)].copy(); od = E[E.p_ord < .1].copy()
print("reversed", len(rv), "also reversed by larger craters", int(((E.p_rev < .1) & (E.p_rev_large < .1)).sum()), "ordered", len(od), "of", len(E)); print(rv.groupby("method").size().to_dict())
used = set(); ctl = []
for r in rv.sort_values("D_old", ascending=False).itertuples():
    c = od[(od.method == r.method) & ~od.index.isin(used)]; d = np.hypot(np.log(c.D_old / r.D_old), np.log(c.D_young / r.D_young)); i = d.idxmin(); used.add(i); ctl.append(i)
S = pd.concat([rv.assign(group="reversed"), od.loc[ctl].assign(group="control")]); S = S.sample(frac=1, random_state=7).reset_index(drop=True); S["case"] = np.arange(len(S))
for s in ("older", "younger"):
    for c in ("unit", "unit_period", "DEG_RIM", "DEG_FLR", "lat", "lon"): S[f"{c}_{s}"] = n[c].to_numpy()[S[s]]
os.makedirs(a.dest, exist_ok=True); S.to_csv(f"{a.dest}/reversed_pairs.csv", index=False)
W = []
for r in S.itertuples():
    for s in ("older", "younger"):
        k = getattr(r, s); W.append({"pair_id": f"{r.case}_{s}", "clat": float(n.lat[k]), "clon": float(n.lon[k] % 360), "hw_km": float(D[k] / 2 * 1.15)})
json.dump(W, open(f"{a.dest}/windows.json", "w")); print(S[["group", "method", "D_old", "D_young", "kso", "ksy", "ratio_small", "p_rev"]].groupby("group").describe().T.to_string()[:2500]); print(len(W))
# how many pairs would pass the reversed test by counting noise alone, if every older interior were RHO times denser?
K = (E.kso + E.ksy).to_numpy(); q1 = (E.Lso / (E.Lso + E.Lsy)).to_numpy(); ok = (K > 0) & (E.Lso > 0) & (E.Lsy > 0); out = {"reversed": len(rv), "ordered": len(od), "testable": int(ok.sum())}
for rho in (1.0, 1.36, 1.62):
    qr = rho * q1 / (rho * q1 + 1 - q1); tot = 0.; to = 0.
    for k_, q_, r_ in zip(K[ok], q1[ok], qr[ok]):
        x = np.arange(k_ + 1); pm = binom.pmf(x, k_, r_); tot += pm[binom.cdf(x, k_, q_) < .1].sum(); to += pm[binom.sf(x - 1, k_, q_) < .1].sum()
    out[f"expected_by_chance_ratio_{rho}"] = {"reversed": round(tot, 1), "ordered": round(to, 1)}
print(out); json.dump(out, open(f"{a.dest}/chance.json", "w"), indent=1)
