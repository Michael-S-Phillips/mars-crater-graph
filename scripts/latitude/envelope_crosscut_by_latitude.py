"""Fresh-depth relation and crosscut test in |latitude| bands.

  python scripts/latitude/envelope_crosscut_by_latitude.py --graph outputs --mesa outputs/mesa --out outputs/latitude

(1) Median and 90th percentile of depth / d0 for rim class 4, d0 = min(0.2 D, A D^B), by band and size,
    and the power law ln(depth) = ln A + B ln D at the 90th percentile for 8-100 km.
(2) Share of rim-overlap pairs (both craters >= 10 km or 3-10 km, Noachian units) whose younger crater has
    the larger relative depth, with the global d0 and with relative depth ranked against all craters of
    similar size in the same band, so that a size trend that differs between bands cancels.
"""
import argparse, json
import numpy as np, pandas as pd
from scipy.optimize import linprog
ap = argparse.ArgumentParser(); ap.add_argument("--graph", required=True); ap.add_argument("--mesa", required=True); ap.add_argument("--out", required=True); a = ap.parse_args()
n = pd.read_csv(f"{a.graph}/nodes.csv.gz", low_memory=False); e = pd.read_csv(f"{a.graph}/edges.csv"); e = e[e.kept & e.method.isin(["arc", "topo+arc"])]
D, al, N = n.D_km.to_numpy(), n.lat.abs().to_numpy(), len(n); noa = (n.unit_period == "N").to_numpy(); rng = np.random.default_rng(0)
BANDS = [(0, 30), (30, 50), (50, 90), (0, 90)]; SRC = {"MOLA": (f"{a.graph}/crater_depths_matched.parquet", .28, .51), "MESA": (f"{a.mesa}/mesa_depths.parquet", .354, .518)}


def q90(D, d):
    x, y = np.log(D), np.log(d); k = len(x); X = np.c_[np.ones(k), x]
    b = linprog(np.r_[np.zeros(4), np.full(k, .9), np.full(k, .1)], A_eq=np.hstack([X, -X, np.eye(k), -np.eye(k)]), b_eq=y, bounds=(0, None), method="highs").x
    return np.exp(b[0] - b[2]), b[1] - b[3]


R = {}
for s, (f, A, B) in SRC.items():
    t = pd.read_parquet(f); d = np.full(N, np.nan); d[t.node] = t.depth_km; d[d <= 0] = np.nan; q = d / np.minimum(.2 * D, A * D ** B); R[s] = {"class4": {}, "crosscut": {}}
    for lo, hi in BANDS:
        bk = f"{lo}-{hi}"; b = (al >= lo) & (al < hi); c4 = b & (n.DEG_RIM == 4).to_numpy() & np.isfinite(q); row = {}
        for u, v in ((3, 5), (5, 8), (8, 15), (15, 100)):
            x = q[c4 & (D >= u) & (D < v)]; row[f"{u}-{v}"] = {"n": len(x), "p50": round(float(np.median(x)), 3), "p90": round(float(np.quantile(x, .9)), 3)} if len(x) > 10 else {"n": len(x)}
        k = c4 & (D >= 8) & (D < 100)
        if k.sum() > 60:
            bs = np.array([q90(D[i], d[i]) for i in (rng.choice(np.flatnonzero(k), k.sum()) for _ in range(100))]); p = q90(D[k], d[k])
            row["p90_power"] = {"n": int(k.sum()), "A": round(p[0], 3), "A_ci": np.quantile(bs[:, 0], [.025, .975]).round(3).tolist(), "B": round(p[1], 3), "B_ci": np.quantile(bs[:, 1], [.025, .975]).round(3).tolist(), "d_at_20km": round(p[0] * 20 ** p[1], 2), "d20_ci": np.quantile(bs[:, 0] * 20 ** bs[:, 1], [.025, .975]).round(2).tolist()}
        R[s]["class4"][bk] = row
        rk = np.full(N, np.nan); pool = np.flatnonzero(b & noa & np.isfinite(d) & (D >= 2.5)); pool = pool[np.argsort(D[pool])]; dd = d[pool] / D[pool]; w = 250
        for i, p_ in enumerate(pool): g = dd[max(0, i - w):i + w]; rk[p_] = (g < dd[i]).mean()
        o, y = e.older.to_numpy(), e.younger.to_numpy(); out = {}
        for nm, u, v in ((">=10", 10, 1e9), ("3-10", 3, 10)):
            m = b[o] & b[y] & noa[o] & noa[y] & (D[o] >= u) & (D[y] >= u) & (D[o] < v) & (D[y] < v) & np.isfinite(q[o]) & np.isfinite(q[y])
            for kind, z in (("global_d0", q), ("rank_in_band", rk)):
                h = (z[y] > z[o])[m]; sm = h[D[y[m]] < D[o[m]]]; lg = h[D[y[m]] >= D[o[m]]]; bs = [rng.choice(h, len(h)).mean() for _ in range(1000)]
                out[f"{nm} {kind}"] = {"n": len(h), "frac": round(float(h.mean()), 3), "ci95": np.quantile(bs, [.025, .975]).round(3).tolist(), "younger_smaller": [len(sm), round(float(sm.mean()), 3)], "younger_larger": [len(lg), round(float(lg.mean()), 3)]}
        R[s]["crosscut"][bk] = out
json.dump(R, open(f"{a.out}/envelope_crosscut_by_latitude.json", "w"), indent=1)
for s in R:
    for part in R[s]:
        for b, r in R[s][part].items(): print(s, part, b); [print("    ", k, v) for k, v in r.items()]
