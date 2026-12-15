"""Bootstrap intervals for the small-crater (1-2 km) vs large-crater (>=2 km) reversal
rates of scripts/age_pair_test.py, and the flagged share of older and younger interiors.

  python scripts/secondaries/reversal_bootstrap.py --out RUNDIR [--boot 100] [--jobs 8]

Same models as age_pair_test.py: one normal on log rho per diameter threshold, and a
bivariate normal on (log rho_small, log rho_large); edges are resampled with replacement.
One numerical change: the normal weights are renormalized on the grid. Without that, a
width below the grid step gives total weight above 1 and an inflated likelihood, so the
optimizer can run to a spurious zero-width solution (0% reversals).
Writes RUNDIR/reversal_bootstrap.json.
"""
import argparse, json, os
import numpy as np
import pandas as pd
from concurrent.futures import ProcessPoolExecutor
from scipy.optimize import minimize
from scipy.stats import binom, multivariate_normal, norm

g2 = np.linspace(-4, 4, 101); d2 = g2[1] - g2[0]
X, Y = np.meshgrid(g2, g2, indexing="ij")
PTS = np.stack([X.ravel(), Y.ravel()], 1)


def load(out):
    r = pd.read_parquet(os.path.join(out, "interior_counts.parquet"))
    e = pd.read_csv(os.path.join(out, "edges.csv")); e = e[e.kept]
    E = e[e.older.isin(r.index) & e.younger.isin(r.index)].reset_index(drop=True)
    mem = pd.read_parquet(os.path.join(out, "interior_members.parquet"))
    inmem = set(zip(mem.host, mem.crater))
    self_in = np.array([(o, y) in inmem for o, y in zip(E.older, E.younger)])
    Dy = r.loc[E.younger, "D_km"].to_numpy()

    def arr(col):
        ko, ky = r.loc[E.older, col].to_numpy().copy(), r.loc[E.younger, col].to_numpy()
        if col.startswith("k_"):
            ko = ko - (self_in & (Dy >= float(col[2:]))).astype(int)
        return ko, ky
    (k1o, k1y), (k2o, k2y), (L1o, L1y), (L2o, L2y) = arr("k_1"), arr("k_2"), arr("L_1"), arr("L_2")
    E["kso"], E["ksy"], E["Lso"], E["Lsy"] = k1o - k2o, k1y - k2y, L1o - L2o, L1y - L2y
    for dm in ("1", "1.5", "2", "3"):
        (E[f"k_{dm}_o"], E[f"k_{dm}_y"]), (E[f"L_{dm}_o"], E[f"L_{dm}_y"]) = arr(f"k_{dm}"), arr(f"L_{dm}")
    E["k2o"], E["k2y"], E["L2o"], E["L2y"] = k2o, k2y, L2o, L2y
    return E


def lm(ko, ky, Lo, Ly):
    K = ko + ky
    q = (np.exp(g2)[None, :] * Lo[:, None]) / (np.exp(g2)[None, :] * Lo[:, None] + Ly[:, None])
    return binom.pmf(ko[:, None], K[:, None], q)


def matrices(E):
    u = ((E.kso + E.ksy > 0) & (E.Lso > 0) & (E.Lsy > 0) & (E.k2o + E.k2y > 0) & (E.L2o > 0) & (E.L2y > 0)).to_numpy()
    s = E[u]
    c = lambda *k: [s[x].to_numpy() for x in k]
    return u, lm(*c("kso", "ksy", "Lso", "Lsy")), lm(*c("k2o", "k2y", "L2o", "L2y"))


def dens(p):
    s1, s2, rho = np.exp(p[2]), np.exp(p[3]), np.tanh(p[4])
    cov = [[s1 * s1, rho * s1 * s2], [rho * s1 * s2, s2 * s2]]
    W = multivariate_normal([p[0], p[1]], cov, allow_singular=True).pdf(PTS).reshape(X.shape)
    return W / max(W.sum(), 1e-300)


def fit(MS, ML, x0=(0.5, 0.6, np.log(0.4), np.log(0.3), 0.8)):
    f = lambda p: -np.sum(np.log(np.einsum("ni,ij,nj->n", MS, dens(p), ML, optimize=True) + 1e-300)) \
        if min(p[2], p[3]) > np.log(d2) and max(p[2], p[3]) < 1.5 and abs(p[4]) < 4 and max(abs(p[0]), abs(p[1])) < 3 else 1e12
    res = minimize(f, x0, method="Nelder-Mead", options={"maxiter": 1500, "xatol": 1e-3, "fatol": 1e-2})
    W = dens(res.x); W /= W.sum()
    return dict(ratio_small=float(np.exp(res.x[0])), ratio_large=float(np.exp(res.x[1])),
                sigma_small=float(np.exp(res.x[2])), sigma_large=float(np.exp(res.x[3])),
                rev_small=float(W[X < 0].sum()), rev_large=float(W[Y < 0].sum()),
                rev_small_only=float(W[(X < 0) & (Y > 0)].sum())), res.x


LG = np.linspace(-5, 5, 201)


def fit1(M):
    def nll(p):
        if not (np.log(0.05) <= p[1] < 1.5 and abs(p[0]) < 4):
            return 1e12
        w = norm.pdf(LG, p[0], np.exp(p[1]))
        return -np.sum(np.log(M @ (w / w.sum()) + 1e-300))
    x = min((minimize(nll, [0.5, l0], method="Nelder-Mead", options={"xatol": 1e-4, "fatol": 1e-4})
             for l0 in (np.log(0.4), np.log(0.12))), key=lambda z: z.fun).x
    return np.exp(x[0]), np.exp(x[1]), norm.cdf(-x[0] / np.exp(x[1]))


def by_dmin(E, boot=200, seed=0):
    rng = np.random.default_rng(seed); out = {}
    for dm in ("1", "1.5", "2", "3"):
        ko, ky, Lo, Ly = (E[f"{q}_{dm}_{w}"].to_numpy() for q, w in (("k", "o"), ("k", "y"), ("L", "o"), ("L", "y")))
        u = (ko + ky > 0) & (Lo > 0) & (Ly > 0)
        q = (np.exp(LG)[None, :] * Lo[u][:, None]); q = q / (q + Ly[u][:, None])
        M = binom.pmf(ko[u][:, None], (ko + ky)[u][:, None], q)
        r, s, f = fit1(M)
        bs = np.array([fit1(M[rng.integers(0, len(M), len(M))]) for _ in range(boot)])
        lo, hi = np.quantile(bs, [0.025, 0.975], axis=0).round(4)
        out[dm] = {"n": int(u.sum()), "ratio": round(r, 4), "ratio_95": [lo[0], hi[0]], "sigma": round(s, 4),
                   "sigma_95": [lo[1], hi[1]], "frac_inverted": round(f, 4), "frac_inverted_95": [lo[2], hi[2]]}
    return out


def nll_at(MS, ML, p):
    return -np.sum(np.log(np.einsum("ni,ij,nj->n", MS, dens(p), ML, optimize=True) + 1e-300))


def _job(a):
    MS, ML, x0 = a
    return fit(MS, ML, x0)[0]


def summarize(E, boot=100, jobs=8, seed=0):
    u, MS, ML = matrices(E)
    best, x = fit(MS, ML)
    for x0 in ((0.4, 0.5, np.log(0.6), np.log(0.5), 0.8), (0.3, 0.4, np.log(0.3), np.log(0.15), 1.0)):
        b2, x2 = fit(MS, ML, x0)
        if nll_at(MS, ML, x2) < nll_at(MS, ML, x):
            best, x = b2, x2
    rng = np.random.default_rng(seed)
    idx = [rng.integers(0, len(MS), len(MS)) for _ in range(boot)]
    with ProcessPoolExecutor(jobs) as ex:
        bs = pd.DataFrame(list(ex.map(_job, [(MS[i], ML[i], x) for i in idx])))
    d = {"n": int(u.sum()), **{k: round(v, 4) for k, v in best.items()}}
    for k in best:
        d[k + "_95"] = np.quantile(bs[k], [0.025, 0.975]).round(4).tolist()
    d["rev_small_minus_large_95"] = np.quantile(bs.rev_small - bs.rev_large, [0.025, 0.975]).round(4).tolist()
    return d


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True); ap.add_argument("--boot", type=int, default=100)
    ap.add_argument("--jobs", type=int, default=8)
    a = ap.parse_args()
    E = load(a.out)
    J = {"small_vs_large": summarize(E, a.boot, a.jobs), "by_dmin": by_dmin(E, a.boot)}
    json.dump(J, open(os.path.join(a.out, "reversal_bootstrap.json"), "w"), indent=1)
    print(json.dumps(J))
