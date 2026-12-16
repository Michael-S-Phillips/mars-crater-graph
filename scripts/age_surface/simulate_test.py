"""Check the age-surface model on synthetic planets with known ages.

  python scripts/age_surface/simulate_test.py [--seeds 3]

Draws a smooth terrain crater-time field with a sharp north-south step, drops craters
>= dmin through time, erases every crater whose center a later, larger rim encloses, and
runs the same model on the survivors. Reports bias and interval coverage.
"""
import argparse, json, os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", ".."))
from mcgraph.agesurface import *

ap = argparse.ArgumentParser()
ap.add_argument("--seeds", type=int, default=3); ap.add_argument("--dmin", type=float, default=3)
ap.add_argument("--ncell", type=int, default=5000); ap.add_argument("--draws", type=int, default=60)
ap.add_argument("--out", default="outputs/age_surface/simulation.json")
a = ap.parse_args()
pts = fibonacci_sphere(a.ncell); F = Field(pts); tree = cKDTree(pts)
pix = fibonacci_sphere(1_500_000); pc = tree.query(pix)[1]
res = []
for seed in range(a.seeds):
    rng = np.random.default_rng(seed)
    z = draws(np.zeros(a.ncell), F.precision(0.5, 2500), 1, rng)[:, 0]
    truth = np.exp(np.log(0.006) + z + 0.7 * np.tanh(-pts[:, 2] / 0.02))
    tmax = truth.max()
    n = rng.poisson(tmax * AREA_MARS * (pf_rel(a.dmin) - pf_rel(362.)))
    p = rng.standard_normal((n, 3)); p /= np.linalg.norm(p, axis=1)[:, None]
    dg = np.geomspace(a.dmin, 362, 4000); cg = 1 - (pf_rel(dg) - pf_rel(362.)) / (pf_rel(a.dmin) - pf_rel(362.))
    D = np.interp(rng.random(n), cg, dg); t = rng.random(n) * tmax        # t = crater time before present
    c = tree.query(p)[1]
    ok = t < truth[c]; p, D, t, c = p[ok], D[ok], t[ok], c[ok]
    tr = cKDTree(p); dead = np.zeros(len(D), bool); E = []
    for h in np.argsort(-D):
        for q in tr.query_ball_point(p[h], 2 * np.sin(D[h] / 4 / R_MARS_KM)):
            if D[q] < D[h] and t[q] > t[h]:
                dead[q] = True
    p, D, t, c = p[~dead], D[~dead], t[~dead], c[~dead]
    tr = cKDTree(p)
    G, extra = age_dag(D, p, [])
    assert all(t[u] > t[v] for u, v in G.edges)
    cov = cover_pixels(pix, p, D)
    Lam = terrain_exposure(pix, pc, cov, a.dmin, a.ncell)
    # exact host exposure, from pixels for craters large enough, else whole floor
    L = host_exposure(D, a.dmin) ; tp = cKDTree(pix)
    for h in np.where(D >= 25)[0]:
        ix = np.array(tp.query_ball_point(p[h], 2 * np.sin(D[h] / 4 / R_MARS_KM)))
        # larger craters enclosing the pixel do not count; smaller superposed ones do
        small = [k for k in tr.query_ball_point(p[h], 2 * np.sin(D[h] / 2 / R_MARS_KM)) if D[k] < D[h] and D[k] >= 2 * a.dmin]
        cv = np.zeros(len(ix))
        for k in small:
            m = np.linalg.norm(pix[ix] - p[k], axis=1) < 2 * np.sin(D[k] / 4 / R_MARS_KM)
            cv[m] = np.maximum(cv[m], D[k])
        L[h] *= (np.mean(pf_rel(np.maximum(cv, a.dmin))) - pf_rel(D[h])) / (pf_rel(a.dmin) - pf_rel(D[h]))
    M = OrderModel(D, L, G); ll = M.cell_loglik(c, Lam)
    best = max(((s, r) + laplace(ll, F.precision(s, r)) for s in (.5, .9, 1.4) for r in (700, 1400, 2800)), key=lambda v: v[-1])
    s, r, x, mu, H, ev = best
    X = draws(x, H, a.draws, rng)
    T = np.stack([M.draw(np.exp(X[:, i]), c, rng) for i in range(a.draws)], 1)
    lt = np.log(truth)
    q = np.quantile(X, [.025, .16, .84, .975], axis=1)
    big = D >= 10; qt = np.quantile(T, [.025, .16, .84, .975], axis=1); far = np.abs(pts[:, 2]) > .06
    o = dict(seed=seed, craters=int(len(D)), sigma=s, range_km=r,
             terrain_bias_log=float((x - lt)[far].mean()), terrain_rms_log=float((x - lt)[far].std()), terrain_rms_log_at_step=float((x - lt)[~far].std()),
             terrain_cov68=float(((lt > q[1]) & (lt < q[2]))[far].mean()), terrain_cov95=float(((lt > q[0]) & (lt < q[3]))[far].mean()), terrain_cov68_at_step=float(((lt > q[1]) & (lt < q[2]))[~far].mean()),
             crater_cov68=float(((t > qt[1]) & (t < qt[2]))[big].mean()), crater_cov95=float(((t > qt[0]) & (t < qt[3]))[big].mean()),
             crater_bias_frac=float((T.mean(1)[big].mean() / t[big].mean()) - 1),
             mean_crater_time_over_terrain=float((t / truth[c]).mean()))
    print(o, flush=True); res.append(o)
json.dump(res, open(a.out, "w"), indent=1)
