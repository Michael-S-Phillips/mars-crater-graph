"""Held-out test of the age surface: fit on a random half of the craters, predict the rest.

A random half of a Poisson process is a Poisson process at half the rate, so every
exposure is halved and nothing else changes. Scores are mean log predictive
probabilities, reported as bits per held-out crater relative to the baseline.

  python scripts/age_surface/holdout.py [--loss]
--loss uses the crater-loss model (loss times fitted to all craters) and writes holdout_loss.json.
"""
import json
from common import *
from scipy.special import gammaln
from scipy.optimize import minimize_scalar, minimize
from mcgraph.chronology import fit_prior, log_lik

rngs = [0, 1]; NS = 100; dmin = 3.0
d = load(dmin); D, xyz, pts, cell, Lam, L = (d[k] for k in ("D", "xyz", "pts", "cell", "Lam", "L"))
LOSS = "--loss" in sys.argv; Q, lamB, LB, _ = with_loss(d) if LOSS else (None, Lam[:, None], L[:, None], None)
def expo(tau, E, z=None):
    """Expected count: exposure times effective crater time; tau (rows x draws), E (rows x bands)."""
    if not LOSS: return tau * E
    o = np.zeros_like(tau)
    for b in np.where(E.sum(0) > 0)[0]: k = E[:, b] > 0; o[k] += E[k, b][:, None] * np.interp(tau[k], GRID, Q.H[b])
    return o
n = len(pts); units, _ = cell_units(pts)
G, extra = age_dag(D, xyz, d["E"]); print(len(D), "craters", G.number_of_edges(), "links", extra, "presumed")
TC = nx.transitive_closure_dag(G)
tree = cKDTree(xyz)
inside = np.zeros(len(D), bool); direct = {}
for h in np.argsort(-D):
    for q in tree.query_ball_point(xyz[h], 2 * np.sin(D[h] / 4 / R_MARS_KM)):
        if D[q] < D[h]: inside[q] = True; direct[q] = h        # smallest enclosing crater wins
pois = lambda k, m: k * np.log(m) - m - gammaln(k + 1)
F0 = Field(pts)
out = []
for s in rngs:
    rng = np.random.default_rng(s); A = rng.random(len(D)) < .5
    ia = np.where(A)[0]; pos = -np.ones(len(D), int); pos[ia] = np.arange(len(ia))
    Ea = np.array([(pos[u], pos[v]) for u, v in TC.edges if A[u] and A[v]])
    Ga, _ = age_dag(D[ia], xyz[ia], Ea)
    La, Lama = L[ia] / 2, Lam / 2
    kA = np.bincount(cell[A & ~inside], minlength=n); kB = np.bincount(cell[~A & ~inside], minlength=n)
    if LOSS: Qa = CraterLoss(Q.bands, Q.a, Q.c, Q.form, zone=Q.zone[ia])
    M = OrderModel(D[ia], LB[ia] / 2 if LOSS else La, Ga, loss=Qa if LOSS else None)
    sc = {}; nB = kB.sum()
    add = lambda name, lp: sc.__setitem__(name, float(lp.sum() / np.log(2) / nB))
    def mix(tau): return np.log(np.mean(np.exp(pois(kB[:, None], np.maximum(expo(tau, lamB / 2), 1e-12))), 1))
    add("one global age", pois(kB, np.maximum(Lama * kA.sum() / Lama.sum(), 1e-12)))
    u, inv = np.unique(units, return_inverse=True)
    ku, lu_ = np.bincount(inv, kA), np.bincount(inv, Lama)
    add("one age per geologic unit", pois(kB, np.maximum(Lama * ((ku + .5) / (lu_ + 50))[inv], 1e-12)))
    # independent cells with a fitted gamma prior (negative binomial predictive)
    def nb(k, a_, b, e): return gammaln(k + a_) - gammaln(a_) - gammaln(k + 1) + a_ * np.log(b / (b + e)) + k * np.log(np.maximum(e, 1e-12) / (b + e))
    r = minimize(lambda p: -nb(kA, np.exp(p[0]), np.exp(p[1]), Lama).sum(), [0., 5.], method="Nelder-Mead")
    a_, b = np.exp(r.x); add("independent cells", nb(kB, a_ + kA, b + Lama, Lama))
    llA = M.cell_loglik(cell[ia], lamB / 2 if LOSS else Lama)
    llN = (-(lamB / 2) @ Q.H + sum(np.bincount(cell[ia][M.roots][bb == b], minlength=n)[:, None] * np.log(Q.H[b] + 1e-300)[None] for b in range(len(Q.H)))) if LOSS and (bb := Qa.band(D[ia][M.roots]) + len(Q.bands) * Qa.zone[M.roots]) is not None else -GRID[None] * Lama[:, None] + np.bincount(cell[ia][M.roots], minlength=n)[:, None] * np.log(GRID)[None]
    for name, ll, F in [("smooth field, counts only", llN, F0), ("smooth field, counts + order", llA, F0)] + [
            (f"same, coupling x{w} across contacts", llA, Field(pts, lambda i, j, w=w: np.where(units[i] == units[j], 1., w))) for w in (.3, .05)]:
        b_ = fit_field(ll, F, sig=(1.0, 1.4, 2.0), rng=(700, 1200, 2000, 3500), verbose=False)
        X = draws(b_[2], b_[4], NS, rng); add(name, mix(np.exp(X)))
        print(s, name, "sigma", b_[0], "range", b_[1], "evidence", round(b_[-1], 1), "bits", round(sc[name], 4), flush=True)
        if name == "smooth field, counts + order": XA = X
    # floors: held-out craters lying directly on floors of retained craters
    hb = np.array([direct.get(q, -1) for q in range(len(D))])
    kf = np.bincount(hb[(hb >= 0) & ~A], minlength=len(D))[ia]; kfA = np.bincount(hb[(hb >= 0) & A], minlength=len(D))[ia]
    H = D[ia] >= 10; has = np.array([Ga.in_degree(v) > 0 for v in range(len(ia))])
    LL = log_lik(kfA[H], La[H], GRID[::2]); g = fit_prior(LL)
    P = np.exp(LL + np.log(g + 1e-300)); P /= P.sum(1, keepdims=True)
    pm = lambda k, m: np.exp(pois(k, np.maximum(m, 1e-12)))
    f0 = np.log((P * pm(kf[H][:, None], GRID[::2][None] * La[H][:, None])).sum(1))
    fl = {}
    for nm, od in (("terrain only", False), ("terrain + crater order", True)):
        T = np.stack([M.draw(np.exp(XA[:, i]), cell[ia], rng, order=od) for i in range(NS)], 1)[H]
        f1 = np.log(pm(kf[H][:, None], expo(T, (LB[ia] / 2)[H])).mean(1))
        for lab, m in (("all", np.ones(H.sum(), bool)), ("with an older neighbor", has[H])):
            fl[f"{nm}, {lab}"] = float((f1 - f0)[m].sum() / np.log(2) / kf[H][m].sum())
            fl[f"{nm}, {lab}, total bits (se)"] = [float((f1 - f0)[m].sum() / np.log(2)), float((f1 - f0)[m].std() * m.sum() ** .5 / np.log(2))]
    out.append(dict(split=s, held_out_terrain=int(nB), held_out_floor=int(kf[H].sum()),
                    terrain_bits_per_crater_vs_global={k: v - sc["one global age"] for k, v in sc.items()},
                    floor_bits_per_crater_vs_population_prior=fl))
    print(json.dumps(out[-1], indent=1), flush=True)
json.dump(out, open(f"{ROOT}/outputs/age_surface/holdout{'_loss' if LOSS else ''}.json", "w"), indent=1)
