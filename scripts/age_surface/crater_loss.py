"""Fit how crater survival depends on size and formation time, from terrain outside craters.

Groups of cells (same mapped epoch, same ~700 km block) share one age, integrated out with a
flat prior in log time. For each size band: H_b(t) = c_b * a_b * (1 - exp(-t/a_b)) or the
arctan form. Craters >=16 km define the clock (no loss). c_b is the plains-type deficit.
Writes outputs/age_surface/crater_loss.json.
"""
import json
from common import *
from scipy.optimize import minimize
from scipy.special import gammaln, logsumexp
BANDS = np.array([(3, 5), (5, 8), (8, 16), (16, 362)], float); nb = len(BANDS)
z = np.load(f"{ROOT}/work/resurfacing_inputs.npz"); K, L = z["K"][3:], z["LAM"][3:]; n = K.shape[1]; lat, ep = z["lat"], z["epoch"]
blk = cKDTree(fibonacci_sphere(300)).query(fibonacci_sphere(n))[1]; ok = np.abs(lat) < 75
key = pd.factorize(pd.Series(blk[ok]).astype(str) + "_" + pd.Series(ep[ok]).astype(str))[0]
kg = np.stack([np.bincount(key, k[ok]) for k in K], 1); lg_ = np.stack([np.bincount(key, l[ok]) for l in L], 1); blockof = np.zeros(key.max() + 1, int); blockof[key] = blk[ok]
def terms(p, form):
    a = np.r_[np.exp(p[:nb - 1]), 1e6]; c = np.r_[np.exp(p[nb - 1:]), 1.]; return CraterLoss(BANDS, a, c, form)
def groupll(p, form):
    H = np.maximum(terms(p, form).H, 1e-300); return logsumexp(kg @ np.log(H) - lg_ @ H, axis=1)
def fit(form, w=None, p0=None):
    w = np.ones(len(kg)) if w is None else w; p0 = np.r_[np.log([.01, .02, .05]), 0, 0, 0] if p0 is None else p0
    return minimize(lambda p: -(w * groupll(p, form)).sum(), p0, method="L-BFGS-B", bounds=[(-8, 4)] * (nb - 1) + [(-1.5, 1.5)] * (nb - 1))
if __name__ == "__main__":
    R = dict(bands=BANDS.tolist(), groups=len(kg)); F = {f: fit(f) for f in ("exp", "arctan")}
    none = minimize(lambda c: -groupll(np.r_[[4.] * (nb - 1), c], "exp").sum(), np.zeros(nb - 1), method="L-BFGS-B")
    R["loglik"] = dict(no_loss=-float(none.fun), **{f: -float(v.fun) for f, v in F.items()}); best = max(F, key=lambda f: -F[f].fun); p = F[best].x
    rng = np.random.default_rng(0); B = np.array([fit(best, np.bincount(rng.integers(0, 300, 300), minlength=300)[blockof].astype(float), p).x for _ in range(60)])
    R.update(form=best, a=np.exp(p[:3]).tolist() + [1e6], c=np.exp(p[3:]).tolist() + [1.], a_68=np.exp(np.percentile(B[:, :3], [16, 84], 0)).tolist(), c_68=np.exp(np.percentile(B[:, 3:], [16, 84], 0)).tolist())
    # 1-3 km craters (flagged secondaries removed) with the larger bands held fixed
    ks = np.bincount(key, z["KP"][:3].sum(0)[ok]); ls = np.bincount(key, z["LAM"][:3].sum(0)[ok]); C0 = terms(p, best); base = kg @ np.log(np.maximum(C0.H, 1e-300)) - lg_ @ C0.H
    def small(q): h = np.exp(q[1] + q[0]) * -np.expm1(-GRID / np.exp(q[0])); return -logsumexp(base + ks[:, None] * np.log(h) - ls[:, None] * h, axis=1).sum()
    q = minimize(small, [np.log(.006), 0], method="Nelder-Mead").x
    # time unit: bands share the misfit of the production function (geometric mean of c = 1)
    k = float(np.exp(p[3:].sum() / nb)); R.update(clock_shift=k, a_model=[x * k for x in R["a"]], c_model=[x / k for x in R["c"]], a_1_3km=float(np.exp(q[0]) * k), c_1_3km=float(np.exp(q[1]) / k))
    C = terms(p, best); T = np.array([3.0, 3.5, 3.7, 3.8, 3.9, 4.0]); tau = np.array([GRID[np.argmin(np.abs(t_of_n1(GRID) - q))] for q in T])
    R["survival_by_formation_age"] = {str(q): np.exp(C.tables(np.array([x]))[1][:, 0]).round(3).tolist() for q, x in zip(T, tau / k)}
    # loss times by latitude zone, with the same c (the same production function) everywhere
    zn = zone_of(lat); kz = np.zeros((kg.shape[0] * 3, nb)); lz = kz.copy()
    for z_ in range(3):
        for b in range(nb): kz[z_ * len(kg):(z_ + 1) * len(kg), b] = np.bincount(key[zn[ok] == z_], K[b, ok][zn[ok] == z_], len(kg)); lz[z_ * len(kg):(z_ + 1) * len(kg), b] = np.bincount(key[zn[ok] == z_], L[b, ok][zn[ok] == z_], len(kg))
    gz, u = np.repeat(np.arange(3), len(kg)), lz.sum(1) > 0; bz = np.tile(blockof, 3)
    def nllz(q, w):
        v = 0.
        for z_ in range(3):
            m = u & (gz == z_); H = np.maximum(terms(np.r_[q[3 * z_:3 * z_ + 3], q[9:]], best).H, 1e-300); v -= (w[m] * logsumexp(kz[m] @ np.log(H) - lz[m] @ H, axis=1)).sum()
        return v
    def fz(w, q0): return minimize(nllz, q0, args=(w,), method="L-BFGS-B", bounds=[(-8, 4)] * 9 + [(-1.5, 1.5)] * 3)
    one = np.ones(len(kz)); q0 = np.r_[np.tile(p[:3], 3), p[3:]]; fq = fz(one, q0); same = nllz(q0, one); qz = fq.x
    BZ = np.array([fz(np.bincount(rng.integers(0, 300, 300), minlength=300)[bz].astype(float), qz).x for _ in range(30)]); kk = float(np.exp(qz[9:].sum() / nb))
    R["zones"] = dict(limits=ZONES, a=[np.exp(qz[3 * z_:3 * z_ + 3]).tolist() + [1e6] for z_ in range(3)], c=np.exp(qz[9:]).tolist() + [1.], clock_shift=kk, loglik_gain=float(same - fq.fun),
                      ratio_to_equator_68=[np.exp(np.percentile(BZ[:, 3 * z_:3 * z_ + 3] - BZ[:, :3], [16, 50, 84], 0)).round(3).tolist() for z_ in (1, 2)])
    json.dump(R, open(f"{ROOT}/outputs/age_surface/crater_loss.json", "w"), indent=1); print(json.dumps(R, indent=1))
