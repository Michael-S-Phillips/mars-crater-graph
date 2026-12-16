"""Calibrate the rim degradation class as an age indicator and test it on held-out craters.

  OMP_NUM_THREADS=8 python scripts/age_surface/rim_class_calibration.py

Ages come from crater counts on ejecta (Lagain et al., 2022): craters >=20 km within 35 deg
of the equator on Noachian and Hesperian units that are younger than 600 Ma. Every other
crater in that set is older than the cut; its age is integrated over the model's own range
(constant flux, crater loss, terrain, order) above the cut. Nothing from the degradation
model of paper 2 is used. Classes (4 = fresh, 1 = most degraded) follow an ordered logit:
    logit P(class <= k | t, D) = a_k + b log(t / 0.003) + s log(D / 30)
Held-out test: the region is split into 20-deg longitude strips, odd against even.
Run after loss_model_tests.py. Writes rim_class_calibration.json.
"""
import json
from common import *
from rim_class import pclass
from scipy.optimize import minimize
O = f"{ROOT}/outputs/age_surface"; W = np.load(f"{ROOT}/work/loss_fit.npz"); rng = np.random.default_rng(5)
d = load(3.0); c, D, cell, pts = d["c"], d["D"], d["cell"], d["pts"]; assert (c.index == W["node"]).all(); T = W["T"].astype(float); n = T.shape[1]
A = pd.read_csv(f"{O}/lagain2022_table_a1.csv"); t6 = A.N1.max(); K = pd.read_csv(f"{O}/compare_lagain2022.csv"); ci = pd.Series(np.arange(len(c)), c.CRATER_ID.astype(str))
meas = np.full(len(c), np.nan); meas[ci[K.CRATER_ID.astype(str)].to_numpy()] = K.N1_lagain
cls = c.DEG_RIM.to_numpy(float); reg = (D >= 20) & (np.abs(c.lat.to_numpy()) <= 35) & c.unit_period.isin(["N", "H"]).to_numpy() & np.isfinite(cls)
def fit(sel):
    y = np.where(sel & np.isfinite(meas))[0]; o = np.where(sel & ~np.isfinite(meas))[0]; w = T[o] > t6; keep = w.sum(1) > 0; o, w = o[keep], w[keep]
    ky, ko = cls[y].astype(int) - 1, cls[o].astype(int) - 1
    def nll(p):
        py = pclass(p, meas[y], D[y])[ky, np.arange(len(y))]; P = pclass(p, T[o], D[o][:, None])[ko, np.arange(len(o))]
        return -np.log(py).sum() - np.log((P * w).sum(1) / w.sum(1)).sum() + .5 * ((p[4] / 2) ** 2)
    return min((minimize(nll, q, method="L-BFGS-B", bounds=[(-12, 12), (-4, 3), (-4, 3), (-2, 6), (-5, 5)]) for q in ([0, .7, .7, 1., 0], [-1, .5, .9, .7, 0], [-1, 1, 1, 2., 0])), key=lambda f: f.fun).x
strip = (c.lon.to_numpy() % 360 // 20).astype(int) % 2
full = fit(reg); half = [fit(reg & (strip == h)) for h in (0, 1)]; print("fits", full, half, flush=True)
R = dict(params=full.tolist(), half_params=[h.tolist() for h in half], n_region=int(reg.sum()), n_measured=int((np.isfinite(meas) & reg).sum()),
         class_counts_measured=pd.Series(cls[np.isfinite(meas)]).value_counts().to_dict(), class_counts_region=pd.Series(cls[reg]).value_counts().to_dict(),
         coverage_by_size={f"{a}-{b}": float(np.isfinite(cls[(D >= a) & (D < b)]).mean()) for a, b in ((3, 5), (5, 10), (10, 20), (20, 200))},
         P_class={f"{q} Ga": pclass(full, np.array([GRID[np.argmin(np.abs(t_of_n1(GRID) - q))]]), np.array([30.]))[:, 0].round(3).tolist() for q in (.1, .6, 2., 3., 3.5, 3.8)})
# refit all crater times with the class as evidence; each strip uses the calibration from the OTHER strips
G, _ = age_dag(D, d["xyz"], d["E"]); Q, lam, L, _ = with_loss(d); S = json.load(open(f"{O}/loss_model_tests.json"))["loss"]["hyper"]; F = Field(pts)
use = np.where((D >= 20) & np.isfinite(cls) & (np.abs(c.lat.to_numpy()) <= 35))[0]      # calibrated latitudes only
def extra(par): return {int(i): np.log(pclass(par[1 - strip[i]] if isinstance(par, list) else par, GRID, np.full(len(GRID), D[i])))[int(cls[i]) - 1].astype(np.float32) for i in use}
iv = lambda t: t_of_n1(t, "Ivanov (2001)"); rb = pd.read_csv(f"{O}/compare_robbins2013.csv"); rb["i"] = ci.reindex(rb.CRATER_ID.astype(str)).to_numpy(); rb = rb[rb.i.notna() & (rb.D_km < 200)]; ri = rb.i.astype(int).to_numpy()
mi = np.where(np.isfinite(meas) & reg)[0]; w = lambda T: t_of_n1(np.quantile(T, .84, 1)) - t_of_n1(np.quantile(T, .16, 1)); lk = np.where(c.in_graph & (D >= 20))[0]
def score(T):
    tot = (T[reg] < t6).sum(0); q = np.quantile(T[mi], [.025, .16, .84, .975], 1); m = meas[mi]; P = (T[reg] < t6).mean(1); y = np.isfinite(meas[reg]); dr = iv(np.median(T[ri], 1)) - rb.iso
    return dict(expected_young=float(tot.mean()), range68=np.quantile(tot, [.16, .84]).tolist(), measured=int(y.sum()), inside68=float(((m >= q[1]) & (m <= q[2])).mean()), inside95=float(((m >= q[0]) & (m <= q[3])).mean()),
                P_young_listed=float(P[y].mean()), P_young_others=float(P[~y].mean()), robbins_median_diff=float(dr.median()),
                median_width_Ga={f"{a}-{b}": float(np.median(w(T[lk[(D[lk] >= a) & (D[lk] < b)]]))) for a, b in ((20, 50), (50, 200))}, width_listed=float(np.median(w(T[mi]))))
R["loss_only"] = score(T)
for nm, par in (("held_out", half), ("full", full)):
    M = OrderModel(D, L, G, loss=Q, extra=extra(par)); x, mu, H, ev = laplace(M.cell_loglik(cell, lam), F.precision(S["s"], S["r"])); tau = np.exp(draws(x, H, n, rng)); T2 = np.stack([M.draw(tau[:, i], cell, rng) for i in range(n)], 1)
    R[nm] = score(T2); R[nm]["terrain_T_median_shift"] = float(np.median(t_of_n1(np.median(tau, 1)) - t_of_n1(np.median(W["tau"], 1)))); print(nm, json.dumps(R[nm], indent=1), flush=True)
np.savez_compressed(f"{ROOT}/work/class_fit.npz", node=c.index.to_numpy(), T=T2.astype(np.float32), tau=tau.astype(np.float32))
json.dump(R, open(f"{O}/rim_class_calibration.json", "w"), indent=1); print(json.dumps(R, indent=1))
