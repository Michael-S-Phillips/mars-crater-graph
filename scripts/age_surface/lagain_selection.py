"""How the selection in Lagain et al. (2022) changes the young-crater comparison.

  OMP_NUM_THREADS=4 python scripts/age_surface/lagain_selection.py

Their Section 2.3.1 starts from craters >=20 km within 35 deg of the equator on Noachian and
Hesperian units, keeps those with an ejecta blanket and preservation state >=2, then removes
by eye those with disturbed ejecta (521 remain). DEG_RIM >=2 and DEG_EJC >=2 stand in for the
first two rules; the visual step cannot be reproduced. Uses work/loss_fit.npz (no rim class).
"""
import json
from common import *
from scipy.optimize import minimize
from rim_class import pclass
O = f"{ROOT}/outputs/age_surface"; W = np.load(f"{ROOT}/work/loss_fit.npz"); T = W["T"].astype(float)
c = pd.read_csv(f"{ROOT}/outputs/nodes.csv.gz", low_memory=False).set_index("node").loc[W["node"]]; D = c.D_km.to_numpy(); K = pd.read_csv(f"{O}/compare_lagain2022.csv"); t6 = pd.read_csv(f"{O}/lagain2022_table_a1.csv").N1.max()
reg = (D >= 20) & (c.lat.abs() <= 35).to_numpy() & c.unit_period.isin(["N", "H"]).to_numpy() & c.DEG_RIM.notna().to_numpy(); rim, ej = c.DEG_RIM.to_numpy(float), c.DEG_EJC.to_numpy(float)
meas = pd.Series(np.nan, c.CRATER_ID); meas[K.CRATER_ID] = K.N1_lagain.to_numpy(); meas = meas.to_numpy(); L = np.isfinite(meas) & reg
keep = reg & (rim >= 2) & (ej >= 2); R = dict(region=int(reg.sum()), pass_rim2_ejecta2=int(keep.sum()), final_set_in_paper=521, listed=int(L.sum()), listed_passing=int((L & keep).sum()))
R["pass_by_rim_class"] = {str(k): [int((reg & (rim == k)).sum()), int((keep & (rim == k)).sum())] for k in (1., 2., 3., 4.)}
# calibrate rim class without assuming the list is complete: listed craters enter given class >=2
# (their selection); every other crater keeps the model's whole age range
def fit(full):
    y = np.where(L & (rim >= 2))[0]; o = np.where(reg & ~L)[0]; w = np.ones((len(o), T.shape[1])) if full else (T[o] > t6); ky, ko = rim[y].astype(int) - 1, rim[o].astype(int) - 1
    def nll(p):
        q = pclass(p, meas[y], D[y]); P = pclass(p, T[o], D[o][:, None])[ko, np.arange(len(o))]
        return -np.log(q[ky, np.arange(len(y))] / q[1:].sum(0)).sum() - np.log((P * w).sum(1) / np.maximum(w.sum(1), 1)).sum() + .125 * p[4] ** 2
    return min((minimize(nll, s, method="L-BFGS-B", bounds=[(-12, 12), (-4, 3), (-4, 3), (-2, 6), (-5, 5)]) for s in ([0, .7, .7, 1., 0], [-1, .5, .9, .7, 0])), key=lambda f: f.fun).x
def young(p, sel):      # expected number below the cut among sel, given each crater's rim class
    i = np.where(sel)[0]; P = pclass(p, T[i], D[i][:, None])[rim[i].astype(int) - 1, np.arange(len(i))]; return float(((P * (T[i] < t6)).sum(1) / P.sum(1)).sum())
R["expected_no_class"] = dict(region=float((T[reg] < t6).mean(1).sum()), passing=float((T[keep] < t6).mean(1).sum()))
for nm, full in (("list_assumed_complete", False), ("list_not_assumed_complete", True)):
    p = fit(full); R[nm] = dict(params=p.tolist(), expected_region=young(p, reg), expected_passing=young(p, keep), expected_rim3plus_ejecta2=young(p, keep & (rim >= 3)), p_class_at_300Ma=pclass(p, np.array([t6 / 2]), np.array([30.]))[:, 0].round(3).tolist())
# constant flux with the production function their ages are tied to (Hartmann, 2005)
H = np.array([4.04e3, 2.33e3, 1.14e3, 4.58e2, 1.91e2, 66.6, 24., 9.44, 3.3, 1.22, .437, .147, .047, .0138, 4.02e-3, 1.15e-3, 3.08e-4, 1.28e-4, 6.85e-5, 3.67e-5, 1.98e-5, 1.06e-5, 5.68e-6, 3.04e-6, 1.62e-6, 8.71e-7, 4.67e-7, 2.4e-7, 1.12e-7, 5.21e-8, 2.43e-8, 1.13e-8, 5.28e-9, 2.47e-9, 1.15e-9, 5.37e-10]); Dk = 2 ** ((np.arange(len(H)) - 16) / 2); C = H[::-1].cumsum()[::-1]
h = lambda d: float(np.exp(np.interp(np.log(d), np.log(Dk), np.log(C))) / C[16]); lon, la = xyz_lonlat(fibonacci_sphere(10000)); _, ep = cell_units(fibonacci_sphere(10000)); A = ((np.abs(la) <= 35) & np.isin([e[-1:] for e in ep], ["N", "H"])).mean() * AREA_MARS
R["area_km2"] = float(A); R["flux"] = {f">={d} km": dict(ivanov=float(t6 * pf_rel(float(d)) * A), hartmann2005=float(t6 * h(d) * A), listed=int((L & (D >= d)).sum()), model=float((T[reg & (D >= d)] < t6).mean(1).sum())) for d in (20, 25, 30, 40, 60)}
json.dump(R, open(f"{O}/lagain_selection.json", "w"), indent=1); print(json.dumps(R, indent=1))
