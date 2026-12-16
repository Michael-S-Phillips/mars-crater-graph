"""Refit the age surface with crater loss and repeat the published-age tests.

  OMP_NUM_THREADS=8 python scripts/age_surface/loss_model_tests.py
Writes outputs/age_surface/loss_model_tests.json, cells_loss.csv.gz and work/loss_fit.npz.
"""
import json
from common import *
O = f"{ROOT}/outputs/age_surface"; n = 300; d = load(3.0); Q, lam, L, RL = with_loss(d); rng = np.random.default_rng(2)
c, D, cell, pts = d["c"], d["D"], d["cell"], d["pts"]; G, _ = age_dag(D, d["xyz"], d["E"]); F = Field(pts); R = {}
def run(M, Lam, grid=True):
    s, r, x, mu, H, ev = fit_field(M.cell_loglik(cell, Lam), F, sig=(.7, 1., 1.4), rng=(1200, 2000, 3500), verbose=False)
    tau = np.exp(draws(x, H, n, rng)); return dict(s=s, r=r, ev=float(ev)), tau, np.stack([M.draw(tau[:, i], cell, rng) for i in range(n)], 1)
A = pd.read_csv(f"{O}/lagain2022_table_a1.csv"); t6 = A.N1.max(); K = pd.read_csv(f"{O}/compare_lagain2022.csv"); pl = pd.read_csv(f"{O}/platz2013_table1.csv")
ci = pd.Series(np.arange(len(c)), c.CRATER_ID.astype(str)); li = ci[K.CRATER_ID.astype(str)].to_numpy()
sel = (D >= 20) & (np.abs(c.lat.to_numpy()) <= 35) & c.unit_period.isin(["N", "H"]).to_numpy(); pc = cKDTree(pts).query(lonlat_xyz(pl.lon.to_numpy(), pl.lat.to_numpy()))[1]
rb = pd.read_csv(f"{O}/compare_robbins2013.csv"); rb["i"] = ci.reindex(rb.CRATER_ID.astype(str)).to_numpy(); rs = rb[rb.i.notna() & (rb.D_km < 200)]
iv = lambda t: t_of_n1(t, "Ivanov (2001)")
Q1 = with_loss(d, 1.)[0]; Q0, lam0, L0, _ = with_loss(d, zones=False)
for nm, M, Lam in (("loss_clock16", OrderModel(D, L, G, loss=Q1), lam), ("loss_one_zone", OrderModel(D, L0, G, loss=Q0), lam0), ("no_loss", OrderModel(D, d["L"], G), d["Lam"]), ("loss", OrderModel(D, L, G, loss=Q), lam)):
    if len(sys.argv) > 1 and nm not in sys.argv[1:]: continue
    h, tau, T = run(M, Lam); tot = (T[sel] < t6).sum(0); rank = np.array([(T[i] < v).mean() for i, v in zip(li, K.N1_lagain)])
    tc = t_of_n1(np.median(tau, 1)); dp = tc[pc] - pl.age1; i = rs.i.astype(int).to_numpy(); q = np.quantile(T[i], [.025, .5, .975], 1); dr = iv(q[1]) - rs.iso
    R[nm] = dict(hyper=h, lagain=dict(expected=float(tot.mean()), range68=np.quantile(tot, [.16, .84]).tolist(), measured=len(A), inside95=float((rank >= .025).mean())),
                 platz=dict(median_diff=float(dp.median()), median_abs=float(dp.abs().median()), by_period={p: float(dp[pl.unit.str.contains(p)].median()) for p in "NHA"}),
                 robbins_150_200km=dict(n=len(rs), median_diff=float(dr.median()), theirs_in_our_95=float(((rs.iso.to_numpy() >= iv(q[0])) & (rs.iso.to_numpy() <= iv(q[2]))).mean())),
                 median_terrain_T=float(np.median(tc)), violations=int(sum((T[u] < T[v]).sum() for u, v in G.edges))); print(nm, json.dumps(R[nm], indent=1), flush=True)
    if nm == "loss":
        lon, lat = xyz_lonlat(pts); qq = np.quantile(tau, [.16, .5, .84], 1); pd.DataFrame(dict(lon=lon, lat=lat, T16=t_of_n1(qq[0]), T50=t_of_n1(qq[1]), T84=t_of_n1(qq[2]), tau50=qq[1])).to_csv(f"{O}/cells_loss.csv.gz", index=False, float_format="%.5g")
        np.savez_compressed(f"{ROOT}/work/loss_fit.npz", node=c.index.to_numpy(), T=T.astype(np.float32), tau=tau.astype(np.float32))
if os.path.exists(f"{O}/loss_model_tests.json"): R = {**json.load(open(f"{O}/loss_model_tests.json")), **R}
json.dump(R, open(f"{O}/loss_model_tests.json", "w"), indent=1)
