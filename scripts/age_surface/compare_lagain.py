"""Compare the model age ranges with crater ages measured from small craters on ejecta.

  python scripts/age_surface/compare_lagain.py outputs/age_surface/lagain2022_table_a1.csv

Input: Table A.1 of Lagain et al. (2022, EPSL 579, 117362; data CC-BY,
doi 10.5281/zenodo.5768723): name, D_km, lat, lon (east positive), N1. It lists all craters
younger than 600 Ma that they found among craters >=20 km within 35 deg of the equator,
on Noachian and Hesperian units. N1 is compared directly, so no chronology enters. Those
counts use craters of ~100-600 m on ejecta, which this model never sees.

  1. Population: how many craters does the model expect to be younger than 600 Ma there?
  2. Rank: where does each measured age fall in that crater's own model range?
"""
import json
from common import *
A = pd.read_csv(sys.argv[1]); d = load(3.0); c, D, cell, pts = d["c"], d["D"], d["cell"], d["pts"]
S3 = json.load(open(f"{ROOT}/outputs/age_surface/summary_d3.json")); rng = np.random.default_rng(2); n = 400
G, _ = age_dag(D, d["xyz"], d["E"]); M = OrderModel(D, d["L"], G); F = Field(pts)
x, mu, H, ev = laplace(M.cell_loglik(cell, d["Lam"]), F.precision(S3["sigma"], S3["range_km"]))
tau = np.exp(draws(x, H, n, rng)); T = np.stack([M.draw(tau[:, i], cell, rng) for i in range(n)], 1)
# match by position and size
p = lonlat_xyz(A.lon.to_numpy(), A.lat.to_numpy()); idx = []
for q, dk in zip(p, A.D_km):
    k = np.array(cKDTree(d["xyz"]).query_ball_point(q, 25 / R_MARS_KM)); k = k[np.abs(D[k] / dk - 1) < .15] if len(k) else k
    idx.append(int(k[np.argmin(((d["xyz"][k] - q) ** 2).sum(1))]) if len(k) else -1)
A["i"] = idx; m = A[A.i >= 0]
unit = c.unit_period.isin(["N", "H"]).to_numpy(); lat = c.lat.to_numpy(); sel = (D >= 20) & (np.abs(lat) <= 35) & unit
t6 = A.N1.max(); pr = (T[sel] < t6); tot = pr.sum(0)
rank = np.array([(T[i] < v).mean() for i, v in zip(m.i, m.N1)])
R = dict(table_rows=len(A), matched=len(m), matched_linked=int(c.in_graph.iloc[m.i].sum()), craters_in_region=int(sel.sum()), N1_cut=float(t6),
         observed_younger=len(A), expected_younger=float(tot.mean()), expected_68=[float(v) for v in np.quantile(tot, [.16, .84])],
         inside_95_range=float((rank >= .025).mean()), median_rank=float(np.median(rank)),
         matched_rim_class=c.DEG_RIM.iloc[m.i].value_counts().to_dict())
# conditional calibration: given that a crater is younger than the cut, the measured time should be uniform in the model's own conditional range
cond = np.array([((T[i] < v).sum() + .5) / ((T[i] < t6).sum() + 1) for i, v in zip(m.i, m.N1)]); R["conditional_rank_quartiles"] = [float(v) for v in np.quantile(cond, [.25, .5, .75])]
# chance the model gives to 'younger than 600 Ma', for the listed craters and for the rest
P6 = (T < t6).mean(1); R["P_young_listed"] = float(P6[m.i].mean()); R["P_young_others"] = float(P6[np.setdiff1d(np.where(sel)[0], m.i)].mean())
# area of the same region x flux
lonp, latp = xyz_lonlat(pts); _, ep = cell_units(pts); inr = (np.abs(latp) <= 35) & np.isin([e[-1:] for e in ep], ["N", "H"])
R["flux_expectation"] = float(t6 * pf_rel(20.) * inr.sum() * AREA_MARS / len(pts))
json.dump(R, open(f"{ROOT}/outputs/age_surface/compare_lagain2022.json", "w"), indent=1, default=float); print(json.dumps(R, indent=1, default=float))
pd.DataFrame(dict(name=m.name, CRATER_ID=c.CRATER_ID.iloc[m.i].to_numpy(), D_km=D[m.i], in_graph=c.in_graph.iloc[m.i].to_numpy(), DEG_RIM=c.DEG_RIM.iloc[m.i].to_numpy(), N1_lagain=m.N1, model_tau025=np.quantile(T[m.i], .025, 1), model_tau50=np.median(T[m.i], 1), model_tau975=np.quantile(T[m.i], .975, 1), rank=rank)).to_csv(f"{ROOT}/outputs/age_surface/compare_lagain2022.csv", index=False, float_format="%.4g")
# 3. ten craters of Hesperian-Amazonian age (Lagain et al., 2021, Table 1): printed only
for nm, la, lo, dk, age in (("Arandas", 42.4, -15., 24.8, .39), ("Bakhuysen", -23., 15.8, 152.9, 3.49), ("Cerulli", 32.2, 22.1, 114.3, 3.5), ("Holden", -26., -34., 152.7, 3.4), ("Jones", -18.9, -19.8, 90.1, 3.6), ("Mojave", 7.5, -33., 58., .0021), ("Reuyl", -9.6, 167., 78.7, 3.63), ("Ritchey", -28.5, -51., 77.2, 3.46), ("Tooting", 23.2, -152.2, 27.9, .003), ("Toro", 17., 71.8, 41.4, 3.62)):
    q = lonlat_xyz(np.array([lo]), np.array([la]))[0]; k = np.array(cKDTree(d["xyz"]).query_ball_point(q, 60 / R_MARS_KM)); k = k[np.abs(D[k] / dk - 1) < .2]
    if not len(k): print(nm, "no match"); continue
    i = k[np.argmin(((d["xyz"][k] - q) ** 2).sum(1))]; print(f"{nm:10s} published {age:6.3f}  model 2.5/16/50/84/97.5:", np.round(t_of_n1(np.quantile(T[i], [.025, .16, .5, .84, .975])), 2), "linked", bool(c.in_graph.iloc[i]), "class", c.DEG_RIM.iloc[i])
