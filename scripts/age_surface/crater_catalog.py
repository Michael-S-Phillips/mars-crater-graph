"""Draft catalog: a model age range for every crater linked in the superposition graph.

  OMP_NUM_THREADS=8 python scripts/age_surface/crater_catalog.py

Craters 3-200 km come from the age-surface model (craters >=3 km, fitted hyperparameters
from loss_model_tests.json) with crater loss (crater_loss.py) and, for craters >=20 km within
35 deg of the equator, the rim class calibrated in rim_class_calibration.py. Order relations that pass through a smaller crater are kept.
Craters 1-3 km carry no counting information of their own: given one draw of the terrain
and the larger craters, their times follow the 1-3 km survival curve on the region that the order allows
(Gibbs sampling). Craters >=200 km are part of the terrain field, so their ages come from
their own floor counts alone. Possible basin rings and near-concentric duplicates are
listed without an age. Writes crater_catalog_linked.csv.gz and crater_catalog.json.
"""
import json
from common import *
import networkx as nx

NDRAW, SWEEPS = 400, 60
out = f"{ROOT}/outputs/age_surface"
S3 = json.load(open(f"{out}/loss_model_tests.json"))["loss"]["hyper"]; PC = json.load(open(f"{out}/rim_class_calibration.json"))["params"]
rng = np.random.default_rng(1)

# ---- one order graph for all craters 1-200 km; contract it onto craters >=3 km
d1 = load(1.0); D1 = d1["D"]; G1, presumed = age_dag(D1, d1["xyz"], d1["E"])
d3 = load(3.0); D3 = d3["D"]; big = D1 >= 3
p3 = np.full(len(D1), -1); p3[big] = np.arange(big.sum())
assert (d1["c"].index[big] == d3["c"].index).all()
G3 = nx.DiGraph(); G3.add_nodes_from(range(len(D3))); through = 0
for a in np.where(big)[0]:
    stack, seen = list(G1.successors(a)), set()
    while stack:
        v = stack.pop()
        if big[v]:
            through += not G1.has_edge(a, v); G3.add_edge(int(p3[a]), int(p3[v])); continue
        if v not in seen:
            seen.add(v); stack.extend(G1.successors(v))
G3 = nx.transitive_reduction(G3)
Q, lam, LB, RL = with_loss(d3); cls = d3["c"].DEG_RIM.to_numpy(float)
from rim_class import pclass
use = np.where((D3 >= 20) & np.isfinite(cls) & (np.abs(d3["c"].lat.to_numpy()) <= 35))[0]
ex = {int(i): np.log(pclass(PC, GRID, np.full(len(GRID), D3[i])))[int(cls[i]) - 1].astype(np.float32) for i in use}
M = OrderModel(D3, LB, G3, loss=Q, extra=ex); F = Field(d3["pts"]); s, r = S3["s"], S3["r"]; AS = RL["a_1_3km"]
def between(lo, hi, u):                                         # truncated exponential survival curve
    w = hi - lo; return lo - AS * np.log1p(u * np.expm1(-w / AS))
x, mu, H, ev = laplace(M.cell_loglik(d3["cell"], lam), F.precision(s, r))
tau = np.exp(draws(x, H, NDRAW, rng))
T3 = np.stack([M.draw(tau[:, i], d3["cell"], rng) for i in range(NDRAW)], 1)
print("large craters drawn", T3.shape, "paths through small craters", through, flush=True)

# ---- craters 1-3 km: Gibbs on the order polytope, linked components only
N = len(D1); T = np.full((N, NDRAW), np.nan); T[big] = T3
terr = tau[d1["cell"]]                                          # terrain time at each crater
small = [int(v) for v in np.where(~big)[0]]
topo = {v: i for i, v in enumerate(nx.topological_sort(G1))}
lo = np.zeros(N, int)
# feasible start: spread small craters between the youngest allowed and oldest allowed times
low = np.zeros((N, NDRAW))
for v in sorted(small, key=lambda v: -topo[v]):                 # youngest first: lower bounds
    for c in G1.successors(v):
        np.maximum(low[v], T[c] if big[c] else low[c], out=low[v])
for v in sorted(small, key=lambda v: topo[v]):                  # oldest first
    hi = terr[v].copy()
    for p in G1.predecessors(v): np.minimum(hi, T[p], out=hi)
    bad = low[v] > hi                                           # overlap across a cell edge
    lo[v] = bad.sum()
    hi = np.maximum(hi, low[v]); T[v] = between(low[v], hi, rng.random(NDRAW))
sub = G1.subgraph(small).to_undirected()
col = nx.greedy_color(sub, strategy="largest_first"); ncol = max(col.values()) + 1
coupled = [v for v in small if sub.degree(v) > 0]               # the rest are already exact draws
for _ in range(SWEEPS):
    for k in range(ncol):
        for v in coupled:
            if col[v] != k: continue
            hi = terr[v].copy(); l = np.zeros(NDRAW)
            for p in G1.predecessors(v): np.minimum(hi, T[p], out=hi)
            for c in G1.successors(v): np.maximum(l, T[c], out=l)
            hi = np.maximum(hi, l); T[v] = between(l, hi, rng.random(NDRAW))
viol = sum(int((T[u] < T[v] - 1e-15).sum()) for u, v in G1.edges)
print("order violations", viol, "draws above terrain", int(lo.sum()), flush=True)

# ---- assemble
nodes = pd.read_csv(f"{ROOT}/outputs/nodes.csv.gz", low_memory=False).set_index("node")
e = pd.read_csv(f"{ROOT}/outputs/edges.csv"); e = e[e.kept]
linked = np.unique(np.r_[e.older, e.younger])
cat = nodes.loc[linked, ["CRATER_ID", "lat", "lon", "D_km", "unit", "n_older", "n_younger", "DEG_RIM"]].copy()
pos = pd.Series(np.arange(N), d1["c"].index).reindex(cat.index); ok = pos.notna().to_numpy(); i = pos[ok].astype(int).to_numpy()
aa = loss_time(Q, RL, D1[i], d1["c"].lat.to_numpy()[i])[:, None]   # what the terrain alone would give: survival curve below the terrain age
U = -aa * np.log1p(rng.random((len(i), NDRAW)) * np.expm1(-terr[i] / aa))
P = [.025, .16, .5, .84, .95, .975]
q = np.quantile(T[i], P, axis=1); u = np.quantile(U, P, axis=1); t = np.quantile(terr[i], [.16, .5, .84], axis=1)
def put(name, v): cat[name] = np.nan; cat.loc[ok, name] = v
for nm, v in zip(("tau16", "tau50", "tau84"), (q[1], q[2], q[3])): put(nm, v)
for nm, v in zip(("T025", "T16", "T50", "T84", "T95", "T975"), q): put(nm, t_of_n1(v))
put("T50_ivanov", t_of_n1(q[2], "Ivanov (2001)")); put("T84_ivanov", t_of_n1(q[3], "Ivanov (2001)"))
for nm, v in zip(("terrain_T16", "terrain_T50", "terrain_T84"), t): put(nm, t_of_n1(v))
w, w0 = np.log(q[3] / q[1]), np.log(u[3] / u[1]); put("narrowing", 1 - w / w0)
put("shift_log_tau", np.log(q[2] / u[2]))
cat["basis"] = np.where(cat.D_km >= 3, "terrain+order+floor count", "terrain+order"); cat.loc[cat.index.isin(d3["c"].index[use]), "basis"] += "+rim class"
# >=200 km: floor counts only (no population prior; flat in crater time)
ic = pd.read_parquet(f"{ROOT}/outputs/interior_counts.parquet"); b = cat.index[cat.D_km >= DTERRAIN]
pos3 = cat.loc[b]; zz = zone_of(pos3.lat.to_numpy()); ka, kl = ic.k_3.reindex(b).to_numpy(), ic.L_3.reindex(b).to_numpy()
pw = np.array([pf_rel(x) - pf_rel(y) for x, y in zip(Q.bands[:, 0], np.r_[Q.bands[1:, 0], 362.])]); pw = pw / pw.sum(); nb = len(pw); g = [[] for _ in P]
for k_, l_, z_ in zip(ka, kl, zz):                              # expected count L * sum_b w_b H_b(t), flat prior in t
    h = l_ * (pw @ Q.H[nb * z_:nb * (z_ + 1)]); lp = k_ * np.log(h) - h + np.log(np.gradient(GRID)); C = np.cumsum(np.exp(lp - lp.max()))
    for q_, p_ in zip(g, P): q_.append(np.interp(p_, C / C[-1], GRID))
g = [np.array(v) for v in g]
for nm, v in zip(("T025", "T16", "T50", "T84", "T95", "T975"), g): cat.loc[b, nm] = t_of_n1(v)
for nm, v in zip(("tau16", "tau50", "tau84"), g[1:4]): cat.loc[b, nm] = v
cat.loc[b, "T50_ivanov"] = t_of_n1(g[2], "Ivanov (2001)"); cat.loc[b, "T84_ivanov"] = t_of_n1(g[3], "Ivanov (2001)")
cat.loc[b, "basis"] = "floor count only"
cat.loc[cat.T50.isna(), "basis"] = "none: possible ring or duplicate"
cat["quality"] = np.select([cat.T50.isna(), cat.basis.eq("floor count only"), cat.narrowing >= .5, cat.narrowing >= 1 / 3], ["X", "B200", "A", "B"], "C")
cat.to_csv(f"{out}/crater_catalog_linked.csv.gz", float_format="%.5g")
np.savez_compressed(f"{ROOT}/work/crater_catalog_draws.npz", node=d1["c"].index.to_numpy()[i], T=T[i].astype(np.float32), terrain=terr[i].astype(np.float32))

bins = [1, 3, 10, 20, 50, 200, 1e4]; gp = pd.cut(cat.D_km, bins, right=False)
res = dict(linked=len(cat), dated=int(cat.T50.notna().sum()), order_violations=viol, small_draws_above_terrain=int(lo.sum()), small_craters_affected=int((lo > 0).sum()),
           paths_through_small=int(through), presumed_links=int(presumed), quality=cat.quality.value_counts().to_dict(),
           by_size={str(k): dict(n=len(v), quality=v.quality.value_counts().to_dict(), median_T50=float(v.T50.median()), median_width_Ga=float((v.T84 - v.T16).median()), median_tau_factor=float((v.tau84 / v.tau16).median())) for k, v in cat.groupby(gp, observed=True)},
           ivanov_minus_HN_Ga=[float(z) for z in (cat.T50_ivanov - cat.T50).quantile([.05, .5, .95])])
# relations that involve a crater >=200 km are not enforced
ee = e[e.older.isin(b) | e.younger.isin(b)]; m = cat.tau50
res["relations_with_200km"] = dict(n=len(ee), medians_reversed=int((m.reindex(ee.older).to_numpy() < m.reindex(ee.younger).to_numpy()).sum()))
json.dump(res, open(f"{out}/crater_catalog.json", "w"), indent=1); print(json.dumps(res, indent=1))
