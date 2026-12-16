"""How much do well-dated craters tighten the ages of the craters linked to them?

  python scripts/age_surface/anchors.py [--loss]      (--loss: crater-loss model, writes anchors_loss.json)

Versions compared on the same linked craters (widths of the 68% range):
  terrain   only "younger than the surface it sits on"
  counts    terrain + the crater's own floor count, no order
  order200  the current model (order among craters <200 km)
  order     the same model with craters >=200 km included as dated craters
Then a what-if: date N more craters to 10% and see how the craters linked to them respond.
"""
import json
from common import *
import networkx as nx
LOSS = "--loss" in sys.argv; ND = 300
if LOSS: h = json.load(open(f"{ROOT}/outputs/age_surface/loss_model_tests.json"))["loss"]["hyper"]; S3 = dict(sigma=h["s"], range_km=h["r"])
else: S3 = json.load(open(f"{ROOT}/outputs/age_surface/summary_d3.json"))
def fit(dmax, seed=3):
    d = load(3.0, dmax=dmax); G, _ = age_dag(d["D"], d["xyz"], d["E"]); d["Q"], lam, d["LB"], d["R"] = with_loss(d) if LOSS else (None, d["Lam"], d["L"], None); M = OrderModel(d["D"], d["LB"], G, loss=d["Q"]); F = Field(d["pts"])
    x, mu, H, ev = laplace(M.cell_loglik(d["cell"], lam), F.precision(S3["sigma"], S3["range_km"])); rng = np.random.default_rng(seed)
    tau = np.exp(draws(x, H, ND, rng)); return d, G, M, tau, rng
def rand(M, tau, cell, rng): return np.stack([M.draw(tau[:, i], cell, rng) for i in range(ND)], 1)
def wid(T): q = np.quantile(T, [.16, .84], axis=1); return pd.DataFrame(dict(w=np.log(q[1] / q[0]), ga=t_of_n1(q[1]) - t_of_n1(q[0]), q16=q[0], q84=q[1], med=np.median(T, 1)))
d2, G2, M2, tau2, r2 = fit(DTERRAIN); d, G, M, tau, rng = fit(1e9)
c, D, cell, n = d["c"], d["D"], d["cell"], len(d["D"]); ter = tau[cell]
T = dict(order=rand(M, tau, cell, rng)); t2 = rand(M2, tau2, d2["cell"], r2)
ix = pd.Series(np.arange(len(d2["D"])), d2["c"].index).reindex(c.index).to_numpy()
T["order200"] = np.full((n, ND), np.nan); T["order200"][np.isfinite(ix)] = t2[ix[np.isfinite(ix)].astype(int)]
aa = loss_time(d["Q"], d["R"], D, c.lat.to_numpy())[:, None] if LOSS else 1e9; T["terrain"] = -aa * np.log1p(rng.random((n, ND)) * np.expm1(-ter / aa))
ic = pd.read_parquet(f"{ROOT}/outputs/interior_counts.parquet").k_3.reindex(c.index).fillna(0).to_numpy(); lg = np.log(GRID)
E0 = nx.DiGraph(); E0.add_nodes_from(range(n)); T["counts"] = rand(OrderModel(D, d["LB"], E0, {i: ic[i] * (np.log(np.maximum(d["LB"][i] @ d["Q"].H, 1e-300)) if LOSS else lg) for i in np.where(ic > 0)[0]}, loss=d["Q"]), tau, cell, rng)
W = {k: wid(v) for k, v in T.items()}; linked = c.in_graph.to_numpy()
com = linked & np.isfinite(W["order200"].w.to_numpy())
R = dict(n=int(n), violations=int(sum((T["order"][u] < T["order"][v]).sum() for u, v in G.edges)), by_size={})
for lo, hi in ((3, 10), (10, 20), (20, 50), (50, 200), (200, 1e4)):
    k = (com if lo < 200 else linked) & (D >= lo) & (D < hi)
    R["by_size"][f"{lo}-{hi:g}"] = dict(n=int(k.sum()), **{v: dict(width_Ga=float(W[v].ga[k].median()), tau_factor=float(np.exp(W[v].w[k].median())), narrowed_third=float((W[v].w[k] < W["terrain"].w[k] * 2 / 3).mean())) for v in ("terrain", "counts", "order200", "order") if np.isfinite(W[v].w[k]).any()})
# anchors: the tightest ages from counts alone, and the craters tied to them
w = W["counts"].w.to_numpy(); fac = np.exp(w); U = nx.Graph(G)
R["anchors"] = {}
for f in (1.5, 2, 3):
    a = np.where(linked & (fac <= f))[0]; s = set(a.tolist()); ch = np.array(sorted({v for u in a for v in G.successors(u)} - s), int); pa = np.array(sorted({v for u in a for v in G.predecessors(u)} - s), int)
    R["anchors"][f"factor<={f}"] = dict(n=len(a), median_D=float(np.median(D[a])), **{nm: dict(n=len(z), width_Ga_counts=float(W["counts"].ga[z].median()), width_Ga_order=float(W["order"].ga[z].median()), factor_counts=float(np.exp(W["counts"].w[z].median())), factor_order=float(np.exp(W["order"].w[z].median()))) for nm, z in (("younger_neighbors", ch), ("older_neighbors", pa)) if len(z)})
both = np.array([G.in_degree(v) > 0 and G.out_degree(v) > 0 for v in range(n)]); R["with_older_and_younger_neighbor"] = int((both & linked).sum()); R["linked_ge3"] = int(linked.sum())
print(json.dumps(R, indent=1), flush=True)
# what-if: new dates with 10% error on N craters; truth = one draw of the model
tgt = pd.read_csv(f"{ROOT}/outputs/graph_math/dating_targets.csv"); ti = pd.Series(np.arange(n), c.index).reindex(tgt["node"]).dropna().astype(int).to_numpy()
deg = np.array([U.degree(v) for v in range(n)]); b20 = np.where(linked & (D >= 20))[0]
sets = {"200 best targets": ti, "1,000 most-connected >=20 km": b20[np.argsort(-deg[b20])][:1000], "all linked >=20 km": b20}
R["what_if"] = {}; base = wid(T["order"])
for nm, A in sets.items():
    res = []
    for r in range(3):
        y = np.log(T["order"][A, r]) + .1 * rng.standard_normal(len(A)); ex = {int(v): -.5 * ((lg - q) / .1) ** 2 for v, q in zip(A, y)}
        Tn = rand(OrderModel(D, d["LB"], G, ex, loss=d["Q"]), np.maximum(tau, 0), cell, rng); wn = wid(Tn); s = set(A.tolist())
        nb = np.array(sorted({v for u in A for v in U.neighbors(u)} - s), int); cov = ((T["order"][nb, r] >= wn.q16[nb]) & (T["order"][nb, r] <= wn.q84[nb])).mean()
        res.append([len(nb), base.ga[nb].median(), wn.ga[nb].median(), np.exp(base.w[nb].median()), np.exp(wn.w[nb].median()), (wn.w[nb] < base.w[nb] * 2 / 3).mean(), cov])
    R["what_if"][nm] = dict(anchors=len(A), **dict(zip(("neighbors", "width_Ga_before", "width_Ga_after", "factor_before", "factor_after", "neighbors_narrowed_third", "truth_inside_68"), map(float, np.mean(res, 0))))); print(nm, R["what_if"][nm], flush=True)
json.dump(R, open(f"{ROOT}/outputs/age_surface/anchors{'_loss' if LOSS else ''}.json", "w"), indent=1)
np.savez_compressed(f"{ROOT}/work/anchors_widths{'_loss' if LOSS else ''}.npz", node=c.index.to_numpy(), **{f"{k}_{m}": v[m].to_numpy() for k, v in W.items() for m in v})
