"""Prototypes of graph and partial-order measures on the published superposition graph.

  python scripts/graph_math/survey.py      -> outputs/graph_math/survey.json, dating_targets.csv
"""
import json, os, sys, time
import numpy as np, pandas as pd, networkx as nx
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components, maximum_bipartite_matching
from scipy.special import gammaln
from scipy.stats import spearmanr, norm
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
O = f"{ROOT}/outputs/graph_math"; rng = np.random.default_rng(0); R = {}
c = pd.read_csv(f"{ROOT}/outputs/nodes.csv.gz", low_memory=False).set_index("node"); N = len(c); D = c.D_km.to_numpy()
e = pd.read_csv(f"{ROOT}/outputs/edges.csv"); e = e[e.kept].reset_index(drop=True)
p = pd.read_parquet(f"{ROOT}/outputs/pairs_evidence.parquet")
u, v = e.older.to_numpy(), e.younger.to_numpy(); ov = (e.method != "containment").to_numpy()
G = nx.DiGraph(); G.add_edges_from(zip(u, v))
say = lambda k: print(k, json.dumps(R[k], indent=1, default=float), flush=True)

# 1. cycles and redundant paths as an error meter ---------------------------------------
scc = lambda a, b: connected_components(sp.csr_matrix((np.ones(len(a)), (a, b)), (N, N)), directed=True, connection="strong")[0]
def confirmed():
    """Rim-overlap edges whose order also follows from a different path."""
    n = ag = lg = 0
    for a, b in zip(u[ov], v[ov]):
        G.remove_edge(a, b)
        if nx.has_path(G, a, b): n += 1; ag += 1; lg += D[b] > D[a]
        elif nx.has_path(G, b, a): n += 1
        G.add_edge(a, b)
    return n, ag, int(lg)
n, ag, lg = confirmed()
trials = {}
small_first = D[u] >= D[v]
for mode in ("random", "toward_smaller_is_younger"):
    for eps in (.002, .004, .006, .008, .01, .012, .015, .02, .05):
        z = []
        for _ in range(400):
            f = ov & (rng.random(len(u)) < eps)
            if mode != "random": f &= ~small_first
            z.append(N - scc(np.where(f, v, u), np.where(f, u, v)))
        trials.setdefault(mode, {})[eps] = dict(p_no_cycle=float(np.mean(np.array(z) == 0)), mean_nodes_in_cycles=float(np.mean(z)))
R["error_meter"] = dict(rim_overlap_edges=int(ov.sum()), larger_is_younger=int((ov & ~small_first).sum()), confirmed_by_second_path=n, agreeing=ag, confirmed_with_larger_younger=lg, flips=trials); say("error_meter")

# 2. orders that follow from existing paths -----------------------------------------------
anc = {}
def older(x):
    if x not in anc: anc[x] = nx.ancestors(G, x) if x in G else set()
    return anc[x]
R["inferred"] = {}
for nm, q in (("unresolved_overlap", p[(p.kind == "overlap") & (p.confidence.isin(["none", "conflict", "low"]))]), ("ejecta_zone", p[p.kind == "ejecta_zone"]), ("touch", p[p.kind == "touch"])):
    a, b = q.big.to_numpy(), q.small.to_numpy()
    sy = np.array([x in older(y) for x, y in zip(a, b)]); by = np.array([y in older(x) for x, y in zip(a, b)])
    R["inferred"][nm] = dict(pairs=len(q), smaller_younger=int(sy.sum()), larger_younger=int(by.sum()))
say("inferred")

# 3. connectivity --------------------------------------------------------------------------
def comp(a, b, keep=None):
    k, l = connected_components(sp.csr_matrix((np.ones(len(a)), (a, b)), (N, N)), directed=False)
    s = np.sort(np.bincount(l))[::-1]
    return dict(pieces_with_links=int((s > 1).sum()), isolated=int((s == 1).sum()), largest=int(s[0]), second=int(s[1]), largest_fraction=s[0] / N)
un = p[(p.kind == "overlap") & (p.confidence.isin(["none", "conflict", "low"]))]
ej = p[p.kind.isin(["ejecta_zone", "touch"])]; x = (ej.d_km / ej.r_big).to_numpy()
R["connectivity"] = {"now": comp(u, v), "plus_unresolved_overlaps": comp(np.r_[u, un.big], np.r_[v, un.small])}
for m in (1.2, 1.4, 1.6, 1.8, 2.0, 2.25, 2.5, 2.75, 3.0):
    k = x <= m; R["connectivity"][f"plus_ejecta_to_{m}r"] = dict(added=int(k.sum()), **comp(np.r_[u, un.big, ej.big[k]], np.r_[v, un.small, ej.small[k]]))
per = c.unit_period.to_numpy()
full = connected_components(sp.csr_matrix((np.ones(len(u) + len(un) + len(ej)), (np.r_[u, un.big, ej.big], np.r_[v, un.small, ej.small])), (N, N)), directed=False)[1]
g = np.bincount(full).argmax(); R["connectivity"]["fraction_of_craters_in_largest_at_3r_by_period"] = {q: float((full[per == q] == g).mean()) for q in "NHA"}
say("connectivity")

# 4. how much of the order is known -------------------------------------------------------
def order_info(G):
    n_y = sum(len(nx.descendants(G, w)) for w in G)
    # hook formula for a forest: orderings = N! / prod(size of each subtree); keep one parent each
    size = {}
    par = {w: min(G.predecessors(w), key=lambda q: D[q], default=None) for w in G}
    for w in reversed(list(nx.topological_sort(G))):
        size[w] = size.get(w, 0) + 1
        if par[w] is not None: size[par[w]] = size.get(par[w], 0) + size[w]
    return n_y, float(np.log2(np.array(list(size.values()))).sum())
bits = lambda n: float(gammaln(n + 1) / np.log(2))
ny, b = order_info(G); GE = nx.DiGraph(G); 
GE.add_edges_from((s, t) for s, t in zip(ej.big, ej.small) if not GE.has_edge(t, s))
R["order_known"] = dict(ordered_pairs=ny, fraction_of_pairs=ny / (N * (N - 1) / 2), bits=b, bits_total=bits(N), fraction_of_bits=b / bits(N))
lab = connected_components(nx.to_scipy_sparse_array(GE, nodelist=range(N) if len(GE) == N else list(GE)), directed=True, connection="strong")[1]
loc = dict(zip(list(GE), lab)); drop = [(s, t) for s, t in zip(ej.big, ej.small) if loc[s] == loc[t] and not G.has_edge(s, t) and GE.has_edge(s, t)]
GE.remove_edges_from(drop)
if nx.is_directed_acyclic_graph(GE):
    ny2, b2 = order_info(GE); R["order_known"]["if_all_ejecta_pairs_smaller_younger"] = dict(dropped_for_cycles=len(drop), longest_chain=nx.dag_longest_path_length(GE) + 1, ordered_pairs=ny2, fraction_of_pairs=ny2 / (N * (N - 1) / 2), fraction_of_bits=b2 / bits(N))
cr = pd.read_csv(f"{ROOT}/outputs/age_surface/crater_ages_surface.csv.gz").set_index("node")
big = cr.index.to_numpy(); lt = np.log(cr.tau50.to_numpy()); sd = np.log(cr.tau84 / cr.tau16).to_numpy() / 2
i, j = rng.integers(0, len(big), (2, 400000)); m = i != j; z = np.abs(lt[i] - lt[j])[m] / np.hypot(sd[i], sd[j])[m]
bg = G.subgraph(big) ; TC = sum(len(nx.descendants(G, w) & set(big)) for w in big if w in G)
R["order_known"]["craters_10km"] = dict(n=len(big), graph_fraction_of_pairs=TC / (len(big) * (len(big) - 1) / 2), age_model_pairs_at_95pct=float((norm.cdf(z) > .95).mean()), age_model_pairs_at_84pct=float((norm.cdf(z) > .84).mean()))
say("order_known")

# 5. height and width of the partial order -----------------------------------------------
pr = [(w, d) for w in G for d in nx.descendants(G, w)]; pr = np.array(pr)
mt = (maximum_bipartite_matching(sp.csr_matrix((np.ones(len(pr)), (pr[:, 0], pr[:, 1])), (N, N)), perm_type="column") >= 0).sum()
R["height_width"] = dict(longest_chain=int(nx.dag_longest_path_length(G)) + 1, width_linked=int(len(G) - mt), linked=len(G)); say("height_width")

# 6. leverage and centrality ---------------------------------------------------------------
nd = c[c.in_graph].copy(); nd["leverage"] = nd.n_older + nd.n_younger
bc = {}
for cc in nx.weakly_connected_components(G):
    if len(cc) > 2: bc.update(nx.betweenness_centrality(G.subgraph(cc), normalized=False))
nd["betweenness"] = pd.Series(bc); nd["betweenness"] = nd.betweenness.fillna(0)
UG = G.to_undirected(); art = set(nx.articulation_points(UG))
t = nd[(nd.D_km >= 20) & (nd.D_km < 200)].sort_values("leverage", ascending=False)
t["both_sides"] = np.minimum(t.n_older, t.n_younger)
t.head(200)[["CRATER_ID", "lat", "lon", "D_km", "unit", "DEG_RIM", "n_older", "n_younger", "leverage", "betweenness"]].to_csv(f"{O}/dating_targets.csv")
b2 = t.sort_values("betweenness", ascending=False).head(10)
order = nd[nd.D_km < 200].sort_values("leverage", ascending=False); cum = set()
cov = {}
for k_, w in enumerate(order.index[:1000], 1):
    cum |= nx.descendants(G, w) | nx.ancestors(G, w)
    if k_ in (10, 100, 1000): cov[k_] = len(cum) / len(G)
R["leverage"] = dict(spearman_leverage_diameter=float(spearmanr(nd.leverage, nd.D_km)[0]), spearman_betweenness_diameter=float(spearmanr(nd.betweenness, nd.D_km)[0]), linked_craters_bounded_by_dating_top=cov, articulation_craters=len(art),
    top=t.head(10)[["CRATER_ID", "D_km", "lat", "lon", "n_older", "n_younger"]].to_dict("records"), top_betweenness=b2[["CRATER_ID", "D_km", "lat", "lon", "n_older", "n_younger", "betweenness"]].to_dict("records")); say("leverage")

# 7. communities ------------------------------------------------------------------------------
cc = max(nx.weakly_connected_components(G), key=len); H = UG.subgraph(cc); root = max(cc, key=lambda w: D[w])
lv = nx.community.louvain_communities(H, seed=0); rest = [len(s) for s in nx.connected_components(H.subgraph(cc - {root}))]
centred = [max(s, key=lambda w: D[w]) for s in lv]
share = np.mean([H.subgraph(s).degree(h) / max(1, H.subgraph(s).number_of_edges()) for s, h in zip(lv, centred)])
R["communities"] = dict(component=len(cc), root=c.CRATER_ID[root], root_D=D[root], louvain=len(lv), modularity=nx.community.modularity(H, lv), pieces_without_root=len(rest), largest_piece_without_root=max(rest), mean_share_of_links_touching_largest_member=float(share)); say("communities")
json.dump(R, open(f"{O}/survey.json", "w"), indent=1, default=float)
