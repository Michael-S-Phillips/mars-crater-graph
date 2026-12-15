"""How much of the chain-depth structure rests on rim overlaps between craters < 3 km?

  python scripts/secondaries/chain_links.py --graph outputs --work work \
      --flags outputs/secondaries/secondary_flags.csv.gz --out outputs/secondaries

Linear clusters: craters < 3 km joined when their rims overlap or touch (pair kinds
overlap and touch) form groups. A group of >= 3 is a candidate secondary chain if the RMS
spread of its centers across the best-fit line is <= 0.2 of the spread along it. The
chance rate is measured by rebuilding each group link by link with random directions
(for groups of up to 6, only rebuilds that keep unlinked craters apart are used).
"""
import argparse, json, os, sys
import numpy as np
import pandas as pd
import networkx as nx
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", ".."))
from mcgraph.graph import node_metrics
from mcgraph.ages import _local_xy

ap = argparse.ArgumentParser()
for k in ("graph", "work", "flags", "out"):
    ap.add_argument("--" + k, required=True)
ap.add_argument("--dmax", type=float, default=3.0)
a = ap.parse_args()
n = pd.read_csv(os.path.join(a.graph, "nodes.csv.gz"), low_memory=False)
D, lat, lon = n.D_km.to_numpy(), n.lat.to_numpy(), n.lon.to_numpy()
e = pd.read_csv(os.path.join(a.graph, "edges.csv")); e = e[e.kept].reset_index(drop=True)
p = pd.read_parquet(os.path.join(a.graph, "pairs_evidence.parquet"), columns=["big", "small", "kind"])
sec = pd.read_csv(a.flags).sort_values("node").secondary.to_numpy(bool)
small = (D[e.older] < a.dmax) & (D[e.younger] < a.dmax)
ov = (e.kind == "overlap").to_numpy()
S = ov & small
J = {"edges": len(e), "overlap_edges": int(ov.sum()), "overlap_edges_both_small": int(S.sum()),
     "of_which_one_or_both_flagged_secondary": int((sec[e.older] | sec[e.younger])[S].sum()),
     "of_which_both_flagged": int((sec[e.older] & sec[e.younger])[S].sum())}

# linear clusters
q = p[p.kind.isin(["overlap", "touch"])]
q = q[(D[q.big] < a.dmax) & (D[q.small] < a.dmax)]
C = nx.Graph(); C.add_edges_from(zip(q.big, q.small))


def spread(xy):
    s = np.linalg.svd(xy - xy.mean(0), compute_uv=False)
    return s[1] / s[0] if s[0] > 0 else 1.0


rng = np.random.default_rng(0)
inline, groups, exp = set(), [], 0.0
for c in nx.connected_components(C):
    if len(c) < 3:
        continue
    c = list(c); xy = np.stack(_local_xy(lat[c[0]], lon[c[0]], lat[c], lon[c]), 1)
    lin = spread(xy) <= 0.2
    tree = list(nx.bfs_edges(C.subgraph(c), c[0])); pos = {v: i for i, v in enumerate(c)}
    L = [np.hypot(*(xy[pos[u]] - xy[pos[v]])) for u, v in tree]
    r = D[c] / 2; linked = np.eye(len(c), dtype=bool)
    for u, v in C.subgraph(c).edges:
        linked[pos[u], pos[v]] = linked[pos[v], pos[u]] = True
    hit = tot = 0
    for _ in range(4000):
        z = np.zeros_like(xy); t = rng.uniform(0, 2 * np.pi, len(L))
        for (u, v), l, th in zip(tree, L, t):
            z[pos[v]] = z[pos[u]] + l * np.array([np.cos(th), np.sin(th)])
        # unlinked craters must stay apart, as they are in the real group
        dd = np.hypot(*(z[:, None] - z[None]).transpose(2, 0, 1))
        if len(c) <= 6 and ((dd < r[:, None] + r[None]) & ~linked).any():
            continue
        tot += 1; hit += spread(z) <= 0.2
        if tot == 200:
            break
    exp += hit / max(tot, 1)
    groups.append((len(c), lin, sec[c].mean()))
    if lin:
        inline |= set(c)
g = pd.DataFrame(groups, columns=["size", "linear", "flagged"])
inl = np.array([o in inline and y in inline for o, y in zip(e.older, e.younger)]) & S
J |= {"groups_ge3": len(g), "linear_groups": int(g.linear.sum()), "linear_groups_expected_by_chance": round(exp, 1),
      "craters_in_groups_ge3": int(g["size"].sum()), "craters_in_linear_groups": len(inline),
      "flagged_fraction_linear_groups": round(float(g[g.linear].flagged.mean()), 3),
      "flagged_fraction_other_groups": round(float(g[~g.linear].flagged.mean()), 3),
      "flagged_fraction_all_under_dmax": round(float(sec[D < a.dmax].mean()), 3),
      "small_overlap_edges_in_linear_groups": int(inl.sum())}


def depths(keep):
    G = nx.DiGraph(); G.add_edges_from(zip(e.older[keep], e.younger[keep]))
    m = node_metrics(G)
    return m.depth, {int(k): int(v) for k, v in m.depth.value_counts().sort_index().items()}


d0, J["depth_counts_all"] = depths(np.ones(len(e), bool))
rows = {"without_linear_group_edges": ~inl, "without_small_overlap_edges": ~S,
        "without_edges_touching_flagged_secondaries": ~(sec[e.older] | sec[e.younger]),
        "without_small_overlap_edges_touching_flagged": ~(S & (sec[e.older] | sec[e.younger]))}
for k, keep in rows.items():
    d, cnt = depths(keep)
    ch = d0.sub(d.reindex(d0.index).fillna(0))
    J[k] = {"edges_removed": int((~keep).sum()), "depth_counts": cnt, "craters_losing_depth": int((ch > 0).sum()),
            "depth_ge2_before_after": [int((d0 >= 2).sum()), int((d >= 2).sum())],
            "depth_ge3_before_after": [int((d0 >= 3).sum()), int((d >= 3).sum())]}
json.dump(J, open(os.path.join(a.out, "chain_links.json"), "w"), indent=1)
print(json.dumps(J, indent=1))
