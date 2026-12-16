"""Compare the rim-continuity test and the graph on MESA with the published (MOLA) results.

  python scripts/mesa/compare_graph.py --old outputs --new outputs/mesa --all work/mesa/run/pairs_e1_all.parquet \
      --ctx validation/ctx_blind_results.csv

Writes NEW/compare_graph.json: agreement of the topography vote with the rim-arc and
degradation votes (MOLA; MESA about catalog centers; MESA about fitted centers) by diameter
of the smaller crater, how many overlaps are decided, edge changes, and the CTX blind pairs.
Implied accuracy a = (A - (1 - q)) / (2 q - 1), with q the agreement of degradation classes
with containment edges (see scripts/validate.py).
"""
import argparse, json, os
import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--old", required=True); ap.add_argument("--new", required=True)
ap.add_argument("--all", required=True); ap.add_argument("--ctx", required=True)
a = ap.parse_args()
P0, P1 = (pd.read_parquet(os.path.join(d, "pairs_evidence.parquet")) for d in (a.old, a.new))
E0, E1 = (pd.read_csv(os.path.join(d, "edges.csv")) for d in (a.old, a.new))
q = json.load(open(os.path.join(a.new, "validation.json")))["deg_ceiling_from_containment"]["q"]
deg = pd.read_csv(os.path.join(a.old, "nodes.csv.gz"), usecols=["DEG_RIM"], low_memory=False).DEG_RIM.to_numpy()
out = {"deg_ceiling_q": q}


def wilson(k, n):
    if n == 0:
        return [None, None]
    z = 1.96; p = k / n; c = (p + z * z / 2 / n) / (1 + z * z / n); h = z * np.sqrt(p * (1 - p) / n + z * z / 4 / n / n) / (1 + z * z / n)
    return [round(float(c - h), 3), round(float(c + h), 3)]


def agree(v, w):
    m = (v != 0) & (w != 0); k = int((v[m] == w[m]).sum()); n = int(m.sum())
    return {"n": n, "agree": round(k / n, 4) if n else None, "ci95": wilson(k, n)}


def implied(A):
    return None if A is None else round(float(np.clip((A - (1 - q)) / (2 * q - 1), 0, 1)), 3)


A = pd.read_parquet(a.all); A["Ds"] = 2 * A.r_small
db, ds = deg[A.big], deg[A.small]
dv = np.where(np.isfinite(db) & np.isfinite(ds), np.sign(np.nan_to_num(ds - db)), 0)   # +1 = the smaller crater is fresher
bins = [(1, 2), (2, 3), (3, 5), (5, 10), (10, 20), (20, 1e4), (3, 1e4)]
tab = []
for lo, hi in bins:
    s = ((A.Ds >= lo) & (A.Ds < hi)).to_numpy(); row = {"D_small_km": [lo, hi], "pairs": int(s.sum())}
    for name, c in (("mola", "topo_mola"), ("mesa_catalog_centers", "topo_vote_cat"), ("mesa_fitted_centers", "topo_vote_fit"), ("mesa_offset_centers", "topo_vote_off")):
        v = A[c].fillna(0).to_numpy()[s]; arc = A.arc_vote.fillna(0).to_numpy()[s]
        dg = agree(v, dv[s]); lone = np.where(arc == 0, v, 0); dl = agree(lone, dv[s])
        row[name] = {"decided": int((v != 0).sum()), "vs_arc": agree(v, arc), "vs_deg": dg, "implied_accuracy": implied(dg["agree"]),
                     "topo_only": int((lone != 0).sum()), "topo_only_vs_deg": dl, "topo_only_implied": implied(dl["agree"])}
    tab.append(row)
out["topo_by_size"] = tab

o = P0.kind == "overlap"; v0, v1 = P0.vote[o].fillna(0), P1.vote[o].fillna(0); c0, c1 = P0.confidence[o], P1.confidence[o]
und = v0 == 0
out["overlaps"] = {"n": int(o.sum()), "undecided_old": int(und.sum()), "undecided_new": int((v1 == 0).sum()),
                   "newly_decided": int((und & (v1 != 0)).sum()), "newly_undecided": int((~und & (v1 == 0)).sum()),
                   "reversed": int(((v0 * v1) == -1).sum()),
                   "newly_decided_by_confidence": c1[und & (v1 != 0)].value_counts().to_dict(),
                   "confidence_old": c0.value_counts().to_dict(), "confidence_new": c1.value_counts().to_dict(),
                   "confidence_transitions": {f"{i} -> {j}": int(n) for (i, j), n in pd.crosstab(c0, c1).stack().items() if n and i != j}}
k0, k1 = (set(zip(E.older[E.kept], E.younger[E.kept])) for E in (E0, E1))
rev = {(y, x) for x, y in k0}
out["edges"] = {"old": len(k0), "new": len(k1), "added": len(k1 - k0 - rev), "dropped": len({e for e in k0 - k1 if (e[1], e[0]) not in k1}), "reversed": len(k1 & rev)}
nd = P1[o][und & (v1 != 0)]
g = np.where(nd.vote > 0, deg[nd.small] - deg[nd.big], deg[nd.big] - deg[nd.small]); g = g[np.isfinite(g) & (g != 0)]
out["newly_decided_vs_deg"] = {"n": int(len(g)), "agree": round(float((g > 0).mean()), 4), "ci95": wilson(int((g > 0).sum()), len(g)), "implied_accuracy": implied(float((g > 0).mean()))}

x = pd.read_csv(a.ctx)[["pair_id", "human", "Ds", "kind"]]
x = x[x.kind == "overlap"].merge(A[["topo_mola", "topo_vote_cat", "topo_vote_fit", "topo_vote_off", "arc_vote"]], left_on="pair_id", right_index=True).merge(
    P1[["vote", "confidence"]].rename(columns={"vote": "vote_new"}), left_on="pair_id", right_index=True).merge(P0[["vote"]].rename(columns={"vote": "vote_old"}), left_on="pair_id", right_index=True)
h = x[x.human.notna()]
out["ctx_blind"] = {"overlap_pairs": int(len(x)), "judged": int(len(h)),
                    **{k: agree(h[c].fillna(0).to_numpy(), h.human.to_numpy()) for k, c in (("combined_old", "vote_old"), ("combined_new", "vote_new"), ("arc", "arc_vote"), ("topo_mola", "topo_mola"), ("topo_mesa", "topo_vote_off"))}}
json.dump(out, open(os.path.join(a.new, "compare_graph.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
