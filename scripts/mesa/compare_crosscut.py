"""Why the crosscut fraction depends on the depth source: the same pairs with four depth tables.

  python scripts/mesa/compare_crosscut.py --graph outputs --mesa outputs/mesa

Fraction of rim-overlap pairs on Noachian units whose younger crater has the larger relative
depth, for pairs with a depth in every table, and MESA alone down to 3 km. "Clear floor" pairs
are those where the younger crater's rim stays more than half an older-crater radius from the
older crater's center, so it does not remove the floor that sets the older crater's depth.
Writes MESA/crosscut_by_depth_source.json.
"""
import argparse, json, os
import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--graph", required=True); ap.add_argument("--mesa", required=True)
a = ap.parse_args()
n = pd.read_csv(os.path.join(a.graph, "nodes.csv.gz"), low_memory=False)
e = pd.read_csv(os.path.join(a.graph, "edges.csv")); e = e[e.kept & e.method.isin(["arc", "topo+arc"])]
D, per = n.D_km.to_numpy(), n.unit_period.to_numpy()


def column(t, c):
    v = np.full(len(n), np.nan); v[t.node] = t[c]
    return v


rob = pd.read_parquet(os.path.join(a.graph, "crater_depths_matched.parquet"))
mes = pd.read_parquet(os.path.join(a.mesa, "mesa_depths.parquet"))
cmp_ = pd.read_parquet(os.path.join(a.mesa, "mola_mesa_depths.parquet"))
old, new = np.minimum(0.2 * D, 0.28 * D ** 0.51), np.minimum(0.2 * D, 0.354 * D ** 0.518)
rel = {"robbins_mola": column(rob, "depth_km") / old, "mola_this_method": column(cmp_, "mola") / old,
       "mesa_fitted_center": column(mes, "depth_km") / new, "mesa_catalog_center": column(mes, "depth_cat_km") / new}
o, y, arc = e.older.to_numpy(), e.younger.to_numpy(), (e.method == "arc").to_numpy()
noa = (per[o] == "N") & (per[y] == "N")
clear = (e.d_km.to_numpy() - D[y] / 2) / (D[o] / 2) > 0.5


def frac(v, m):
    k, N = int((v[y] > v[o])[m].sum()), int(m.sum())
    return {"n": N, "k": k, "frac": round(k / N, 4) if N else None}


out = {}
for dmin in (3, 5, 8, 10):
    base = noa & (D[o] >= dmin) & (D[y] >= dmin); r = {}
    if dmin >= 5:
        c = base.copy()
        for v in rel.values():
            c &= np.isfinite(v[o]) & np.isfinite(v[y])
        r["same_pairs"] = {k: {"all": frac(v, c), "arc_only": frac(v, c & arc), "clear_floor": frac(v, c & clear)} for k, v in rel.items()}
    v = rel["mesa_fitted_center"]; m = base & np.isfinite(v[o]) & np.isfinite(v[y])
    r["mesa"] = {"all": frac(v, m), "arc_only": frac(v, m & arc), "clear_floor": frac(v, m & clear), "arc_only_clear_floor": frac(v, m & arc & clear)}
    out[f"D>={dmin}"] = r
json.dump(out, open(os.path.join(a.mesa, "crosscut_by_depth_source.json"), "w"), indent=1)
for k, r in out.items():
    print(k, json.dumps(r["mesa"]))
    for s, q in r.get("same_pairs", {}).items():
        print("   ", s, {i: (j["frac"], j["n"]) for i, j in q.items()})
