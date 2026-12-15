"""Section 5 power-law slopes, fitted with craterstats PowerLawMLE (Robbins et al., 2018).

  python scripts/secondaries/powerlaw_slopes.py --craterstats-src PATH/craterstats_dev/src \
      --graph outputs --out outputs/secondaries

PowerLawMLE.py is loaded by path (it needs only numpy and scipy). "Relations" are direct
graph edges per crater. Slopes are cumulative (-alpha).
"""
import argparse, importlib.util, json, os
import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--craterstats-src", required=True); ap.add_argument("--graph", required=True)
ap.add_argument("--out", required=True)
a = ap.parse_args()
sp = importlib.util.spec_from_file_location("plm", os.path.join(a.craterstats_src, "craterstats", "PowerLawMLE.py"))
mod = importlib.util.module_from_spec(sp); sp.loader.exec_module(mod)
M = mod.PowerLawMLE
n = pd.read_csv(os.path.join(a.graph, "nodes.csv.gz"), usecols=["D_km"])
e = pd.read_csv(os.path.join(a.graph, "edges.csv"), usecols=["older", "younger", "kept"]); e = e[e.kept]
deg = np.bincount(np.r_[e.older, e.younger], minlength=len(n)).astype(float)
D = n.D_km.to_numpy()


def row(f):
    return {"cumulative_slope": -round(f["alpha"], 3), "sigma": round(f["sigma_alpha"], 3), "N": f["N"],
            "min": f["d_min"], "max": f.get("d_max"), "model": f["model"]}


J = {"relations_ge100": row(M.fit_pareto(deg, d_min=100)),
     "relations_ge100_truncated_at_max": row(M.fit_truncated_pareto(deg, 100, deg.max())),
     "catalog_40_362km": row(M.fit_truncated_pareto(D, 40, 362)),
     "catalog_40_362km_unbounded": row(M.fit_pareto(D[D <= 362], d_min=40))}
for k in (50, 75, 150, 200):
    J[f"relations_ge{k}"] = row(M.fit_pareto(deg, d_min=k))
json.dump(J, open(os.path.join(a.out, "powerlaw_slopes.json"), "w"), indent=1)
print(json.dumps(J, indent=1))
