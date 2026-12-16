"""Floor ages of the Robbins et al. (2013) craters by minimum counted diameter.

If small craters were erased from the floors, ages should rise with the minimum diameter
and approach the rim ages. Run after compare_robbins.py.
"""
import json
from common import *
from mcgraph.ages import interior_counts
r = pd.read_csv(f"{ROOT}/outputs/age_surface/compare_robbins2013.csv"); r = r[r.T50_ivanov.notna()]
cat = pd.read_parquet(f"{ROOT}/work/catalog.parquet"); pairs = pd.read_parquet(f"{ROOT}/outputs/pairs_evidence.parquet"); e = pd.read_csv(f"{ROOT}/outputs/edges.csv"); e = e[e.kept]
idx = pd.Series(np.arange(len(cat)), cat.CRATER_ID.astype(str)); hosts = idx[r.CRATER_ID.astype(str)].to_numpy()
DM = (3., 5., 8., 10., 15.); out = interior_counts(cat, pairs, e, hosts, dmins=DM)
out = out.loc[hosts]; sh = (r.T50_ivanov - r.T50).to_numpy(); R = {}
for d in DM:
    k, L = out[f"k_{d:g}"].to_numpy(), out[f"L_{d:g}"].to_numpy(); ok = k >= 2; t = t_of_n1(k[ok] / L[ok]) + sh[ok]
    R[f">={d:g} km"] = dict(craters=int(ok.sum()), counted=int(k.sum()), stacked_age=float(t_of_n1(k.sum() / L.sum()) + np.median(sh)), median_diff_to_rim=float(np.median(t - r.iso.to_numpy()[ok])))
R["median_rim_age"] = float(r.iso.median()); json.dump(R, open(f"{ROOT}/outputs/age_surface/robbins_floor_size.json", "w"), indent=1); print(json.dumps(R, indent=1))
