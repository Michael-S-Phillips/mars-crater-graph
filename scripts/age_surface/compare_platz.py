"""Terrain ages against the 48 type areas of Platz et al. (2013, Table 1).

  python scripts/age_surface/compare_platz.py outputs/age_surface/platz2013_table1.csv

Their first age comes from the largest craters, later ones from smaller craters after resurfacing.
"""
import sys, json
from common import *
from scipy.stats import spearmanr
p = pd.read_csv(sys.argv[1]); c = pd.read_csv(f"{ROOT}/outputs/age_surface/resurfacing_cells.csv.gz"); s = pd.read_csv(f"{ROOT}/outputs/age_surface/cells_d3.csv.gz")
i = cKDTree(lonlat_xyz(c.lon.to_numpy(), c.lat.to_numpy())).query(lonlat_xyz(p.lon.to_numpy(), p.lat.to_numpy()))[1]; m = c.iloc[i].reset_index(drop=True)
p["T_large"], p["T_large_16"], p["T_large_84"], p["T_small"], p["kept"], p["cell_unit"] = m.T_large_50, m.T_large_16, m.T_large_84, m.T_small_50, m.kept_50, m.unit
p.round(3).to_csv(f"{ROOT}/outputs/age_surface/compare_platz2013.csv", index=False)
def st(a, b): d = a - b; return dict(n=len(d), spearman=float(spearmanr(a, b)[0]), median_diff=float(d.median()), median_abs_diff=float(d.abs().median()), within_0p1=float((d.abs() <= .1).mean()))
R = dict(large_vs_oldest=st(p.T_large, p.age1), small_vs_oldest=st(p.T_small, p.age1)); q = p[p.age2.notna()]
R["large_vs_oldest_overlap_68"] = float(((p.T_large_84 >= p.age1_min) & (p.T_large_16 <= p.age1_max)).mean())
R["small_vs_second"] = st(q.T_small, q.age2); R["noachian_second_age"] = [float(v) for v in q[q.age1 > 3.83].age2.quantile([.16, .5, .84])]
R["noachian_T_small_between"] = float(((q.T_small < q.age1) & (q.T_small > q.age2))[q.age1 > 3.83].mean()); N = p.age1 > 3.83; R["noachian_like"] = dict(n=int(N.sum()), large=st(p.T_large[N], p.age1[N]))
R["oldest_by_site_units"] = {k: dict(n=int(g.shape[0]), published=float(g.age1.median()), model=float(g.T_large.median())) for k, g in p.groupby(p.unit.str.extract("([NHA])")[0].fillna("?"))}
json.dump(R, open(f"{ROOT}/outputs/age_surface/compare_platz2013.json", "w"), indent=1); print(json.dumps(R, indent=1)); print(p[["loc", "unit", "cell_unit", "age1", "age2", "T_large", "T_small", "kept"]].round(2).to_string())
