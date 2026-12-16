"""Crater ages against Robbins et al. (2013), online Table 3 (craters >=150 km).

  python scripts/age_surface/compare_robbins.py "<path>/Table 3.tex"

They count craters on the rim (not the floor) and fit isochrons with the Ivanov (2001)
chronology, so the Ivanov version of our ages is used.
"""
import re, sys, json
from common import *
from scipy.stats import spearmanr
num = lambda s: [float(x) for x in re.findall(r"-?\d+\.?\d*", re.sub(r"_\{|\^\{|\}", " ", s.replace("$", "")))]
rows = []
for l in open(sys.argv[1], encoding="utf8", errors="replace"):
    p = l.split("&")
    if len(p) < 13 or "Diameter" in l: continue
    v = [num(x) for x in p[1:]]; g = lambda k: v[k] if len(v[k]) >= 3 else [np.nan] * 3
    rows.append([p[0].strip(), v[0][0], v[1][0], v[2][0], *g(10), *g(4), *g(6)])
k = lambda n: [n, n + "_minus", n + "_plus"]
r = pd.DataFrame(rows, columns=["name", "D", "lat", "lon"] + k("iso") + k("N10") + k("N25")); n_list = len(r); r = r[r.iso.notna()].reset_index(drop=True)
c = pd.read_csv(f"{ROOT}/outputs/age_surface/crater_catalog_linked.csv.gz"); c = c[c.D_km > 100].reset_index(drop=True)
# nearest catalog crater of similar size
t = cKDTree(lonlat_xyz(c.lon.to_numpy(), c.lat.to_numpy())); q = lonlat_xyz(r.lon.to_numpy(), r.lat.to_numpy()); j = []
for x, D in zip(q, r.D):
    a = [i for i in t.query_ball_point(x, .3 * D / R_MARS_KM) if .75 < c.D_km[i] / D < 1.33]; j.append(min(a, key=lambda i: np.linalg.norm(t.data[i] - x)) if a else -1)
r["cat"] = j; m = c.reindex(r.cat).reset_index(drop=True)
cols = ["CRATER_ID", "D_km", "T16", "T50", "T84", "T025", "T975", "T50_ivanov", "quality", "terrain_T50"]
r = pd.concat([r, m[cols]], axis=1); r.round(3).to_csv(f"{ROOT}/outputs/age_surface/compare_robbins2013.csv", index=False)
u = r[r.T50_ivanov.notna()]; sh = u.T50_ivanov - u.T50
def st(u, ref):
    u = u[u[ref].notna()]; sh = u.T50_ivanov - u.T50; d = u.T50_ivanov - u[ref]
    return dict(n=len(u), median_diff=float(d.median()), median_abs_diff=float(d.abs().median()), spearman=float(spearmanr(u.T50_ivanov, u[ref])[0]), overlap68=float(((u.T84 + sh >= u[ref] + u[ref + "_minus"]) & (u.T16 + sh <= u[ref] + u[ref + "_plus"])).mean()), theirs_in_our_95=float(((u[ref] <= u.T975 + sh) & (u[ref] >= u.T025 + sh)).mean()))
R = dict(listed=n_list, with_age=len(r), matched=int((r.cat >= 0).sum()), linked_dated=len(u)); sm, bg = u[u.D_km < 200], u[u.D_km >= 200]
for ref in ("iso", "N10", "N25"): R[ref] = dict(all=st(u, ref), below_200km=st(sm, ref), from_200km=st(bg, ref))
json.dump(R, open(f"{ROOT}/outputs/age_surface/compare_robbins2013.json", "w"), indent=1); print(json.dumps(R, indent=1)); print(u[["name", "D", "D_km", "iso", "N10", "N25", "T50_ivanov", "T16", "T84", "quality"]].round(2).to_string())
