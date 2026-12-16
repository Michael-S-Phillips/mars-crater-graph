"""Do crater depth, rim class, and crater loss change with latitude?

  OMP_NUM_THREADS=4 python scripts/age_surface/latitude_check.py
Depths: outputs/mesa/mesa_depths.parquet (>=3 km only; MESA is too shallow below that).
Loss times: crater_loss.py refitted separately in |lat| bands. Writes latitude_check.json.
"""
import json
from common import *
import crater_loss as CL
R = {}; c = pd.read_csv(f"{ROOT}/outputs/nodes.csv.gz", low_memory=False).set_index("node"); m = pd.read_parquet(f"{ROOT}/outputs/mesa/mesa_depths.parquet").set_index("node"); c = c.join(m[["depth_km", "fit_ok", "cover"]]); c["al"] = c.lat.abs(); c["dD"] = c.depth_km / c.D_km
g = c[c.fit_ok.fillna(False).astype(bool) & c.dD.gt(0)]; LB = [0, 15, 30, 40, 50, 60, 75]; rng = np.random.default_rng(0)
def row(v, q): 
    if len(v) < 30: return None
    b = np.quantile(rng.choice(v, (300, len(v))), q, axis=1); return [round(float(np.quantile(v, q)), 4), round(float(b.std()), 4), len(v)]
for a, b in ((3, 5), (5, 10), (10, 20), (20, 200)):
    for u in ("N", "H"):
        for nm, q in (("median", .5), ("p90", .9)): R[f"dD {a}-{b} km {u} {nm}"] = {f"{x}-{y}": row(g[(g.D_km >= a) & (g.D_km < b) & (g.unit_period == u) & (g.al >= x) & (g.al < y)].dD.to_numpy(), q) for x, y in zip(LB, LB[1:])}
for a, b in ((20, 200),):
    for u in ("N", "H"):
        s = c[(c.D_km >= a) & (c.D_km < b) & (c.unit_period == u) & c.DEG_RIM.notna()]; R[f"rim class {a}-{b} km {u}"] = {f"{x}-{y}": [round(float((s[(s.al >= x) & (s.al < y)].DEG_RIM >= 3).mean()), 3), int(((s.al >= x) & (s.al < y)).sum())] for x, y in zip(LB, LB[1:])}
al = np.abs(CL.lat)
for x, y in ((0, 30), (30, 50), (50, 75)):
    s = CL.ok & (al >= x) & (al < y); key = pd.factorize(pd.Series(CL.blk[s]).astype(str) + "_" + pd.Series(CL.ep[s]).astype(str))[0]
    CL.kg = np.stack([np.bincount(key, k[s]) for k in CL.K], 1); CL.lg_ = np.stack([np.bincount(key, l[s]) for l in CL.L], 1); f = CL.fit("exp"); p = f.x; B = np.array([CL.fit("exp", np.bincount(rng.integers(0, len(CL.kg), len(CL.kg)), minlength=len(CL.kg)).astype(float), p).x for _ in range(25)]); k = np.exp(p[3:].sum() / 4)
    R[f"loss {x}-{y}"] = dict(groups=len(CL.kg), a=(np.exp(p[:3]) * k).round(4).tolist(), a_68=np.exp(np.percentile(B[:, :3] + B[:, 3:].sum(1)[:, None] / 4, [16, 84], 0)).round(4).tolist(), c=(np.r_[np.exp(p[3:]), 1] / k).round(3).tolist())
json.dump(R, open(f"{ROOT}/outputs/age_surface/latitude_check.json", "w"), indent=1)
for k, v in R.items(): print(k, v)
