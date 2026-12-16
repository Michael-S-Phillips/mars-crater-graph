"""Do the image-based rim scores mean the same depth at every latitude?

  python scripts/latitude/score_by_latitude.py --graph outputs --scores work/crater_state_1_100km_1027.csv.gz --out outputs/latitude

Median score, DEG_RIM share, and median relative depth by |latitude| band and size, and the score
offset between bands at fixed relative depth and diameter (linear model of logit score).
"""
import argparse, json
import numpy as np, pandas as pd
ap = argparse.ArgumentParser(); ap.add_argument("--graph", required=True); ap.add_argument("--scores", required=True); ap.add_argument("--out", required=True); a = ap.parse_args()
n = pd.read_csv(f"{a.graph}/nodes.csv.gz", low_memory=False); s = pd.read_csv(a.scores)[["crater_id", "deg_rim_score"]].rename(columns={"crater_id": "CRATER_ID"})
m = n.merge(s, on="CRATER_ID"); m = m[m.unit_period == "N"]; m["band"] = pd.cut(m.lat.abs(), [0, 30, 50, 90], labels=["0-30", "30-50", "50-90"], right=False)
m = m.merge(pd.read_parquet(f"{a.graph}/crater_depths_matched.parquet")[["node", "depth_km"]], on="node", how="left"); m["q"] = m.depth_km / np.minimum(.2 * m.D_km, .28 * m.D_km ** .51)
R = {"by_size": {}}
for lo, hi in ((1, 1.5), (1.5, 2), (2, 3), (3, 5), (5, 10), (10, 20), (20, 50)):
    g = m[(m.D_km >= lo) & (m.D_km < hi)].groupby("band", observed=True)
    R["by_size"][f"{lo}-{hi}"] = {b: {"n": len(x), "score_p50": round(float(x.deg_rim_score.median()), 3), "score_iqr": x.deg_rim_score.quantile([.25, .75]).round(3).tolist(), "rim34": round(float((x.DEG_RIM[x.DEG_RIM.notna()] >= 3).mean()), 3), "q_p50": round(float(x.q.median()), 3)} for b, x in g}
c = m[(m.D_km >= 5) & (m.D_km < 50) & m.q.gt(0)]; y = np.log(c.deg_rim_score.clip(.005, .995) / (1 - c.deg_rim_score.clip(.005, .995)))
k = pd.cut(c.q, [0, .1, .2, .3, .4, .5, .6, .7, .8, .9, 1, 1.2, 99]); X = pd.get_dummies(k).astype(float); X["lnD"] = np.log(c.D_km / 7); X["b30"] = (c.band == "30-50").astype(float); X["b50"] = (c.band == "50-90").astype(float)
b = np.linalg.lstsq(X.to_numpy(), y.to_numpy(), rcond=None)[0]; R["logit_offset_at_fixed_depth"] = {"30-50": round(float(b[-2]), 2), "50-90": round(float(b[-1]), 2), "n": len(c)}
R["score_at_fixed_q"] = {str(i): {w: [len(x), round(float(x.deg_rim_score.median()), 3)] for w, x in c[k == i].groupby("band", observed=True)} for i in k.cat.categories[[0, 1, 3, 5, 7, 9]]}
json.dump(R, open(f"{a.out}/score_by_latitude.json", "w"), indent=1)
for z, r in R["by_size"].items(): print(z, r)
print(R["logit_offset_at_fixed_depth"]); [print(i, v) for i, v in R["score_at_fixed_q"].items()]
