"""Add the Lagain et al. (2021) secondary class (TYPE 4) to secondary_flags.csv.gz.

  python scripts/secondaries/match_lagain_flags.py --geojson lagain_db.json --work work --out outputs/secondaries

Their entries carry over positions and IDs from the Robbins database, so they are matched
to the 2020 catalog by position (centers within 0.25 D or 4 km, diameters within 25%),
nearest first. Adds columns lagain_matched, lagain_secondary and either_flag, and writes
flag_comparison.json.
"""
import argparse, json, os
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

ap = argparse.ArgumentParser()
ap.add_argument("--geojson", required=True); ap.add_argument("--work", required=True); ap.add_argument("--out", required=True)
a = ap.parse_args()
g = pd.DataFrame([f["properties"] for f in json.load(open(a.geojson, encoding="utf-8", errors="replace"))["features"]])
g["D"] = 2 * g.RADIUS / 1000
c = pd.read_parquet(os.path.join(a.work, "catalog.parquet"), columns=["lat", "lon", "D_km"])


def xyz(la, lo):
    la, lo = np.radians(np.asarray(la, float)), np.radians(np.asarray(lo, float))
    return np.c_[np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)]


X, G = xyz(c.lat, c.lon), xyz(g.Y, g.X)
D = c.D_km.to_numpy()
d, k = cKDTree(G).query(X, k=8)
good = (d * 3389.5 <= np.maximum(0.25 * D, 4.0)[:, None]) & (np.abs(g.D.to_numpy()[k] / D[:, None] - 1) <= 0.25)
# cost favors the same size as well as the same place, since 4 km covers several small craters
cost = np.where(good, d * 3389.5 / D[:, None] + 10 * np.abs(g.D.to_numpy()[k] / D[:, None] - 1), np.inf)
ci, kk = np.where(good); order = np.argsort(cost[ci, kk])
m = np.full(len(c), -1); used = np.zeros(len(g), bool)
for i, q in zip(ci[order], k[ci, kk][order]):
    if m[i] < 0 and not used[q]:
        m[i] = q; used[q] = True
f = pd.read_csv(os.path.join(a.out, "secondary_flags.csv.gz"))
t = g.TYPE.to_numpy()[np.maximum(m, 0)]
f["lagain_matched"] = m >= 0
f["lagain_secondary"] = (m >= 0) & (t == 4)
f["either_flag"] = f.secondary | f.lagain_secondary
f.to_csv(os.path.join(a.out, "secondary_flags.csv.gz"), index=False)
B = pd.cut(c.D_km, [1, 2, 3, 5, 10, 1e4], right=False, labels=["1-2", "2-3", "3-5", "5-10", ">=10"]).to_numpy()
J = {"database_entries": len(g), "type_counts": g.TYPE.value_counts().to_dict(), "matched": int((m >= 0).sum()),
     "lagain_flagged_matched": int(f.lagain_secondary.sum()),
     "both": int((f.secondary & f.lagain_secondary).sum()),
     "robbins_only": int((f.secondary & ~f.lagain_secondary).sum()),
     "lagain_only": int((~f.secondary & f.lagain_secondary).sum()),
     "lagain_fraction_by_size": f.groupby(B).lagain_secondary.mean().round(4).to_dict(),
     "robbins_fraction_by_size": f.groupby(B).secondary.mean().round(4).to_dict(),
     "either_fraction_by_size": f.groupby(B).either_flag.mean().round(4).to_dict()}
json.dump(J, open(os.path.join(a.out, "flag_comparison.json"), "w"), indent=1, default=int)
print(json.dumps(J, indent=1, default=int))
