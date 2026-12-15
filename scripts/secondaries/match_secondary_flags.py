"""Attach the Robbins and Hynek (2014) secondary flag to the 2020 catalog used by the graph.

  python scripts/secondaries/match_secondary_flags.py --v2 CombinedCatalog20140830v2.txt \
      --work work --out outputs/secondaries

IDs are joined on (field 1, field 2, int(field 3)) because the releases pad the last
field differently. An ID match is accepted only if the two entries are the same crater:
diameters within 25% and centers within 0.25 D or 4 km, whichever is larger (poleward of
about 60 deg the two releases differ by a systematic 2-3 km at equal diameter). The rest are matched by position: nearest
Version 2 crater within 0.25 D and 25% in diameter that no accepted ID match has used.
Writes secondary_flags.csv.gz (node, CRATER_ID, secondary, match) and match_summary.json.
"""
import argparse, json, os
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

R = 3389.5
ap = argparse.ArgumentParser()
ap.add_argument("--v2", required=True); ap.add_argument("--work", required=True); ap.add_argument("--out", required=True)
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)

v = pd.read_csv(a.v2, sep="\t", lineterminator="\r", encoding="latin-1", low_memory=False,
                usecols=["CRATER_ID", "LATITUDE_CIRCLE_IMAGE", "LONGITUDE_CIRCLE_IMAGE", "DIAM_CIRCLE_IMAGE", "SECONDARY"])
v.columns = ["id", "lat", "lon", "D", "sec"]
v = v[v.id.notna()].reset_index(drop=True)
v["sec"] = v.sec.eq("Y")
c = pd.read_parquet(os.path.join(a.work, "catalog.parquet"), columns=["CRATER_ID", "lat", "lon", "D_km"])


def key(s):
    p = s.astype(str).str.strip().str.split("-", expand=True)
    return p[0] + "-" + p[1] + "-" + p[2].astype(int).astype(str)


def xyz(la, lo):
    la, lo = np.radians(la), np.radians(lo)
    return np.c_[np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)]


X, V = xyz(c.lat, c.lon), xyz(v.lat, v.lon)
vi = pd.Series(np.arange(len(v)), index=key(v.id))
j = vi.reindex(key(c.CRATER_ID)).to_numpy()
has = ~np.isnan(j); ji = np.where(has, j, 0).astype(int)


def same(ci, vj, slack_km=0.0):
    D = c.D_km.to_numpy()[ci]
    off = np.linalg.norm(X[ci] - V[vj], axis=1) * R
    return (off <= np.maximum(0.25 * D, slack_km)) & (np.abs(v.D.to_numpy()[vj] / D - 1) <= 0.25)


ok = has & same(np.arange(len(c)), ji, slack_km=4.0)
match = np.where(ok, "id", "none").astype(object)
m = np.where(ok, ji, -1)
used = np.zeros(len(v), bool); used[ji[ok]] = True
free = np.flatnonzero(~used)
todo = np.flatnonzero(~ok)
d, k = cKDTree(V[free]).query(X[todo], k=5)
for t, kk in zip(todo, k):
    for q in kk:
        if q < len(free) and not used[free[q]] and same(np.array([t]), np.array([free[q]]))[0]:
            m[t] = free[q]; used[free[q]] = True; match[t] = "position"
            break
sec = np.where(m >= 0, v.sec.to_numpy()[np.maximum(m, 0)], False)
out = pd.DataFrame({"node": c.index, "CRATER_ID": c.CRATER_ID, "secondary": sec, "match": match})
out.to_csv(os.path.join(a.out, "secondary_flags.csv.gz"), index=False)
B = pd.cut(c.D_km, [1, 2, 3, 5, 10, 1e4], right=False, labels=["1-2", "2-3", "3-5", "5-10", ">=10"])
J = {"v2_craters": len(v), "v2_flagged": int(v.sec.sum()), "catalog_craters": len(c),
     "id_found": int(has.sum()), "id_flagged_unchecked": int((v.sec.to_numpy()[ji] & has).sum()),
     "id_found_but_different_crater": int((has & ~ok).sum()),
     "match": pd.Series(match).value_counts().to_dict(), "flagged": int(sec.sum()),
     "flags_changed_by_position_check": int((sec != (v.sec.to_numpy()[ji] & has)).sum()),
     "unmatched_by_size": pd.Series(match == "none").groupby(B.to_numpy()).sum().to_dict(),
     "flagged_fraction_by_size": pd.Series(sec).groupby(B.to_numpy()).mean().round(4).to_dict(),
     "v2_unused": int((~used).sum()), "v2_unused_flagged": int((v.sec.to_numpy() & ~used).sum())}
json.dump(J, open(os.path.join(a.out, "match_summary.json"), "w"), indent=1, default=int)
print(json.dumps(J, indent=1, default=int))
