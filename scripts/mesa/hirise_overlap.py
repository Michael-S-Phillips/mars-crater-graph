"""List catalog craters inside the footprints of released HiRISE DTMs.

  python scripts/mesa/hirise_overlap.py --index work/hirise/DTMCUMINDEX.TAB --work work \
      --out work/hirise/crater_dtm_overlap.csv

The index is the cumulative DTM index of the public HiRISE PDS archive
(https://www.uahirise.org/PDS/INDEX/DTMCUMINDEX.TAB). Footprints are the four corner
coordinates; rim_in is the fraction of the catalog rim inside the footprint (> 0.6 kept).
"""
import argparse, os
import numpy as np
import pandas as pd
from matplotlib.path import Path

ap = argparse.ArgumentParser()
ap.add_argument("--index", required=True); ap.add_argument("--work", required=True); ap.add_argument("--out", required=True)
a = ap.parse_args()
COLS = ("vol file host inst pid ver targ rat left right src dtype lines samp naz latmin latmax lonmin lonmax mscale mres "
        "proj plat plon loff soff c1la c1lo c2la c2lo c3la c3lo c4la c4lo").split()
KM = 59.274  # km per degree of latitude
t = pd.read_csv(a.index, names=COLS, skipinitialspace=True)
for c in COLS:
    if t[c].dtype.kind not in "fiu":
        t[c] = t[c].astype(str).str.strip()
d = t[t["dtype"] == "DTM"]
c = pd.read_parquet(os.path.join(a.work, "catalog.parquet"), columns=["CRATER_ID", "lat", "lon", "D_km", "DEG_RIM"])
la, lo, D = c.lat.to_numpy(), c.lon.to_numpy(), c.D_km.to_numpy()
th = np.linspace(0, 2 * np.pi, 72, endpoint=False)
rows = []
for r in d.itertuples():
    if r.lonmax - r.lonmin > 180:   # footprint across the 0/360 seam: skipped
        continue
    k, lc = np.cos(np.radians((r.latmin + r.latmax) / 2)), (r.lonmin + r.lonmax) / 2
    P = (np.array([[r.c1lo, r.c1la], [r.c2lo, r.c2la], [r.c3lo, r.c3la], [r.c4lo, r.c4la]]) - [lc, 0]) * [k * KM, KM]
    foot = Path(np.vstack([P, P[:1]]), closed=True)
    for i in np.flatnonzero((la > r.latmin) & (la < r.latmax) & (lo > r.lonmin) & (lo < r.lonmax)):
        xy = np.c_[(lo[i] - lc) * k * KM + D[i] / 2 * np.cos(th), la[i] * KM + D[i] / 2 * np.sin(th)]
        f = foot.contains_points(xy).mean()
        if f > 0.6:
            rows.append((c.index[i], c.CRATER_ID.iloc[i], la[i], lo[i], D[i], c.DEG_RIM.iloc[i], f, r.pid, r.file, r.lines, r.samp, r.mscale, r.proj))
o = pd.DataFrame(rows, columns="node CRATER_ID lat lon D_km DEG_RIM rim_in pid file lines samp mscale proj".split())
o.to_csv(a.out, index=False)
print(len(d), "DTMs;", len(o), "crater-DTM pairs,", o.node.nunique(), "craters,", o.pid.nunique(), "DTMs with craters")
