"""Interior counts with flagged secondary craters left out of the counts.

  python scripts/secondaries/recount_without_secondaries.py --work work --graph outputs \
      --flags outputs/secondaries/secondary_flags.csv.gz --rundir work/secondaries/noflag

Same method and hosts as scripts/interior_counts.py. Flagged craters are not counted but
still remove the area they excavated. The run directory gets the new interior_counts and
interior_members plus links to the published graph tables, so age_pair_test.py,
make_age_figures.py and make_score_age_figure.py run on it unchanged with --out RUNDIR.
--flags none reproduces the published counts (a check on the pipeline).
"""
import argparse, os, sys, time
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", ".."))
from mcgraph.ages import interior_counts

ap = argparse.ArgumentParser()
ap.add_argument("--work", required=True); ap.add_argument("--graph", required=True)
ap.add_argument("--flags", required=True); ap.add_argument("--rundir", required=True)
ap.add_argument("--column", default="secondary")
a = ap.parse_args()
os.makedirs(a.rundir, exist_ok=True)
for f in ("edges.csv", "nodes.csv.gz", "pairs_evidence.parquet"):
    dst = os.path.join(a.rundir, f)
    if not os.path.lexists(dst):
        os.symlink(os.path.abspath(os.path.join(a.graph, f)), dst)
cat = pd.read_parquet(os.path.join(a.work, "catalog.parquet"))
pairs = pd.read_parquet(os.path.join(a.graph, "pairs_evidence.parquet"),
                        columns=["big", "small", "near_concentric", "possible_ring"])
e = pd.read_csv(os.path.join(a.graph, "edges.csv")); e = e[e.kept]
sec = None
if a.flags != "none":
    sec = np.zeros(len(cat), bool)
    f = pd.read_csv(a.flags)
    sec[f.node[f[a.column].astype(bool)]] = True
hosts = np.where((cat.D_km >= 10) & (cat.D_km <= 600))[0]
t0 = time.time(); mem = []
r = interior_counts(cat, pairs, e, hosts, dmins=(1.0, 1.25, 1.5, 2.0, 3.0, 4.0, 5.0), members=mem, uncounted=sec)
r.insert(0, "CRATER_ID", cat.CRATER_ID.to_numpy()[r.index])
r.to_parquet(os.path.join(a.rundir, "interior_counts.parquet"))
pd.DataFrame(mem, columns=["host", "crater", "D_km"]).to_parquet(os.path.join(a.rundir, "interior_members.parquet"))
print(len(r), "hosts,", 0 if sec is None else int(sec.sum()), "craters not counted,", round(time.time() - t0), "s")
