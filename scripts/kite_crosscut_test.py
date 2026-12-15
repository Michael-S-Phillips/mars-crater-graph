"""Repeat the crosscutting-crater depth test of Kite (2015) on the superposition graph.

  python scripts/kite_crosscut_test.py --out outputs

Kite (2015, Workshop on Issues in Crater Studies, abstract 9010) compared depths of
crosscutting and crosscut craters >8 km in Sinus Sabaeus (MC-20). Here the rim-overlap
edges of the graph play the role of his crosscuts. Reports (1) the fraction of overlap
edges whose younger crater has the larger relative depth, and (2) mean d/D of craters
that only crosscut versus craters that are only crosscut, for heavily modified (d/D <
0.05) craters on Noachian units. Caveat: the topography test that orients some edges
uses rim prominence, which correlates with depth, so the test is not fully independent.
"""
import argparse, os
import numpy as np
import pandas as pd

ap = argparse.ArgumentParser(); ap.add_argument("--out", required=True); a = ap.parse_args()
n = pd.read_csv(os.path.join(a.out, "nodes.csv.gz"), low_memory=False)
e = pd.read_csv(os.path.join(a.out, "edges.csv")); e = e[e.kept]
d = pd.read_parquet(os.path.join(a.out, "crater_depths_matched.parquet"))
N = len(n); dep = np.full(N, np.nan); dep[d.node.to_numpy()] = d.depth_km.to_numpy()
D = n.D_km.to_numpy(); per = n.unit_period.to_numpy()
lat = n.lat.to_numpy(); lon = n.lon.to_numpy() % 360
q = dep / np.minimum(0.2 * D, 0.28 * D ** 0.51)
dD = dep / D
ov = e[e.method.isin(["arc", "topo+arc"])]
o, y, meth = ov.older.to_numpy(), ov.younger.to_numpy(), ov.method.to_numpy()
rng = np.random.default_rng(0)


def frac(m):
    hit = (q[y] > q[o])[m]
    bs = [rng.choice(hit, len(hit)).mean() for _ in range(1000)]
    return f"{hit.sum()}/{m.sum()} = {hit.mean():.2f} (95% {np.quantile(bs, .025):.2f}-{np.quantile(bs, .975):.2f})"


mc20 = (lat <= 0) & (lat >= -30) & (lon < 45)
for dmin in (8, 10):
    base = (D[o] >= dmin) & (D[y] >= dmin) & ~np.isnan(dep[o]) & ~np.isnan(dep[y])
    nn = base & (per[o] == "N") & (per[y] == "N")
    he = nn & (dD[o] < 0.05) & (dD[y] < 0.05)
    print(f"--- both craters >= {dmin} km: younger crater has the larger relative depth")
    print("  all units:", frac(base))
    print("  Noachian units:", frac(nn))
    print("  Noachian, both d/D < 0.05:", frac(he))
    print("  MC-20 only, both d/D < 0.05:", frac(he & mc20[o] & mc20[y]))
    for mt in ("arc", "topo+arc"):
        print(f"  Noachian, method {mt}:", frac(nn & (meth == mt)))
    sel = (D >= dmin) & (per == "N") & ~np.isnan(dep) & (dD < 0.05)
    m = sel[o] & sel[y]
    cuts = np.zeros(N, bool); cut = np.zeros(N, bool)
    cuts[y[m]] = True; cut[o[m]] = True
    A, B = dD[cuts & ~cut], dD[cut & ~cuts]
    bs = [rng.choice(A, len(A)).mean() / rng.choice(B, len(B)).mean() for _ in range(2000)]
    print(f"  crosscutting only (n={len(A)}): d/D {A.mean():.4f}; crosscut only (n={len(B)}): {B.mean():.4f}; "
          f"crosscutting deeper by {100 * (A.mean() / B.mean() - 1):.0f}% "
          f"(95% {100 * (np.quantile(bs, .025) - 1):.0f}-{100 * (np.quantile(bs, .975) - 1):.0f}%)")
