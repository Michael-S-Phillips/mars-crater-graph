"""Does crater d/D depend on latitude, and is the trend the same at every size?

  python scripts/latitude/depth_by_latitude.py --graph outputs --mesa outputs/mesa --out outputs/latitude

Median d/D in |latitude| bands for MOLA (Robbins and Hynek, 2012) and MESA depths, for all craters,
Noachian units, and rim class 3-4. Ratios to the 0-30 band carry 95% bootstrap intervals. MESA depth
error by latitude comes from craters that also have HiRISE depths.
"""
import argparse, json, os
import numpy as np, pandas as pd
ap = argparse.ArgumentParser(); ap.add_argument("--graph", required=True); ap.add_argument("--mesa", required=True); ap.add_argument("--out", required=True); a = ap.parse_args()
n = pd.read_csv(f"{a.graph}/nodes.csv.gz", low_memory=False, usecols=["node", "lat", "D_km", "DEG_RIM", "unit_period"]); rng = np.random.default_rng(0); R = {}
src = {"MOLA": pd.read_parquet(f"{a.graph}/crater_depths_matched.parquet")[["node", "depth_km"]], "MESA": pd.read_parquet(f"{a.mesa}/mesa_depths.parquet").query("cover > .9")[["node", "depth_km"]]}
BANDS = [(0, 30), (30, 50), (50, 90)]; SIZES = [(3, 5), (5, 10), (10, 20), (20, 50), (50, 100)]
def med(x, nb=1000): b = np.median(x[rng.integers(0, len(x), (nb, len(x)))], axis=1) if len(x) < 4000 else np.array([np.median(x[rng.integers(0, len(x), len(x))]) for _ in range(nb)]); return np.median(x), b
for s, d in src.items():
    m = n.merge(d, on="node").dropna(subset=["depth_km"]); m = m[m.depth_km > 0]; m["dd"] = m.depth_km / m.D_km; al = m.lat.abs(); R[s] = {}
    for g, k in {"all": np.ones(len(m), bool), "Noachian": m.unit_period == "N", "Noachian south": (m.unit_period == "N") & (m.lat < 0), "Noachian north": (m.unit_period == "N") & (m.lat > 0), "class 3-4": m.DEG_RIM >= 3, "class 4": m.DEG_RIM == 4}.items():
        for lo, hi in SIZES:
            row = {}; ref = None
            for b in BANDS:
                x = m.dd[k & (m.D_km >= lo) & (m.D_km < hi) & (al >= b[0]) & (al < b[1])].to_numpy()
                if len(x) < 30: row[f"{b[0]}-{b[1]}"] = {"n": len(x)}; continue
                v, bs = med(x); ref = (v, bs) if ref is None else ref
                row[f"{b[0]}-{b[1]}"] = {"n": len(x), "dD": round(float(v), 4), "ratio": round(float(v / ref[0]), 3), "ci95": [round(float(q), 3) for q in np.percentile(bs / ref[1], [2.5, 97.5])]}
            R[s].setdefault(g, {})[f"{lo}-{hi}"] = row
h = pd.read_csv(f"{a.mesa}/hirise_depths.csv"); h = h[h.h_ok & (h.h_cover > .9) & (h.h_depth > 0) & (h.m_depth > 0)]; h["r"] = h.m_depth / h.h_depth; h["dd"] = h.h_depth / h.D_km / 1000; H = {}
for lo, hi in ((1, 1.5), (1.5, 3), (3, 6)):
    for b in BANDS:
        x = h[(h.D_km >= lo) & (h.D_km < hi) & (h.lat.abs() >= b[0]) & (h.lat.abs() < b[1])]
        if len(x): H[f"{lo}-{hi} km, {b[0]}-{b[1]}"] = {"n": len(x), "mesa_over_hirise": round(float(x.r.median()), 3), "iqr": [round(float(q), 2) for q in x.r.quantile([.25, .75])], "hirise_dD": round(float(x.dd.median()), 3)}
R["MESA_over_HiRISE"] = H
json.dump(R, open(f"{a.out}/depth_by_latitude.json", "w"), indent=1)
for s in ("MOLA", "MESA"):
    for g in R[s]:
        print(s, g); [print("  ", z, " | ".join(f"{b}: {v.get('dD')} x{v.get('ratio')} {v.get('ci95')} n{v['n']}" for b, v in r.items())) for z, r in R[s][g].items()]
for k, v in H.items(): print(k, v)
