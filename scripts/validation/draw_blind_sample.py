"""Draw a global, stratified sample of graph edges for a blind visual check by a person.

  python scripts/validation/draw_blind_sample.py --out outputs --old validation/ctx_blind_key.csv --dest work/blind

Edges of the default graph are stratified by method, direction, and size of the smaller crater, and
spread over 12 regions (six longitude sectors, two hemispheres) within 65 degrees of the equator.
Pairs judged in the first check are left out. Candidates are drawn in random order with spares,
because some will be dropped for gaps in the CTX mosaic (fetch_ctx_chips.py).
"""
import argparse, json, os
import numpy as np, pandas as pd
ap = argparse.ArgumentParser(); ap.add_argument("--out", required=True); ap.add_argument("--old"); ap.add_argument("--dest", required=True); ap.add_argument("--seed", type=int, default=20261216)
a = ap.parse_args(); rng = np.random.default_rng(a.seed)
n = pd.read_csv(f"{a.out}/nodes.csv.gz", low_memory=False); e = pd.read_csv(f"{a.out}/edges.csv"); e = e[e.kept].copy()
old = set(pd.read_csv(a.old).pair_id) if a.old else set(); e = e[~e.pair_id.isin(old)]
D, lat, lon = n.D_km.to_numpy(), n.lat.to_numpy(), n.lon.to_numpy() % 360
e["big"] = np.where(D[e.older] >= D[e.younger], e.older, e.younger); e["small"] = np.where(D[e.older] >= D[e.younger], e.younger, e.older)
e["dir"] = np.where(e.younger == e.small, "+", "-"); Ds = D[e.small]
STRATA = {("arc", "+", 1, 2): 14, ("arc", "+", 2, 3): 12, ("arc", "+", 3, 5): 12, ("arc", "+", 5, 10): 12, ("arc", "+", 10, 999): 12,
          ("arc", "-", 1, 3): 12, ("arc", "-", 3, 10): 10, ("arc", "-", 10, 999): 10, ("topo+arc", "+", 3, 999): 14, ("topo+arc", "-", 3, 999): 10, ("containment", "+", 1, 999): 14}
e["region"] = (lon[e.small] // 60).astype(int) * 2 + (lat[e.small] > 0); ok = (np.abs(lat[e.small]) < 65) & (D[e.big] < 200)
rows = []
for (m, d, lo, hi), k in STRATA.items():
    f = e[(e.method == m) & (e.dir == d) & (Ds >= lo) & (Ds < hi)]; g = f[ok[f.index.map({i: j for j, i in enumerate(e.index)})]]
    if m == "containment": g = g[D[g.small] >= .1 * D[g.big]]  # otherwise the inner crater is too small to see beside the outer rim
    g = g.sample(frac=1, random_state=int(rng.integers(1e9)))
    g["rank"] = g.groupby("region").cumcount(); g["jit"] = rng.random(len(g)); g = g.sort_values(["rank", "jit"]).head(3 * k)  # one per region, then a second...
    g["stratum"] = f"{m}{d}_{lo}-{hi}"; g["want"] = k; g["population"] = len(f); g["order"] = np.arange(len(g)); rows.append(g)
s = pd.concat(rows); R = np.pi / 180 * 3389.5; wins = []
for r in s.itertuples():
    c = r.big; dx = ((lon[r.small] - lon[c] + 180) % 360 - 180) * np.cos(np.radians(lat[c])) * R; dy = (lat[r.small] - lat[c]) * R
    if r.method == "containment": x0 = x1 = y0 = y1 = 0; rb, rs = D[c] / 2, D[r.small] / 2; x0, x1, y0, y1 = -rb, rb, -rb, rb
    else:
        rb, rs = D[c] / 2, D[r.small] / 2; x0, x1, y0, y1 = min(-rb, dx - rs), max(rb, dx + rs), min(-rb, dy - rs), max(rb, dy + rs)
    hw = max(1.2 * max(x1 - x0, y1 - y0) / 2, 1.2); cx, cy = (x0 + x1) / 2, (y0 + y1) / 2
    wins.append({"pair_id": int(r.pair_id), "clat": float(lat[c] + cy / R), "clon": float((lon[c] + cx / R / np.cos(np.radians(lat[c]))) % 360), "hw_km": float(hw)})
os.makedirs(a.dest, exist_ok=True); json.dump(wins, open(f"{a.dest}/windows.json", "w"))
s.drop(columns=["rank", "jit"]).to_parquet(f"{a.dest}/candidates.parquet"); print(s.groupby("stratum").agg(want=("want", "first"), candidates=("pair_id", "size"), population=("population", "first"), regions=("region", "nunique")))
