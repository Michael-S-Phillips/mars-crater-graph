"""Crosscut contrast and sample sizes for craters within 30 degrees of the equator on Noachian units.

  python scripts/latitude/equatorial_crosscut.py --graph outputs --mesa outputs/mesa \
      --scores work/crater_state_1_100km_1027.csv.gz --out outputs/equatorial

Both craters of a pair lie within 30 degrees. Same definitions as Section 6 of the degradation paper:
pairs >= 10 km, ordered by rim arc or by rim arc and topography, relative depth = depth / d0.
"""
import argparse, json, os
import numpy as np, pandas as pd
ap = argparse.ArgumentParser(); [ap.add_argument(k, required=True) for k in ("--graph", "--mesa", "--scores", "--out")]; a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
n = pd.read_csv(f"{a.graph}/nodes.csv.gz", low_memory=False); D = n.D_km.to_numpy(); E = (n.lat.abs() < 30).to_numpy(); N = (n.unit_period == "N").to_numpy(); EN = E & N; rng = np.random.default_rng(0); R = {}
env = {"mola": lambda D: np.minimum(.2 * D, .28 * D ** .51), "mesa": lambda D: np.minimum(.2 * D, .354 * D ** .518)}
def st(h):
    h = np.asarray(h); return {"n": len(h), "frac": round(float(h.mean()), 3), "ci95": np.quantile([rng.choice(h, len(h)).mean() for _ in range(2000)], [.025, .975]).round(3).tolist()}
# masked depths of both craters, and the catalog depths of the same pairs
p = pd.read_parquet(f"{a.mesa}/depth_method_pairs.parquet"); ok = (D[p.big] >= 10) & (D[p.small] >= 10) & EN[p.big] & EN[p.small]
t = pd.read_parquet(f"{a.graph}/crater_depths_matched.parquet"); d = np.full(len(n), np.nan); d[t.node] = t.depth_km; d[d <= 0] = np.nan; q = d / env["mola"](D)
for c in [c for c in p.columns if c.endswith("_p50")]: ok &= np.isfinite(p[c]).to_numpy()
fin = np.isfinite(q[p.big]) & np.isfinite(q[p.small]); hit = {"robbins": q[p.younger] > q[p.older]}
for s in env:
    b, m = p[f"{s}_big_masked_p50"].to_numpy() / env[s](D[p.big]), p[f"{s}_small_masked_p50"].to_numpy() / env[s](D[p.small]); hit[s] = np.where(p.younger == p.small, m > b, b > m)
arc = (p.method == "arc").to_numpy(); sy = (p.younger == p.small).to_numpy()
R["all_depths_present"] = {s: {"all": st(h[ok & fin]), "arc_only": st(h[ok & fin & arc]), "smaller_younger": st(h[ok & fin & sy]), "larger_younger": st(h[ok & fin & ~sy])} for s, h in hit.items()}
R["masked_only"] = {s: {"all": st(hit[s][ok]), "arc_only": st(hit[s][ok & arc]), "smaller_younger": st(hit[s][ok & sy]), "larger_younger": st(hit[s][ok & ~sy])} for s in env}
# every oriented pair with catalog depths, the shallow pairs of Kite (2015), and the share of pairs the graph orients
e = pd.read_csv(f"{a.graph}/edges.csv"); e = e[e.kept & e.method.isin(["arc", "topo+arc"])]; o, y = e.older.to_numpy(), e.younger.to_numpy()
m = EN[o] & EN[y] & (D[o] >= 10) & (D[y] >= 10) & np.isfinite(q[o]) & np.isfinite(q[y]); h = q[y] > q[o]; s = D[y] < D[o]; R["catalog_pairs"] = {"all": st(h[m]), "smaller_younger": st(h[m & s]), "larger_younger": st(h[m & ~s])}
w = m & (d[o] / D[o] < .05) & (d[y] / D[y] < .05); R["catalog_pairs"]["both_dD_below_0.05"] = st(h[w])
ev = pd.read_parquet(f"{a.graph}/pairs_evidence.parquet"); ev = ev[(ev.kind == "overlap").to_numpy() & EN[ev.big] & EN[ev.small] & (D[ev.big] >= 10) & (D[ev.small] >= 10)]
R["oriented_share"] = {"pairs": len(ev), "share": round(float(ev.method.isin(["arc", "topo+arc"]).mean()), 3)}
sc = pd.read_csv(a.scores, low_memory=False); R["score_columns"] = list(sc.columns); key = [c for c in sc.columns if c.upper() == "CRATER_ID"][0]
sc = n[["CRATER_ID", "D_km"]].assign(EN=EN).merge(sc[[key]].rename(columns={key: "CRATER_ID"}), on="CRATER_ID"); R["scored_1_5km"] = int((sc.EN & (sc.D_km >= 1) & (sc.D_km < 5)).sum())
R["catalog_craters"] = {f"{u}-{v}": int((EN & (D >= u) & (D < v)).sum()) for u, v in ((1, 2), (2, 3), (3, 5), (5, 363), (16, 363))}
R["class4_8_100km"] = {s: int((E & (n.DEG_RIM == 4).to_numpy() & (D >= 8) & (D < 100) & np.isfinite(x)).sum()) for s, x in (("mola", d),)}
json.dump(R, open(f"{a.out}/crosscut.json", "w"), indent=1); R.pop("score_columns"); print(json.dumps(R, indent=1))
