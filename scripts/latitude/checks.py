"""Three checks by |latitude| band: masked crosscut pairs, MESA error against HiRISE, graph votes; and late depth loss.

  python scripts/latitude/checks.py --graph outputs --mesa outputs/mesa --fits outputs/latitude --out outputs/latitude
"""
import argparse, glob, json, os
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu
ap = argparse.ArgumentParser(); [ap.add_argument(k, required=True) for k in ("--graph", "--mesa", "--fits", "--out")]; a = ap.parse_args()
n = pd.read_csv(f"{a.graph}/nodes.csv.gz", low_memory=False); al = n.lat.abs().to_numpy(); D = n.D_km.to_numpy(); N = (n.unit_period == "N").to_numpy(); B = [(0, 30), (30, 50), (50, 90), (0, 90)]; rng = np.random.default_rng(0); R = {}
p = pd.read_parquet(f"{a.mesa}/depth_method_pairs.parquet"); env = {"mola": (.28, .51), "mesa": (.354, .518)}; R["crosscut_masked"] = {}
for s, (A, b) in env.items():
    for st in ("p5", "p50"):
        big, sm = p[f"{s}_big_masked_{st}"] / np.minimum(.2 * D[p.big], A * D[p.big] ** b), p[f"{s}_small_masked_{st}"] / np.minimum(.2 * D[p.small], A * D[p.small] ** b)
        hit = np.where(p.younger == p.small, sm > big, big > sm); ok = (D[p.big] >= 10) & (D[p.small] >= 10) & N[p.big] & N[p.small]
        for c in [c for c in p.columns if "_masked_" in c or "_plain_" in c]: ok &= (p[c] > 0).to_numpy() if c.endswith("p5") else np.isfinite(p[c]).to_numpy()
        for lo, hi in B:
            for nm, k in (("all", ok), ("arc_only", ok & (p.method == "arc").to_numpy())):
                h = hit[k & (al[p.big] >= lo) & (al[p.big] < hi)]; R["crosscut_masked"][f"{s} {st} {nm} {lo}-{hi}"] = [len(h), round(float(h.mean()), 3), np.quantile([rng.choice(h, len(h)).mean() for _ in range(1000)], [.025, .975]).round(3).tolist()]
h = pd.read_csv(f"{a.mesa}/hirise_depths.csv"); h = h[h.h_ok & (h.h_cover > .9) & (h.h_depth > 0) & (h.m_depth > 0)]; s = h[(h.D_km >= 1) & (h.D_km < 1.5)]; u, v = s[s.lat.abs() < 30], s[(s.lat.abs() >= 30) & (s.lat.abs() < 50)]; R["small_1_1.5km"] = {}
for nm, f in (("mesa_over_hirise", lambda x: x.m_depth / x.h_depth), ("hirise_dD", lambda x: x.h_depth / x.D_km / 1e3), ("mesa_dD", lambda x: x.m_depth / x.D_km / 1e3)):
    x, y = f(u).to_numpy(), f(v).to_numpy(); bs = [np.median(rng.choice(y, len(y))) / np.median(rng.choice(x, len(x))) for _ in range(4000)]
    R["small_1_1.5km"][nm] = {"0-30": round(float(np.median(x)), 3), "30-50": round(float(np.median(y)), 3), "ratio": round(float(np.median(y) / np.median(x)), 2), "ci95": np.quantile(bs, [.025, .975]).round(2).tolist(), "p": round(float(mannwhitneyu(x, y).pvalue), 3), "n": [len(x), len(y)]}
ev = pd.read_parquet(f"{a.graph}/pairs_evidence.parquet"); ev = ev[ev.kind == "overlap"]; tv, av = [c for c in ev.columns if c.startswith("topo") and "vote" in c][0], [c for c in ev.columns if c.startswith("arc") and "vote" in c][0]; R["graph_votes"] = {}
for lo, hi in B:
    x = ev[(al[ev.big] >= lo) & (al[ev.big] < hi)]; t, r = x[tv].fillna(0), x[av].fillna(0); both = (t != 0) & (r != 0)
    R["graph_votes"][f"{lo}-{hi}"] = {"pairs": len(x), "topo_votes": round(float((t != 0).mean()), 3), "arc_votes": round(float((r != 0).mean()), 3), "both": int(both.sum()), "agree": round(float((t == r)[both].mean()), 3), "arc_smaller_younger": round(float((r[r != 0] > 0).mean()), 3)}
R["late_loss_nm_per_yr"] = {}
for f in sorted(glob.glob(f"{a.fits}/sim_score_fit_*.json")):
    d = json.load(open(f)); t = os.path.basename(f)[14:-5]; A, b = env["mesa" if "mesa" in t else "mola"]; k, e = d["best"]["kappa_late"], d["best"]["eps_infill"]; o = {"kappa_late": k, "kappa_early": d["best"]["kappa_early"], "infill": e, "model_crosscut": round(d["fit"]["xcut_frac"], 3), "kappa_late_without_scores": d["best_without_scores"]["kappa_late"]}
    for Dk in (10., 100.): d0 = .85 * min(.2 * Dk, A * Dk ** b) * 1e3; o[f"D{Dk:g}"] = round((d0 - d0 / (1 + 32 * k * 3700 / (Dk * 1e3) ** 2) + e * 3700) / 3700 * 1e3, 1)
    R["late_loss_nm_per_yr"][t] = o
json.dump(R, open(f"{a.out}/checks.json", "w"), indent=1)
for k, v in R.items(): print(k); [print("   ", i, j) for i, j in v.items()]
