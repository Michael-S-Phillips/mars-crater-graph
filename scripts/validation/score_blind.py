"""Score the blind check against the graph.

  python scripts/validation/score_blind.py --answers answers.csv --key work/blind/KEY_do_not_open.csv [--out FILE]

answers.csv is what the page copies (item, choice, conf, bad, note), or a JSON list of the saved documents.
"Can't tell" and items marked as mismatched circles are left out and counted. Accuracy is given per stratum
(Wilson 95% intervals) and for the whole default graph, weighting each stratum by the edges it stands for;
that interval is a Monte Carlo over Jeffreys posteriors. Repeats test whether the rater repeats a call.
"""
import argparse, json
import numpy as np, pandas as pd
ap = argparse.ArgumentParser(); ap.add_argument("--answers", required=True); ap.add_argument("--key", required=True); ap.add_argument("--out"); a = ap.parse_args()
r = pd.DataFrame(json.load(open(a.answers))) if a.answers.endswith(".json") else pd.read_csv(a.answers)
for c in ("conf", "bad", "note"):
    if c not in r: r[c] = None
r["item"] = r["item"].astype(int); k = pd.read_csv(a.key).rename(columns={"id": "item"}); m = k.merge(r, on="item", how="left")
m["bad"] = m.bad.map(lambda v: str(v).lower() in ("1", "1.0", "true")); m["used"] = m.choice.isin(["A", "B"]) & ~m.bad; m["ok"] = m.choice == m.graph_younger
def wilson(x, n, z=1.96):
    if not n: return [None, None]
    p = x / n; c = (p + z * z / 2 / n) / (1 + z * z / n); h = z * np.sqrt(p * (1 - p) / n + z * z / 4 / n / n) / (1 + z * z / n); return [round(float(c - h), 3), round(float(c + h), 3)]
def rate(d): n = len(d); x = int(d.ok.sum()); return {"correct": x, "judged": n, "rate": round(x / n, 3) if n else None, "ci95": wilson(x, n)}
f = m[m["repeat"] == 0]; u = f[f.used]; rng = np.random.default_rng(0); res = {"shown": len(f), "answered": int(f.choice.notna().sum()), "cannot_tell": int((f.choice == "?").sum()), "circles_wrong": int(f.bad.sum()), "judged": rate(u), "sure": rate(u[u.conf == "high"]), "leaning": rate(u[u.conf == "low"])}
res["by_stratum"] = {s: {**rate(g[g.used]), "edges_represented": int(g.population.iloc[0])} for s, g in f.groupby("stratum")}
res["by_method"] = {s: rate(g) for s, g in u.groupby("method")}; res["by_region"] = {str(s): rate(g) for s, g in u.groupby("region")}
w = {s: v for s, v in res["by_stratum"].items() if v["judged"]}; W = np.array([v["edges_represented"] for v in w.values()], float)
def graph_rate(keys):
    v = [w[s] for s in keys if s in w]
    if not v: return None
    e = np.array([x["edges_represented"] for x in v], float); e /= e.sum(); d = np.array([rng.beta(x["correct"] + .5, x["judged"] - x["correct"] + .5, 20000) for x in v])
    return {"rate": round(float(sum(e[i] * x["correct"] / x["judged"] for i, x in enumerate(v))), 3), "ci95": [round(float(q), 3) for q in np.percentile(e @ d, [2.5, 97.5])]}
res["graph_weighted"] = graph_rate(list(w)); res["rim_overlap_weighted"] = graph_rate([s for s in w if not s.startswith("containment")])
rep = m.groupby("pair_id").filter(lambda g: len(g) == 2 and g.choice.isin(["A", "B"]).all()); same = [(g.ok.iloc[0] == g.ok.iloc[1]) for _, g in rep.groupby("pair_id")]; res["repeats"] = {"pairs": len(same), "same_call": int(sum(same))}
res["mismatches"] = [{"item": int(x.item_), "pair_id": str(x.pair_id), "stratum": x.stratum, "D_small": round(x.D_small, 1), "conf": x.conf, "note": x.note if isinstance(x.note, str) else ""} for x in u[~u.ok].rename(columns={"item": "item_"}).itertuples()]
s = json.dumps(res, indent=1); print(s)
if a.out: open(a.out, "w").write(s)
