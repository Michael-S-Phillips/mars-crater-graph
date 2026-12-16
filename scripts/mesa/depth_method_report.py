"""Summarize depth_method_test.py and compare with Robbins and Hynek (2012) depths.

  python scripts/mesa/depth_method_report.py --work work --graph outputs --mesa outputs/mesa

1. overlap effect   automated / Robbins depth for older, younger, and isolated craters (both on MOLA)
2. synthetic        error of each measurement against the known depth, and how often the
                    younger crater is called relatively deeper when it is
3. references       Robbins, this method on MOLA, and MESA against HiRISE depths (3-5.5 km), and
                    against the degradation score and class (isolated and overlapping craters)
4. crosscut         the test with each depth source on the same pairs
Writes MESA/depth_method.json.
"""
import argparse, json, os
import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--work", required=True); ap.add_argument("--graph", required=True); ap.add_argument("--mesa", required=True)
ap.add_argument("--scores", default="work/crater_state_1_100km_1027.csv.gz")
a = ap.parse_args()
n = pd.read_csv(os.path.join(a.graph, "nodes.csv.gz"), low_memory=False); D = n.D_km.to_numpy(); cl = n.DEG_RIM.to_numpy()
rng = np.random.default_rng(1)


def col(t, c, key="node"):
    v = np.full(len(n), np.nan); v[t[key]] = t[c]
    return v


def med(v):
    v = np.asarray(v, float); v = v[np.isfinite(v)]
    if len(v) < 5:
        return None
    b = [np.median(rng.choice(v, len(v))) for _ in range(500)]
    return {"n": len(v), "median": round(float(np.median(v)), 3), "ci95": [round(float(q), 3) for q in np.percentile(b, [2.5, 97.5])]}


def share(m):
    m = np.asarray(m); k, N = int(m.sum()), len(m)
    b = rng.binomial(N, k / N, 2000) / N
    return {"n": N, "frac": round(k / N, 4), "ci95": [round(float(q), 3) for q in np.percentile(b, [2.5, 97.5])]}


env = lambda d, A: np.minimum(0.2 * d, A * d ** 0.518)
rob = col(pd.read_parquet(os.path.join(a.graph, "crater_depths_matched.parquet")), "depth_km")
M = pd.read_parquet(os.path.join(a.mesa, "mola_mesa_depths.parquet")); moc, mec = col(M, "mola_cat"), col(M, "mesa_cat")
P = pd.read_parquet(os.path.join(a.mesa, "depth_method_pairs.parquet")); Q = pd.read_parquet(os.path.join(a.mesa, "depth_method_synthetic.parquet"))
out = {}

# 1. overlap effect
o, y = P.older.to_numpy(), P.younger.to_numpy(); bigold = P.big.to_numpy() == o
A = pd.read_parquet(os.path.join(a.graph, "pairs_evidence.parquet"), columns=["big", "small", "kind"]); A = A[A.kind.isin(["overlap", "contain"])]
A = A[D[A.small] >= 0.1 * D[A.big]]; busy = np.zeros(len(n), bool); busy[A.big] = True; busy[A.small] = True
iso = ~busy & (D >= 5) & (D < 100) & (n.unit_period.to_numpy() == "N") & (rob > 0.05)


def val(dem, var, fl, who):
    b, s = P[f"{dem}_big_{var}_{fl}"].to_numpy() / 1000, P[f"{dem}_small_{var}_{fl}"].to_numpy() / 1000
    return np.where(bigold, b, s) if who == "older" else np.where(bigold, s, b)


r1 = {"isolated, mola": {f"class {c}": med((moc / rob)[iso & (cl == c)]) for c in (1, 2, 3, 4)}}
for who, i in (("older", o), ("younger", y)):
    for var in ("plain", "masked"):
        v = val("mola", var, "p5", who) / rob[i]; g = rob[i] > 0.05
        r1[f"{who}, mola {var}"] = {f"class {c}": med(v[g & (cl[i] == c)]) for c in (1, 2, 3, 4)}
out["ratio_to_robbins"] = r1

# 2. synthetic: true order = order of the known depths; measured order uses both measured depths
r2 = {}; Dh = Q.D_km.to_numpy(); Dy = (Q.D_km * Q.ratio).to_numpy()
for dem in ("mola", "mesa"):
    for fl in ("p5", "p50"):
        t, ty = Q[f"{dem}_true_{fl}"].to_numpy(), Q[f"young_true_{fl}"].to_numpy(); e = {}
        v = {w: (Q[f"{dem}_{w}_{fl}"].to_numpy(), Q[f"{dem}_young_{w}_{fl}"].to_numpy()) for w in ("plain", "masked")}
        g = (t > 100) & np.isfinite(ty) & np.isfinite(np.array([q for w in v.values() for q in w])).all(0) & (Dy >= 3)
        for w, (mo_, my_) in v.items():
            yt, ym = (ty / env(Dy, .354) > t / env(Dh, .354))[g], (my_ / env(Dy, .354) > mo_ / env(Dh, .354))[g]
            e[w] = {"older measured/true": med((mo_ / t)[g]), "older 16-84%": np.percentile((mo_ / t)[g], [16, 84]).round(3).tolist(), "older mean": round(float(np.mean(np.clip((mo_ / t)[g], 0, 3))), 3),
                    "younger measured/true": med((my_ / ty)[g]), "younger 16-84%": np.percentile((my_ / ty)[g], [16, 84]).round(3).tolist(),
                    "true share": round(float(yt.mean()), 4), "measured share": round(float(ym.mean()), 4), "order right": round(float((yt == ym).mean()), 4)}
            big10 = (Dy >= 10)[g]; e[w]["both >= 10 km"] = {"n": int(big10.sum()), "true share": round(float(yt[big10].mean()), 4), "measured share": round(float(ym[big10].mean()), 4)}
        r2[f"{dem} {fl}"] = e
out["synthetic"] = r2

# 3. references
H = pd.read_csv(os.path.join(a.mesa, "hirise_depths.csv")); H = H[(H.D_km >= 3) & (H.h_depth > 0)]; i = H.node.to_numpy()
scale = 1.0 if H.h_depth.median() < 5 else 1000.0
D3 = pd.read_parquet(os.path.join(a.mesa, "mesa_depths.parquet")); m3 = col(D3, "depth_cat_km"); HM = pd.read_csv(os.path.join(a.mesa, "depth_method_hirise.csv"))
out["hirise_3km"] = {k: med(v[i] / (H.h_depth.to_numpy() / scale)) for k, v in (("robbins", rob), ("mesa", m3), ("this method on mola", col(HM, "mola_p5") / 1000))}
sc = pd.read_csv(a.scores); s = n[["CRATER_ID"]].merge(sc.drop_duplicates("crater_id"), left_on="CRATER_ID", right_on="crater_id", how="left").deg_rim_score.to_numpy()
r3 = {}
for nm, i, src in [("isolated", np.flatnonzero(iso & np.isfinite(moc) & np.isfinite(mec)), {"robbins": rob, "mola": moc, "mesa": mec})]:
    for k, v in src.items():
        q = pd.DataFrame({"r": v[i] / env(D[i], 0.354), "s": s[i], "c": cl[i]}); r3[f"{nm}: {k}"] = {"n": int(q.dropna().shape[0]), "spearman score": round(q.r.corr(q.s, "spearman"), 3), "spearman class": round(q.r.corr(q.c, "spearman"), 3)}
for who, i in (("older", o), ("younger", y)):
    src = {"robbins": rob[i]} | {f"{d} {v}": val(d, v, "p5", who) for d in ("mola", "mesa") for v in ("plain", "masked")}
    g = np.isfinite(np.array(list(src.values()))).all(0)
    for k, v in src.items():
        q = pd.DataFrame({"r": v[g] / env(D[i[g]], 0.354), "s": s[i[g]], "c": cl[i[g]]}); r3[f"{who}: {k}"] = {"n": int(q.dropna().shape[0]), "spearman score": round(q.r.corr(q.s, "spearman"), 3), "spearman class": round(q.r.corr(q.c, "spearman"), 3)}
out["degradation"] = r3

# 4. crosscut
src = {"robbins": (rob[o], rob[y], 0.28)} | {f"{d} {v} {f}": (val(d, v, f, "older"), val(d, v, f, "younger"), 0.354 if d == "mesa" else 0.315) for d in ("mola", "mesa") for v in ("plain", "masked") for f in ("p5", "p50")}
ok = np.isfinite(np.array([q for t in src.values() for q in t[:2]])).all(0); arc = (P.method == "arc").to_numpy(); r4 = {}
for dm in (3, 5, 10):
    b = ok & (np.minimum(D[o], D[y]) >= dm)
    for k, (vo, vy, c) in src.items():
        w = vy / env(D[y], c) > vo / env(D[o], c)
        r4[f">={dm} km: {k}"] = {"all": share(w[b]), "arc_only": share(w[b & arc])}
        if k != "robbins":
            wr = rob[y] / env(D[y], .28) > rob[o] / env(D[o], .28); r4[f">={dm} km: {k}"]["same order as robbins"] = round(float((w == wr)[b].mean()), 4)
out["crosscut"] = r4
# 5. without the masked versions, so that pairs are not lost to masking
r5 = {}
for dm in (3, 5, 10):
    for dem, c in (("mola", .315), ("mesa", .354)):
        if dem == "mola" and dm == 3:
            continue
        for f in ("p5", "p50"):
            vo, vy = val(dem, "plain", f, "older"), val(dem, "plain", f, "younger")
            b = np.isfinite(vo) & np.isfinite(vy) & (np.minimum(D[o], D[y]) >= dm); w = vy / env(D[y], c) > vo / env(D[o], c)
            r5[f">={dm} km: {dem} {f}"] = {"all": share(w[b]), "arc_only": share(w[b & arc])}
    b = np.isfinite(rob[o]) & np.isfinite(rob[y]) & (np.minimum(D[o], D[y]) >= dm); w = rob[y] / env(D[y], .28) > rob[o] / env(D[o], .28)
    r5[f">={dm} km: robbins"] = {"all": share(w[b]), "arc_only": share(w[b & arc])}
out["crosscut_all_pairs"] = r5
# 6. do Robbins depths share the geometric bias? Robbins / masked median-floor depth on MOLA, overlapping relative to isolated craters of the same class, >= 10 km
h = Q.drop_duplicates("host"); hi = h.host.to_numpy(); r6 = {}
grp = {"isolated": (rob[hi] / (h.mola_true_p50.to_numpy() / 1000), hi), "older": (rob[o] / val("mola", "masked", "p50", "older"), o), "younger": (rob[y] / val("mola", "masked", "p50", "younger"), y)}
for k, (v, i) in grp.items():
    g = np.isfinite(v) & (v > 0) & (v < 5) & (D[i] >= 10)
    r6[k] = {f"class {c}": med(v[g & (cl[i] == c)]) for c in (1, 2, 3)}
out["robbins_over_masked"] = r6
# paired bootstrap: rate with each source minus the rate with the masked median-floor depth, same pairs
r7 = {}
for dm in (5, 10):
    b = np.flatnonzero(ok & (np.minimum(D[o], D[y]) >= dm)); f = {k: (vy / env(D[y], c) > vo / env(D[o], c))[b].astype(float) for k, (vo, vy, c) in src.items()}
    for k in ("robbins", "mola plain p5", "mola plain p50", "mesa plain p5", "mesa plain p50", "mesa masked p50"):
        d = f[k] - f["mola masked p50"]; q = [d[rng.integers(0, len(d), len(d))].mean() for _ in range(1000)]
        r7[f">={dm} km: {k}"] = [round(100 * float(d.mean()), 1)] + [round(100 * float(v), 1) for v in np.percentile(q, [2.5, 97.5])]
out["rate_minus_masked_points"] = r7
b = ok & (np.minimum(D[o], D[y]) >= 10); f = {k: (src[k][1] / env(D[y], src[k][2]) > src[k][0] / env(D[o], src[k][2]))[b] for k in ("robbins", "mola masked p50")}
out["order_differs_10km"] = {"n pairs": int(b.sum()), "robbins and masked differ": int((f["robbins"] != f["mola masked p50"]).sum()), "only robbins has younger deeper": int((f["robbins"] & ~f["mola masked p50"]).sum())}
json.dump(out, open(os.path.join(a.mesa, "depth_method.json"), "w"), indent=1)
for k, v in out.items():
    print("==", k)
    for kk, vv in v.items():
        print("  ", kk, json.dumps(vv))
