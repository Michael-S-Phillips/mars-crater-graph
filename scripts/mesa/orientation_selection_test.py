"""How much do the rim-arc test's votes depend on degradation alone?

  python scripts/mesa/orientation_selection_test.py --out outputs --sims work/mesa/sim/arc30_{1,2,3} \
      --json outputs/mesa/orientation_selection.json

Degraded craters have less complete rims (ARC_IMG) even where nothing overlaps them, so the
rim-arc test can call the more degraded crater older with no superposition evidence.
(1) Placebo: keep the overlap geometry of real Noachian pairs (both >=10 km) but give each
    crater the ARC_IMG of a crater that overlaps nothing, matched on size and degradation class.
(2) Selection in the model: take the best-fit diffusion model's overlapping pairs, whose order is
    known, give each crater an ARC_IMG from non-overlapping real craters of similar relative depth,
    remove the part of the older rim inside the younger crater, and orient with the real rule.
"""
import argparse, json, os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", ".."))
from mcgraph.evidence import arc_test
ap = argparse.ArgumentParser(); ap.add_argument("--out", required=True); ap.add_argument("--sims", nargs="+"); ap.add_argument("--json")
ap.add_argument("--fit", default="63000,70,0.005", help="kappa_early,kappa_late,eps_infill of the model"); ap.add_argument("--lat", default=None, help="LO,HI: |latitude| band of the craters used"); ap.add_argument("--area-n", default="6.827976e7")
a = ap.parse_args(); rng = np.random.default_rng(0); R = {}
n = pd.read_csv(f"{a.out}/nodes.csv.gz", low_memory=False); ev = pd.read_parquet(f"{a.out}/pairs_evidence.parquet")
dm = pd.read_parquet(f"{a.out}/crater_depths_matched.parquet")
N = len(n); D = n.D_km.to_numpy(); per = n.unit_period.to_numpy(); deg = n.DEG_RIM.to_numpy(float); arc = n.ARC_IMG.to_numpy()
env = lambda D: np.minimum(.2 * D, .28 * D ** .51)
q = np.full(N, np.nan); q[dm.node] = dm.depth_km; q /= env(D)
rim = ev[ev.kind.isin(["overlap", "touch"])]
free = np.ones(N, bool); free[rim.big] = False; free[rim.small] = False
LO, HI = (float(v) for v in (a.lat or "0,91").split(",")); band = (n.lat.abs() >= LO).to_numpy() & (n.lat.abs() < HI).to_numpy(); per = np.where(band, per, "x"); FIT = [float(v) for v in a.fit.split(",")]
iso = free & (per == "N") & np.isfinite(arc) & (D >= 7)
R["arc_below_0.9_nonoverlapping"] = {int(c): float((arc[iso & (D >= 10) & (deg == c)] < .9).mean()) for c in (1, 2, 3, 4)}
ov = ev[ev.kind == "overlap"].reset_index(drop=True); b, s = ov.big.to_numpy(), ov.small.to_numpy()
ok = (D[b] >= 10) & (D[s] >= 10) & (per[b] == "N") & (per[s] == "N") & np.isfinite(q[b]) & np.isfinite(q[s]) & (deg[b] > 0) & (deg[s] > 0)
ov = ov[ok].reset_index(drop=True); b, s = b[ok], s[ok]
def stats(v, qb, qs, cb, cs):
    m = v != 0; y = np.where(v > 0, qs > qb, qb > qs); dc = (cs - cb) * v; k = m & (dc != 0)
    return {"pairs": len(v), "vote_rate": float(m.mean()), "vote_smaller_younger": float((v[m] > 0).mean()),
            "younger_deeper": float(y[m].mean()), "agrees_with_class": float((dc[k] > 0).mean())}
v0 = arc_test(ov, pd.DataFrame({"ARC_IMG": arc})).arc_vote.to_numpy()
R["real"] = stats(v0, q[b], q[s], deg[b], deg[s])
def draw(idx):
    out = np.empty(len(idx))
    for c in (1, 2, 3, 4):
        pool = np.where(iso & (deg == c))[0]; pool = pool[np.argsort(D[pool])]; w = deg[idx] == c
        pos = np.searchsorted(D[pool], D[idx[w]]) + rng.integers(-60, 61, w.sum()); out[w] = arc[pool[np.clip(pos, 0, len(pool) - 1)]]
    return out
res = []
for _ in range(50):
    t = ov.assign(big=np.arange(len(ov)), small=np.arange(len(ov)) + len(ov))
    v = arc_test(t, pd.DataFrame({"ARC_IMG": np.r_[draw(b), draw(s)]})).arc_vote.to_numpy(); res.append(stats(v, q[b], q[s], deg[b], deg[s]))
R["placebo"] = {k: float(np.mean([r[k] for r in res])) for k in res[0]}
# the topography votes do not use ARC_IMG: confusion table, and the older rim's recorded loss per unit overlap
O = ev[(ev.kind == "overlap") & (ev.topo_vote != 0)]; T = O[O.arc_vote != 0]
R["arc_vs_topo"] = {f"topo{int(t):+d}_arc{int(c):+d}": int(((T.topo_vote == t) & (T.arc_vote == c)).sum()) for t in (1, -1) for c in (1, -1)}
O = O[(D[O.big] >= 10) & (D[O.small] >= 10)]; tv = O.topo_vote.to_numpy(); bb, ss = O.big.to_numpy(), O.small.to_numpy()
fo = np.where(tv > 0, O.f_big_in_small, O.f_small_in_big); fy = np.where(tv > 0, O.f_small_in_big, O.f_big_in_small)
ao = arc[np.where(tv > 0, bb, ss)]; ay = arc[np.where(tv > 0, ss, bb)]
LOSS = ((1 - ao) / fo)[fo >= .1]; LY = ((1 - ay) / fy)[fy >= .1]
R["topo_oriented_pairs_10km"] = {"n": len(O), "older_loss_over_overlap_quantiles": np.nanquantile(LOSS, [.1, .25, .5, .75, .9]).round(2).tolist(),
    "older_loss_below_half": float((LOSS < .5).mean()), "younger_loss_below_half": float((LY < .5).mean())}
LOSS = np.clip(LOSS[np.isfinite(LOSS)], 0, 1)

# observed rates by which crater is younger, and the undecided pairs (Robbins depths; masked MOLA and MESA depths where measured)
use = ov.method.isin(["arc", "topo+arc"]).to_numpy(); vv = ov.vote.to_numpy()
def split(qb, qs, v, u):
    f = np.isfinite(qb) & np.isfinite(qs); out = {}
    for k, m, h in (("smaller_younger", u & (v > 0), qs > qb), ("larger_younger", u & (v < 0), qb > qs), ("undecided_smaller_deeper", ~u, qs > qb)):
        m = m & f
        if m.sum(): bs = [rng.choice(h[m], m.sum()).mean() for _ in range(1000)]; out[k] = {"n": int(m.sum()), "frac": float(h[m].mean()), "ci95": np.quantile(bs, [.025, .975]).round(3).tolist()}
    return out
R["observed_by_order"] = {"robbins": split(q[b], q[s], vv, use)}
P = pd.read_parquet(f"{a.out}/mesa/depth_method_pairs.parquet"); P = P[(D[P.big] >= 10) & (D[P.small] >= 10) & (per[P.big] == "N") & (per[P.small] == "N")]
for dem in ("mola", "mesa"):
    R["observed_by_order"][dem + "_masked_p50"] = split(P[f"{dem}_big_masked_p50"].to_numpy() / env(D[P.big]), P[f"{dem}_small_masked_p50"].to_numpy() / env(D[P.small]),
        np.where(P.younger == P.small, 1, -1), np.ones(len(P), bool))

# ---- (2) model
if a.sims:
    src = open("scripts/sim_score_fit.py").read().split("t0 = time.time()")[0]
    sys.argv = ["x", "--out", a.out, "--sims", *a.sims, "--scores", "work/crater_state_1_100km_1027.csv.gz", "--calib", "trend", "--ke", str(FIT[0]), "--kl", str(FIT[1]), "--ei", str(FIT[2]), "--tag", "x", "--area-n", a.area_n] + (["--lat", a.lat] if a.lat else [])
    G = {"__name__": "m", "__file__": os.path.abspath("scripts/sim_score_fit.py")}; exec(compile(src, "sim_score_fit", "exec"), G)
    pool = np.where(iso & np.isfinite(q))[0]; pool = pool[np.argsort(q[pool])]
    def fin(r1, r2, d):  # fraction of circle 1 inside circle 2
        return np.arccos(np.clip((r1**2 + d**2 - r2**2) / (2 * r1 * d), -1, 1)) / np.pi
    rows = {}
    for z in G["sims"]:
        sd = [p for p in a.sims if p.endswith(z["name"])][0]; xy = np.load(f"{sd}/sim_state.npz")["xy"]; L = np.sqrt(z["area"])
        ns = G["match_ns"](z, *FIT); al, cur = G["state"](z, ns, *FIT)
        o, y, DD = z["older"], z["younger"], z["D"]; m = al[o] & al[y] & ~z["contain"] & (DD[o] >= 10) & (DD[y] >= 10); o, y = o[m], y[m]
        dv = np.abs(xy[o] - xy[y]); dv = np.minimum(dv, L - dv); d = np.hypot(*dv.T); qq = cur / z["d0env"]
        sy = DD[y] <= DD[o]; B, S = np.where(sy, o, y), np.where(sy, y, o)
        fb, fs = fin(DD[B] / 2, DD[S] / 2, d), fin(DD[S] / 2, DD[B] / 2, d); truth = np.where(sy, 1, -1)
        for g in (1., .7, .3, 0., "empirical"):
            A = []; gg = rng.choice(LOSS, len(B)) if g == "empirical" else g
            for c, f, old in ((B, fb, sy), (S, fs, ~sy)):
                p = np.clip(np.searchsorted(q[pool], qq[c]) + rng.integers(-80, 81, len(c)), 0, len(pool) - 1)
                A.append(np.clip(arc[pool[p]] - gg * f * old, 0, 1))
            t = pd.DataFrame({"big": np.arange(len(B)), "small": np.arange(len(B)) + len(B), "f_big_in_small": fb, "f_small_in_big": fs})
            v = arc_test(t, pd.DataFrame({"ARC_IMG": np.concatenate(A)})).arc_vote.to_numpy(); k = v != 0
            hit = np.where(v > 0, qq[S] > qq[B], qq[B] > qq[S]); ht = qq[y] > qq[o]
            rows.setdefault(f"loss_{g}", []).append({"pairs": len(v), "vote_rate": k.mean(), "smaller_younger_all": sy.mean(), "smaller_younger_voted": (v[k] > 0).mean(),
                "votes_correct": (v[k] == truth[k]).mean(), "younger_deeper_all_true_order": ht.mean(), "younger_deeper_voted": hit[k].mean(), "younger_deeper_voted_true_order": ht[k].mean(),
                "younger_deeper_if_smaller_younger": ht[sy].mean(), "younger_deeper_if_larger_younger": ht[~sy].mean()})
    R["model"] = {k: {c: float(np.mean([r[c] for r in v])) for c in v[0]} for k, v in rows.items()}
print(json.dumps(R, indent=1))
if a.json: json.dump(R, open(a.json, "w"), indent=1)
