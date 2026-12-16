"""Degradation fit with a third constraint: the degradation scores of small craters.

  python scripts/sim_score_fit.py --out outputs --sims outputs/sim/arc30_1 ... \
      --scores work/crater_state_1_100km_1027.csv.gz --calib trend --tag score_trend

Extends sim_erosion_fit.py (diffusion model, 30% rim-arc erasure states). Besides the
size-frequency distribution (2-362 km) and the relative-depth distribution of craters
>= 5 km, the fit uses the distribution of rim degradation scores of craters 1-2, 2-3,
and 3-5 km on Noachian units. The scores come from J. Fang's classifier, a fine-tuned
CTX vision transformer (mars-vit-base-ctx2m), applied to every cataloged crater 1-100 km.

Degradation after T_b (3.7 Ga) combines diffusion (kappa_late, m^2/Myr) with uniform
infill that lowers every crater floor at eps_infill (m/Myr):
    depth = d0 / (1 + 32 K / D^2) - I,   K = sum(kappa * dt),  I = eps_infill * t_late
Before T_b, degradation is diffusive at kappa_early.

Observation model for scores. On craters 5-50 km with MOLA depths, the logit of the rim
score depends on relative depth q and falls by about 1.0 per e-fold of diameter at fixed
q. We fit logit(s) = g(q) + beta ln(D / 7 km) + e, with g piecewise constant in q bins and
e drawn from the pooled residuals. --calib trend applies beta below 5 km; --calib clamp
holds D at 5 km for smaller craters (no extrapolation of the size trend).

The score deviance is scaled to the sample size of the depth term, so that the 214,000
small craters do not outweigh the other two constraints.

--depths replaces the MOLA depths with another table (node, depth_km), such as
outputs/mesa/mesa_depths.parquet, and --depth-bins splits the relative-depth term by
diameter, so it can start below 5 km. --d0c sets the envelope min(0.2 D, A D^B) used for
the data and the model. --score-weight 0 leaves the scores out of the total deviance.
--lat with --area-n fits one |latitude| band, with the scores calibrated inside the band.
"""
import argparse, json, os, sys, time
import numpy as np
import pandas as pd
from scipy.special import logit, expit
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from mcgraph.ages import t_of_n1

ap = argparse.ArgumentParser()
ap.add_argument("--out", required=True)
ap.add_argument("--sims", nargs="+", required=True)
ap.add_argument("--scores", required=True)
ap.add_argument("--calib", choices=["trend", "clamp"], default="trend")
ap.add_argument("--tb", default="3.7", help="comma list: end of the fast-degradation period, Ga")
ap.add_argument("--ramp", type=float, default=0.0, help="width (Ga) of a log-linear decline from kappa_early to kappa_late, centered on tb; 0 = step")
ap.add_argument("--d0", choices=["env", "tornabene"], default="env",
                help="fresh depth: env = min(0.2D, 0.28D^0.51) (90th pct of class-4 MOLA depths); tornabene = min(0.2D, 0.357D^0.52)")
ap.add_argument("--fresh-median", type=float, default=None, help="median fresh depth / d0 (default 0.85 env, 1.0 tornabene)")
ap.add_argument("--ee", default="0", help="comma list of early infill rates (m/Myr) added to early diffusion (with --early diffusion)")
ap.add_argument("--early", choices=["diffusion", "linear"], default="diffusion",
                help="degradation before tb: diffusion at kappa_early (m^2/Myr), or uniform infill/depth loss at kappa_early read as m/Myr")
ap.add_argument("--ejfill", type=float, default=0.0, help="1: ejecta from later craters fills older craters by its thickness at their centers")
ap.add_argument("--qmin", type=float, default=0.05)
ap.add_argument("--thin12", type=int, default=1, help="1: thin 1-2 km craters at random to the observed count; 0: none")
ap.add_argument("--ke", default="99661.8", help="comma list of kappa_early, m^2/Myr")
ap.add_argument("--kl", default="0.3,3,10,30,100", help="comma list of kappa_late, m^2/Myr")
ap.add_argument("--ei", default="0,0.01,0.02,0.03,0.05", help="comma list of late infill rates, m/Myr")
ap.add_argument("--grid-sims", type=int, default=1)
ap.add_argument("--tag", default="score")
ap.add_argument("--depths", default=None, help="parquet with node and depth_km, in place of crater_depths_matched.parquet")
ap.add_argument("--depth-bins", default="5,362", help="comma list of diameter edges (km) for the relative-depth term")
ap.add_argument("--depth-scale", default=None, help="comma list, one per depth bin: measured/true depth ratio; observed depths are divided by it")
ap.add_argument("--d0c", default=None, help="A,B for the fresh envelope min(0.2 D, A D^B)")
ap.add_argument("--score-weight", type=float, default=1.0)
ap.add_argument("--lat", default=None, help="LO,HI: use only craters with LO <= |latitude| < HI (needs --area-n)")
ap.add_argument("--area-n", type=float, default=6.827976e7, help="area of the Noachian units used, km^2")
a = ap.parse_args()

AREA_N = a.area_n
BINS = np.array([1, 2, 4, 8, 16, 32, 64, 128, 256, 362.0001])
QB = np.array([0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 10])
SB = np.linspace(0, 1.0, 11); SB[-1] = 1.0001
SMALL = [(1, 2), (2, 3), (3, 5)]
TBS = [float(v) for v in a.tb.split(",")]
TB = TBS[0] * 1000.0
FRESH = a.fresh_median if a.fresh_median is not None else (0.85 if a.d0 == "env" else 1.0)


DB = [float(v) for v in a.depth_bins.split(",")]
DBINS = list(zip(DB[:-1], DB[1:]))


def d0_of(D):
    if a.d0c:
        A_, B_ = (float(v) for v in a.d0c.split(","))
        return np.minimum(0.2 * D, A_ * D ** B_)
    if a.d0 == "tornabene":
        return np.minimum(0.2 * D, 0.357 * D ** 0.52)
    return np.minimum(0.2 * D, 0.28 * D ** 0.51)


# ---------------- observations (Noachian units) ----------------
nodes = pd.read_csv(os.path.join(a.out, "nodes.csv.gz"), low_memory=False)
deps = pd.read_parquet(os.path.join(a.out, "crater_depths_matched.parquet"))
if a.depths:
    deps = pd.read_parquet(a.depths)[["node", "depth_km"]].dropna().merge(nodes[["node", "CRATER_ID", "D_km", "unit_period"]], on="node")
    deps = deps[deps.D_km >= DB[0]]
if a.depth_scale:
    f_ = np.array([float(v) for v in a.depth_scale.split(",")])
    deps["depth_km"] /= f_[np.clip(np.searchsorted(DB, deps.D_km, side="right") - 1, 0, len(f_) - 1)]
if a.lat:
    lo_, hi_ = (float(v) for v in a.lat.split(","))
    nodes = nodes[(nodes.lat.abs() >= lo_) & (nodes.lat.abs() < hi_)]
    deps = deps[deps.node.isin(nodes.node)]
deps["q"] = deps.depth_km / d0_of(deps.D_km)
sc = pd.read_csv(a.scores)
isN = nodes.unit_period == "N"
Dn = nodes.D_km[isN & (nodes.D_km <= 362)].to_numpy()
dn_ = deps[deps.unit_period == "N"]
qhists = [np.histogram(np.clip(dn_.q[(dn_.D_km >= lo) & ((dn_.D_km < hi) | (hi == DB[-1]) & (dn_.D_km <= hi))], 0, 9.99), QB)[0].astype(float) for lo, hi in DBINS]
obs = {"sfd": np.histogram(Dn, BINS)[0].astype(float), "N16": float((Dn >= 16).sum()),
       "qhist": np.sum(qhists, axis=0), "qhists": qhists}
m = nodes[isN][["CRATER_ID", "D_km"]].merge(sc[["crater_id", "deg_rim_score"]], left_on="CRATER_ID", right_on="crater_id")
obs["shist"] = [np.histogram(m.deg_rim_score[(m.D_km >= lo) & (m.D_km < hi)], SB)[0].astype(float) for lo, hi in SMALL]

# ---------------- score observation model ----------------
c = deps.merge(sc[["crater_id", "deg_rim_score"]], left_on="CRATER_ID", right_on="crater_id")
c = c[(c.D_km >= 5) & (c.D_km < 50)]
QC = np.array([0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.2, 10])
qk = np.clip(np.searchsorted(QC, c.q.clip(0, 9.99), side="right") - 1, 0, len(QC) - 2)
X = np.zeros((len(c), len(QC) - 1)); X[np.arange(len(c)), qk] = 1
X = np.column_stack([X, np.log(c.D_km / 7.0)])
yl = logit(c.deg_rim_score.clip(0.005, 0.995)).to_numpy()
beta, *_ = np.linalg.lstsq(X, yl, rcond=None)
G_Q, B_D = beta[:-1], beta[-1]
RES = yl - X @ beta
res_q = np.quantile(RES, np.linspace(0.005, 0.995, 100))  # residual draws (100 quantiles)
print(f"calibration: beta_lnD = {B_D:.3f}, residual sd = {RES.std():.2f}, n = {len(c)}")


def score_hist(q, D):
    """Expected score histogram (10 bins) for craters with relative depth q, diameter D."""
    if len(q) == 0:
        return np.zeros(10)
    Dc = D if a.calib == "trend" else np.maximum(D, 5.0)
    k = np.clip(np.searchsorted(QC, np.clip(q, 0, 9.99), side="right") - 1, 0, len(QC) - 2)
    mu = G_Q[k] + B_D * np.log(Dc / 7.0)
    s = expit(mu[:, None] + res_q[None, :]).ravel()
    return np.histogram(s, SB)[0] / len(res_q)


def poisson_dev(o, e):
    e = np.maximum(e, 1e-9)
    t = np.where(o > 0, o * np.log(np.where(o > 0, o, 1) / e), 0.0)
    return 2 * float(np.sum(t - (o - e)))


def multinom_dev(o, p):
    p = np.maximum(p / p.sum(), 1e-9)
    e = o.sum() * p
    return 2 * float(np.sum(np.where(o > 0, o * np.log(np.where(o > 0, o, 1) / e), 0.0)))


# ---------------- simulations ----------------
sims = []
for sdir in a.sims:
    z = np.load(os.path.join(sdir, "sim_state.npz"))
    D = z["D"]; n = len(D); L = float(z["side"])
    scatter = np.exp(np.log(FRESH) + 0.15 * np.random.default_rng(3).standard_normal(n))
    sims.append({"name": os.path.basename(sdir), "D": D, "d0": d0_of(D) * scatter, "d0env": d0_of(D), "n": n,
                 "area": L * L, "imp": np.minimum(z["erase_rim"], z["erase_arc_only"]),
                 "ej_i": z["ej_i"].astype(np.int64), "ej_j": z["ej_j"].astype(np.int64),
                 "ej_t": z["ej_thick"].astype(float), "u": np.random.default_rng(4).random(n),
                 "older": z["older"], "younger": z["younger"], "contain": z["contain"]})
    s_ = sims[-1]
    ds_ = np.minimum(D[s_["older"]], D[s_["younger"]])
    p_dec = np.interp(np.log(ds_), np.log([1.4, 2.8, 5.7, 11.3, 32, 160]), [0.69, 0.59, 0.52, 0.44, 0.46, 0.39])
    s_["dec"] = s_["contain"] | (np.random.default_rng(12).random(len(ds_)) < p_dec)
    print("loaded", sims[-1]["name"], n)


TG = np.arange(0, 4601.0)  # Myr before present
EEI = 0.0  # early infill rate (m/Myr), set in the grid loop


def zcum(t_myr, ke, kl, ei):
    """Diffusion K (m^2) and infill I (km) accumulated from t (Myr ago) to the present."""
    if a.early == "linear":
        K = kl * np.minimum(t_myr, TB)
        I = (ei * np.minimum(t_myr, TB) + ke * np.maximum(t_myr - TB, 0)) / 1000.0
        return K, I
    if a.ramp <= 0:
        K = kl * np.minimum(t_myr, TB) + ke * np.maximum(t_myr - TB, 0)
    else:
        w = a.ramp * 1000.0
        lk = np.interp(TG, [TB - w / 2, TB + w / 2], [np.log(kl), np.log(ke)])
        Kc = np.concatenate([[0.0], np.cumsum(np.exp(0.5 * (lk[1:] + lk[:-1])))])
        K = np.interp(t_myr, TG, Kc)
    I = (ei * np.minimum(t_myr, TB) + EEI * np.maximum(t_myr - TB, 0)) / 1000.0
    return K, I


def depth_after(d0, D, dK, dI):
    return d0 / (1.0 + 32.0 * dK / (D * 1000.0) ** 2) - dI


def state(s, ns, ke, kl, ei, thin=True):
    n, area = s["n"], s["area"]
    idx = np.arange(n)
    T = np.full(n, -1.0)
    T[:ns] = t_of_n1((ns - idx[:ns]) / area) * 1000.0
    K = np.zeros(n); I = np.zeros(n)
    K[:ns], I[:ns] = zcum(T[:ns], ke, kl, ei)
    d0 = s["d0"]
    alive = (idx < ns) & (s["imp"] >= ns)
    i, j, th = s["ej_i"], s["ej_j"], s["ej_t"]
    k = j < ns
    i, j, th = i[k], j[k], th[k]
    bur = th >= depth_after(d0[i], s["D"][i], K[i] - K[j], I[i] - I[j])
    alive[np.unique(i[bur])] = False
    cur = depth_after(d0, s["D"], K, I)
    if a.ejfill:
        cur = cur - a.ejfill * np.bincount(i, weights=th, minlength=n)
    alive &= cur > a.qmin * d0
    if thin and a.thin12:
        small = alive & (s["D"] < 2)
        target = obs["sfd"][0] * s["area"] / AREA_N
        if small.sum() > target:
            alive &= ~(small & (s["u"] > target / small.sum()))
    return alive, cur


def match_ns(s, ke, kl, ei):
    big = s["D"] >= 16
    scale = AREA_N / s["area"]
    lo, hi = int(0.2 * s["n"]), s["n"]
    for _ in range(11):
        mid = (lo + hi) // 2
        al, _ = state(s, mid, ke, kl, ei)
        if (al & big).sum() * scale < obs["N16"]:
            lo = mid
        else:
            hi = mid
    return hi


def evaluate(ke, kl, ei, use):
    sfd = np.zeros(len(BINS) - 1); qh = [np.zeros(len(QB) - 1) for _ in DBINS]
    sh = [np.zeros(10) for _ in SMALL]; nsd = {}; n12_raw = 0.0; xc = []; xh = []
    for s in use:
        ns = match_ns(s, ke, kl, ei); nsd[s["name"]] = ns
        al, cur = state(s, ns, ke, kl, ei)
        al_raw, _ = state(s, ns, ke, kl, ei, thin=False)
        n12_raw += ((s["D"] < 2) & al_raw).sum() * AREA_N / s["area"]
        sfd += np.histogram(s["D"][al], BINS)[0] * AREA_N / s["area"]
        for b, (lo, hi) in enumerate(DBINS):
            sel = al & (s["D"] >= lo) & ((s["D"] < hi) | (hi == DB[-1]))
            qh[b] += np.histogram(np.clip(cur[sel] / s["d0env"][sel], 0, 9.99), QB)[0]
        for b, (lo, hi) in enumerate(SMALL):
            ss = al & (s["D"] >= lo) & (s["D"] < hi)
            sh[b] += score_hist(cur[ss] / s["d0env"][ss], s["D"][ss]) * ss.sum()
        # crosscut test (Kite 2015): overlapping pairs, both >= 10 km; younger has larger relative depth?
        o_, y_ = s["older"], s["younger"]
        mm = al[o_] & al[y_] & ~s["contain"] & (s["D"][o_] >= 10) & (s["D"][y_] >= 10)
        qq = cur / s["d0env"]; dd = cur / s["D"]
        xc.append(float(np.mean(qq[y_[mm]] > qq[o_[mm]])))
        hm = mm & (dd[o_] < 0.05) & (dd[y_] < 0.05)
        xh.append(float(np.mean(qq[y_[hm]] > qq[o_[hm]])) if hm.any() else np.nan)
    sfd /= len(use); n12_raw /= len(use)
    fb = BINS[:-1] >= 2
    nq = obs["qhist"].sum()
    dev_s = [multinom_dev(o, p) * nq / o.sum() for o, p in zip(obs["shist"], sh)]
    dev_qb = [multinom_dev(o, h) for o, h in zip(obs["qhists"], qh)]
    qt = np.sum(qh, axis=0)
    return {"dev_sfd": poisson_dev(obs["sfd"][fb], sfd[fb]), "dev_q": float(np.sum(dev_qb)), "dev_q_bins": dev_qb,
            "qfrac_bins": [(h / h.sum()).tolist() for h in qh],
            "dev_score": float(np.sum(dev_s)), "dev_score_bins": dev_s,
            "sfd": sfd.tolist(), "qfrac": (qt / qt.sum()).tolist(),
            "sfrac": [(h / h.sum()).tolist() for h in sh], "n12_unthinned": float(n12_raw), "ns": nsd,
            "xcut_frac": float(np.mean(xc)), "xcut_frac_hm": float(np.nanmean(xh))}


def depth_from(o, y, n):
    d = np.zeros(n, dtype=np.int64)
    for _ in range(64):
        new = d.copy()
        np.maximum.at(new, y, d[o] + 1)
        if np.array_equal(new, d):
            break
        d = new
    return d


def graph_stats(ke, kl, ei, ns_map):
    """Chain depth and older-neighbor counts on Noachian units (size-based overlap decisions)."""
    res = []
    for s in sims:
        al, _ = state(s, ns_map[s["name"]], ke, kl, ei)
        row = {}
        for name, emask in (("containment", s["contain"]), ("contain+decided_overlap", s["dec"])):
            m_ = al[s["older"]] & al[s["younger"]] & emask
            o, y = s["older"][m_], s["younger"][m_]
            d = depth_from(o, y, s["n"])
            indeg = np.bincount(y, minlength=s["n"]); outdeg = np.bincount(o, minlength=s["n"])
            linked = al & ((indeg + outdeg) > 0)
            f = AREA_N / s["area"]
            row[name] = {"depth_counts": (np.bincount(d[linked], minlength=8)[:8] * f).round(1).tolist(),
                         "indeg_counts": (np.bincount(indeg[linked], minlength=8)[:8] * f).round(1).tolist()}
        res.append(row)
    return res


t0 = time.time()
KE = [float(v) for v in a.ke.split(",")]
KL = [float(v) for v in a.kl.split(",")]
EI = [float(v) for v in a.ei.split(",")]
grid = []
for tb, EEI in [(t_, e_) for t_ in TBS for e_ in [float(v) for v in a.ee.split(",")]]:
  TB = tb * 1000.0
  for ke in KE:
    for kl in KL:
        for ei in EI:
            r = evaluate(ke, kl, ei, sims[:a.grid_sims])
            row = {"tb": tb, "eps_early_infill": EEI, "kappa_early": ke, "kappa_late": kl, "eps_infill": ei,
                   "xcut_frac": r["xcut_frac"], "xcut_frac_hm": r["xcut_frac_hm"],
                   **{k: r[k] for k in ("dev_sfd", "dev_q", "dev_score", "n12_unthinned")},
                   **({f"dev_q_{lo:g}_{hi:g}": v for (lo, hi), v in zip(DBINS, r["dev_q_bins"])} if len(DBINS) > 1 else {}),
                   **{f"dev_score_{lo}_{hi}": v for (lo, hi), v in zip(SMALL, r["dev_score_bins"])}}
            grid.append(row)
            print(f"tb {tb:.2f} ke {ke:9.0f} kl {kl:6.1f} ei {ei:5.3f}  xcut {r['xcut_frac']:.2f}/{r['xcut_frac_hm']:.2f}  sfd {r['dev_sfd']:8.0f}  q {r['dev_q']:7.0f}  "
                  f"score {r['dev_score']:7.0f}  n12 {r['n12_unthinned']:8.0f}  {time.time() - t0:.0f}s", flush=True)
Gd = pd.DataFrame(grid)
Gd["dev"] = Gd.dev_sfd + Gd.dev_q + a.score_weight * Gd.dev_score
Gd["dev_noscore"] = Gd.dev_sfd + Gd.dev_q
b = Gd.loc[Gd.dev.idxmin()]
b0 = Gd.loc[Gd.dev_noscore.idxmin()]
print(Gd.sort_values("dev").head(8).round(3).to_string())
TB = float(b.tb) * 1000.0
EEI = float(b.eps_early_infill)
fit = evaluate(float(b.kappa_early), float(b.kappa_late), float(b.eps_infill), sims)
gfit = graph_stats(float(b.kappa_early), float(b.kappa_late), float(b.eps_infill), fit["ns"])
TB = float(b0.tb) * 1000.0
EEI = float(b0.eps_early_infill)
fit0 = evaluate(float(b0.kappa_early), float(b0.kappa_late), float(b0.eps_infill), sims)
for g_ in gfit:
    print("graph", g_["contain+decided_overlap"]["depth_counts"][:6], g_["contain+decided_overlap"]["indeg_counts"][:5])
out = {"graph": gfit, "calib": a.calib, "beta_lnD": float(B_D), "thin12": a.thin12, "grid": Gd.to_dict("records"),
       "best": {k: float(b[k]) for k in ("tb", "eps_early_infill", "kappa_early", "kappa_late", "eps_infill")},
       "best_without_scores": {k: float(b0[k]) for k in ("tb", "kappa_early", "kappa_late", "eps_infill")},
       "options": {"early": a.early, "d0": a.d0, "fresh_median": FRESH, "ejfill": a.ejfill, "ramp_Ga": a.ramp},
       "fit": fit, "fit_without_scores": fit0,
       "obs": {"sfd": obs["sfd"].tolist(), "qhist": obs["qhist"].tolist(),
               "qhists": [h.tolist() for h in obs["qhists"]], "depth_bins": DB,
               "shist": [h.tolist() for h in obs["shist"]]},
       "bins_km": BINS.tolist(), "q_bins": QB.tolist(), "score_bins": SB.tolist(), "small_bins": SMALL}
json.dump(out, open(os.path.join(a.out, f"sim_score_fit_{a.tag}.json"), "w"), indent=1, default=float)
print("done", round(time.time() - t0), "s")
