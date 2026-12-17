"""Numbers quoted in the degradation paper, from the fits to craters within 30 degrees of the equator.

  python scripts/paper2/equatorial_numbers.py --fits outputs/equatorial --sims work/mesa/sim/arc30_1 work/mesa/sim/arc30_2 work/mesa/sim/arc30_3 --json outputs/equatorial/numbers.json

Depth-loss rates are averages for a crater that starts at the median fresh depth: from the model age
of the surface to 3.7 Ga, and from 3.7 Ga (starting fresh then) to the present.
"""
import argparse, json, os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", ".."))
from mcgraph.ages import t_of_n1
ap = argparse.ArgumentParser(); ap.add_argument("--fits", required=True); ap.add_argument("--sims", nargs="+", required=True); ap.add_argument("--json", required=True); a = ap.parse_args()
TWELVE = ["mola5", "mola5_20", "mola5b", "mola5_p90", "mola5_20_p90", "mesa5", "mesa5_20", "mesa3", "mesa3_20", "mesa3_20_corr", "mesa3_corr", "mesa3_fm80"]
AREA = {os.path.basename(s): float(np.load(f"{s}/sim_state.npz")["side"]) ** 2 for s in a.sims}
ENV = {"mola5_p90": (.306, .532), "mola5_20_p90": (.306, .532)}
def env(t, D):
    A, B = (.358, .515) if t.startswith("mesa") else ENV.get(t, (.28, .51)); return min(.2 * D, A * D ** B)
R = {"fits": {}}
for t in TWELVE + ["mola5_clamp", "mesa3_clamp", "sens_ejfill", "sens_ramp", "sens_torn085", "sens_torn"]:
    d = json.load(open(f"{a.fits}/sim_score_fit_eq_{t}.json")); b, b0, f, f0 = d["best"], d["best_without_scores"], d["fit"], d["fit_without_scores"]
    age = float(np.mean([t_of_n1(n / AREA[s]) for s, n in f["ns"].items()])); r = {"best": b, "best_without_scores": b0, "surface_age_Ga": age, "xcut": f["xcut_frac"], "xcut_without_scores": f0["xcut_frac"],
        "dev": {k: f[k] for k in ("dev_sfd", "dev_q", "dev_score")}, "dev_without_scores": {k: f0[k] for k in ("dev_sfd", "dev_q", "dev_score")}, "n12": f["n12_unthinned"], "n12_without_scores": f0["n12_unthinned"]}
    if not t.startswith("sens"):
        med = d["options"]["fresh_median"]
        for D in (10, 100):
            d0 = med * env(t, D) * 1000; loss = lambda K, I: d0 - d0 / (1 + 32 * K / (D * 1e3) ** 2) + I
            e = (age - b["tb"]) * 1000; r[f"early_m_per_Myr_{D}km"] = loss(b["kappa_early"] * e, 0) / e
            L = b["tb"] * 1000; r[f"late_nm_per_yr_{D}km"] = min(d0, loss(b["kappa_late"] * L, b["eps_infill"] * L)) / L * 1000
        for D in (1, 2, 3): r[f"q_{D}km_after_tb"] = med / (1 + 32 * b["kappa_late"] * b["tb"] * 1000 / (D * 1e3) ** 2) - b["eps_infill"] * b["tb"] / env(t, D)
    R["fits"][t] = r
d = json.load(open(f"{a.fits}/sim_score_fit_eq_mola5.json")); o = d["obs"]
R["obs"] = {"sfd": o["sfd"], "qfrac": (np.array(o["qhist"]) / sum(o["qhist"])).round(4).tolist(), "n_q": sum(o["qhist"]), "sfrac_12": (np.array(o["shist"][0]) / sum(o["shist"][0])).round(4).tolist(), "n_scores": float(sum(map(sum, o["shist"]))), "beta_lnD": d["beta_lnD"]}
R["model_qfrac"] = {"with_scores": np.round(d["fit"]["qfrac"], 4).tolist(), "without_scores": np.round(d["fit_without_scores"]["qfrac"], 4).tolist()}; R["model_sfrac_12_without_scores"] = np.round(d["fit_without_scores"]["sfrac"][0], 4).tolist()
c = json.load(open(f"{a.fits}/sim_score_fit_eq_const.json")); R["constant_rate"] = {"best_without_scores": c["best_without_scores"], "dev": {k: c["fit_without_scores"][k] for k in ("dev_sfd", "dev_q")}}
T = [R["fits"][t] for t in TWELVE]; rng = lambda k: [round(min(x[k] for x in T), 3), round(max(x[k] for x in T), 3)]
R["range_of_12"] = {k: rng(k) for k in T[0] if isinstance(T[0][k], float)} | {f"{s}{k}": [min(x[s][k] for x in T), max(x[s][k] for x in T)] for s in ("best", "best_without_scores") for k in ("kappa_early", "kappa_late", "eps_infill")}
json.dump(R, open(a.json, "w"), indent=1); print(json.dumps({k: v for k, v in R.items() if k != "fits"}, indent=1)); [print(t, {k: (round(v, 3) if isinstance(v, float) else v) for k, v in r.items()}) for t, r in R["fits"].items()]
