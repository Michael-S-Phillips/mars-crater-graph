"""Figures 2-5 of the degradation paper, from craters within 30 degrees of the equator.

  python scripts/paper2/make_equatorial_figures.py --fits outputs/equatorial --crosscut outputs/equatorial/crosscut.json --fig figures/paper2

Fits are the sim_score_fit_eq_*.json files written by scripts/sim_score_fit.py --lat 0,30 --area-n 3.558e7.
"""
import argparse, json, os, sys
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", ".."))
from mcgraph.style import INK, INK2, MUTED, GRID, OLDER, YOUNGER, FOURTH
ap = argparse.ArgumentParser(); [ap.add_argument(k, required=True) for k in ("--fits", "--crosscut", "--fig")]; a = ap.parse_args(); os.makedirs(a.fig, exist_ok=True)
J = lambda t: json.load(open(f"{a.fits}/sim_score_fit_eq_{t}.json")); DASH = (0, (4, 2)); KL = "κ_late (m²/Myr)"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": MUTED, "axes.labelcolor": INK2, "xtick.color": MUTED, "ytick.color": MUTED, "axes.spines.top": False, "axes.spines.right": False})
def grid(ax, axis="y"): ax.grid(axis=axis, color=GRID, lw=.6); ax.set_axisbelow(True)
def title(ax, s): ax.set_title(s, loc="left", fontsize=9.5, color=INK)
def done(fig, nm): fig.tight_layout(); fig.savefig(f"{a.fig}/{nm}", dpi=200, facecolor="white"); plt.close(fig)
def num(v): return f"{v:g}"
m5, cl, co = J("mola5"), J("mola5_clamp"), J("const"); kb, k0, kc = (m5["best"]["kappa_late"], m5["best_without_scores"]["kappa_late"], cl["best"]["kappa_late"])

# Figure 2: sizes and depths, without the scores
fig, axs = plt.subplots(1, 2, figsize=(8.6, 3.8)); ax = axs[0]; b = np.array(m5["bins_km"]); c = np.sqrt(b[:-1] * b[1:]); f0, fc = m5["fit_without_scores"], co["fit_without_scores"]
ax.axvspan(1, 2, color=GRID, alpha=.5, lw=0); ax.text(1.05, 8, "1–2 km: thinned to\nobserved, not fitted", fontsize=6.5, color=INK2)
ax.plot(c, m5["obs"]["sfd"], "s", color=INK, ms=5, label="observed", zorder=3); ax.plot(c, f0["sfd"], "-o", color=YOUNGER, ms=3.5, lw=2, label="diffusive degradation"); ax.plot(c, fc["sfd"], ls="--", color=OLDER, lw=1.5, label="uniform depth loss")
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xticks([1, 4, 16, 64, 256]); ax.set_xticklabels(["1", "4", "16", "64", "256"]); ax.minorticks_off(); ax.set_xlabel("Crater diameter (km)"); ax.set_ylabel("Craters per factor-of-2 diameter bin"); ax.legend(fontsize=7, frameon=False, loc="upper right"); title(ax, "a  Size-frequency distribution"); grid(ax)
ax = axs[1]; q = np.array(m5["q_bins"]); q[-1] = 1.2; w = np.diff(q); qc = .5 * (q[:-1] + q[1:]); o = np.array(m5["obs"]["qhist"]); ax.bar(qc, o / o.sum() / w, width=w * .92, color=GRID, label="observed (MOLA depths)")
ax.plot(qc, np.array(f0["qfrac"]) / w, "-o", color=YOUNGER, ms=3.5, lw=2, label="diffusive degradation"); ax.plot(qc, np.array(fc["qfrac"]) / w, "--", color=OLDER, lw=1.5, label="uniform depth loss"); ax.set_xlim(0, 1.2); ax.set_ylim(0, 2.0); ax.set_xlabel("Depth ÷ fresh depth (craters ≥5 km)"); ax.set_ylabel("Probability density"); ax.legend(fontsize=7, frameon=False, loc="upper right"); title(ax, "b  Relative crater depth"); grid(ax)
done(fig, "fig_fit_equatorial.png")

# Figure 3: scores of craters 1-5 km
fig, axs = plt.subplots(1, 4, figsize=(13, 3.6), gridspec_kw={"width_ratios": [1, 1, 1, 1.15]}); s = np.array(m5["score_bins"]); s[-1] = 1; x = .5 * (s[:-1] + s[1:])
for i, (lo, hi) in enumerate(m5["small_bins"]):
    ax = axs[i]; o = np.array(m5["obs"]["shist"][i]); ax.bar(x, o / o.sum(), width=.092, color=GRID, label="observed")
    ax.plot(x, f0["sfrac"][i], ls=DASH, color=MUTED, lw=1.8, marker="o", ms=3, label=f"without scores: κ_late = {num(k0)}"); ax.plot(x, m5["fit"]["sfrac"][i], color=YOUNGER, lw=2, marker="o", ms=3.5, label=f"with scores, size trend: κ_late = {num(kb)}"); ax.plot(x, cl["fit"]["sfrac"][i], color=OLDER, lw=1.5, ls=(0, (1, 1.5)), marker="s", ms=3, label=f"with scores, clamped: κ_late = {num(kc)}")
    ax.set_xlim(0, 1); ax.set_ylim(0, .78 if i == 0 else .62); ax.set_xlabel("Rim degradation score"); title(ax, f"{'abc'[i]}  Craters {lo}–{hi} km"); grid(ax)
axs[0].set_ylabel("Fraction of craters"); axs[0].legend(fontsize=6.5, frameon=False, loc="upper left"); ax = axs[3]
for d, ls in ((m5, "-"), (cl, DASH)):
    g = pd.DataFrame(d["grid"]); g = g[np.isclose(g.kappa_early, d["best"]["kappa_early"]) & np.isclose(g.eps_infill, d["best"]["eps_infill"])].sort_values("kappa_late")
    for k, col, mk in (("1_2", YOUNGER, "o"), ("2_3", OLDER, "s"), ("3_5", FOURTH, "^")): y = g[f"dev_score_{k}"]; ax.plot(g.kappa_late, y - y.min(), color=col, ls=ls, lw=1.6, marker=mk, ms=3.5)
for k, col, mk in (("1–2 km", YOUNGER, "o"), ("2–3 km", OLDER, "s"), ("3–5 km", FOURTH, "^")): ax.plot([], [], color=col, marker=mk, ms=3.5, lw=1.6, label=k)
ax.plot([], [], color=MUTED, label="size trend"); ax.plot([], [], color=MUTED, ls=DASH, label="clamped"); ax.set_xscale("log"); ax.set_yscale("symlog", linthresh=100); ax.set_ylim(0, 3e6); ax.set_xlabel(KL); ax.set_ylabel("Score deviance above its minimum"); ax.legend(fontsize=6.5, frameon=False, loc="upper center", ncol=2); title(ax, "d  Late diffusivity preferred by size"); grid(ax)
done(fig, "fig_scores_equatorial.png")

# Figure 4: misfit against late diffusivity
fig, axs = plt.subplots(1, 2, figsize=(9.4, 3.8), sharex=True)
for t, nm, col, mk in (("mola5", "MOLA, 0.28D^0.51, ≥5 km", MUTED, "D"), ("mola5_p90", "MOLA, 0.306D^0.532, ≥5 km", OLDER, "s"), ("mesa5", "MESA, 0.358D^0.515, ≥5 km", YOUNGER, "o"), ("mesa3_20", "MESA, 0.358D^0.515, 3–20 km", FOURTH, "^")):
    g = pd.DataFrame(J(t)["grid"])
    for ax, k in zip(axs, ("dev_noscore", "dev")): p = g.groupby("kappa_late")[k].min(); ax.plot(p.index, 100 * (p / p.min() - 1), color=col, lw=2, marker=mk, ms=5, label=nm)
for ax, tt, top in zip(axs, ("a  Depths and crater density only", "b  Depths, density, and degradation scores"), (100, 300)): ax.set_xscale("log"); ax.set_xticks([.3, 1, 3, 10, 30, 100, 200]); ax.set_xticklabels(["0.3", "1", "3", "10", "30", "100", "200"]); ax.minorticks_off(); ax.set_ylim(-.02 * top, top); ax.set_xlabel(KL); title(ax, tt); grid(ax)
axs[0].set_ylabel("Misfit above its minimum (%)"); axs[0].legend(fontsize=7, frameon=False, loc="upper center"); done(fig, "fig_kappa_equatorial.png")

# Figure 5: variants and the crosscut contrast
V = [("mola5", "Baseline: diffusion, step at 3.7 Ga"), ("sens_ejfill", "+ partial ejecta fill"), ("sens_torn085", "Deeper fresh depth (median 0.85)"), ("sens_torn", "Deeper fresh depth (median 1.0)"), ("sens_ramp", "Gradual decline (0.3 Gyr wide)"), ("sens_linear", "Early infill in place of diffusion")]
T = [t for t in ("mola5", "mola5_20", "mola5b", "mola5_p90", "mola5_20_p90", "mesa5", "mesa5_20", "mesa3", "mesa3_20", "mesa3_20_corr", "mesa3_corr", "mesa3_fm80")]; kt = [J(t)["best"]["kappa_late"] for t in T]
X = json.load(open(a.crosscut))["all_depths_present"]; lo, hi = min(X[s]["all"]["ci95"][0] for s in ("mola", "mesa")), max(X[s]["all"]["ci95"][1] for s in ("mola", "mesa")); fig, axs = plt.subplots(1, 2, figsize=(11, 3.9)); Y = np.arange(len(V))[::-1]; top = Y[0] + .45
axs[0].axvspan(min(kt) * .97, max(kt) * 1.03, color=GRID, alpha=.9, lw=0); axs[0].text(np.sqrt(min(kt) * max(kt)), top, "range of the\n12 fits with scores", fontsize=7, color=INK2, ha="center", va="bottom")
for (t, lab), yy in zip(V, Y):
    d = J(t); k, f = d["best"]["kappa_late"], d["fit"]["xcut_frac"]; axs[0].plot(k, yy, "o", color=YOUNGER, ms=7, mec="white"); axs[0].text(k * 1.12, yy, num(k), va="center", fontsize=7.5, color=INK2)
    axs[1].plot(f, yy, "o", color=OLDER if t == "sens_linear" else YOUNGER, ms=7, mec="white"); axs[1].text(f + .008, yy + .18, f"{f:.2f}", fontsize=7.5, color=INK2); print(t, d["best"], round(f, 3), round(d["fit"]["dev_sfd"] + d["fit"]["dev_q"] + d["fit"]["dev_score"]))
ax = axs[0]; ax.set_xscale("log"); ax.set_xlim(1, 200); ax.set_xticks([1, 3, 10, 30, 100]); ax.set_xticklabels(["1", "3", "10", "30", "100"]); ax.minorticks_off(); ax.set_yticks(Y); ax.set_yticklabels([v[1] for v in V], fontsize=8); ax.set_xlabel("Fitted late diffusivity, κ_late (m²/Myr)"); title(ax, "a  Post-3.7 Ga degradation rate")
ax = axs[1]; ax.axvspan(lo, hi, color=GRID, alpha=.9, lw=0); ax.text((lo + hi) / 2, top, "observed\n(95% interval)", fontsize=7, color=INK2, ha="center", va="bottom"); ax.axvline(.72, color=INK2, lw=1, ls=(0, (3, 2))); ax.text(.715, top, "Kite (2015b),\nSinus Sabaeus", fontsize=7, color=INK2, ha="right", va="bottom"); ax.set_xlim(.45, .95); ax.set_yticks(Y); ax.set_yticklabels([]); ax.set_xlabel("Overlapping pairs ≥10 km with the younger crater deeper"); title(ax, "b  Crosscut depth contrast")
for ax in axs: ax.set_ylim(-.6, Y[0] + 1.2); grid(ax, "x")
done(fig, "fig_sensitivity_equatorial.png"); print("12 fits", dict(zip(T, kt)))
