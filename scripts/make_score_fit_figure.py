"""Figure: small-crater degradation scores against the degradation model.

  python scripts/make_score_fit_figure.py --out outputs --fig figures
"""
import argparse, json, os, sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ap = argparse.ArgumentParser()
ap.add_argument("--out", required=True); ap.add_argument("--fig", required=True)
a = ap.parse_args()
J = lambda t: json.load(open(os.path.join(a.out, f"sim_score_fit_{t}.json")))
g1t, bt, bc = J("grid1_trend"), J("best_trend"), J("best_clamp")
g2 = {c: pd.DataFrame(J(f"grid2_{c}")["grid"]) for c in ("trend", "clamp")}

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from mcgraph.style import INK, INK2, MUTED, GRID, OLDER, YOUNGER, FOURTH
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": MUTED,
                     "axes.labelcolor": INK2, "xtick.color": MUTED, "ytick.color": MUTED,
                     "axes.spines.top": False, "axes.spines.right": False})
fig, axs = plt.subplots(1, 4, figsize=(13, 3.6), gridspec_kw={"width_ratios": [1, 1, 1, 1.15]})
sb = np.array(bt["score_bins"]); sb[-1] = 1.0
xc = 0.5 * (sb[:-1] + sb[1:])
for b, (lo, hi) in enumerate(bt["small_bins"]):
    ax = axs[b]
    o = np.array(bt["obs"]["shist"][b]); o = o / o.sum()
    ax.bar(xc, o, width=0.092, color=GRID, label="observed (Noachian units)")
    ax.plot(xc, g1t["fit_without_scores"]["sfrac"][b], ls=(0, (4, 2)), color=MUTED, lw=1.8, marker="o", ms=3,
            label="depth fit only: κ_late = 0.3")
    ax.plot(xc, bt["fit"]["sfrac"][b], color=YOUNGER, lw=2, marker="o", ms=3.5,
            label="with scores, size-trend calibration: κ_late = 70")
    ax.plot(xc, bc["fit"]["sfrac"][b], color=OLDER, lw=1.5, ls=(0, (1, 1.5)), marker="s", ms=3,
            label="with scores, clamped calibration: κ_late = 20")
    ax.set_xlim(0, 1); ax.set_ylim(0, 0.66 if b == 0 else 0.5)
    ax.set_xlabel("Rim degradation score")
    if b == 0:
        ax.set_ylabel("Fraction of craters")
    ax.set_title(f"{'abc'[b]}  Craters {lo}–{hi} km", loc="left", fontsize=9.5, color=INK)
    ax.grid(axis="y", color=GRID, lw=0.6); ax.set_axisbelow(True)
axs[0].legend(fontsize=6.5, frameon=False, loc="upper left")

ax = axs[3]
cols = {"1_2": YOUNGER, "2_3": OLDER, "3_5": FOURTH}
for calib, ke, ls in (("trend", 79191.0, "-"), ("clamp", 99661.8, (0, (4, 2)))):
    G = g2[calib]
    G = G[(np.isclose(G.kappa_early, ke)) & (G.eps_infill == 0)].sort_values("kappa_late")
    for k, col in cols.items():
        d = G[f"dev_score_{k}"].to_numpy()
        ax.plot(G.kappa_late, d - d.min(), color=col, ls=ls, lw=1.8, marker="o", ms=3)
ax.set_xscale("log"); ax.set_yscale("symlog", linthresh=100); ax.set_ylim(0, 1e5)
ax.set_xlabel("κ_late (m²/Myr)"); ax.set_ylabel("Score deviance above its minimum")
for k, col in cols.items():
    lo, hi = k.split("_")
    ax.plot([], [], color=col, lw=1.8, label=f"{lo}–{hi} km")
ax.plot([], [], color=MUTED, lw=1.8, label="size-trend calibration")
ax.plot([], [], color=MUTED, lw=1.8, ls=(0, (4, 2)), label="clamped calibration")
ax.legend(fontsize=6.5, frameon=False, loc="upper center", ncol=2)
ax.set_title("d  Late diffusivity preferred by each size", loc="left", fontsize=9.5, color=INK)
ax.grid(axis="y", color=GRID, lw=0.6); ax.set_axisbelow(True)
fig.tight_layout()
fig.savefig(os.path.join(a.fig, "fig_score_fit.png"), dpi=200)
print("written")
