"""Figure: sensitivity of the degradation fit (fitted rates and crosscut depth contrast).

  python scripts/paper2/make_sensitivity_figure.py --out outputs --fig figures/paper2

Differs from scripts/make_sensitivity_figure.py: no depth-only bound (it depends on the fresh-depth
relation, see outputs/mesa/SUMMARY.md) and the crosscut fraction measured with each partner masked.
"""
import argparse, json, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ap = argparse.ArgumentParser(); ap.add_argument("--out", required=True); ap.add_argument("--fig", required=True)
a = ap.parse_args()
V = [("sens_base", "Baseline: diffusion, step at 3.7 Ga"),
     ("sens_ejfill2", "+ partial ejecta fill"),
     ("sens_torn085b", "Deeper fresh depth (median 0.85)"),
     ("sens_tornb", "Deeper fresh depth (median 1.0)"),
     ("sens_ramp", "Gradual decline (0.3 Gyr wide)"),
     ("sens_linear", "Early infill in place of diffusion")]
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", ".."))
from mcgraph.style import INK, INK2, MUTED, GRID, OLDER, YOUNGER
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": MUTED,
                     "axes.labelcolor": INK2, "xtick.color": MUTED, "ytick.color": MUTED,
                     "axes.spines.top": False, "axes.spines.right": False})
fig, axs = plt.subplots(1, 2, figsize=(11, 3.9), gridspec_kw={"width_ratios": [1, 1]})
ypos = np.arange(len(V))[::-1]
rows = []
for (tag, lab), yy in zip(V, ypos):
    j = json.load(open(os.path.join(a.out, f"sim_score_fit_{tag}.json")))
    b, F = j["best"], j["fit"]
    rows.append((lab, b, F["xcut_frac"], F["dev_sfd"] + F["dev_q"] + F["dev_score"]))
    ax = axs[0]
    ax.plot(b["kappa_late"], yy, "o", color=YOUNGER, ms=7, mec="white")
    ax.text(b["kappa_late"] * 1.12, yy, f"{b['kappa_late']:.0f}", va="center", fontsize=7.5, color=INK2)
    ax = axs[1]
    ax.plot(F["xcut_frac"], yy, "o", color=OLDER if tag == "sens_linear" else YOUNGER, ms=7, mec="white")
    ax.text(F["xcut_frac"] + 0.008, yy + 0.18, f"{F['xcut_frac']:.2f}", fontsize=7.5, color=INK2)
ax = axs[0]
ax.axvspan(70, 100, color=GRID, alpha=0.8, lw=0)
ax.text(66, ypos[0] + 0.45, "range of the\n12 fits with scores", fontsize=7, color=INK2, va="bottom", ha="right")
ax.set_xscale("log"); ax.set_xlim(10, 600)
ax.set_yticks(ypos); ax.set_yticklabels([r[0] for r in rows], fontsize=8)
ax.set_xlabel("Fitted late diffusivity, κ_late (m²/Myr)")
ax.set_title("a  Post-3.7 Ga degradation rate", loc="left", fontsize=9.5, color=INK)
ax = axs[1]
ax.axvspan(0.78, 0.82, color=GRID, alpha=0.9, lw=0)
ax.axvline(0.72, color=INK2, lw=1, ls=(0, (3, 2)))
ax.text(0.715, ypos[0] + 0.45, "Kite (2015b),\nSinus Sabaeus", fontsize=7, color=INK2, va="bottom", ha="right")
ax.text(0.80, ypos[0] + 0.45, "observed\n(95% interval)", fontsize=7, color=INK2, va="bottom", ha="center")
ax.set_xlim(0.45, 0.9); ax.set_yticks(ypos); ax.set_yticklabels([])
ax.set_ylim(ypos[-1] - 0.6, ypos[0] + 1.2); axs[0].set_ylim(ypos[-1] - 0.6, ypos[0] + 1.2)
ax.set_xlabel("Overlapping pairs ≥10 km with the younger crater deeper")
ax.set_title("b  Crosscut depth contrast", loc="left", fontsize=9.5, color=INK)
for axx in axs:
    axx.grid(axis="x", color=GRID, lw=0.6); axx.set_axisbelow(True)
fig.tight_layout()
fig.savefig(os.path.join(a.fig, "fig_sensitivity.png"), dpi=200)
for r in rows: print(r[0], r[1], round(r[2], 3), round(r[3]))
