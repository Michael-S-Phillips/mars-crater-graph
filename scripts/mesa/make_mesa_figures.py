"""Figures for the MESA analyses.

  python scripts/mesa/make_mesa_figures.py --mesa outputs/mesa --graph outputs --fig figures/mesa

fig_mesa_validation.png  MESA depths against HiRISE and MOLA
fig_mesa_rim_test.png    agreement of the rim-continuity vote with the rim-arc test
fig_mesa_kappa.png       misfit of the degradation model against late diffusivity
"""
import argparse, json, os, sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ap = argparse.ArgumentParser()
ap.add_argument("--mesa", required=True); ap.add_argument("--graph", required=True); ap.add_argument("--fig", required=True)
a = ap.parse_args(); os.makedirs(a.fig, exist_ok=True)
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", ".."))
from mcgraph.style import INK, INK2, MUTED, GRID, OLDER, YOUNGER, FOURTH
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": MUTED, "axes.labelcolor": INK2,
                     "xtick.color": MUTED, "ytick.color": MUTED, "axes.spines.top": False, "axes.spines.right": False})


def finish(fig, name):
    fig.tight_layout(); fig.savefig(os.path.join(a.fig, name), dpi=200, facecolor="white"); plt.close(fig)


def grid(ax, axis="y"):
    ax.grid(axis=axis, color=GRID, lw=0.6); ax.set_axisbelow(True)


# ---- depths against HiRISE and MOLA
h = pd.read_csv(os.path.join(a.mesa, "hirise_depths.csv")); h = h[(h.h_depth > 0) & (h.m_depth > 0)]; h["r"] = h.m_depth / h.h_depth
m = pd.read_parquet(os.path.join(a.mesa, "mola_mesa_depths.parquet")); m = m[(m.mola > 0.02) & (m.mesa > 0)]; m["r"] = m.mesa / m.mola
fig, axs = plt.subplots(1, 2, figsize=(9, 3.6))
for ax, t, col, bins, title in ((axs[0], h, YOUNGER, [1, 1.25, 1.5, 2, 3, 5, 5.5], "a  MESA / HiRISE depth, 143 craters"),
                                (axs[1], m, OLDER, [5, 7, 10, 14, 20, 30, 50, 80, 150], f"b  MESA / MOLA depth, {len(m):,} craters")):
    if len(t) < 1000:
        ax.plot(t.D_km, t.r, "o", ms=3.5, color="#bdbbb4", label="one crater")
    g = t.groupby(pd.cut(t.D_km, bins, right=False), observed=True).r.quantile([.16, .5, .84]).unstack()
    x = np.sqrt(np.array([i.left * i.right for i in g.index]))
    ax.errorbar(x, g[.5], yerr=[g[.5] - g[.16], g[.84] - g[.5]], fmt="o-", color=col, lw=2, ms=5, elinewidth=1.3, label="median and 16–84% range")
    ax.axhline(1, color=INK2, lw=0.8); ax.set_xscale("log"); ax.set_xlabel("Crater diameter (km)"); grid(ax)
    ax.set_title(title, loc="left", fontsize=9.5, color=INK)
axs[0].axvspan(0.95, 3, color=GRID, alpha=0.5, lw=0); axs[0].text(1.02, 1.5, "below 3 km: not used", fontsize=7.5, color=INK2)
axs[0].set_xlim(0.95, 6); axs[0].set_ylim(0, 1.6); axs[0].set_xticks([1, 2, 3, 5]); axs[0].set_xticklabels([1, 2, 3, 5]); axs[0].set_ylabel("Depth ratio")
axs[1].set_ylim(0.9, 1.4); axs[1].set_xticks([5, 10, 20, 50, 100]); axs[1].set_xticklabels([5, 10, 20, 50, 100])
for ax in axs:
    ax.minorticks_off(); ax.legend(fontsize=7, frameon=False, loc="lower right" if ax is axs[0] else "upper right")
finish(fig, "fig_mesa_validation.png")
print("HiRISE points above the axis:", int((h.r > 1.6).sum()))

# ---- rim test
c = json.load(open(os.path.join(a.mesa, "compare_graph.json")))["topo_by_size"][:-1]
lab = ["1–2", "2–3", "3–5", "5–10", "10–20", "≥20"]
fig, ax = plt.subplots(figsize=(6.2, 3.6))
for k, col, name, dx, mk in (("mola", MUTED, "MOLA", -0.24, "D"), ("mesa_catalog_centers", OLDER, "MESA, catalog centers", -0.08, "s"),
                             ("mesa_fitted_centers", FOURTH, "MESA, recentered", 0.08, "^"), ("mesa_offset_centers", YOUNGER, "MESA, constant offset (used)", 0.24, "o")):
    for i, r in enumerate(c):
        v = r[k]["vs_arc"]
        if v["n"]:
            ax.errorbar(i + dx, v["agree"], yerr=[[max(v["agree"] - v["ci95"][0], 0)], [max(v["ci95"][1] - v["agree"], 0)]], fmt=mk, color=col, ms=6, elinewidth=1.3, label=name)
hd, lb = ax.get_legend_handles_labels(); u = dict(zip(lb, hd)); ax.legend(u.values(), u.keys(), fontsize=7.5, frameon=False, loc="lower right")
ax.axvline(1.5, color=MUTED, lw=0.8, ls=(0, (3, 3))); ax.text(1.46, 0.46, "not used", ha="right", fontsize=7.5, color=INK2)
ax.set_xticks(range(len(lab))); ax.set_xticklabels(lab); ax.set_ylim(0.45, 1.02); grid(ax)
ax.set_xlabel("Diameter of the smaller crater (km)"); ax.set_ylabel("Agreement with the rim-arc test")
finish(fig, "fig_mesa_rim_test.png")

# ---- late diffusivity: what the depths alone and depths + scores prefer
J = lambda t: pd.DataFrame(json.load(open(os.path.join(a.mesa, f"sim_score_fit_{t}.json")))["grid"])
fig, axs = plt.subplots(1, 2, figsize=(9.4, 3.8), sharex=True)
for t, name, col, mk in (("mola5", "MOLA, published envelope, ≥5 km", MUTED, "D"), ("mola5_p90", "MOLA, envelope refit to MOLA, ≥5 km", OLDER, "s"),
                         ("mesa5", "MESA, envelope refit to MESA, ≥5 km", YOUNGER, "o"), ("mesa3_20", "MESA, 3–5, 5–10, 10–20 km bins", FOURTH, "^")):
    g = J(t)
    for ax, k in zip(axs, ("dev_noscore", "dev")):
        p = g.groupby("kappa_late")[k].min(); ax.plot(p.index, 100 * (p / p.min() - 1), color=col, lw=2, marker=mk, ms=5, label=name)
for ax, ttl, top in zip(axs, ("a  Depths and crater density only", "b  Depths, density, and degradation scores"), (55, 200)):
    ax.set_xscale("log"); ax.set_xticks([0.3, 3, 10, 30, 100, 200]); ax.set_xticklabels([0.3, 3, 10, 30, 100, 200]); ax.minorticks_off()
    ax.set_ylim(-top * 0.02, top); grid(ax); ax.set_xlabel("κ_late (m²/Myr)"); ax.set_title(ttl, loc="left", fontsize=9.5, color=INK)
axs[0].set_ylabel("Misfit above its minimum (%)"); axs[1].legend(fontsize=7, frameon=False, loc="center left", bbox_to_anchor=(0, 0.45))
finish(fig, "fig_mesa_kappa.png")
