"""Stacked interior model ages of craters 10-100 km binned by degradation score.

  python scripts/make_score_age_figure.py --out outputs --fig figures \
      --scores work/crater_state_1_100km_1027.csv.gz

The scores are J. Fang's rim degradation scores (0 = most degraded, 1 = freshest).
Interior counts of craters >= 3 km (interior_counts.parquet) are stacked within each
score bin, as for the rim degradation classes in Table 4. Writes
outputs/score_stacked_ages.csv and figures/fig_score_ages.png.
"""
import argparse, os, sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from mcgraph.ages import t_of_n1

ap = argparse.ArgumentParser()
ap.add_argument("--out", required=True); ap.add_argument("--fig", required=True)
ap.add_argument("--scores", required=True)
ap.add_argument("--dmin", default="3")
a = ap.parse_args()

r = pd.read_parquet(os.path.join(a.out, "interior_counts.parquet"))
n = pd.read_csv(os.path.join(a.out, "nodes.csv.gz"), low_memory=False)
sc = pd.read_csv(a.scores)
r = r.join(n[["DEG_RIM"]])
r = r.reset_index().merge(sc[["crater_id", "deg_rim_score"]], left_on="CRATER_ID", right_on="crater_id", how="left")
h = r[(r.D_km >= 10) & (r.D_km <= 100)].dropna(subset=["deg_rim_score"]).copy()
K, L = f"k_{a.dmin}", f"L_{a.dmin}"
rng = np.random.default_rng(0)


def stack(g):
    k, lam = g[K].to_numpy(), g[L].to_numpy()
    tau = k.sum() / lam.sum()
    if k.sum() == 0:  # one-sided 95% Poisson upper limit
        return {"n": len(g), "k": 0, "tau": 0.0, "lo": 0.0, "hi": 3.0 / lam.sum()}
    bs = [k[i].sum() / lam[i].sum() for i in (rng.integers(0, len(g), len(g)) for _ in range(500))]
    lo, hi = np.quantile(bs, [0.025, 0.975])
    return {"n": len(g), "k": int(k.sum()), "tau": tau, "lo": lo, "hi": hi}


rows = []
edges = np.round(np.arange(0, 1.01, 0.1), 2)
for lo_, hi_ in zip(edges[:-1], edges[1:]):
    g = h[(h.deg_rim_score >= lo_) & ((h.deg_rim_score < hi_) | (hi_ == 1.0))]
    st = stack(g)
    rows.append({"group": "score", "lo_score": lo_, "hi_score": hi_, "mean_score": g.deg_rim_score.mean(),
                 "median_D_km": g.D_km.median(), **st})
for c in (1, 2, 3, 4):
    g = h[h.DEG_RIM == c]
    m = g.deg_rim_score.median()
    rows.append({"group": f"class{c}", "mean_score": g.deg_rim_score.mean(), "median_D_km": g.D_km.median(), **stack(g)})
    for half, gg in (("low", g[g.deg_rim_score < m]), ("high", g[g.deg_rim_score >= m])):
        rows.append({"group": f"class{c}_{half}", "mean_score": gg.deg_rim_score.mean(),
                     "median_D_km": gg.D_km.median(), **stack(gg)})
T = pd.DataFrame(rows)
for c in ("tau", "lo", "hi"):
    T[f"T_{c}"] = [float(t_of_n1(v)) if v > 0 else 0.0 for v in T[c]]
T.to_csv(os.path.join(a.out, "score_stacked_ages.csv"), index=False)
print(T[["group", "lo_score", "n", "k", "T_tau", "T_lo", "T_hi", "median_D_km"]].round(3).to_string())

INK, INK2, MUTED, GRID, BLUE = "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#2a78d6"
DEG = {1: "#0d366b", 2: "#1c5cab", 3: "#3987e5", 4: "#86b6ef"}
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": MUTED,
                     "axes.labelcolor": INK2, "xtick.color": MUTED, "ytick.color": MUTED,
                     "axes.spines.top": False, "axes.spines.right": False})
fig, axs = plt.subplots(1, 2, figsize=(10, 3.9), gridspec_kw={"width_ratios": [1.35, 1]})
ax = axs[0]
S = T[T.group == "score"]
x = (S.lo_score + S.hi_score).to_numpy() / 2
for xx, row in zip(x, S.itertuples()):
    if row.k == 0:
        ax.annotate("", (xx, row.T_hi - 0.12), (xx, row.T_hi), arrowprops=dict(arrowstyle="-|>", color=BLUE, lw=1.5))
        ax.plot(xx, row.T_hi, "_", color=BLUE, ms=10, mew=2)
        continue
    ax.plot([xx, xx], [max(row.T_lo, 2.5), row.T_hi], color=BLUE, lw=1.5, clip_on=True)
    ax.plot(xx, row.T_tau, "o", color=BLUE, ms=6, mec="white", mew=1)
ax.text(x[-1], S.T_hi.iloc[-1] - 0.16, "no craters ≥3 km\n(95% upper limit)", fontsize=7, color=INK2, ha="center", va="top")
for c in (1, 2, 3, 4):
    row = T[T.group == f"class{c}"].iloc[0]
    ax.plot(row.mean_score, row.T_tau, "s", color=MUTED, ms=6, mec="white", mew=1, zorder=4)
    ax.text(row.mean_score - 0.015, row.T_tau + 0.035, f"class {c}", fontsize=7, color=MUTED, ha="right")
ax.set_xlim(0, 1); ax.set_ylim(2.5, 3.9)
ax.set_xlabel("Rim degradation score (0 = most degraded, 1 = freshest)")
ax.set_ylabel("Stacked interior model age (Ga)")
ax.set_title("a  Interior age by degradation score", loc="left", fontsize=9.5, color=INK)
ax.plot([], [], "o", color=BLUE, label="score bins of 0.1 (95% bootstrap interval)")
ax.plot([], [], "s", color=MUTED, label="Robbins rim classes, at their mean score")
ax.legend(fontsize=7, frameon=False, loc="lower left")

ax = axs[1]
for i, c in enumerate((1, 2, 3, 4)):
    for j, half in enumerate(("low", "high")):
        row = T[T.group == f"class{c}_{half}"].iloc[0]
        xx = i + (j - 0.5) * 0.32
        mk = "o" if half == "low" else "D"
        if row.k == 0:
            continue
        ax.plot([xx, xx], [max(row.T_lo, 2.5), row.T_hi], color=DEG[c], lw=1.5)
        if row.T_tau >= 2.5:
            ax.plot(xx, row.T_tau, mk, color=DEG[c], ms=6, mec="white", mew=1)
        else:
            ax.annotate("", (xx, 2.5), (xx, 2.62), arrowprops=dict(arrowstyle="-|>", color=DEG[c], lw=1.5))
            ax.text(xx + 0.06, 2.56, f"{row.T_tau:.1f} Ga", fontsize=7, color=INK2)
ax.set_xticks(range(4)); ax.set_xticklabels(["1", "2", "3", "4"])
ax.set_xlabel("Robbins rim class (1 = most degraded)")
ax.set_ylim(2.5, 3.9); ax.set_xlim(-0.6, 3.6)
ax.plot([], [], "o", color=MUTED, label="lower-scoring half of the class")
ax.plot([], [], "D", color=MUTED, label="higher-scoring half")
ax.legend(fontsize=7, frameon=False, loc="lower left")
ax.set_title("b  Score separates ages within a class", loc="left", fontsize=9.5, color=INK)
for axx in axs:
    axx.grid(axis="y", color=GRID, lw=0.6); axx.set_axisbelow(True)
fig.tight_layout()
fig.savefig(os.path.join(a.fig, "fig_score_ages.png"), dpi=200)
print("written")
