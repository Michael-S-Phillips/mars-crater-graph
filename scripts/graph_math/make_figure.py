"""Figure for the graph-mathematics prototypes."""
import json, os, sys
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")); sys.path.insert(0, ROOT)
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt, numpy as np
from mcgraph.style import *
plt.rcParams.update({"font.size": 9, "axes.edgecolor": MUTED, "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False})
R = json.load(open(f"{ROOT}/outputs/graph_math/survey.json")); fig, ax = plt.subplots(1, 3, figsize=(11.5, 3.6), constrained_layout=True)
o = R["order_known"]; v = [100 * o["craters_10km"]["graph_fraction_of_pairs"], 100 * o["craters_10km"]["age_model_pairs_at_95pct"]]
ax[0].bar([0, 1], v, width=.5, color=[YOUNGER, OLDER]); ax[0].set_yscale("log"); ax[0].set_ylim(3e-4, 40); ax[0].set_xticks([0, 1], ["superposition\nalone", "age surface\n(≥95% sure)"])
for i, q in enumerate(v): ax[0].text(i, q * 1.25, f"{q:.2g}%", ha="center", color=INK2)
ax[0].set_ylabel("Pairs of craters ≥10 km in known order, %"); ax[0].set_title("a  How much of the order is known", loc="left", fontsize=9)
c = R["connectivity"]; x = [1.0] + [float(k[15:-1]) for k in c if k.startswith("plus_ejecta")]; y = [100 * c["plus_unresolved_overlaps"]["largest_fraction"]] + [100 * c[k]["largest_fraction"] for k in c if k.startswith("plus_ejecta")]
ax[1].plot(x, y, "-o", color=OLDER, lw=2, ms=6, mec="white"); ax[1].set_ylim(0, 25); ax[1].set_xlabel("Ejecta pairs linked out to this distance\n(radii of the larger crater)"); ax[1].set_ylabel("Craters in the largest cluster, %"); ax[1].set_title("b  Linking clusters through ejecta", loc="left", fontsize=9)
f = R["error_meter"]["flips"]["random"]; x = [100 * float(k) for k in f]; ax[2].plot(x, [q["p_no_cycle"] for q in f.values()], "-o", color=OLDER, lw=2, ms=6, mec="white"); ax[2].axhline(.05, color=MUTED, lw=1, ls="--"); ax[2].text(5, .07, "5%", ha="right", color=INK2)
ax[2].set_xlabel("Share of rim-overlap edges flipped at random, %"); ax[2].set_ylabel("Probability of finding zero cycles"); ax[2].set_ylim(0, 1); ax[2].set_title("c  Cycles as an error check", loc="left", fontsize=9)
fig.savefig(f"{ROOT}/figures/graph_math/fig_graph_math.png", dpi=200)
