"""Figure: crater depth, best-fit late diffusivity, and the crosscut test by |latitude|.

  python scripts/latitude/make_figure.py
"""
import json, os, sys
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."); sys.path.insert(0, ROOT)
from mcgraph.style import OLDER, YOUNGER, THIRD, FOURTH, INK2, MUTED, GRID
plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": MUTED}); L = f"{ROOT}/outputs/latitude"
fig, ax = plt.subplots(1, 3, figsize=(10.2, 3.2), constrained_layout=True)
n = pd.read_csv(f"{ROOT}/outputs/nodes.csv.gz", low_memory=False, usecols=["node", "lat", "D_km", "unit_period"]).merge(pd.read_parquet(f"{ROOT}/outputs/mesa/mesa_depths.parquet").query("cover > .9")[["node", "depth_km"]], on="node")
n = n[(n.unit_period == "N") & (n.depth_km > 0)]; n["dd"] = n.depth_km / n.D_km; al = n.lat.abs(); E = np.arange(0, 80, 10)
for (lo, hi), c, m in zip(((3, 5), (5, 10), (10, 20), (20, 50)), (OLDER, THIRD, FOURTH, YOUNGER), "osD^"):
    y = [n.dd[(n.D_km >= lo) & (n.D_km < hi) & (al >= u) & (al < u + 10)].median() for u in E[:-1]]; ax[0].plot(E[:-1] + 5, y, color=c, marker=m, ms=4, lw=1.6, label=f"{lo}–{hi} km")
ax[0].set(xlabel="|Latitude| (°)", ylabel="Median depth / diameter (MESA)", ylim=(0, None), xlim=(0, 70), title="(a) Craters on Noachian units"); ax[0].legend(frameon=False)
for (t, t2, lab, c) in ((("lat0_mola5_fine", "lat0_mola5"), ("lat0_mesa3_fine", "lat0_mesa3"), "0–30°", OLDER), (("lat30_mola5",), ("lat30_mesa3",), "30–50°", THIRD), (("lat50_mola5_ext", "lat50_mola5"), ("lat50_mesa3",), ">50°", YOUNGER)):
    for tags, ls in ((t, "-"), (t2, "--")):
        g = pd.concat([pd.DataFrame(json.load(open(f"{L}/sim_score_fit_{x}.json"))["grid"]) for x in tags if os.path.exists(f"{L}/sim_score_fit_{x}.json")]); v = (g.dev_sfd + g.dev_q + g.dev_score).groupby(g.kappa_late).min(); v = v[v.index >= 1]; k = v.idxmin(); top = (v.min())
        ax[1].plot(v.index, v / top, ls=ls, color=c, lw=1.5, label=lab if ls == "-" else None); ax[1].plot(k, 1, "o", color=c, ms=5)
ax[1].axvspan(70, 100, color=GRID, zorder=0); ax[1].text(112, 7.4, "fit to all latitudes", va="top", color=INK2, fontsize=7); ax[1].text(112, 6.8, "solid MOLA, dashed MESA", va="top", color=INK2, fontsize=7)
ax[1].set(xscale="log", xlabel="Late diffusivity (m²/Myr)", ylabel="Misfit / smallest misfit in band", ylim=(.8, 7.5), title="(b) Fit by latitude band"); ax[1].legend(frameon=False, loc="upper left")
C = json.load(open(f"{L}/checks.json")); bands = ["0-30", "30-50", "50-90"]
for s, o, c in (("mola", -.07, OLDER), ("mesa", .07, YOUNGER)):
    r = [C["crosscut_masked"][f"{s} p50 all {b}"] for b in bands]; y = np.array([v[1] for v in r]); e = np.array([v[2] for v in r]); ax[2].errorbar(np.arange(3) + o, y, yerr=[y - e[:, 0], e[:, 1] - y], fmt="o", color=c, ms=5, lw=1.5, label=f"Observed, {s.upper()}")
f = C["late_loss_nm_per_yr"]; mo = [[f[x]["model_crosscut"] for x in t] for t in (("lat0_mola5_fine", "lat0_mesa3_fine"), ("lat30_mola5", "lat30_mesa3"), ("lat50_mola5_ext", "lat50_mesa3"))]
ax[2].vlines(range(3), [min(m) - .004 for m in mo], [max(m) + .004 for m in mo], color=MUTED, lw=9, label="Diffusion model"); ax[2].axhline(.5, color=GRID, lw=1)
ax[2].set(xticks=range(3), xticklabels=["0–30°", "30–50°", ">50°"], xlim=(-.4, 2.4), ylim=(.45, .95), xlabel="|Latitude|", ylabel="Share with younger crater\nrelatively deeper", title="(c) Overlapping pairs ≥10 km"); ax[2].legend(frameon=False, loc="upper right", fontsize=7)
fig.savefig(f"{ROOT}/figures/latitude/fig_latitude.png", dpi=220)
