"""Resurfacing figure: ages from large and small craters, the share of small craters kept,
and density by size band against the plains. Run after resurfacing_map.py and resurfacing_check.py."""
from common import *
from mcgraph.style import *
import json, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm
from landmarks import draw
plt.rcParams.update({"font.family": "Arial", "font.size": 8, "axes.edgecolor": MUTED, "text.color": INK, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2})
O = f"{ROOT}/outputs/age_surface"; c = pd.read_csv(f"{O}/resurfacing_cells.csv.gz"); R = json.load(open(f"{O}/resurfacing_check.json"))
tree = cKDTree(fibonacci_sphere(len(c)))
def fwd(lon, lat):
    p = np.radians(np.asarray(lat, float)); t = p.copy()
    for _ in range(40): t = t - (2 * t + np.sin(2 * t) - np.pi * np.sin(p)) / np.maximum(2 + 2 * np.cos(2 * t), 1e-9)
    return 2 * np.radians(lon) / np.pi * np.cos(t), np.sin(t)
X, Y = np.meshgrid(np.linspace(-2, 2, 1800), np.linspace(1, -1, 900)); ok = X ** 2 / 4 + Y ** 2 < 1; th = np.arcsin(Y)
la = np.degrees(np.arcsin(np.clip((2 * th + np.sin(2 * th)) / np.pi, -1, 1))); ln = np.clip(np.degrees(np.pi * X / (2 * np.maximum(np.cos(th), 1e-9))), -180, 180)
dist, ix = tree.query(lonlat_xyz(ln[ok], la[ok]), k=6); w = 1 / (dist + 1e-3) ** 2; w /= w.sum(1, keepdims=True); polar = np.abs(la[ok]) > 75
def grid(v): g = np.full(X.shape, np.nan); z = (v.to_numpy()[ix] * w).sum(1); z[polar] = np.nan; g[ok] = z; return g
fig = plt.figure(figsize=(7.2, 5.6))
def axm(box, v, t, cm, nm, ticks, lab):
    ax = fig.add_axes(box); ax.set_xlim(-2.03, 2.03); ax.set_ylim(-1.02, 1.02); ax.set_aspect("equal"); ax.axis("off"); ax.set_title(t, loc="left", fontsize=8.5)
    ax.add_patch(matplotlib.patches.Ellipse((0, 0), 4, 2, fc=GRID, ec="none", zorder=0)); im = ax.imshow(grid(v), extent=(-2, 2, -1, 1), cmap=cm, norm=nm); L = np.linspace(-90, 90, 181)
    for g in range(-120, 180, 60): ax.plot(*fwd(np.full(181, g), L), color="white", lw=.4, alpha=.6)
    for g in range(-60, 61, 30): ax.plot(*fwd(np.linspace(-180, 180, 181), np.full(181, g)), color="white", lw=.4, alpha=.6)
    for e in (-180, 180): ax.plot(*fwd(np.full(181, e), L), color=MUTED, lw=.8)
    draw(ax, fwd, 5.5)
    cb = fig.colorbar(im, cax=ax.inset_axes([.14, -.09, .72, .045]), orientation="horizontal", ticks=ticks); cb.set_label(lab, fontsize=7.5); cb.ax.tick_params(labelsize=7); cb.outline.set_visible(False); cb.ax.set_xticklabels([f"{q:g}" for q in ticks])
B = [0, 1, 2, 3, 3.4, 3.6, 3.7, 3.8, 3.9, 4.1]; nm = BoundaryNorm(B, 256)
axm([.01, .56, .48, .40], c.T_large_50, "a  Age from craters ≥8 km", sequential(), nm, B, "Model age, Ga")
axm([.51, .56, .48, .40], c.T_small_50, "b  Age from craters 2–5 km", sequential(), nm, B, "Model age, Ga")
BR = [.2, .33, .5, .75, 1.33, 2, 3, 5]; axm([.01, .07, .48, .40], c.kept_50, "c  Small craters still present (white = no loss)", diverging().reversed(), BoundaryNorm(BR, 256), BR, "2–5 km craters present / expected from ≥8 km")
ax = fig.add_axes([.60, .10, .37, .34]); x = [np.sqrt(a * min(b, 60)) for a, b in R["bands"]]
for g, col, nmx in (("early_H", THIRD, "early Hesperian"), ("late_N", RAMP[1], "late Noachian"), ("middle_N", RAMP[2], "middle Noachian"), ("early_N", RAMP[3], "early Noachian")):
    v = R["unflagged"][g]["vs_plains"]; ax.fill_between(x, v[2], v[3], color=col, alpha=.22, lw=0); ax.plot(x, v[0], color=col, lw=1.6, marker="o", ms=3, label=nmx)
ax.axhline(1, color=YOUNGER, lw=1.2); ax.text(1.15, 1.04, "plains = 1", color=INK2, fontsize=7.5); ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xticks([1, 2, 5, 10, 20], ["1", "2", "5", "10", "20"]); ax.minorticks_off(); ax.set_yticks([.2, .3, .5, 1, 1.5], ["0.2", "0.3", "0.5", "1", "1.5"])
ax.set_xlabel("Crater diameter, km"); ax.set_ylabel("Craters present / expected"); ax.legend(frameon=False, fontsize=7, loc="lower right"); ax.spines[["top", "right"]].set_visible(False); ax.set_title("d  Highland craters by size, relative to plains", loc="left", fontsize=8.5, x=-.2)
fig.savefig(f"{ROOT}/figures/age_surface/fig_resurfacing.png", dpi=220)
