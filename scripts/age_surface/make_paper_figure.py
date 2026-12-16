"""Draft headline figure for the age-surface paper: terrain ages, crater ages, and the
comparison with Lagain et al. (2022). Colors from mcgraph/style.py (dark rust = older)."""
from common import *
from mcgraph.style import *
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm
import rasterio, json
from landmarks import draw
plt.rcParams.update({"font.family": "Arial", "font.size": 8, "axes.edgecolor": MUTED, "text.color": INK, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2})
O = f"{ROOT}/outputs/age_surface"
a = rasterio.open(f"{O}/age_surface_loss.tif").read(1) / 1e3
c = pd.read_csv(f"{O}/crater_catalog_linked.csv.gz"); v = pd.read_csv(f"{O}/compare_lagain2022.csv"); R = json.load(open(f"{O}/compare_lagain2022.json")); RL = json.load(open(f"{O}/loss_model_tests.json"))["loss"]["lagain"]["expected"]
B = [0, .5, 1, 2, 3, 3.4, 3.6, 3.7, 3.8, 3.9, 4.1]; cm = sequential(); nm = BoundaryNorm(B, 256)
fig = plt.figure(figsize=(7.2, 9.0)); gs = fig.add_gridspec(3, 2, height_ratios=[1, 1, .62], hspace=.22, wspace=.55, left=.07, right=.89, top=.97, bottom=.06)
def fwd(lon, lat):
    """Mollweide (equal area), x in -2..2, y in -1..1."""
    p = np.radians(np.asarray(lat, float)); t = p.copy()
    for _ in range(40): t = t - (2 * t + np.sin(2 * t) - np.pi * np.sin(p)) / np.maximum(2 + 2 * np.cos(2 * t), 1e-9)
    return 2 * np.radians(lon) / np.pi * np.cos(t), np.sin(t)
def moll(a, w=2600):
    X, Y = np.meshgrid(np.linspace(-2, 2, w), np.linspace(1, -1, w // 2)); ok = X ** 2 / 4 + Y ** 2 < 1
    th = np.arcsin(Y); la = np.degrees(np.arcsin(np.clip((2 * th + np.sin(2 * th)) / np.pi, -1, 1))); ln = np.degrees(np.pi * X / (2 * np.maximum(np.cos(th), 1e-9)))
    r = np.clip(((90 - la) / .125).astype(int), 0, a.shape[0] - 1); k = np.clip(((np.clip(ln, -180, 180) + 180) / .125).astype(int), 0, a.shape[1] - 1)
    return np.where(ok, a[r, k], np.nan)
def axm(r, t, grid):
    ax = fig.add_subplot(gs[r, :]); ax.set_xlim(-2.08, 2.02); ax.set_ylim(-1.07, 1.02); ax.set_aspect("equal"); ax.axis("off"); ax.set_title(t, loc="left", fontsize=9)
    L = np.linspace(-90, 90, 181)
    for g in range(-120, 180, 60): ax.plot(*fwd(np.full(181, g), L), color=grid, lw=.4, alpha=.6, zorder=3)
    for g in range(-60, 61, 30):
        ax.plot(*fwd(np.linspace(-180, 180, 181), np.full(181, g)), color=grid, lw=.4, alpha=.6, zorder=3)
        x, y = fwd(-180., g); ax.text(float(x) - (.025 if abs(g) < 45 else .06), float(y) + .02 * np.sign(g), f"{abs(g)}°{'N' if g > 0 else 'S' if g < 0 else ''}", ha="right", va="center", fontsize=7, color=INK2)
    for g in (range(-120, 121, 60) if r == 0 else ()):                       # longitudes on the equator
        ax.text(float(fwd(g, 0.)[0]), -.02, f"{abs(g)}°{'E' if g > 0 else 'W' if g < 0 else ''}", ha="center", va="top", fontsize=6.5, color=INK, zorder=4, bbox=dict(fc="white", ec="none", alpha=.65, pad=.6))
    for e in (-180, 180): ax.plot(*fwd(np.full(181, e), L), color=MUTED, lw=.8, zorder=4)
    return ax
ax = axm(0, "a  Terrain model age", "white"); im = ax.imshow(moll(a), extent=(-2, 2, -1, 1), cmap=cm, norm=nm, interpolation="nearest")
ax2 = axm(1, "b  Linked craters whose age range is narrowed by at least a third", "white"); ax2.add_patch(matplotlib.patches.Ellipse((0, 0), 4, 2, fc=GRID, ec="none", zorder=0))
k = c[c.quality.isin(["A", "B", "B200"])].sort_values("D_km", ascending=False); lon = np.where(k.lon > 180, k.lon - 360, k.lon)
ax2.scatter(*fwd(lon, k.lat), s=np.clip(k.D_km / 8, .6, 60), c=k.T50, cmap=cm, norm=nm, lw=0)
for x in (ax, ax2): draw(x, fwd)
for x in (ax, ax2): cb = fig.colorbar(im, cax=x.inset_axes([1.015, .08, .02, .84]), ticks=B); cb.set_label("Model age, Ga"); cb.outline.set_visible(False)
ax = fig.add_subplot(gs[2, 0]); n = c.groupby(pd.cut(c.D_km, [1, 3, 10, 20, 50, 200], right=False), observed=True).quality.value_counts(normalize=True).unstack().fillna(0) * 100
y = np.arange(len(n)); ax.bar(y, n.A, .6, color=OLDER, label="at least a half"); ax.bar(y, n.B, .6, bottom=n.A, color=THIRD, label="a third to a half", edgecolor="white", lw=1)
ax.set_xticks(y, ["1–3", "3–10", "10–20", "20–50", "50–200"]); ax.set_xlabel("Crater diameter, km"); ax.set_ylabel("Linked craters, %"); ax.set_ylim(0, 80); ax.legend(title="Range narrowed by", frameon=False, loc="upper left", fontsize=7.5, title_fontsize=7.5); ax.set_title("c  What counts and order add", loc="left", fontsize=9)
for i, t in enumerate(n.A + n.B): ax.text(i, t + 1.5, f"{t:.0f}", ha="center", color=INK2)
LS = json.load(open(f"{O}/lagain_selection.json")); ax = fig.add_subplot(gs[2, 1]); b = [R["observed_younger"], LS["flux"][">=20 km"]["hartmann2005"], LS["flux"][">=20 km"]["ivanov"], RL]
ax.barh(range(4), b, .6, color=[YOUNGER, MUTED, MUTED, OLDER]); ax.set_yticks(range(4), ["published list\n(Lagain et al., 2022)", "constant flux,\ntheir crater sizes", "constant flux,\nour crater sizes", "our model"]); ax.invert_yaxis(); ax.set_xlim(0, 125); ax.set_xlabel("Craters ≥20 km younger than 600 Ma")
for i, t in enumerate(b): ax.text(t + 3, i, f"{t:.0f}", va="center", color=INK2)
ax.set_title("d  Young craters: model against a selected list", loc="left", fontsize=9, x=-.42)
for x in fig.axes[-2:]: x.spines[["top", "right"]].set_visible(False)
fig.savefig(f"{ROOT}/figures/age_surface/fig_paper_draft.png", dpi=220)
