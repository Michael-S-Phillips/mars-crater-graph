"""Figures for the age surface: the map with its uncertainty, and the tests."""
import json
from common import *
import rasterio, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mcgraph.style import *
plt.rcParams.update({"font.size": 9, "axes.edgecolor": MUTED, "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False, "font.family": "sans-serif"})
O, FG = f"{ROOT}/outputs/age_surface", f"{ROOT}/figures/age_surface"
with rasterio.open(f"{O}/age_surface_d3.tif") as ds: med, lo, hi = (ds.read(i) / 1e3 for i in (1, 2, 3))

def moll(a, w=2400):
    X, Y = np.meshgrid(np.linspace(-2, 2, w), np.linspace(1, -1, w // 2)); ok = X ** 2 / 4 + Y ** 2 < 1
    th = np.arcsin(np.clip(Y, -1, 1)); la = np.degrees(np.arcsin(np.clip((2 * th + np.sin(2 * th)) / np.pi, -1, 1)))
    with np.errstate(all="ignore"): ln = np.degrees(np.pi * X / (2 * np.cos(th)))
    i = np.clip(((90 - la) / .125).astype(int), 0, a.shape[0] - 1); j = np.clip(((np.nan_to_num(ln) + 180) / .125).astype(int), 0, a.shape[1] - 1)
    return np.where(ok, a[i, j], np.nan)
def fwd(lon, lat):
    p = np.radians(lat); t = p
    for _ in range(30): t = t - (2 * t + np.sin(2 * t) - np.pi * np.sin(p)) / np.maximum(2 + 2 * np.cos(2 * t), 1e-9)
    return 2 * np.radians(lon) / np.pi * np.cos(t), np.sin(t)
def panel(ax, a, cmap, norm, label, ticks, names):
    im = ax.imshow(moll(a), extent=(-2, 2, -1, 1), cmap=cmap, norm=norm, interpolation="nearest"); ax.axis("off")
    for g in range(-150, 180, 30): ax.plot(*fwd(np.full(90, g), np.linspace(-89, 89, 90)), color="white", lw=.3, alpha=.5)
    for g in (-60, -30, 0, 30, 60): ax.plot(*fwd(np.linspace(-180, 180, 90), np.full(90, g)), color="white", lw=.3, alpha=.5)
    for n, x, y in names: ax.text(*fwd(x, y), n, ha="center", va="center", fontsize=7.5, color=INK, bbox=dict(fc="white", ec="none", alpha=.6, pad=1))
    cb = plt.colorbar(im, ax=ax, orientation="horizontal", fraction=.045, pad=.02, aspect=45, ticks=ticks); cb.set_label(label); cb.outline.set_visible(False); return cb
names = [("Tharsis", -105, 5), ("Elysium", 147, 25), ("Hellas", 70, -42), ("Argyre", -43, -50), ("Isidis", 87, 13), ("Arabia Terra", 15, 22), ("Utopia", 115, 48), ("Noachis", 10, -35), ("Hesperia", 110, -22)]
from matplotlib.colors import BoundaryNorm
# near-equal steps in crater density are very unequal steps in age, so the classes follow the epochs
B = epoch_boundaries_tau(); b = [0] + [float(t_of_n1(B[k])) for k in ("LA/MA", "MA/EA", "EA/LH", "LH/EH", "EH/LN", "LN/MN", "MN/EN")] + [4.1]
print("epoch boundaries Ga", np.round(b, 2))
fine = np.unique(np.concatenate([np.linspace(b[i], b[i + 1], 7) for i in range(8)]))
fig, ax = plt.subplots(2, 1, figsize=(8.2, 9.6), constrained_layout=True)
cb = panel(ax[0], med, sequential(), BoundaryNorm(fine, 256), "Model age, Ga (ticks at the Michael (2013) epoch boundaries)", b, names)
cb.ax.set_xticklabels([f"{v:.2f}" for v in b]); 
for i, n in enumerate(("lA", "mA", "eA", "lH", "eH", "lN", "mN", "eN")): cb.ax.text((i + .5) / 8, 1.25, n, transform=cb.ax.transAxes, ha="center", fontsize=7.5, color=INK2)
ax[0].set_title("a  Crater-retention age of the Martian surface, craters ≥3 km; floors of craters ≥10 km drawn at their own ages", loc="left", fontsize=9)
cmu = sequential(); wb = [0, .05, .1, .2, .4, .8, 1.6]
panel(ax[1], hi - lo, cmu, BoundaryNorm(wb, 256), "Width of the 68% interval, Ga (counting and interpolation error only)", wb, names)
ax[1].set_title("b  Uncertainty", loc="left", fontsize=9)
fig.savefig(f"{FG}/fig_age_surface.png", dpi=200); plt.close()

H = json.load(open(f"{O}/holdout.json")); S = {k: json.load(open(f"{O}/summary_d{k}.json")) for k in (1, 3, 5, 10)}; C = {k: pd.read_csv(f"{O}/cells_d{k}.csv.gz") for k in (1, 3, 5, 10)}
fig, ax = plt.subplots(1, 3, figsize=(11.5, 3.9), constrained_layout=True)
k = ["independent cells", "one age per geologic unit", "smooth field, counts + order", "smooth field, counts only"]
y = [np.mean([h["terrain_bits_per_crater_vs_global"][q] for h in H]) for q in k]
ax[0].barh(range(4), y, height=.55, color=[MUTED, MUTED, OLDER, OLDER]); ax[0].set_yticks(range(4), ["120 km cells,\nno smoothing", "one age per\ngeologic unit", "age surface,\ncounts + order", "age surface,\ncounts only"])
for i, q in enumerate(y): ax[0].text(q + .005, i, f"{q:.3f}", va="center", color=INK2)
ax[0].set_xlim(0, .43); ax[0].set_xlabel("Information gained over one global age\n(bits per held-out terrain crater)"); ax[0].set_title("a  Predicting held-out craters", loc="left", fontsize=9)
eps = ["eN", "mN", "lN", "eH", "lH", "eA", "mA", "lA"]; bd = dict(zip(["lA", "mA", "eA", "lH", "eH", "lN", "mN", "eN"], zip(b[:-1], b[1:])))
for i, q in enumerate(eps):
    ax[1].add_patch(plt.Rectangle((i - .42, bd[q][0]), .84, bd[q][1] - bd[q][0], color=GRID, zorder=0))
    v = C[3].T50[C[3].unit_epoch == q].quantile([.16, .5, .84]).to_numpy(); ax[1].plot([i, i], v[[0, 2]], color=OLDER, lw=2); ax[1].plot(i, v[1], "o", color=OLDER, ms=6, mec="white")
ax[1].set_xticks(range(8), eps); ax[1].set_ylim(4.15, 0); ax[1].set_xlabel("Mapped epoch of the unit (Tanaka et al., 2014)"); ax[1].set_ylabel("Model age, Ga"); ax[1].set_title("b  Surface age by mapped epoch\n(gray: age range of that epoch)", loc="left", fontsize=9)
g = ["mNh", "eNh", "lNh", "eHv", "AHi", "lHl", "AHv", "lHv"]; lab = ["mNh  middle Noachian highland", "eNh  early Noachian highland", "lNh  late Noachian highland", "eHv  early Hesperian volcanic", "AHi  impact", "lHl  late Hesperian lowland", "AHv  Amazonian–Hesperian volcanic", "lHv  late Hesperian volcanic"]
for d, col, mk in ((1, YOUNGER, "o"), (3, THIRD, "s")):
    r = [(C[d].tau50 / C[10].tau50)[C[d].unit == q].median() for q in g]; ax[2].plot(r, range(8), mk, color=col, ms=7, mec="white", label=f"≥{d} km")
ax[2].axvline(1, color=MUTED, lw=1); ax[2].set_yticks(range(8), lab, fontsize=8); ax[2].set_xlim(0, 1.7); ax[2].set_xlabel("Crater time relative to craters ≥10 km\n(1 = no loss of small craters)"); ax[2].legend(frameon=False, loc="lower right"); ax[2].set_title("c  Missing small craters by unit", loc="left", fontsize=9)
fig.savefig(f"{FG}/fig_age_surface_tests.png", dpi=200)
