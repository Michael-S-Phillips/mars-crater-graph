"""Outlines of large Martian features for global maps, traced from smoothed MOLA elevation.

`python scripts/age_surface/landmarks.py` rebuilds outputs/age_surface/landmarks.json from
work/mola128_global.i2; `draw(ax, fwd)` adds outlines and names to a projected map.
"""
import json, os
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")); OUT = f"{ROOT}/outputs/age_surface/landmarks.json"
# name: (west, east, south, north) in degrees east, contour elevation (m), label position (lon, lat)
F = {"Hellas": ((40, 106, -62, -24), -2000, (70, -43)), "Argyre": ((302, 328, -60, -38), -1000, (316, -50)), "Isidis": ((72, 97, 0, 21.5), -3500, (87.5, 12.5)),
     "Valles Marineris": ((268, 321, -19, 0), 0, (297, -21.5)), "Olympus Mons": ((217, 236, 10, 28), 2000, (226, 31))}
def trace():
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    from scipy.ndimage import gaussian_filter
    z = np.memmap(f"{ROOT}/work/mola128_global.i2", dtype="<i2", mode="r", shape=(22528, 46080))[::32, ::32].astype(float)   # 88N-88S, 0.25 deg
    g = gaussian_filter(z, 1.5, mode=("nearest", "wrap")); la, lo = 88 - .125 - .25 * np.arange(g.shape[0]), .125 + .25 * np.arange(g.shape[1]); R = {}
    for n, ((w, e, s, t), lv, _) in F.items():
        i, j = (la >= s) & (la <= t), (lo >= w) & (lo <= e); seg = plt.contour(lo[j], la[i], g[np.ix_(i, j)], levels=[lv]).allsegs[0]
        size = [np.hypot(*np.diff(q, axis=0).T).sum() for q in seg]; R[n] = [np.round(q, 2).tolist() for q, k in zip(seg, size) if k > .25 * max(size)]
    json.dump(R, open(OUT, "w")); return R
def draw(ax, fwd, size=6.5, color="#0b0b0b"):
    import matplotlib.patheffects as pe
    halo = lambda w: [pe.Stroke(linewidth=w, foreground="white", alpha=.85), pe.Normal()]
    for n, segs in json.load(open(OUT)).items():
        for q in segs: q = np.array(q); ax.plot(*fwd(np.where(q[:, 0] > 180, q[:, 0] - 360, q[:, 0]), q[:, 1]), color=color, lw=.8, zorder=5, path_effects=halo(1.9))
        lon, lat = F[n][2]; x, y = fwd(lon - 360. if lon > 180 else float(lon), float(lat)); ax.text(float(x), float(y), n, ha="center", va="center", fontsize=size, color=color, zorder=6, path_effects=halo(2))
if __name__ == "__main__": print({k: [len(q) for q in v] for k, v in trace().items()})
