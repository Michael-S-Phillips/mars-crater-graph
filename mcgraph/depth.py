"""Crater center and rim-to-floor depth from a gridded DEM window.

depth = median over azimuth of the highest elevation at 0.8-1.25 r, minus the 5th
percentile of elevation within 0.5 r. The same code runs on every DEM, so depth ratios
between DEMs contain no method difference.
"""
from __future__ import annotations

import numpy as np

N_AZ = 72


def _rim_crest(z, x, y, cx, cy, r, lo, hi):
    """Per azimuth bin: crest elevation and its position (NaN where a bin is empty)."""
    dx, dy = x - cx, y - cy
    d = np.hypot(dx, dy) / r
    s = np.isfinite(z) & (d > lo) & (d < hi)
    out = np.full((N_AZ, 3), np.nan)
    if not s.any():
        return out
    b = np.minimum(((np.arctan2(dy[s], dx[s]) + np.pi) / (2 * np.pi) * N_AZ).astype(int), N_AZ - 1)
    zs, xs, ys = z[s], x[s], y[s]
    o = np.lexsort((-zs, b))
    ub, first = np.unique(b[o], return_index=True)
    out[ub] = np.c_[zs[o[first]], xs[o[first]], ys[o[first]]]
    return out


def _fit_circle(z, x, y, r, start, max_shift, n_iter=12):
    """Fit a circle to rim-crest points, starting from `start`.

    Crest points are the highest cell per azimuth within +/-30% of the current radius
    (narrowed to 15%); points are weighted by a Tukey
    biweight on their radial misfit. Returns (cx, cy, r_fit, rms / r, ok); ok is False,
    and the catalog circle is returned, if the center moves more than max_shift * r, the
    radius leaves 0.75-1.3 r, or fewer than half of the azimuths have a crest point.
    """
    zz = z
    cx, cy = start; rr = r; rms = np.nan
    for it in range(n_iter):
        w = 0.30 if it < 4 else 0.15
        c = _rim_crest(zz, x, y, cx, cy, rr, 1 - w, 1 + w)
        c = c[np.isfinite(c[:, 0])]
        if len(c) < N_AZ // 2:
            return 0.0, 0.0, r, np.nan, False
        wt = np.ones(len(c)); nx, ny, nr = cx, cy, rr
        for _ in range(10):
            dx, dy = c[:, 1] - nx, c[:, 2] - ny
            d = np.hypot(dx, dy); res = d - nr
            s = max(1.4826 * np.median(np.abs(res - np.median(res))), 0.01 * r)
            wt = np.clip(1 - (res / (4.685 * s)) ** 2, 0, None) ** 2
            J = np.c_[dx / d, dy / d, np.ones(len(c))]
            q, *_ = np.linalg.lstsq(J * wt[:, None], res * wt, rcond=None)
            nx, ny, nr = nx + q[0], ny + q[1], nr + q[2]
        step = np.hypot(nx - cx, ny - cy)
        cx, cy, rr = nx, ny, nr
        rms = float(np.sqrt(np.average(res ** 2, weights=np.maximum(wt, 1e-9)))) / r
        if np.hypot(cx, cy) > max_shift * r or not 0.75 * r < rr < 1.3 * r:
            return 0.0, 0.0, r, rms, False
        if it >= 4 and step < 0.002 * r:
            break
    return float(cx), float(cy), float(rr), rms, True


def recenter(z, x, y, r, max_shift=0.5):
    """Best rim circle near the catalog circle; shift limited to max_shift * r.

    A regional plane is removed, then _fit_circle runs from the catalog center and from
    rings of starts around it (0.35 r apart, inside the limit), because the crest search
    only finds rims within 30% of the starting circle. The fit with the largest
    rim-to-floor relief, reduced by its radial misfit, is kept. Same returns as
    _fit_circle.
    """
    far = np.isfinite(z) & (np.hypot(x, y) > 1.3 * r)
    if far.sum() > 50:
        A = np.c_[x[far], y[far], np.ones(far.sum())]
        p, *_ = np.linalg.lstsq(A, z[far], rcond=None)
        z = z - (p[0] * x + p[1] * y)
    starts = [(0.0, 0.0)]
    for q in np.arange(0.35, max_shift + 1e-9, 0.35):
        t = np.linspace(0, 2 * np.pi, 8, endpoint=False)
        starts += list(zip(q * r * np.cos(t), q * r * np.sin(t)))
    best, top = (0.0, 0.0, r, np.nan, False), -np.inf
    for s0 in starts:
        f = _fit_circle(z, x, y, r, s0, max_shift)
        if f[4]:
            v = measure(z, x, y, r, f[0], f[1])["depth_m"] * max(1 - 3 * f[3], 0.05)
            if np.isfinite(v) and v > top:
                best, top = f, v
    return best


def shift_limit(D_km):
    """Largest accepted center shift in radii: 0.5 r, or 0.6 km (at most 1 r) for small
    craters, whose catalog centers are off by up to ~0.5 km."""
    r = D_km / 2
    return float(min(max(0.5, 0.6 / r), 1.0))


def measure(z, x, y, r, cx=0.0, cy=0.0):
    """Depth, rim height above the 1.3-1.6 r surroundings (m), and data coverage."""
    d = np.hypot(x - cx, y - cy) / r
    ok = np.isfinite(z)
    need = d < 1.25
    cover = float(ok[need].mean()) if need.any() else 0.0
    fl = ok & (d < 0.5); out = ok & (d > 1.3) & (d < 1.6)
    c = _rim_crest(z, x, y, cx, cy, r, 0.8, 1.25)[:, 0]
    rim_cover = float(np.isfinite(c).mean())
    if fl.sum() < 10 or rim_cover < 0.6 or cover < 0.7:
        return dict(depth_m=np.nan, rim_m=np.nan, floor_m=np.nan, rim_height_m=np.nan, cover=cover, rim_cover=rim_cover)
    rim, floor = float(np.nanmedian(c)), float(np.percentile(z[fl], 5))
    return dict(depth_m=rim - floor, rim_m=rim, floor_m=floor,
                rim_height_m=rim - float(np.median(z[out])) if out.sum() > 20 else np.nan,
                cover=cover, rim_cover=rim_cover)
