"""Sanity tests for geometry, pair classification and edge direction."""
import os, sys
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from mcgraph.catalog import destination, bearing, frac_circle_inside, R_MARS_KM
from mcgraph.pairs import find_pairs
from mcgraph.graph import edge_table


def test_destination_bearing_roundtrip():
    la, lo = destination(-20.0, 330.0, np.radians(60), 100 / R_MARS_KM)
    b = bearing(-20.0, 330.0, la, lo)
    assert abs(np.degrees(b) - 60) < 1e-6


def test_frac_circle_inside():
    assert frac_circle_inside(1, 10, 0) == 1.0           # small fully inside
    assert frac_circle_inside(1, 10, 20) == 0.0          # disjoint
    # centre of B on A's rim, B much smaller -> about half of B inside
    assert abs(frac_circle_inside(0.01, 10, 10) - 0.5) < 0.01


def _cat(rows):
    df = pd.DataFrame(rows, columns=["lat", "lon", "D_km"])
    df["r_km"] = df.D_km / 2; df["ang_r"] = df.r_km / R_MARS_KM
    la, lo = np.radians(df.lat), np.radians(df.lon)
    df["x"], df["y"], df["z"] = np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)
    return df


def test_pair_kinds_and_containment_direction():
    k = R_MARS_KM * np.pi / 180  # km per degree
    df = _cat([[0, 10, 100],                 # 0: big crater
               [0, 10 + 10 / k, 10],         # 1: inside 0
               [0, 10 + 50 / k, 20],         # 2: straddles 0's rim
               [0, 10 + 90 / k, 10]])        # 3: outside the rim, within one radius of it
    p = find_pairs(df)
    kinds = {(int(r.big), int(r.small)): r.kind for r in p.itertuples()}
    assert kinds[(0, 1)] == "contain"
    assert kinds[(0, 2)] == "overlap"
    assert kinds[(0, 3)] == "ejecta_zone"
    p["vote"] = 0
    e = edge_table(p)
    row = e[(e.method == "containment")].iloc[0]
    assert (row.older, row.younger) == (0, 1)


def test_uncounted_craters_still_remove_area():
    from mcgraph.ages import interior_counts
    k = R_MARS_KM * np.pi / 180
    df = _cat([[0, 10, 100], [0, 10 + 10 / k, 20], [0, 10 - 20 / k, 10]])
    p = find_pairs(df); p["vote"] = 0
    e = edge_table(p)
    full = interior_counts(df, p, e, [0]).loc[0]
    part = interior_counts(df, p, e, [0], uncounted=np.array([False, True, False])).loc[0]
    assert (full["k_1"], part["k_1"]) == (2, 1)
    assert part["L_1"] == full["L_1"]


def _bowl(D_m=2000.0, depth=300.0, rim=60.0, off=(0.0, 0.0), n=161):
    """Parabolic bowl with a raised rim that decays outward, on a 2 r window."""
    r = D_m / 2
    v = np.linspace(-2 * r, 2 * r, n)
    x, y = np.meshgrid(v, v[::-1])
    d = np.hypot(x - off[0], y - off[1]) / r
    z = np.where(d < 1, rim - depth * (1 - d ** 2), rim * np.maximum(d, 1) ** -3.0)
    return z, x, y, r


def test_depth_and_recentering_on_synthetic_crater():
    from mcgraph.depth import measure, recenter
    z, x, y, r = _bowl()
    assert abs(measure(z, x, y, r)["depth_m"] - 300 * 0.9875) < 8  # floor is a 5th percentile
    z, x, y, r = _bowl(off=(250.0, -150.0))
    z = z + 0.02 * x                                   # regional slope
    low = measure(z, x, y, r)["depth_m"]
    cx, cy, rr, rms, ok = recenter(z, x, y, r)
    assert ok and abs(cx - 250) < 30 and abs(cy + 150) < 30 and abs(rr / r - 1) < 0.04
    fit = measure(z, x, y, r, cx, cy)["depth_m"]
    assert abs(fit - 297) < 3 and low < fit - 5        # off-center depths are biased low
    z, x, y, r = _bowl(off=(700.0, 300.0))             # beyond the reach of a single start
    cx, cy, _, _, ok = recenter(z, x, y, r, max_shift=1.0)
    assert ok and np.hypot(cx - 700, cy - 300) < 60
    flat = np.random.default_rng(0).normal(0, 1, z.shape)
    cx, cy, _, _, ok = recenter(flat, x, y, r)
    assert np.hypot(cx, cy) <= 0.5 * r                 # never wanders farther than allowed


def test_mesa_reader():
    try:
        import rasterio
        from rasterio.transform import from_bounds
    except ImportError:
        print("  (skipped: no rasterio)"); return
    import tempfile
    from mcgraph.mesa import MesaDEM, level_for, aeqd_to_latlon
    assert [level_for(D) for D in (1.0, 1.8, 3.6, 7.2, 100.0)] == [0, 1, 2, 3, 6]
    la, lo = aeqd_to_latlon(60.0, 359.9, np.array([0.0, 20000.0]), np.array([10000.0, 0.0]))
    k = R_MARS_KM * np.pi / 180
    assert abs(la[0] - 60 - 10 / k) < 1e-6 and abs(lo[1] - 359.9 - 20 / k / np.cos(np.radians(la[1]))) < 1e-3
    h, w = 1800, 3600                                  # 0.1 deg pixels
    lat = 90 - (np.arange(h) + 0.5) * 0.1; lon = -180 + (np.arange(w) + 0.5) * 0.1
    z = (10 * lat[:, None] + 100 * np.cos(np.radians(lon))[None, :]).astype("float32")
    z[900:905, 100:105] = -9999.0
    m = np.zeros((h, w), "uint8"); m[200:210, 300:310] = 3
    with tempfile.TemporaryDirectory() as t:
        for f, a, nd in (("dem.tif", z, -9999.0), ("mask.tif", m, 255)):
            with rasterio.open(os.path.join(t, f), "w", driver="GTiff", height=h, width=w, count=1, dtype=a.dtype,
                               nodata=nd, tiled=True, blockxsize=512, blockysize=512,
                               transform=from_bounds(-180, -90, 180, 90, w, h)) as d:
                d.write(a, 1); d.build_overviews([2, 4], rasterio.enums.Resampling.average)
        dem = MesaDEM(url=os.path.join(t, "dem.tif"), mask_path=os.path.join(t, "mask.tif"))
        q = lambda la, lo: 10 * la + 100 * np.cos(np.radians(lo))
        for la, lo in ((0.0, 10.0), (45.03, 179.98), (-30.0, 180.02), (70.0, 350.0)):  # includes the seam
            for L in (0, 1):
                assert abs(float(dem.sample([la], [lo], level=L)[0]) - q(la, lo)) < 0.3, (la, lo, L)
        rng = np.random.default_rng(0)                             # sparse samples: _pick matches the window path
        la, lo = rng.uniform(-89, 89, 40), rng.uniform(-180, 180, 40)
        a = dem.sample(la, lo, level=0)                            # 1800 x 3600 window, so this uses _pick
        b = np.array([dem.sample([u], [v], level=0)[0] for u, v in zip(la, lo)])
        assert np.allclose(a, b, atol=0.05, equal_nan=True)
        assert np.isnan(dem.sample([lat[902]], [lon[102]])[0])      # nodata
        assert np.isnan(dem.sample([lat[205]], [lon[305]])[0])      # MOLA fill masked by default
        g, x, y = dem.grid(45.0, 180.0, 200.0, level=0)
        i = g.shape[0] // 2
        assert abs(g[i, i] - q(45, 180)) < 0.3 and g[0, i] > g[-1, i] and x[0, -1] == 200000.0


if __name__ == "__main__":
    for name, f in list(globals().items()):
        if name.startswith("test_"):
            f(); print("ok", name)
