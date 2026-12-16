"""Shared inputs for the age-surface scripts (reads published outputs, writes nothing)."""
import os, sys
for k in ("PROJ_LIB", "PROJ_DATA"):      # another conda env's PROJ database breaks rasterio
    os.environ.pop(k, None)
import numpy as np, pandas as pd
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, ROOT)
from mcgraph.agesurface import *
from mcgraph.ages import t_of_n1, epoch_boundaries_tau, pf_rel

DTERRAIN = 200.0      # craters this large are part of the terrain field, not single-age floors
GEO = os.path.expanduser("~/Documents/Software/MarsGlobalGeology/mars_geology_atlas_of_space/data/"
                         "SIM3292_MarsGlobalGeologicGIS_20M/SIM3292_Shapefiles/SIM3292_Global_Geology.shp")


def load(dmin, ncell=10000, npix=2_000_000, dmax=DTERRAIN):
    c = pd.read_csv(f"{ROOT}/outputs/nodes.csv.gz", low_memory=False).set_index("node")
    pr = pd.read_parquet(f"{ROOT}/outputs/pairs_evidence.parquet",
                         columns=["big", "small", "near_concentric", "possible_ring", "size_ratio"])
    bad = pr.small[pr.possible_ring | (pr.near_concentric & (pr.size_ratio > 0.9))]
    use = (c.D_km >= dmin) & (c.D_km < dmax) & ~c.index.isin(bad)
    c = c[use]
    pos = pd.Series(np.arange(len(c)), c.index)
    e = pd.read_csv(f"{ROOT}/outputs/edges.csv"); e = e[e.kept]
    e = e[e.older.isin(c.index) & e.younger.isin(c.index)]
    E = np.c_[pos[e.older].to_numpy(), pos[e.younger].to_numpy()]
    xyz = lonlat_xyz(c.lon.to_numpy(), c.lat.to_numpy()); D = c.D_km.to_numpy()
    pts = fibonacci_sphere(ncell); tr = cKDTree(pts)
    pix = fibonacci_sphere(npix); pc = tr.query(pix)[1]
    cell = tr.query(xyz)[1]
    cov = cover_pixels(pix, xyz, D)
    Lam = terrain_exposure(pix, pc, cov, dmin, ncell)
    ic = pd.read_parquet(f"{ROOT}/outputs/interior_counts.parquet")
    col = f"L_{dmin:g}"
    L = host_exposure(D, dmin, ic[col].reindex(c.index).to_numpy() if col in ic else None)
    return dict(c=c, D=D, xyz=xyz, E=E, pts=pts, pix=pix, pc=pc, cell=cell, cov=cov, Lam=Lam, L=L, dmin=dmin)


def cell_units(pts):
    import geopandas as gpd
    from mcgraph.units import parse_unit
    lon, lat = xyz_lonlat(pts); lon = np.where(lon > 180, lon - 360, lon)
    g = gpd.read_file(GEO)[["Unit", "geometry"]]
    p = gpd.GeoDataFrame({"i": np.arange(len(pts))}, geometry=gpd.points_from_xy(lon, lat), crs=g.crs)
    j = gpd.sjoin(p, g, how="left", predicate="within").drop_duplicates("i").set_index("i").Unit.reindex(range(len(pts)))
    return j.fillna("none").to_numpy(), np.array([parse_unit(u)[1] or "" for u in j])


def fit_field(ll, F, sig=(0.7, 1.0, 1.4, 2.0), rng=(400, 700, 1200, 2000, 3500), verbose=True):
    best = None
    for s in sig:
        for r in rng:
            v = laplace(ll, F.precision(s, r))
            if verbose: print(f"   sigma {s} range {r} evidence {v[-1]:.1f}", flush=True)
            if best is None or v[-1] > best[-1]: best = (s, r) + v
    return best


ZONES = (30., 50.)      # |latitude| limits of the loss zones


def zone_of(lat): return np.searchsorted(ZONES, np.abs(lat), side="right")


def with_loss(d, clock=None, zones=True):
    """Crater-loss model fitted by crater_loss.py, with exposures split into its size bands.
    clock: 1 = the production function is exact for craters >=16 km; default: bands share its misfit.
    zones: loss times differ by latitude zone (|lat| <30, 30-50, >50 deg)."""
    import json
    R = json.load(open(f"{ROOT}/outputs/age_surface/crater_loss.json")); B = np.array(R["bands"]); nb = len(B)
    n = len(d["Lam"]); A = AREA_MARS / len(d["pix"]); up = np.r_[B[1:, 0], 362.]
    lam = np.stack([np.bincount(d["pc"], pf_rel(np.clip(d["cov"], a, b)) - pf_rel(b), n) * A for a, b in zip(B[:, 0], up)], 1)
    D = d["D"]; area = 2 * np.pi * R_MARS_KM ** 2 * (1 - np.cos(D / 2 / R_MARS_KM)); D_ = np.minimum(D, 362.)
    L = np.stack([area * np.maximum(pf_rel(np.minimum(a, D_)) - pf_rel(np.minimum(b, D_)), 0) for a, b in zip(B[:, 0], up)], 1)
    L *= (d["L"] / np.maximum(L.sum(1), 1e-300))[:, None]      # measured count area where available
    if not zones:
        k = R["clock_shift"] if clock is None else clock
        return CraterLoss(B, np.array(R["a"]) * k, np.array(R["c"]) / k, R["form"]), lam, L, R
    Z = R["zones"]; k = Z["clock_shift"] if clock is None else clock; nz = len(ZONES) + 1; zc, zl = zone_of(d["c"].lat.to_numpy()), zone_of(xyz_lonlat(d["pts"])[1])
    def spread(X, z): Y = np.zeros((len(X), nb * nz)); Y[np.arange(len(X))[:, None], z[:, None] * nb + np.arange(nb)] = X; return Y
    return CraterLoss(B, np.ravel(Z["a"]) * k, np.tile(Z["c"], nz) / k, R["form"], zone=zc), spread(lam, zl), spread(L, zc), R


def loss_time(Q, R, D, lat):
    """Crater loss time (crater-time units) of each crater; 1-3 km uses the single fitted value."""
    return np.where(D < Q.bands[0, 0], R["a_1_3km"], Q.a[Q.band(D) + len(Q.bands) * zone_of(lat)])
