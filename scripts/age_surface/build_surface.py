"""Fit the age surface and write the map, crater ages, and comparison with mapped units.

  python scripts/age_surface/build_surface.py --dmin 3      (main run; writes the GeoTIFF)
  python scripts/age_surface/build_surface.py --dmin 10     (comparison runs: cells only)
"""
import argparse, json
from common import *
from scipy.stats import spearmanr
ap = argparse.ArgumentParser(); ap.add_argument("--dmin", type=float, default=3); ap.add_argument("--draws", type=int, default=120)
a = ap.parse_args(); out = f"{ROOT}/outputs/age_surface"; tag = f"d{a.dmin:g}"
d = load(a.dmin); D, xyz, pts, cell, Lam, L, c = (d[k] for k in ("D", "xyz", "pts", "cell", "Lam", "L", "c"))
n = len(pts); rng = np.random.default_rng(0)
G, extra = age_dag(D, xyz, d["E"]); M = OrderModel(D, L, G)
ll = M.cell_loglik(cell, Lam); F = Field(pts)
s, r, x, mu, H, ev = fit_field(ll, F)
X = draws(x, H, a.draws, rng); tau = np.exp(X)
q = np.quantile(X, [.16, .5, .84], axis=1)
lon, lat = xyz_lonlat(pts); units, ep = cell_units(pts)
ncr = np.bincount(cell[M.roots], minlength=n)
cells = pd.DataFrame(dict(lon=lon, lat=lat, unit=units, unit_epoch=ep, n_terrain_craters=ncr, exposure=Lam,
    tau16=np.exp(q[0]), tau50=np.exp(q[1]), tau84=np.exp(q[2]), T16=t_of_n1(np.exp(q[0])), T50=t_of_n1(np.exp(q[1])), T84=t_of_n1(np.exp(q[2])),
    T50_ivanov=t_of_n1(np.exp(q[1]), "Ivanov (2001)"), information=1 - X.var(1) / s ** 2))
cells.to_csv(f"{out}/cells_{tag}.csv.gz", index_label="cell", float_format="%.5g")
S = dict(dmin=a.dmin, craters=len(D), links=G.number_of_edges(), presumed_links=extra, clusters_tied_to_terrain=int(len(M.roots)),
         multi_parent=int(sum(len(p) > 1 for p in M.parents)), sigma=s, range_km=r, mean_log_tau=float(mu),
         median_T=float(cells.T50.median()), T_quantiles={str(p): float(cells.T50.quantile(p)) for p in (.05, .25, .5, .75, .95)},
         median_width_Ga=float((cells.T84 - cells.T16).median()), width_Ga_by_age={}, median_width_factor_tau=float((cells.tau84 / cells.tau16).median()),
         cells_under_5_craters=float((ncr < 5).mean()))
for lo, hi in ((0, 1), (1, 2), (2, 3), (3, 3.5), (3.5, 3.8), (3.8, 4.6)):
    m = (cells.T50 >= lo) & (cells.T50 < hi); S["width_Ga_by_age"][f"{lo}-{hi}"] = [int(m.sum()), float((cells.T84 - cells.T16)[m].median()) if m.any() else None]
# mapped epochs
order = ["lA", "mA", "eA", "lH", "eH", "lN", "mN", "eN"]; B = epoch_boundaries_tau()
b = [0, B["LA/MA"], B["MA/EA"], B["EA/LH"], B["LH/EH"], B["EH/LN"], B["LN/MN"], B["MN/EN"], 9]
me = np.searchsorted(b, cells.tau50) - 1
k = np.isin(ep, order); ie = np.array([order.index(e) if e in order else -1 for e in ep])
S["epoch_bounds_tau"] = B
S["epochs"] = dict(cells=int(k.sum()), spearman=float(spearmanr(ie[k], cells.tau50[k])[0]), same=float((me[k] == ie[k]).mean()), within_one=float((abs(me[k] - ie[k]) <= 1).mean()),
    younger_by_2plus=float((ie[k] - me[k] >= 2).mean()), older_by_2plus=float((me[k] - ie[k] >= 2).mean()),
    table={e: dict(cells=int((ep == e).sum()), T50=[float(v) for v in cells.T50[ep == e].quantile([.16, .5, .84])]) for e in order if (ep == e).any()})
if a.dmin == 3:
    T = np.stack([M.draw(tau[:, i], cell, rng) for i in range(a.draws)], 1).astype(np.float32)
    # every relation holds in every draw
    v = sum(int((T[u] < T[w]).sum()) for u, w in G.edges); S["order_violations"] = v
    big = np.where(D >= 10)[0]; Q = np.quantile(T[big], [.16, .5, .84], axis=1)
    naive = np.bincount(cell[big], Q[1], n) / np.maximum(np.bincount(cell[big], minlength=n), 1); ok = np.bincount(cell[big], minlength=n) >= 3
    S["mean_crater_tau_over_terrain"] = float(np.median(naive[ok] / cells.tau50[ok]))
    pub = pd.read_parquet(f"{ROOT}/outputs/crater_ages_main.parquet").reindex(c.index[big])
    cr = pd.DataFrame(dict(CRATER_ID=c.CRATER_ID.to_numpy()[big], D_km=D[big], terrain_tau50=cells.tau50.to_numpy()[cell[big]], tau16=Q[0], tau50=Q[1], tau84=Q[2], T16=t_of_n1(Q[0]), T50=t_of_n1(Q[1]), T84=t_of_n1(Q[2]),
        DEG_RIM=c.DEG_RIM.to_numpy()[big], n_parents=[len(M.parents[i]) for i in big]), index=c.index[big])
    cr.to_csv(f"{out}/crater_ages_surface.csv.gz", float_format="%.5g")
    wl = np.log(Q[2] / Q[0]); S["craters_10km"] = dict(n=len(big), width_log_tau_here=float(np.median(wl)), width_log_tau_published=float(np.nanmedian(np.log(pub.tau84 / pub.tau16))),
        spearman_DEG_here=float(spearmanr(cr.DEG_RIM, cr.tau50, nan_policy="omit")[0]), spearman_DEG_published=float(spearmanr(cr.DEG_RIM, pub.tau50, nan_policy="omit")[0]),
        spearman_DEG_count_only=float(spearmanr(cr.DEG_RIM, pub.tau50_u, nan_policy="omit")[0]), above_terrain_published=float((pub.tau50.to_numpy() > cr.terrain_tau50.to_numpy()).mean()))
    # raster: terrain field blended between cells, crater floors >= 10 km painted on top
    import rasterio; from rasterio.transform import from_origin
    st = .125; la = 90 - st / 2 - st * np.arange(int(180 / st)); lo = -180 + st / 2 + st * np.arange(int(360 / st))
    LO, LA = np.meshgrid(lo, la); P = lonlat_xyz(LO.ravel(), LA.ravel()).astype(np.float32)
    dd, jj = cKDTree(pts).query(P, k=4, workers=8); w = 1 / np.maximum(dd, 1e-6) ** 2; w /= w.sum(1, keepdims=True)
    nd = 60; V = np.zeros((len(P), nd), np.float32)
    for m in range(4): V += (w[:, m, None] * X[jj[:, m], :nd]).astype(np.float32)
    floor = np.zeros(len(P), np.uint8); tp = cKDTree(P)
    for i in big:
        ix = tp.query_ball_point(xyz[i], 2 * np.sin(D[i] / 4 / R_MARS_KM))
        V[ix] = np.minimum(V[ix], np.log(T[i, :nd])); floor[ix] = 1
    R = np.quantile(V, [.16, .5, .84], axis=1)
    bands = [1e3 * t_of_n1(np.exp(R[1])), 1e3 * t_of_n1(np.exp(R[0])), 1e3 * t_of_n1(np.exp(R[2])), np.exp(R[1]) * 1e6, floor]
    names = ["model_age_Ma_median", "model_age_Ma_p16", "model_age_Ma_p84", "N1_per_1e6km2_median", "crater_floor_flag"]
    with rasterio.open(f"{out}/age_surface_d3.tif", "w", driver="GTiff", width=len(lo), height=len(la), count=5, dtype="int32", compress="deflate", predictor=2, tiled=True,
                       crs="+proj=longlat +R=3396190 +no_defs", transform=from_origin(-180, 90, st, st)) as ds:
        for i, (bb, nm) in enumerate(zip(bands, names), 1): ds.write(bb.reshape(LO.shape).round().astype("int32"), i); ds.set_band_description(i, nm)
    al = np.cos(np.radians(LA.ravel())); S["floor_area_fraction"] = float((floor * al).sum() / al.sum())
json.dump(S, open(f"{out}/summary_{tag}.json", "w"), indent=1); print(json.dumps(S, indent=1))
