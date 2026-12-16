"""Raster of the loss-corrected age surface (same layout as age_surface_d3.tif).

  OMP_NUM_THREADS=8 python scripts/age_surface/surface_loss.py      (after loss_model_tests.py)
"""
from common import *
import rasterio; from rasterio.transform import from_origin
W = np.load(f"{ROOT}/work/loss_fit.npz"); nd = 60; X = np.log(W["tau"][:, :nd]); T = W["T"][:, :nd]
c = pd.read_csv(f"{ROOT}/outputs/nodes.csv.gz", low_memory=False).set_index("node").loc[W["node"]]; D = c.D_km.to_numpy(); xyz = lonlat_xyz(c.lon.to_numpy(), c.lat.to_numpy()); pts = fibonacci_sphere(len(X))
st = .125; la = 90 - st / 2 - st * np.arange(int(180 / st)); lo = -180 + st / 2 + st * np.arange(int(360 / st)); LO, LA = np.meshgrid(lo, la); P = lonlat_xyz(LO.ravel(), LA.ravel()).astype(np.float32)
dd, jj = cKDTree(pts).query(P, k=4, workers=8); w = 1 / np.maximum(dd, 1e-6) ** 2; w /= w.sum(1, keepdims=True); V = np.zeros((len(P), nd), np.float32)
for m in range(4): V += (w[:, m, None] * X[jj[:, m]]).astype(np.float32)
floor = np.zeros(len(P), np.uint8); tp = cKDTree(P)
for i in np.where(D >= 10)[0]:
    ix = tp.query_ball_point(xyz[i], 2 * np.sin(D[i] / 4 / R_MARS_KM)); V[ix] = np.minimum(V[ix], np.log(T[i])); floor[ix] = 1
R = np.quantile(V, [.16, .5, .84], axis=1); b = [1e3 * t_of_n1(np.exp(R[1])), 1e3 * t_of_n1(np.exp(R[0])), 1e3 * t_of_n1(np.exp(R[2])), np.exp(R[1]) * 1e6, floor]
with rasterio.open(f"{ROOT}/outputs/age_surface/age_surface_loss.tif", "w", driver="GTiff", width=len(lo), height=len(la), count=5, dtype="int32", compress="deflate", predictor=2, tiled=True, crs="+proj=longlat +R=3396190 +no_defs", transform=from_origin(-180, 90, st, st)) as ds:
    for i, (x, nm) in enumerate(zip(b, ["model_age_Ma_median", "model_age_Ma_p16", "model_age_Ma_p84", "N1_per_1e6km2_median", "crater_floor_flag"]), 1): ds.write(x.reshape(LO.shape).round().astype("int32"), i); ds.set_band_description(i, nm)
