"""Crater density by size band on terrain outside larger craters, by mapped unit and latitude.

Each band's density is expressed as crater time tau = N(>=1)-equivalent per km^2, so every
band would give the same tau on a surface that kept all its craters. Writes
outputs/age_surface/resurfacing_bands.json and work/resurfacing_inputs.npz.
"""
import json
from common import *
BANDS = [(1, 1.5), (1.5, 2), (2, 3), (3, 5), (5, 8), (8, 16), (16, 362)]
NC = 10000
c = pd.read_csv(f"{ROOT}/outputs/nodes.csv.gz", low_memory=False).set_index("node")
pr = pd.read_parquet(f"{ROOT}/outputs/pairs_evidence.parquet", columns=["big", "small", "near_concentric", "possible_ring", "size_ratio"])
c = c[(c.D_km >= 1) & (c.D_km < DTERRAIN) & ~c.index.isin(pr.small[pr.possible_ring | (pr.near_concentric & (pr.size_ratio > .9))])]
f = pd.read_csv(f"{ROOT}/outputs/secondaries/secondary_flags.csv.gz"); fc = "either_flag"            # flagged by Robbins and Hynek (2014) or the 2021 database
sec = f.set_index("node")[fc].reindex(c.index).eq(True).to_numpy()
xyz = lonlat_xyz(c.lon.to_numpy(), c.lat.to_numpy()); D = c.D_km.to_numpy()
pts = fibonacci_sphere(NC); tr = cKDTree(pts); pix = fibonacci_sphere(2_000_000); pc = tr.query(pix)[1]; cell = tr.query(xyz)[1]
cov = cover_pixels(pix, xyz, D)
inside = np.zeros(len(D), bool); t = cKDTree(xyz)            # center inside a larger crater
for h in np.where(D >= 2)[0]:
    k = np.array(t.query_ball_point(xyz[h], 2 * np.sin(D[h] / 4 / R_MARS_KM))); inside[k[D[k] < D[h]]] = True
K = np.zeros((len(BANDS), NC)); KP = K.copy(); LAM = K.copy()
for b, (a, z) in enumerate(BANDS):
    m = (D >= a) & (D < z) & ~inside; K[b] = np.bincount(cell[m], minlength=NC); KP[b] = np.bincount(cell[m & ~sec], minlength=NC)
    LAM[b] = np.bincount(pc, pf_rel(np.clip(cov, a, z)) - pf_rel(float(z)), NC) * AREA_MARS / len(pix)
lon, lat = xyz_lonlat(pts); un, ep = cell_units(pts)
np.savez_compressed(f"{ROOT}/work/resurfacing_inputs.npz", K=K, KP=KP, LAM=LAM, bands=np.array(BANDS), lon=lon, lat=lat, unit=un.astype(str), epoch=ep.astype(str))
R = dict(flag_columns=fc, bands=BANDS, groups={})
def row(m): return dict(cells=int(m.sum()), tau_all=(K[:, m].sum(1) / LAM[:, m].sum(1)).tolist(), tau_unflagged=(KP[:, m].sum(1) / LAM[:, m].sum(1)).tolist(), n=K[:, m].sum(1).astype(int).tolist())
for u in pd.Series(un).value_counts().index[:22]: R["groups"][u] = row(un == u)
N = np.char.endswith(ep.astype(str), "N")
for lo, hi in ((0, 20), (20, 30), (30, 40), (40, 50), (50, 60), (60, 75)): R["groups"][f"Noachian |lat| {lo}-{hi}"] = row(N & (abs(lat) >= lo) & (abs(lat) < hi))
json.dump(R, open(f"{ROOT}/outputs/age_surface/resurfacing_bands.json", "w"), indent=1)
print(fc, "ratio of band tau to the 8-16 km band; flagged secondaries removed"); print(f"{'group':26s} cells tau8-16(1e-3) " + " ".join(f"{a}-{z}".rjust(7) for a, z in BANDS), "| all 1-1.5")
for g, v in R["groups"].items(): q = np.array(v["tau_unflagged"]); print(f"{g:26s} {v['cells']:5d} {q[5]*1e3:8.2f}    ", " ".join(f"{x:7.2f}" for x in q / q[5]), f"| {v['tau_all'][0]/q[5]:.2f}")
