"""Is the shortage of small craters in the highlands real? Compare with volcanic and lowland plains.

On a surface that kept its craters, every size band gives the same crater time. The plains
(AHv, lHv, lHl) measure the bias shared by all terrains: production-function shape, catalog
completeness, and over-flagged secondaries. Dividing by them assumes the plains lost no craters.
68% and 95% ranges come from resampling ~1,000 km blocks.
"""
import json
from common import *
z = np.load(f"{ROOT}/work/resurfacing_inputs.npz"); LAM, B = z["LAM"], z["bands"]; un, ep, lat = z["unit"], z["epoch"], z["lat"]; n = LAM.shape[1]
blk = cKDTree(fibonacci_sphere(150)).query(fibonacci_sphere(n))[1]; rng = np.random.default_rng(5); ok = np.abs(lat) < 75
G = dict(plains=np.isin(un, ["AHv", "lHv", "lHl"]), AHv=un == "AHv", lHv=un == "lHv", lHl=un == "lHl", early_N=ep == "eN", middle_N=ep == "mN", late_N=ep == "lN", early_H=ep == "eH", N_lat_0_40=np.char.endswith(ep, "N") & (abs(lat) < 40), N_lat_40_75=np.char.endswith(ep, "N") & (abs(lat) >= 40))
W = np.stack([np.ones(n)] + [np.bincount(rng.integers(0, 150, 150), minlength=150)[blk] for _ in range(1000)])
def curve(K, m):                                            # tau per band relative to craters >=8 km
    w = W * (m & ok); t = (w @ K.T) / (w @ LAM.T); big = (w @ (K[5] + K[6])) / (w @ (LAM[5] + LAM[6])); return t / big[:, None], big
R = dict(bands=B.tolist())
for nm, K in (("unflagged", z["KP"]), ("all", z["K"])):
    p, _ = curve(K, G["plains"]); R[nm] = {}
    for g, m in G.items():
        c, big = curve(K, m); r = c / p; f = lambda a: [a[0].tolist(), *np.nanpercentile(a[1:], [2.5, 16, 84, 97.5], axis=0).tolist()]
        R[nm][g] = dict(raw=f(c), vs_plains=f(r), T_band_calibrated=t_of_n1(r[0] * big[0]).tolist(), T_band_raw=t_of_n1(c[0] * big[0]).tolist(), T_large=float(t_of_n1(big[0])))
json.dump(R, open(f"{ROOT}/outputs/age_surface/resurfacing_check.json", "w"), indent=1)
for nm in ("unflagged", "all"):
    print(nm, "bands", [f"{a:g}-{b:g}" for a, b in B])
    for g, v in R[nm].items(): print(f"{g:12s} T_large {v['T_large']:.2f} raw", np.round(v["raw"][0], 2), "vs plains", np.round(v["vs_plains"][0], 2), "T", np.round(v["T_band_calibrated"], 2))
print("middle_N vs plains 95%", np.round(R["unflagged"]["middle_N"]["vs_plains"][1], 2), np.round(R["unflagged"]["middle_N"]["vs_plains"][4], 2))
