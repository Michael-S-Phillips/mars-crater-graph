"""Two crater-retention ages per place: craters >=8 km and craters 2-5 km.

  python scripts/age_surface/resurfacing_map.py      (after resurfacing_bands.py)

Both counts use only terrain outside larger craters. Craters flagged as secondaries in
either published list are dropped from the 2-5 km count. Each density is a smooth field
like the age surface; the two are fitted separately. Writes resurfacing_cells.csv.gz and
resurfacing.json.
"""
import json
from common import *
z = np.load(f"{ROOT}/work/resurfacing_inputs.npz"); K, KP, LAM = z["K"], z["KP"], z["LAM"]; n = K.shape[1]
pts = fibonacci_sphere(n); F = Field(pts); ND = 300; ep, un, lon, lat = z["epoch"], z["unit"], z["lon"], z["lat"]
def field(k, lam, seed):
    ll = k[:, None] * np.log(GRID)[None] - GRID[None] * lam[:, None]
    s, r, x, mu, H, ev = fit_field(ll, F, verbose=False); return dict(s=s, r=r, x=x, X=draws(x, H, ND, np.random.default_rng(seed)))
S = {"large": field(K[5] + K[6], LAM[5] + LAM[6], 1), "small": field(KP[2] + KP[3], LAM[2] + LAM[3], 2), "small_all": field(K[2] + K[3], LAM[2] + LAM[3], 3)}
# Bias shared by all terrain at 2-5 km, measured on plains (AHv, lHv, lHl) and divided out of the small-crater field.
pl = np.isin(un, ["AHv", "lHv", "lHl"]) & (np.abs(lat) < 75); tb = lambda k, b: k[b][:, pl].sum() / LAM[b][:, pl].sum()
BIAS = float(tb(KP, [2, 3]) / tb(K, [5, 6])); BALL = float(tb(K, [2, 3]) / tb(K, [5, 6]))
S["small"]["X"] = S["small"]["X"] - np.log(BIAS); S["small_all"]["X"] = S["small_all"]["X"] - np.log(BALL)
L, s = S["large"]["X"], S["small"]["X"]; d = s - L                       # log ratio of crater times
TL, Ts = t_of_n1(np.exp(L)), t_of_n1(np.exp(s)); q = lambda a: np.quantile(a, [.16, .5, .84], axis=1)
out = pd.DataFrame(dict(lon=lon, lat=lat, unit=un, epoch=ep, n_large=(K[5] + K[6]).astype(int), n_small=(KP[2] + KP[3]).astype(int)))
for nm, a in (("T_large", TL), ("T_small", Ts), ("gap_Ga", TL - Ts), ("kept", np.exp(d))):
    for p, v in zip((16, 50, 84), q(a)): out[f"{nm}_{p}"] = v
out["p_lost_half"] = (d < np.log(.5)).mean(1); out["T_small_all_50"] = np.median(t_of_n1(np.exp(S["small_all"]["X"])), 1)
out.to_csv(f"{ROOT}/outputs/age_surface/resurfacing_cells.csv.gz", index_label="cell", float_format="%.5g")
ok = np.abs(lat) < 75; isN = np.char.endswith(ep, "N"); R = dict(plains_bias=BIAS, plains_bias_with_flagged=BALL, hyper={k: [v["s"], v["r"]] for k, v in S.items()}, area_lost_half_95=float((out.p_lost_half[ok] > .95).mean()), area_lost_half_median=float((out.kept_50[ok] < .5).mean()))
def g(m): return dict(cells=int(m.sum()), T_large=[float(v) for v in out.T_large_50[m].quantile([.16, .5, .84])], T_small=[float(v) for v in out.T_small_50[m].quantile([.16, .5, .84])], ratio=float(out.kept_50[m].median()), T_small_all=float(out.T_small_all_50[m].median()))
R["epochs"] = {e: g(ok & (ep == e)) for e in ("eN", "mN", "lN", "eH", "lH", "eA", "mA", "lA") if (ok & (ep == e)).sum() > 20}
R["units"] = {u: g(ok & (un == u)) for u in ("eNh", "mNh", "lNh", "eHv", "lHv", "AHv", "lAv", "lHl")}
box = {"Arabia": (0, 45, 0, 35), "Noachis": (-20, 40, -50, -15), "Cimmeria/Sirenum": (150, 230, -50, -15), "Hellas floor": (55, 85, -52, -32), "Tharsis": (-130, -90, -10, 20), "Hesperia": (105, 122, -32, -15), "Utopia": (90, 140, 30, 60), "Chryse/Acidalia": (-50, -10, 30, 60)}
l = np.where(lon > 180, lon - 360, lon); R["regions"] = {k: g((np.where(b[1] > 180, lon, l) >= b[0]) & (np.where(b[1] > 180, lon, l) <= b[1]) & (lat >= b[2]) & (lat <= b[3])) for k, b in box.items()}
R["noachian_latitude"] = {f"{a}-{b}": g(isN & (abs(lat) >= a) & (abs(lat) < b)) for a, b in ((0, 20), (20, 40), (40, 60), (60, 75))}
m = ok & isN; from scipy.stats import spearmanr
# is the small-crater age uniform across the highlands, beyond its own error?
def spread(X, m): v = X[m]; return float(np.median(v.std(0))), float(np.sqrt(np.median(v.var(1))))
R["highlands"] = dict(spread_small=spread(Ts, m), spread_large=spread(TL, m), corr=float(spearmanr(out.T_large_50[m], out.T_small_50[m])[0]))
json.dump(R, open(f"{ROOT}/outputs/age_surface/resurfacing.json", "w"), indent=1); print({k: v for k, v in R.items() if k != "hyper"})
