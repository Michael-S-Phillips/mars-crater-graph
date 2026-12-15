"""Are small craters clustered inside interiors whose small-crater order is reversed?

  python scripts/secondaries/interior_randomness.py --run RUNDIR --work work --out outputs/secondaries --tag all \
      [--craterstats-src .../craterstats_dev/src]

Randomness analysis of Michael et al. (2012), with the mean 2nd-closest-neighbor distance
(m2cnd) used in craterstats Randomnessanalysis.py: counted craters of each interior are
split into root-2 diameter bins from 1 km, and each bin with >= 3 craters is compared with
random sets of the same size on the interior. Distances are great-circle and points are
uniform on the spherical cap, so curvature is included. As in craterstats, a new random
crater erases earlier ones closer than half the bin diameter. n_sigma < 0 means clustered.
--craterstats-src checks the fast version here against craterstats itself.

Pair groups: reversed = the younger interior has the higher 1-2 km density and a
conditional binomial test rejects equal density at p < 0.1; ordered = the same with the
older interior denser. n_sigma grows with the count, so the ordered group is reweighted to
the reversed group's count distribution.
"""
import argparse, json, os, sys
import numpy as np
import pandas as pd
from concurrent.futures import ProcessPoolExecutor
from scipy.stats import binom
sys.path.insert(0, os.path.dirname(__file__))
R = 3389.5


def unit(la, lo):
    la, lo = np.radians(la), np.radians(lo)
    return np.stack([np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)], -1)


def m2cnd(x):
    d = np.arccos(np.clip(x @ np.swapaxes(x, -1, -2), -1, 1))
    return np.sort(d, -1)[..., 2].mean(-1) * R


def cap(n, theta, rng):
    z = 1 - rng.random(n) * (1 - np.cos(theta)); p = rng.uniform(0, 2 * np.pi, n); s = np.sqrt(1 - z * z)
    return np.stack([s * np.cos(p), s * np.sin(p), z], -1)


def trial(n, theta, dmin, rng):
    pts = np.empty((0, 3))
    while len(pts) < n:
        q = cap(1, theta, rng)
        if len(pts):
            pts = pts[np.arccos(np.clip(pts @ q[0], -1, 1)) * R > dmin / 2]
        pts = np.vstack([pts, q])
    return pts


def nsig(args):
    X, theta, dmin, trials, seed = args
    rng = np.random.default_rng(seed)
    T = m2cnd(np.stack([trial(len(X), theta, dmin, rng) for _ in range(trials)]))
    m0 = m2cnd(X)
    return (m0 - T.mean()) / T.std(), (T < m0).mean()


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True); ap.add_argument("--work", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--tag", required=True); ap.add_argument("--trials", type=int, default=300)
    ap.add_argument("--jobs", type=int, default=12); ap.add_argument("--craterstats-src")
    a = ap.parse_args()
    from reversal_bootstrap import load
    E = load(a.run)
    cat = pd.read_parquet(os.path.join(a.work, "catalog.parquet"), columns=["lat", "lon", "D_km"])
    U = unit(cat.lat.to_numpy(), cat.lon.to_numpy()); D = cat.D_km.to_numpy()
    mem = pd.read_parquet(os.path.join(a.run, "interior_members.parquet"))
    mem = mem[(mem.D_km >= 1) & (mem.D_km < 5)]
    mem["bin"] = np.floor(2 * np.log2(mem.D_km)).astype(int)
    K = (E.kso + E.ksy).to_numpy(); q0 = (E.Lso / (E.Lso + E.Lsy)).to_numpy()
    ok = (K > 0) & (E.Lso > 0) & (E.Lsy > 0)
    plo = binom.cdf(E.kso, K, q0); phi = binom.sf(E.kso - 1, K, q0)   # few / many craters in the older interior
    E["grp"] = np.where(ok & (plo < 0.1), "reversed", np.where(ok & (phi < 0.1), "ordered", "undecided"))
    hosts = np.union1d(E.older[E.grp != "undecided"], E.younger[E.grp != "undecided"])
    g = mem[mem.host.isin(hosts)].groupby(["host", "bin"])
    jobs, keys = [], []
    for (h, b), s in g:
        if len(s) >= 3:
            jobs.append((U[s.crater.to_numpy()], D[h] / 2 / R, 2 ** (b / 2), a.trials, int(h) * 10 + b)); keys.append((h, b, len(s)))
    with ProcessPoolExecutor(a.jobs) as ex:
        res = list(ex.map(nsig, jobs, chunksize=20))
    T = pd.DataFrame(keys, columns=["host", "bin", "n"]); T["n_sigma"] = [r[0] for r in res]; T["pct"] = [r[1] for r in res]
    T.to_csv(os.path.join(a.work, "secondaries", f"interior_nsigma_{a.tag}.csv"), index=False)
    J = {"pairs": E.grp.value_counts().to_dict(), "interior_bins_tested": len(T),
         "all_tested_mean_n_sigma": round(float(T.n_sigma.mean()), 3)}
    rng = np.random.default_rng(0)
    for side in ("older", "younger"):
        d = {}
        M = E[["older", "younger", "grp"]].merge(T, left_on=side, right_on="host").drop_duplicates(["grp", "host", "bin"])
        M["nc"] = np.minimum(np.floor(np.log2(M.n) * 2), 14)
        rv, od = M[M.grp == "reversed"], M[M.grp == "ordered"]
        w = (rv.groupby("nc").size() / len(rv)).reindex(od.nc).fillna(0).to_numpy() / od.groupby("nc").size().reindex(od.nc).to_numpy()
        w = w / w.sum()

        def ci(x, p=None):
            v = x.n_sigma.to_numpy(); bs = [v[rng.choice(len(v), len(v), p=p)].mean() for _ in range(2000)]
            return [round(float(q), 3) for q in np.quantile(bs, [.025, .975])]
        d["reversed"] = {"interior_bins": len(rv), "median_count": float(rv.n.median()), "mean_n_sigma": round(float(rv.n_sigma.mean()), 3),
                         "95": ci(rv), "share_below_-2": round(float((rv.n_sigma < -2).mean()), 3)}
        d["ordered_count_matched"] = {"interior_bins": len(od), "mean_n_sigma": round(float((od.n_sigma * w).sum()), 3),
                                      "95": ci(od, w), "share_below_-2": round(float(((od.n_sigma < -2) * w).sum()), 3)}
        d["ordered"] = {"median_count": float(od.n.median()), "mean_n_sigma": round(float(od.n_sigma.mean()), 3)}
        J[side] = d
    if a.craterstats_src:
        sys.path.insert(0, a.craterstats_src)
        from collections import namedtuple
        import math, spherely as sph, astropy_healpix as hpx, astropy.units as u
        import craterstats, importlib; RA = importlib.import_module("craterstats.Randomnessanalysis"); RA = sys.modules["craterstats.Randomnessanalysis"]
        chk = []
        for i in np.argsort(-T.n.to_numpy())[[0, 20, 100, 400]]:
            h, b, n = keys[i]; th = jobs[i][1]; dm = jobs[i][2]
            az = np.linspace(0, 2 * np.pi, 181)[:-1]
            sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", ".."))
            from mcgraph.catalog import destination
            la, lo = destination(cat.lat[h], cat.lon[h], az, th); lo = (lo + 180) % 360 - 180
            if lo.max() - lo.min() > 180:
                continue
            poly = sph.create_polygon(list(zip(lo, la))[::-1])
            area = sph.area(poly, radius=R); yr = [la.min(), la.max()]; xr = [lo.min(), lo.max()]
            enc = R ** 2 * math.radians(xr[1] - xr[0]) * (math.sin(math.radians(yr[1])) - math.sin(math.radians(yr[0])))
            nside = 2 ** max(0, round(np.log2(math.sqrt(4 * math.pi * R ** 2 / (area / (n / 10)) / 12))))
            S = RA.self_pp_tuple(hp=hpx.HEALPix(nside=nside, order="nested"), planetary_radius=R, area=area, enclosing_area=enc,
                                 polygon=poly, xr=xr, yr=yr, max_threads=1, trials=100, measure="m2cnd")
            s = mem[(mem.host == h) & (mem.bin == b)].crater.to_numpy()
            lo2 = (cat.lon[s] + 180) % 360 - 180
            pts = [sph.create_point(longitude=x, latitude=y) for x, y in zip(lo2, cat.lat[s])]
            ids = [S.hp.lonlat_to_healpix(x * u.deg, y * u.deg) for x, y in zip(lo2, cat.lat[s])]
            hd = {}
            for q, k in zip(pts, ids):
                hd.setdefault(k, []).append(q)
            m0 = RA.kth_nearest_neighbour_pp(S, pts, ids, hd, k=2)[0]
            tr = [RA.run_trial(S, dm, n, t) for t in range(100)]
            chk.append({"host": int(h), "n": int(n), "craterstats_n_sigma": round(float((m0 - np.mean(tr)) / np.std(tr)), 2), "this_script": round(float(T.n_sigma[i]), 2)})
        J["craterstats_check"] = chk
    json.dump(J, open(os.path.join(a.out, f"interior_randomness_{a.tag}.json"), "w"), indent=1, default=float)
    print(json.dumps(J, indent=1, default=float))
