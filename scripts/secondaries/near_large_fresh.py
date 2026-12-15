"""Reversal rates of host pairs near and far from large fresh craters.

  python scripts/secondaries/near_large_fresh.py --run RUNDIR --graph outputs --out outputs/secondaries --tag all

A pair is assigned the smallest distance, in radii of the large crater and measured rim
to host center, from its older host to any class 4 crater of D >= Dbig that is not
itself in the pair. Classes are fixed multiples of the radius. Reversal model as in
reversal_bootstrap.py.
"""
import argparse, json, os, sys
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
from reversal_bootstrap import load, summarize

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True); ap.add_argument("--graph", required=True)
    ap.add_argument("--out", required=True); ap.add_argument("--tag", required=True); ap.add_argument("--boot", type=int, default=100)
    a = ap.parse_args()
    n = pd.read_csv(os.path.join(a.graph, "nodes.csv.gz"), low_memory=False)
    la, lo = np.radians(n.lat.to_numpy()), np.radians(n.lon.to_numpy())
    X = np.c_[np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)]
    D = n.D_km.to_numpy()
    E = load(a.run); o, y = E.older.to_numpy(), E.younger.to_numpy()
    J = {}
    for Db in (20, 50):
        big = np.flatnonzero((n.DEG_RIM == 4) & (D >= Db))
        ang = np.arccos(np.clip(X[o] @ X[big].T, -1, 1)) * 3389.5
        ang[(o[:, None] == big[None]) | (y[:, None] == big[None])] = np.inf
        x = (ang / (D[big] / 2)[None]).min(1)
        E["x"] = x
        for lab, m in ((f"D>={Db}, within 5 R", x < 5), (f"D>={Db}, 5-10 R", (x >= 5) & (x < 10)),
                       (f"D>={Db}, within 10 R", x < 10), (f"D>={Db}, 10-20 R", (x >= 10) & (x < 20)), (f"D>={Db}, beyond 20 R", x >= 20)):
            s = E[m].reset_index(drop=True)
            if len(s) < 60:
                J[lab] = {"n_pairs": int(len(s)), "note": "too few pairs to fit"}; print(lab, J[lab]); continue
            J[lab] = {"n_pairs": int(len(s)), **summarize(s, a.boot, 10)}
            print(lab, {k: J[lab][k] for k in ("n_pairs", "n", "ratio_small", "sigma_small", "rev_small", "rev_small_95", "rev_large", "rev_large_95")}, flush=True)
    json.dump(J, open(os.path.join(a.out, f"near_large_fresh_{a.tag}.json"), "w"), indent=1)
