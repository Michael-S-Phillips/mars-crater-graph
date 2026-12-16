"""Build the blind-check page: images, circles labeled A/B at random, and a form; the key stays out of it.

  python scripts/validation/build_blind_page.py --work work/blind --out outputs --template scripts/validation/blind_page.html

Writes work/blind/page/{index.html,items.json,img/*.jpg} and work/blind/KEY_do_not_open.csv. 12 pairs are
shown twice with the labels swapped, at least 50 places apart, to measure how repeatable the calls are.
"""
import argparse, base64, json, os, shutil, subprocess, sys
import numpy as np, pandas as pd
from PIL import Image
ap = argparse.ArgumentParser(); ap.add_argument("--work", required=True); ap.add_argument("--out", required=True); ap.add_argument("--template", required=True); ap.add_argument("--repeats", type=int, default=12); ap.add_argument("--seed", type=int, default=4107)
a = ap.parse_args(); rng = np.random.default_rng(a.seed); W = a.work
c = pd.read_parquet(f"{W}/candidates.parquet"); n = pd.read_csv(f"{a.out}/nodes.csv.gz", usecols=["lat", "lon", "D_km"])
z = {p: np.load(f"{W}/chips/{p}.npz") for p in c.pair_id}; c["gap"] = [float((z[p]["ctx"] == 0).mean()) for p in c.pair_id]
s = c[c.gap <= .02].sort_values("order"); s = s[s.groupby("stratum").cumcount() < s.want]; s = s.sample(frac=1, random_state=int(rng.integers(1e9))).reset_index(drop=True)
m = len(s); rep = rng.choice(60, a.repeats, replace=False); order = [(i, 0) for i in range(m)]
for i in sorted(rep): order.insert(int(rng.integers(i + 60, len(order) + 1)), (int(i), 1))
first = np.array([["A", "B"], ["B", "A"]])[rng.integers(0, 2, m)]; codes = rng.choice(np.arange(1000, 10000), len(order), replace=False); R = np.pi / 180 * 3389.5
shutil.rmtree(f"{W}/page", ignore_errors=True); os.makedirs(f"{W}/page/img"); items, key = [], []
near = [{"pair_id": f"{int(e.pair_id)}_near", "clat": float(n.lat[e.small]), "clon": float(n.lon[e.small] % 360), "hw_km": float(max(2 * n.D_km[e.small], 1.2))} for e in s.itertuples() if n.D_km[e.small] / 2 < .2 * float(z[e.pair_id]["hw_km"])]
json.dump(near, open(f"{W}/near.json", "w")); subprocess.run([sys.executable, os.path.join(os.path.dirname(__file__), "fetch_ctx_chips.py"), f"{W}/near.json", f"{W}/chips"], check=True); near = {w["pair_id"] for w in near}
for pos, ((i, r), code) in enumerate(zip(order, codes)):
    e = s.iloc[i]; lab = first[i][::-1] if r else first[i]; it = {"id": str(code)}
    for view, name in (("", f"{e.pair_id}"), ("z", f"{e.pair_id}_near")):
        if view and name not in near: continue
        q = np.load(f"{W}/chips/{name}.npz"); im = q["ctx"].astype(float); v = im[im > 0]; lo, hi = np.percentile(v, [1, 99]); hw = float(q["hw_km"])
        Image.fromarray((np.clip((im - lo) / (hi - lo), 0, 1) * 255).astype(np.uint8)).save(f"{W}/page/img/{code}{view}.jpg", quality=82); it["km" + view] = round(2 * hw, 1)
        for tag, L in zip(("big", "small"), lab):
            k = e[tag]; x = ((n.lon[k] - float(q["clon"]) + 180) % 360 - 180) * np.cos(np.radians(float(q["clat"]))) * R; y = (n.lat[k] - float(q["clat"])) * R
            x, y = x - .21, y - .17  # catalog centers sit 0.21 km east and 0.17 km north of the rims on CTX (outputs/mesa/SUMMARY.md)
            it[L + view] = [round(float((x / hw + 1) / 2), 4), round(float((1 - y / hw) / 2), 4), round(float(n.D_km[k] / 4 / hw), 4)]
    items.append({k: it[k] for k in ("id", "km", "A", "B", "kmz", "Az", "Bz") if k in it}); yl = lab[0] if e.younger == e.big else lab[1]
    key.append({"id": code, "position": pos, "repeat": r, "pair_id": e.pair_id, "graph_younger": yl, "stratum": e.stratum, "population": e.population, "method": e.method, "region": e.region, "D_small": n.D_km[e.small], "D_big": n.D_km[e.big]})
for j in range(0, len(items), 12):  # images packed 12 positions to a file, so the page is 14 files in place of 199
    pack = {}
    for it in items[j:j + 12]:
        it["p"] = j // 12
        for view in ("", "z"):
            f = f"{W}/page/img/{it['id']}{view}.jpg"
            if os.path.exists(f): pack[it["id"] + view] = "data:image/jpeg;base64," + base64.b64encode(open(f, "rb").read()).decode()
    json.dump(pack, open(f"{W}/page/pack{j // 12:02d}.json", "w"))
shutil.rmtree(f"{W}/page/img"); json.dump(items, open(f"{W}/page/items.json", "w")); pd.DataFrame(key).to_csv(f"{W}/KEY_do_not_open.csv", index=False); shutil.copy(a.template, f"{W}/page/index.html")
print(m, "pairs +", a.repeats, "repeats;", s.groupby("region").size().to_dict(), "; graph says A for", np.mean([k["graph_younger"] == "A" for k in key]).round(2))
