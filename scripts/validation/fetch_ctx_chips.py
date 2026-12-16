"""Cut CTX chips from the global mosaic tile service (Murray Lab beta01 mosaic, hosted by Esri).

  python scripts/validation/fetch_ctx_chips.py WINDOWS.json DEST [--px 900] [--workers 4]

Chips are local equirectangular windows, DEST/<pair_id>.npz with ctx (uint8, 0 = no data) and the window.
Credit: NASA/JPL/MSSS/The Murray Lab.
"""
import argparse, io, json, math, os, time
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
import numpy as np, requests
from PIL import Image
ap = argparse.ArgumentParser(); ap.add_argument("windows"); ap.add_argument("dest"); ap.add_argument("--px", type=int, default=900); ap.add_argument("--workers", type=int, default=4)
a = ap.parse_args(); os.makedirs(a.dest, exist_ok=True)
URL = "https://astro.arcgis.com/arcgis/rest/services/OnMars/CTX1/MapServer/tile/{}/{}/{}"; KM = math.pi / 180 * 3389.5; S = requests.Session(); BYTES = [0]
@lru_cache(maxsize=400)
def tile(z, y, x):
    for k in range(4):
        try:
            r = S.get(URL.format(z, y, x), timeout=60)
            if r.status_code == 200:
                BYTES[0] += len(r.content); im = Image.open(io.BytesIO(r.content)).convert("LA"); g, al = np.array(im)[..., 0], np.array(im)[..., 1]
                return np.where(al > 0, np.maximum(g, 1), 0).astype(np.uint8)
            if r.status_code in (400, 404): return np.zeros((512, 512), np.uint8)
        except (requests.RequestException, OSError): pass  # dropped connection or truncated image
        time.sleep(2 ** k)
    print(f"unreadable tile {z}/{y}/{x}, left blank", flush=True); return np.zeros((512, 512), np.uint8)
def chip(w):
    f = os.path.join(a.dest, f"{w['pair_id']}.npz")
    if os.path.exists(f): return
    res = 2 * w["hw_km"] / a.px / KM; z = int(np.clip(math.ceil(math.log2(180 / 512 / res)), 0, 12)); d = 180 / 2 ** z / 512
    off = (np.arange(a.px) + .5) / a.px * 2 - 1; la = w["clat"] - off * w["hw_km"] / KM; lo = (w["clon"] + off * w["hw_km"] / KM / math.cos(math.radians(w["clat"])) + 180) % 360
    r, c = ((90 - la) / d).astype(int), (lo / d).astype(int) % (2 ** (z + 1) * 512); out = np.zeros((a.px, a.px), np.uint8)
    for ty in np.unique(r // 512):
        for tx in np.unique(c // 512):
            t = tile(z, int(ty), int(tx)); i, j = np.where(r // 512 == ty)[0], np.where(c // 512 == tx)[0]; out[np.ix_(i, j)] = t[np.ix_(r[i] % 512, c[j] % 512)]
    np.savez_compressed(f, ctx=out, **w)
W = json.load(open(a.windows))
with ThreadPoolExecutor(a.workers) as ex: list(ex.map(chip, W))
print(len(W), "chips,", round(BYTES[0] / 1e6), "MB fetched")
