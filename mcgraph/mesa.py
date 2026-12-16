"""Windowed reader for MESA, the 18 m global CTX-derived DEM of Mars.

The DEM is one cloud-optimized GeoTIFF (s3://planetarydems/mars/mesa/v1/, CC BY 4.0) on an
equirectangular grid, so pixels shrink in x by cos(latitude). `MesaDEM.grid` returns
elevations on a local azimuthal-equidistant grid in meters, and `MesaDEM.sample` returns
bilinear samples at any latitude and longitude, so `evidence.rim_profiles` can use it.

Overview level L has a pixel of 18 * 2**L m. Tiles read over the network are kept in
`cache_dir`; a full local copy (`local_dem`) or a local level 3 array (`local_l3`, raw
little-endian float32 in 512 x 512 tiles, row-major by tile) is used in place of the
network when it exists.
"""
from __future__ import annotations

import os
import threading
import time
from collections import OrderedDict

import numpy as np

from .catalog import R_MARS_KM

URL = ("/vsicurl/https://planetarydems.s3.us-west-2.amazonaws.com/"
       "mars/mesa/v1/dem/mesa_mars_dem_18m_v1.tif")
ENV = dict(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR", GDAL_HTTP_MULTIRANGE="YES",
           GDAL_HTTP_MERGE_CONSECUTIVE_RANGES="YES", GDAL_HTTP_MAX_RETRY="6",
           GDAL_HTTP_RETRY_DELAY="2", GDAL_CACHEMAX=256)
WIDTH, HEIGHT, TILE = 1185494, 592747, 512
PIXEL_M = 18.0
NODATA = -9999.0


def level_for(D_km: float, px_across: float = 50.0, max_level: int = 8) -> int:
    """Coarsest overview level that still puts >= px_across pixels on the diameter."""
    n = D_km * 1000.0 / (px_across * PIXEL_M)
    return int(np.clip(np.floor(np.log2(max(n, 1.0))), 0, max_level))


def aeqd_to_latlon(lat0, lon0, x_m, y_m):
    """Inverse azimuthal-equidistant projection about (lat0, lon0); x east, y north (m)."""
    c = np.hypot(x_m, y_m) / (R_MARS_KM * 1000.0)
    az = np.arctan2(x_m, y_m)
    p0 = np.radians(lat0)
    sp = np.sin(p0) * np.cos(c) + np.cos(p0) * np.sin(c) * np.cos(az)
    lat = np.arcsin(np.clip(sp, -1, 1))
    lon = np.radians(lon0) + np.arctan2(np.sin(az) * np.sin(c) * np.cos(p0),
                                        np.cos(c) - np.sin(p0) * sp)
    return np.degrees(lat), np.degrees(lon)


def _write_tile(path, a):
    """One cached tile, compressed like the source (about a third of the raw size)."""
    import rasterio
    with rasterio.open(path, "w", driver="GTiff", height=a.shape[0], width=a.shape[1], count=1, dtype="float32",
                       compress="deflate", predictor=3, zlevel=1,
                       transform=rasterio.Affine(1, 0, 0, 0, -1, 0)) as d:
        d.write(a, 1)


def _read_tile(path):
    import rasterio
    with rasterio.open(path) as d:
        return d.read(1)


class MesaDEM:
    """Elevation in meters above the MOLA areoid, NaN where MESA has no data.

    max_fill  highest mask value to keep: 0 = CTX-derived only, 1 = also network infill,
              2 = also short bridges and seams, 3 = also MOLA fill (default 2)
    """

    lat_max = 90.0

    def __init__(self, url: str = URL, mask_path: str | None = None, cache_dir: str | None = None,
                 local_dem: str | None = None, local_l3: str | None = None, max_fill: int = 2,
                 level: int | None = None, mem_tiles: int = 400):
        self.url = local_dem if local_dem and os.path.exists(local_dem) else url
        self.remote = self.url.startswith("/vsi")
        self.mask_path, self.cache_dir, self.max_fill, self.level = mask_path, cache_dir, max_fill, level
        self._tls, self._lock = threading.local(), threading.Lock()
        self._mem, self._nmem = OrderedDict(), mem_tiles
        self.bytes_read = 0
        self._shape = {}
        if self.url == URL:     # known grid: no network needed until a tile is read
            self._shape = {L: (HEIGHT // 2 ** L, WIDTH // 2 ** L) for L in range(9)}
        self.height, self.width = self.shape(0)
        self.l3 = None
        if local_l3 and os.path.exists(local_l3):
            h3, w3 = self.shape(3)
            self.l3 = np.memmap(local_l3, dtype="<f4", mode="r",
                                shape=(-(-h3 // TILE), -(-w3 // TILE), TILE, TILE))

    def at_level(self, level: int) -> "MesaDEM":
        """The same DEM with a fixed level for `sample` (shares the tile caches)."""
        v = object.__new__(MesaDEM)
        v.__dict__.update(self.__dict__)
        v.level = level
        return v

    def _ds(self, which, level):
        import rasterio
        d = self._tls.__dict__.setdefault("open", {})
        if (which, level) not in d:
            if "env" not in self._tls.__dict__:
                self._tls.env = rasterio.Env(**ENV)
                self._tls.env.__enter__()
            path = self.url if which == "dem" else self.mask_path
            kw = {} if level == 0 else {"overview_level": level - 1}
            d[(which, level)] = rasterio.open(path, **kw)
        return d[(which, level)]

    def shape(self, level):
        if level not in self._shape:
            ds = self._ds("dem", level)
            self._shape[level] = (ds.height, ds.width)
        return self._shape[level]

    def _tile(self, which, level, i, j):
        key = (which, level, i, j)
        with self._lock:
            if key in self._mem:
                self._mem.move_to_end(key)
                return self._mem[key]
        h, w = self.shape(level)
        r0, c0 = i * TILE, j * TILE
        nr, nc = min(TILE, h - r0), min(TILE, w - c0)
        if which == "dem" and level == 3 and self.l3 is not None:
            a = np.array(self.l3[i, j, :nr, :nc])
        else:
            f = None
            if which == "dem" and self.remote and self.cache_dir:
                f = os.path.join(self.cache_dir, f"L{level}", str(i), f"{j}.tif")
            if f and os.path.exists(f):
                a = _read_tile(f)
            else:
                from rasterio.windows import Window
                for k in range(5):
                    try:
                        a = self._ds(which, level).read(1, window=Window(c0, r0, nc, nr))
                        break
                    except Exception:
                        if k == 4:
                            raise
                        self._tls.__dict__.pop("open", None)
                        time.sleep(2 * (k + 1))
                if f:
                    self.bytes_read += a.nbytes
                    os.makedirs(os.path.dirname(f), exist_ok=True)
                    tmp = f"{f}.{os.getpid()}.{threading.get_ident()}.tmp"
                    _write_tile(tmp, a)
                    os.replace(tmp, f)
        with self._lock:
            self._mem[key] = a
            while len(self._mem) > self._nmem:
                self._mem.popitem(last=False)
        return a

    def window(self, level, r0, r1, c0, c1, which="dem"):
        """Rows r0..r1-1 and columns c0..c1-1; columns wrap in longitude."""
        h, w = self.shape(level)
        r0, r1 = max(r0, 0), min(r1, h)
        out = np.empty((r1 - r0, c1 - c0), np.float32 if which == "dem" else np.uint8)
        for seg0 in range((c0 // w) * w, c1, w):
            a0, a1 = max(c0, seg0), min(c1, seg0 + w)
            for i in range(r0 // TILE, (r1 - 1) // TILE + 1):
                for j in range((a0 - seg0) // TILE, (a1 - 1 - seg0) // TILE + 1):
                    t = self._tile(which, level, i, j)
                    y0, x0 = i * TILE, j * TILE + seg0
                    ra, rb = max(r0, y0), min(r1, y0 + t.shape[0])
                    ca, cb = max(a0, x0), min(a1, x0 + t.shape[1])
                    out[ra - r0:rb - r0, ca - c0:cb - c0] = t[ra - y0:rb - y0, ca - x0:cb - x0]
        return out, r0

    def sample(self, lat, lon, level=None):
        """Bilinear elevation at lat, lon (any shape). NaN if any of the 4 pixels is empty
        or excluded by the mask."""
        level = self.level if level is None else level
        level = 0 if level is None else level
        lat = np.asarray(lat, float); lon = np.asarray(lon, float)
        h, w = self.shape(level)
        r = (90.0 - lat) / 180.0 * h - 0.5
        ref = lon.flat[0] if lon.size else 0.0
        lo = ref + (lon - ref + 180.0) % 360.0 - 180.0     # continuous across the seam
        c = (lo + 180.0) / 360.0 * w - 0.5
        r = np.clip(r, 0, h - 1.001)
        r0, c0 = np.floor(r).astype(np.int64), np.floor(c).astype(np.int64)
        fr, fc = (r - r0).astype(np.float32), (c - c0).astype(np.float32)
        rows, cols = (int(r0.min()), int(r0.max()) + 2), (int(c0.min()), int(c0.max()) + 2)
        if (rows[1] - rows[0]) * (cols[1] - cols[0]) > max(16 * r0.size, 4_000_000):
            # sparse samples in a huge window (large craters, or windows near a pole that span
            # all longitudes): pick pixels tile by tile and never build the window
            get = lambda which: [self._pick(which, level, r0 + dr, c0 + dc) for dr in (0, 1) for dc in (0, 1)]
        else:
            def get(which):
                v, top = self.window(level, *rows, *cols, which)
                i, j = r0 - top, c0 - cols[0]
                return [v[i + dr, j + dc] for dr in (0, 1) for dc in (0, 1)]
        q = [np.where(v <= -9000, np.nan, v) for v in get("dem")]
        if self.mask_path and self.max_fill < 3:
            q = [np.where(m > self.max_fill, np.nan, v) for v, m in zip(q, get("mask"))]
        return (1 - fr) * ((1 - fc) * q[0] + fc * q[1]) + fr * ((1 - fc) * q[2] + fc * q[3])

    def _pick(self, which, level, r, c):
        """Pixel values at integer rows and columns (any shape), reading one tile at a time."""
        h, w = self.shape(level)
        shape = np.shape(r); r, c = np.clip(r, 0, h - 1).ravel(), (c % w).ravel()
        nt = -(-w // TILE)
        key = r // TILE * nt + c // TILE
        o = np.argsort(key, kind="stable")
        cut = np.flatnonzero(np.diff(key[o])) + 1
        out = np.empty(len(r), np.float32 if which == "dem" else np.uint8)
        for g in np.split(o, cut):
            i, j = divmod(int(key[g[0]]), nt)
            out[g] = self._tile(which, level, i, j)[r[g] - i * TILE, c[g] - j * TILE]
        return out.reshape(shape)

    def grid(self, lat0, lon0, D_km, k=2.0, n_across=80, level=None):
        """Elevations out to k radii on an azimuthal-equidistant grid centered on the crater.

        Returns (z, x, y) in meters, row 0 at the north edge; n_across cells per diameter.
        """
        return aeqd_grid(self, lat0, lon0, D_km, k, n_across,
                         level=level_for(D_km) if level is None else level)


def aeqd_grid(dem, lat0, lon0, D_km, k=2.0, n_across=80, **kw):
    """`MesaDEM.grid` for any DEM with a sample(lat, lon) method (for example MolaDEM)."""
    half = k * D_km * 500.0
    n = int(round(k * n_across)) | 1
    v = np.linspace(-half, half, n)
    x, y = np.meshgrid(v, v[::-1])
    la, lo = aeqd_to_latlon(lat0, lon0, x, y)
    return dem.sample(la, lo, **kw), x, y
