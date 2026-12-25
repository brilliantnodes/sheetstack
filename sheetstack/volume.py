"""Reading a Zarr volume only around a surface.

A scroll scan has more than a million million voxels, a surface needs a few hundred megabytes of them. `Volume` fetches
the chunks around given points, keeps the blocks that were needed in memory, and looks values up along the normals.
A yes/no volume (a surface prediction) is kept as single bits, so that the surroundings of a whole winding fit easily.
"""
from __future__ import annotations

import json
import os
import threading
import time
from concurrent.futures import ThreadPoolExecutor

import numba as nb
import numcodecs
import numpy as np
import requests

BLOCK = 64  # voxels along each side of the blocks kept in memory


class Volume:
    """A Zarr v2 array of bytes, indexed z, y, x, at a local path or an http(s) address.

    bits: keep only "above 127" for every voxel (surface predictions with the values 0 and 255).
    """

    def __init__(self, address: str, bits: bool = False, threads: int = 32):
        self.address = address.rstrip("/")
        if self.address.startswith("s3://"):
            bucket, _, path = self.address[5:].partition("/")
            self.address = f"https://{bucket}.s3.amazonaws.com/{path}"
        self.web = requests.Session()
        self.web.mount("https://", requests.adapters.HTTPAdapter(pool_maxsize=threads))
        # proxy and certificates are looked up once, not again for every one of some thousand chunks
        usual = self.web.merge_environment_settings(self.address, {}, None, None, None)
        self.web.proxies, self.web.verify, self.web.trust_env = usual["proxies"], usual["verify"], False
        meta = self._get(".zarray")
        if meta is None:
            raise FileNotFoundError(f"no Zarr v2 array at {self.address} (give the path of one level, for example .../0)")
        meta = json.loads(meta)
        if np.dtype(meta["dtype"]) != np.uint8:
            raise ValueError(f"expected a volume of bytes, found {meta['dtype']}")
        self.shape = np.array(meta["shape"])
        self.chunk = np.array(meta["chunks"])
        self.separator = meta.get("dimension_separator", ".")
        self.codec = numcodecs.get_codec(meta["compressor"]) if meta["compressor"] else None
        self.bits = bits
        self.pool = ThreadPoolExecutor(threads)
        self.lock = threading.Lock()
        self.bytes_read = 0
        self.places = np.full(-(-self.shape // BLOCK), -1, np.int32)  # block -> row in self.data, -2 = asked for, empty
        self.data = np.zeros((0, BLOCK, BLOCK, BLOCK // 8 if bits else BLOCK), np.uint8)
        self.used = 0

    def _get(self, key: str) -> bytes | None:
        if not self.address.startswith("http"):
            try:
                with open(os.path.join(self.address, key), "rb") as f:
                    return f.read()
            except FileNotFoundError:
                return None
        for attempt in range(6):
            try:
                r = self.web.get(f"{self.address}/{key}", timeout=60)
                if r.status_code in (403, 404):  # an empty chunk is not stored
                    return None
                r.raise_for_status()
                return r.content
            except requests.RequestException:  # cut off on the way
                if attempt == 5:
                    raise
            time.sleep(0.3 * 2**attempt)

    def _chunk(self, index) -> np.ndarray | None:
        raw = self._get(self.separator.join(str(int(i)) for i in index))
        if not raw:
            return None
        with self.lock:
            self.bytes_read += len(raw)
        return np.frombuffer(self.codec.decode(raw) if self.codec else raw, np.uint8).reshape(self.chunk)

    def fetch(self, points: np.ndarray, normals: np.ndarray, reach: int) -> None:
        """Bring every block within `reach` voxels of the points, along the normals, into memory."""
        wanted = np.zeros(self.places.shape, bool)
        steps = np.unique(np.r_[np.arange(-reach - 1, reach + 2, 16), reach + 1]).astype(np.float64)
        _mark(points, normals, steps, wanted)
        blocks = np.argwhere(wanted & (self.places == -1))
        if len(blocks) == 0:
            return
        first = self.used
        self.used += len(blocks)
        if self.used > len(self.data):
            grown = np.zeros((max(self.used, int(1.5 * len(self.data))), *self.data.shape[1:]), np.uint8)
            grown[:first] = self.data[:first]
            self.data = grown
        self.places[tuple(blocks.T)] = np.arange(first, self.used)
        # which chunks touch which blocks
        jobs: dict[tuple, list[int]] = {}
        low, high = blocks * BLOCK // self.chunk, (np.minimum((blocks + 1) * BLOCK, self.shape) - 1) // self.chunk
        for i, (a, b) in enumerate(zip(low, high)):
            for z in range(a[0], b[0] + 1):
                for y in range(a[1], b[1] + 1):
                    for x in range(a[2], b[2] + 1):
                        jobs.setdefault((z, y, x), []).append(i)

        def load(item):
            index, rows = item
            chunk = self._chunk(index)
            if chunk is None:
                return
            origin = np.array(index) * self.chunk
            for i in rows:
                corner = blocks[i] * BLOCK
                a, b = np.maximum(corner, origin), np.minimum(corner + BLOCK, origin + self.chunk)
                part = chunk[tuple(slice(s, e) for s, e in zip(a - origin, b - origin))]
                to = tuple(slice(s, e) for s, e in zip(a - corner, b - corner))
                if not self.bits:
                    self.data[first + i][to] = part
                elif part.shape[2] == BLOCK:
                    self.data[first + i][to[:2]] = np.packbits(part > 127, axis=2, bitorder="little")
                else:
                    whole = np.zeros((*part.shape[:2], BLOCK), bool)
                    whole[:, :, to[2]] = part > 127
                    with self.lock:
                        self.data[first + i][to[:2]] |= np.packbits(whole, axis=2, bitorder="little")

        list(self.pool.map(load, jobs.items()))

    def layers(self, points: np.ndarray, normals: np.ndarray, reach: int) -> np.ndarray:
        """Values of the nearest voxels at points + j * normals, j = -reach..reach -> [2 reach + 1, points], bytes."""
        points, normals = np.ascontiguousarray(points, np.float64), np.ascontiguousarray(normals, np.float64)
        self.fetch(points, normals, reach)
        out = np.zeros((2 * reach + 1, len(points)), np.uint8)
        (_layers_bits if self.bits else _layers_bytes)(self.data, self.places, points, normals, reach, out)
        return out

    def smooth_layers(self, points: np.ndarray, normals: np.ndarray, reach: int) -> np.ndarray:
        """As `layers`, interpolated between the eight voxels around every place. Not for yes/no volumes."""
        if self.bits:
            raise ValueError("a volume kept as bits has no values in between")
        points, normals = np.ascontiguousarray(points, np.float64), np.ascontiguousarray(normals, np.float64)
        self.fetch(points, normals, reach + 1)
        out = np.zeros((2 * reach + 1, len(points)), np.uint8)
        _layers_linear(self.data, self.places, points, normals, reach, out)
        return out


@nb.njit(cache=True)
def _mark(points, normals, steps, wanted):
    a, b, c = wanted.shape
    for i in range(len(points)):
        for s in steps:
            z = int(np.floor(points[i, 0] + s * normals[i, 0]))
            y = int(np.floor(points[i, 1] + s * normals[i, 1]))
            x = int(np.floor(points[i, 2] + s * normals[i, 2]))
            for corner in range(8):
                p = (z + 2 * (corner >> 2) - 1) >> 6
                q = (y + 2 * ((corner >> 1) & 1) - 1) >> 6
                r = (x + 2 * (corner & 1) - 1) >> 6
                if 0 <= p < a and 0 <= q < b and 0 <= r < c:
                    wanted[p, q, r] = True


@nb.njit(parallel=True, cache=True)
def _layers_bits(data, places, points, normals, reach, out):
    a, b, c = places.shape
    n = len(points)
    for part in nb.prange((n + 4095) // 4096):
        for i in range(part * 4096, min(n, (part + 1) * 4096)):
            for j in range(-reach, reach + 1):
                z = int(np.floor(points[i, 0] + j * normals[i, 0] + 0.5))
                y = int(np.floor(points[i, 1] + j * normals[i, 1] + 0.5))
                x = int(np.floor(points[i, 2] + j * normals[i, 2] + 0.5))
                p, q, r = z >> 6, y >> 6, x >> 6
                if 0 <= p < a and 0 <= q < b and 0 <= r < c:
                    k = places[p, q, r]
                    if k >= 0:
                        out[j + reach, i] = 255 * ((data[k, z & 63, y & 63, (x & 63) >> 3] >> (x & 7)) & 1)


@nb.njit(parallel=True, cache=True)
def _layers_bytes(data, places, points, normals, reach, out):
    a, b, c = places.shape
    n = len(points)
    for part in nb.prange((n + 4095) // 4096):
        for i in range(part * 4096, min(n, (part + 1) * 4096)):
            for j in range(-reach, reach + 1):
                z = int(np.floor(points[i, 0] + j * normals[i, 0] + 0.5))
                y = int(np.floor(points[i, 1] + j * normals[i, 1] + 0.5))
                x = int(np.floor(points[i, 2] + j * normals[i, 2] + 0.5))
                p, q, r = z >> 6, y >> 6, x >> 6
                if 0 <= p < a and 0 <= q < b and 0 <= r < c:
                    k = places[p, q, r]
                    if k >= 0:
                        out[j + reach, i] = data[k, z & 63, y & 63, x & 63]


@nb.njit(parallel=True, cache=True)
def _layers_linear(data, places, points, normals, reach, out):
    a, b, c = places.shape
    n = len(points)
    for part in nb.prange((n + 1023) // 1024):
        for i in range(part * 1024, min(n, (part + 1) * 1024)):
            for j in range(-reach, reach + 1):
                fz = points[i, 0] + j * normals[i, 0]
                fy = points[i, 1] + j * normals[i, 1]
                fx = points[i, 2] + j * normals[i, 2]
                z0, y0, x0 = int(np.floor(fz)), int(np.floor(fy)), int(np.floor(fx))
                wz, wy, wx = fz - z0, fy - y0, fx - x0
                total = 0.0
                for corner in range(8):
                    z, y, x = z0 + (corner >> 2), y0 + ((corner >> 1) & 1), x0 + (corner & 1)
                    p, q, r = z >> 6, y >> 6, x >> 6
                    if 0 <= p < a and 0 <= q < b and 0 <= r < c:
                        k = places[p, q, r]
                        if k >= 0:
                            w = (wz if corner >> 2 else 1 - wz) * (wy if (corner >> 1) & 1 else 1 - wy)
                            total += w * (wx if corner & 1 else 1 - wx) * data[k, z & 63, y & 63, x & 63]
                out[j + reach, i] = int(total + 0.5)
