"""Reading a Zarr volume only around a surface.

A scroll scan has more than a million million voxels, a surface needs a few hundred megabytes of them. `Volume` fetches
the chunks around given points, keeps them in memory in blocks, and looks values up along the normals. A yes/no volume (a
surface prediction) is kept as single bits, so that the surroundings of a whole winding fit easily. What is in memory
stays there for the next surface nearby, until somebody calls `forget`.
"""
from __future__ import annotations

import itertools
import json
import os
import threading
import time
from concurrent.futures import ThreadPoolExecutor

import numba as nb
import numcodecs
import numpy as np
import requests


def asked(web, address: str, **options) -> bytes | None:
    """The contents of a web address, or None if there is nothing. Asks again if the connection is cut off."""
    for attempt in range(8):
        try:
            r = web.get(address, timeout=60, **options)
            if r.status_code in (403, 404):
                return None
            r.raise_for_status()
            return r.content
        except requests.RequestException:
            if attempt == 7:
                raise
        time.sleep(min(0.3 * 2**attempt, 10))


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
        # the blocks kept in memory: as large as the chunks, but not more than 64 voxels along each side
        self.shift = int(np.clip(np.log2(self.chunk.min()), 3, 6))
        self.block = block = 1 << self.shift
        self.places = np.full(-(-self.shape // block), -1, np.int32)  # block -> row in self.data
        self.data = np.zeros((0, block, block, block // 8 if bits else block), np.uint8)
        self.used = 0
        # the chunks in which every block begins and ends, along each axis
        corner = [np.arange(n) * block for n in self.places.shape]
        self.first = [a // c for a, c in zip(corner, self.chunk)]
        self.last = [(np.minimum(a + block, n) - 1) // c for a, n, c in zip(corner, self.shape, self.chunk)]

    def _get(self, key: str) -> bytes | None:
        if self.address.startswith("http"):
            return asked(self.web, f"{self.address}/{key}")
        try:
            with open(os.path.join(self.address, key), "rb") as f:
                return f.read()
        except FileNotFoundError:  # an empty chunk is not stored
            return None

    def _chunk(self, index) -> np.ndarray | None:
        raw = self._get(self.separator.join(str(int(i)) for i in index))
        if not raw:
            return None
        with self.lock:
            self.bytes_read += len(raw)
        return np.frombuffer(self.codec.decode(raw) if self.codec else raw, np.uint8).reshape(self.chunk)

    def _whole(self, blocks: np.ndarray) -> np.ndarray:
        """These blocks, and all others inside the chunks they touch."""
        touched, at = np.zeros(-(-self.shape // self.chunk), bool), np.argwhere(blocks).T
        for ends in itertools.product((self.first, self.last), repeat=3):
            touched[tuple(end[axis][at[axis]] for axis, end in enumerate(ends))] = True
        inside = [np.flatnonzero(a == b) for a, b in zip(self.first, self.last)]
        whole = blocks.copy()
        whole[np.ix_(*inside)] |= touched[np.ix_(*(a[i] for a, i in zip(self.first, inside)))]
        return whole

    def fetch(self, points: np.ndarray, normals: np.ndarray, reach: int) -> None:
        """Bring every block within `reach` steps of the points, along the normals, into memory."""
        wanted = np.zeros(self.places.shape, bool)
        pieces = max(1, int(np.ceil(reach / 8)))  # of the way along a normal
        half = reach / pieces
        _mark(points, normals, half * np.arange(1.0 - pieces, pieces, 2), half, self.shift, wanted)
        wanted &= self.places == -1
        if not wanted.any():
            return
        if self.bits:  # a surface that is moved and looked at again needs the rest of its chunks sooner or later
            wanted = self._whole(wanted) & (self.places == -1)
        blocks, block = np.argwhere(wanted), self.block
        first = self.used
        self.used += len(blocks)
        if self.used > len(self.data):
            grown = np.zeros((max(self.used, int(1.5 * len(self.data))), *self.data.shape[1:]), np.uint8)
            grown[:first] = self.data[:first]
            self.data = grown
        self.places[tuple(blocks.T)] = np.arange(first, self.used)
        # which chunks touch which blocks
        jobs: dict[tuple, list[int]] = {}
        low, high = (np.stack([a[i] for a, i in zip(ends, blocks.T)], -1) for ends in (self.first, self.last))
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
                corner = blocks[i] * block
                a, b = np.maximum(corner, origin), np.minimum(corner + block, origin + self.chunk)
                part = chunk[tuple(slice(s, e) for s, e in zip(a - origin, b - origin))]
                to = tuple(slice(s, e) for s, e in zip(a - corner, b - corner))
                if not self.bits:
                    self.data[first + i][to] = part
                elif part.shape[2] == block:
                    self.data[first + i][to[:2]] = np.packbits(part > 127, axis=2, bitorder="little")
                else:
                    whole = np.zeros((*part.shape[:2], block), bool)
                    whole[:, :, to[2]] = part > 127
                    with self.lock:
                        self.data[first + i][to[:2]] |= np.packbits(whole, axis=2, bitorder="little")

        try:
            list(self.pool.map(load, jobs.items()))
        except BaseException:  # whoever asks again must not take these blocks for empty ones
            self.places[tuple(blocks.T)] = -1
            raise

    def forget(self, most: float = 1e9) -> None:
        """Give back the memory of all blocks if they take up more than so many bytes."""
        if self.data.nbytes > most:
            self.places[:] = -1
            self.data, self.used = np.zeros((0, *self.data.shape[1:]), np.uint8), 0

    def layers(self, points: np.ndarray, normals: np.ndarray, reach: int) -> np.ndarray:
        """Values of the nearest voxels at points + j * normals, j = -reach..reach -> [2 reach + 1, points], bytes."""
        points, normals = np.ascontiguousarray(points, np.float64), np.ascontiguousarray(normals, np.float64)
        self.fetch(points, normals, reach)
        out = np.zeros((2 * reach + 1, len(points)), np.uint8)
        (_layers_bits if self.bits else _layers_bytes)(self.data, self.places, self.shift, points, normals, reach, out)
        return out

    def smooth_layers(self, points: np.ndarray, normals: np.ndarray, reach: int) -> np.ndarray:
        """As `layers`, interpolated between the eight voxels around every place. Not for yes/no volumes."""
        if self.bits:
            raise ValueError("a volume kept as bits has no values in between")
        points, normals = np.ascontiguousarray(points, np.float64), np.ascontiguousarray(normals, np.float64)
        self.fetch(points, normals, reach + 1)
        out = np.zeros((2 * reach + 1, len(points)), np.uint8)
        _layers_linear(self.data, self.places, self.shift, points, normals, reach, out)
        return out


class Crests:
    """A phase map that is asked like a surface prediction, for scans that have none. The map is 255 on a sheet and 0 half
    way to the next one; yes is where it is above 191, a sixth of the way to either side of a sheet. That gives bands about
    as thick as those of a prediction. larger: voxels of the prediction's grid along one voxel of the map."""

    def __init__(self, phase: Volume, larger: int):
        self.phase, self.larger, self.address, self.shape = phase, larger, phase.address, phase.shape * larger

    def layers(self, points: np.ndarray, normals: np.ndarray, reach: int) -> np.ndarray:
        found = self.phase.smooth_layers((points + 0.5) / self.larger - 0.5, normals / self.larger, reach)
        return np.where(found > 191, np.uint8(255), np.uint8(0))

    def forget(self) -> None:
        self.phase.forget()


def prediction(address: str, larger: int = 0) -> Volume | Crests:
    """Where sheets are, yes or no: a surface prediction, or a phase map with voxels so many times larger in its place."""
    return Crests(Volume(address), larger) if larger else Volume(address, bits=True)


@nb.njit(cache=True)
def _mark(points, normals, steps, half, shift, wanted):
    """Marks the blocks around pieces of the normals: `half` a piece on either side of every step."""
    a, b, c = wanted.shape
    for i in range(len(points)):
        fz, fy, fx = half * abs(normals[i, 0]) + 1, half * abs(normals[i, 1]) + 1, half * abs(normals[i, 2]) + 1
        for s in steps:
            z, y, x = points[i, 0] + s * normals[i, 0], points[i, 1] + s * normals[i, 1], points[i, 2] + s * normals[i, 2]
            for p in range(max(int(np.floor(z - fz)) >> shift, 0), min((int(np.floor(z + fz)) >> shift) + 1, a)):
                for q in range(max(int(np.floor(y - fy)) >> shift, 0), min((int(np.floor(y + fy)) >> shift) + 1, b)):
                    for r in range(max(int(np.floor(x - fx)) >> shift, 0), min((int(np.floor(x + fx)) >> shift) + 1, c)):
                        wanted[p, q, r] = True


@nb.njit(parallel=True, cache=True)
def _layers_bits(data, places, shift, points, normals, reach, out):
    (a, b, c), rest = places.shape, (1 << shift) - 1
    n = len(points)
    for part in nb.prange((n + 4095) // 4096):
        for i in range(part * 4096, min(n, (part + 1) * 4096)):
            for j in range(-reach, reach + 1):
                z = int(np.floor(points[i, 0] + j * normals[i, 0] + 0.5))
                y = int(np.floor(points[i, 1] + j * normals[i, 1] + 0.5))
                x = int(np.floor(points[i, 2] + j * normals[i, 2] + 0.5))
                p, q, r = z >> shift, y >> shift, x >> shift
                if 0 <= p < a and 0 <= q < b and 0 <= r < c:
                    k = places[p, q, r]
                    if k >= 0:
                        out[j + reach, i] = 255 * ((data[k, z & rest, y & rest, (x & rest) >> 3] >> (x & 7)) & 1)


@nb.njit(parallel=True, cache=True)
def _layers_bytes(data, places, shift, points, normals, reach, out):
    (a, b, c), rest = places.shape, (1 << shift) - 1
    n = len(points)
    for part in nb.prange((n + 4095) // 4096):
        for i in range(part * 4096, min(n, (part + 1) * 4096)):
            for j in range(-reach, reach + 1):
                z = int(np.floor(points[i, 0] + j * normals[i, 0] + 0.5))
                y = int(np.floor(points[i, 1] + j * normals[i, 1] + 0.5))
                x = int(np.floor(points[i, 2] + j * normals[i, 2] + 0.5))
                p, q, r = z >> shift, y >> shift, x >> shift
                if 0 <= p < a and 0 <= q < b and 0 <= r < c:
                    k = places[p, q, r]
                    if k >= 0:
                        out[j + reach, i] = data[k, z & rest, y & rest, x & rest]


@nb.njit(parallel=True, cache=True)
def _layers_linear(data, places, shift, points, normals, reach, out):
    (a, b, c), rest = places.shape, (1 << shift) - 1
    n = len(points)
    for part in nb.prange((n + 1023) // 1024):
        for i in range(part * 1024, min(n, (part + 1) * 1024)):
            for j in range(-reach, reach + 1):
                fz = points[i, 0] + j * normals[i, 0]
                fy = points[i, 1] + j * normals[i, 1]
                fx = points[i, 2] + j * normals[i, 2]
                z0, y0, x0 = int(np.floor(fz)), int(np.floor(fy)), int(np.floor(fx))
                wz, wy, wx = fz - z0, fy - y0, fx - x0
                one = z0 & rest < rest and y0 & rest < rest and x0 & rest < rest  # all eight voxels are in one block
                total, k = 0.0, -1
                for corner in range(8):
                    z, y, x = z0 + (corner >> 2), y0 + ((corner >> 1) & 1), x0 + (corner & 1)
                    if corner == 0 or not one:
                        p, q, r = z >> shift, y >> shift, x >> shift
                        k = places[p, q, r] if 0 <= p < a and 0 <= q < b and 0 <= r < c else -1
                    if k >= 0:
                        w = (wz if corner >> 2 else 1 - wz) * (wy if (corner >> 1) & 1 else 1 - wy)
                        total += w * (wx if corner & 1 else 1 - wx) * data[k, z & rest, y & rest, x & rest]
                out[j + reach, i] = int(total + 0.5)
