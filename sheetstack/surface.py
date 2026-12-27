"""Surfaces as grids of points: reading and writing tifxyz, continuing them over holes, a fine and even grid, normals.

Points are z, y, x in voxels of the scan. A surface has the shape [rows, columns, 3] and comes with a mask of the grid
points that hold papyrus.
"""
from __future__ import annotations

import json
import os

import numpy as np
import tifffile
from scipy.ndimage import binary_erosion, gaussian_filter, map_coordinates

STEP = 4  # voxels between the points of the grid all the work is done on


def unit(a: np.ndarray) -> np.ndarray:
    return a / np.maximum(np.linalg.norm(a, axis=-1, keepdims=True), 1e-9)


def smooth(a: np.ndarray, sigma: float) -> np.ndarray:
    """Gaussian smoothing of a [rows, columns] or [rows, columns, n] array over rows and columns."""
    if a.ndim == 2:
        return gaussian_filter(a, sigma, mode="nearest")
    return np.stack([gaussian_filter(a[..., k], sigma, mode="nearest") for k in range(a.shape[-1])], -1)


def at_places(a: np.ndarray, rows: np.ndarray, columns: np.ndarray) -> np.ndarray:
    """Values of a grid between its points (linear)."""
    if a.ndim == 2:
        return map_coordinates(a, [rows, columns], order=1, mode="nearest")
    return np.stack([map_coordinates(a[..., k], [rows, columns], order=1, mode="nearest") for k in range(a.shape[-1])], -1)


def cells(a: np.ndarray, n: int) -> np.ndarray:
    """Means over blocks of n x n grid points; the rest at the edges is dropped."""
    h, w = a.shape[0] // n, a.shape[1] // n
    return a[: h * n, : w * n].reshape(h, n, w, n, *a.shape[2:]).mean((1, 3))


def spread(a: np.ndarray, shape: tuple[int, int], n: int) -> np.ndarray:
    """The reverse of `cells`: values of blocks of n x n points, interpolated at every point of a grid of this shape."""
    rows, columns = np.meshgrid((np.arange(shape[0]) - (n - 1) / 2) / n, (np.arange(shape[1]) - (n - 1) / 2) / n, indexing="ij")
    return at_places(a, rows, columns)


def normals(points: np.ndarray, sigma: float = 1.5) -> np.ndarray:
    q = smooth(points, sigma)
    return unit(np.cross(np.gradient(q, axis=1), np.gradient(q, axis=0)))


# ---------------------------------------------------------------------------------------------------------------- tifxyz


def read_tifxyz(folder: str, finer: int = 1, whole: bool = False) -> tuple[np.ndarray, np.ndarray, tuple[float, float]]:
    """-> points, mask, and the distance between neighbouring grid points along columns and rows, in voxels. finer: the
    surface is drawn on a grid with so many voxels along one of ours; whole: with the parts that its mask.tif leaves out."""
    points = np.stack([tifffile.imread(os.path.join(folder, f"{a}.tif")).astype(np.float64) for a in "zyx"], -1)
    mask = (points > 0).all(-1) & np.isfinite(points).all(-1)
    extra = os.path.join(folder, "mask.tif")
    if os.path.exists(extra) and not whole:
        m = tifffile.imread(extra)
        m = m[0] if m.ndim == 3 else m
        if m.shape == mask.shape:
            mask &= m > 0
    with open(os.path.join(folder, "meta.json")) as f:
        scale = json.load(f)["scale"]
    return (points + 0.5) / finer - 0.5, mask, (1 / scale[0] / finer, 1 / scale[1] / finer)


def write_tifxyz(folder: str, points: np.ndarray, mask: np.ndarray, spacing: tuple[float, float], voxel_um: float | None = None, finer: int = 1, **more) -> dict:
    """Write a surface the way VC3D and the other tools read it: -1 where there is no papyrus. Places are rounded to 1/16
    voxel and stored as differences, which halves the files. finer: as in `read_tifxyz`."""
    os.makedirs(folder, exist_ok=True)
    points, spacing = (points + 0.5) * finer - 0.5, (spacing[0] * finer, spacing[1] * finer)
    p = np.where(mask[..., None], np.round(points * 16) / 16, -1).astype(np.float32)
    for k, a in enumerate("zyx"):
        tifffile.imwrite(os.path.join(folder, f"{a}.tif"), p[..., k], compression="zlib", predictor=3)
    quads = quad_areas(points, mask)
    inside = points[mask]
    name = more.pop("name", os.path.basename(os.path.normpath(folder)))
    meta = {
        "uuid": name,
        "name": name,
        "type": "seg",
        "format": "tifxyz",
        "scale": [1 / spacing[0], 1 / spacing[1]],
        "bbox": [inside.min(0)[::-1].tolist(), inside.max(0)[::-1].tolist()] if len(inside) else [[-1] * 3, [-1] * 3],
        "area_vx2": float(quads.sum()),
        **({"area_cm2": float(quads.sum() * (voxel_um / finer * 1e-4) ** 2)} if voxel_um else {}),
        **more,
    }
    with open(os.path.join(folder, "meta.json"), "w") as f:
        json.dump(meta, f, indent=1)
    return meta


def quad_areas(points: np.ndarray, mask: np.ndarray) -> np.ndarray:
    """Area of every grid square whose four corners hold papyrus, in square voxels."""
    a, b, c, d = points[:-1, :-1], points[:-1, 1:], points[1:, :-1], points[1:, 1:]
    whole = mask[:-1, :-1] & mask[:-1, 1:] & mask[1:, :-1] & mask[1:, 1:]
    area = 0.5 * np.linalg.norm(np.cross(b - a, c - a), axis=-1) + 0.5 * np.linalg.norm(np.cross(b - d, c - d), axis=-1)
    return np.where(whole, area, 0)


# ----------------------------------------------------------------------------------------------------------------- grids


def continue_over_holes(points: np.ndarray, mask: np.ndarray, scales=(1, 2, 4, 8, 16)) -> tuple[np.ndarray, np.ndarray]:
    """Fill holes, and a margin outside, by carrying value and slope of the nearest papyrus on. -> points, mask."""
    have = mask.copy()
    p = np.where(have[..., None], points, 0.0)
    y, x = np.mgrid[: p.shape[0], : p.shape[1]].astype(np.float64)
    for s in scales:
        w = have.astype(np.float64)
        todo = ~have & (gaussian_filter(w, s) > 0.02)
        if not todo.any():
            continue
        # a plane fitted around every missing point, weighted with a Gaussian, in rows and columns counted from there
        r, c = y[todo], x[todo]
        w0, wy, wx, wyy, wyx, wxx = (gaussian_filter(w * a, s)[todo] for a in (1.0, y, x, y * y, y * x, x * x))
        yy, yx, xx = wyy - 2 * r * wy + r * r * w0, wyx - r * wx - c * wy + r * c * w0, wxx - 2 * c * wx + c * c * w0
        wy, wx, flat = wy - r * w0, wx - c * w0, 1e-4 * w0  # `flat`: no slope where the points around do not tell it
        left = np.stack([w0, wy, wx, wy, yy + flat, yx, wx, yx, xx + flat], -1).reshape(-1, 3, 3)
        right = []
        for k in range(p.shape[2]):
            q, qy, qx = (gaussian_filter(w * a * p[..., k], s)[todo] for a in (1.0, y, x))
            right.append(np.stack([q, qy - r * q, qx - c * q], -1))
        p[todo] = np.linalg.solve(left, np.stack(right, -1))[:, 0]
        have |= todo
    return p, have


def refine(points: np.ndarray, mask: np.ndarray, spacing: tuple[float, float], step: int = STEP) -> tuple[np.ndarray, np.ndarray]:
    """The same surface on a grid with `step` voxels between points, slightly smoothed; its first point is the first row
    and the first column with papyrus. -> points, mask."""
    margin = 3  # grid points around the papyrus, so that the smoothing does not pull the edges in
    where = np.argwhere(mask)
    (r0, c0), (r1, c1) = where.min(0), where.max(0)
    points, mask = (np.pad(a[r0 : r1 + 1, c0 : c1 + 1], [(margin, margin)] * 2 + [(0, 0)] * (a.ndim - 2)) for a in (points, mask))
    p, have = continue_over_holes(points, mask)
    w = have.astype(np.float64)
    p = smooth(p * w[..., None], 0.7) / np.maximum(gaussian_filter(w, 0.7, mode="nearest"), 1e-3)[..., None]
    f = spacing[0] / step, spacing[1] / step
    edge = [int(np.ceil((margin - 1) * k)) for k in f]
    size = [-(-int(n * k + 1) // 4) * 4 for n, k in zip((r1 - r0, c1 - c0), f)]  # whole cells, up to the last point
    rows, columns = np.meshgrid(*(margin + np.arange(-e, n + e) / k for e, n, k in zip(edge, size, f)), indexing="ij")
    fine = at_places(p, rows, columns)
    fine = np.stack([gaussian_filter(fine[..., k], (0.6 * f[0], 0.6 * f[1]), mode="nearest") for k in range(3)], -1)
    inner = slice(edge[0], edge[0] + size[0]), slice(edge[1], edge[1] + size[1])
    return fine[inner], at_places(mask.astype(np.float32), rows, columns)[inner] > 0.99


def without_leaps(points: np.ndarray, mask: np.ndarray, most: float = 2.0) -> np.ndarray:
    """The mask without the places where the surface leaps from one sheet to another: neighbouring points are more than
    `most` times as far apart there as they should be."""
    mask = mask.copy()
    down, along = (np.linalg.norm(np.diff(points, axis=k), axis=-1) <= most * STEP for k in (0, 1))
    mask[1:] &= down
    mask[:-1] &= down
    mask[:, 1:] &= along
    mask[:, :-1] &= along
    return mask


def eroded(mask: np.ndarray, n: int) -> np.ndarray:
    return binary_erosion(mask, iterations=n) if n else mask
