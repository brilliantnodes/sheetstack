"""The common way to put a rough surface on the papyrus, for comparison: every point moves along its normal to the
nearest sheet of the prediction.

Written from the description of the step in the public PHerc. 343 First Letters recipe (Erwin Nieuwlaar, 2026): the
centre of the nearest sheet within 15 voxels; offsets more than 6 voxels off the median of their 5 x 5 neighbours are
rejected and filled from around; the offsets are smoothed over one grid step (20 voxels). It is our own code, not that
script. People who use the rough surfaces of the eligible scrolls run the step twice, and so does `twice`.

    python compare/nearest.py PHerc0800 nearest/PHerc0800 meshes/PHerc0800/*
"""
from __future__ import annotations

import argparse
import os
import sys
import warnings

import numpy as np
from scipy.ndimage import gaussian_filter

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from sheetstack.opendata import find
from sheetstack.surface import read_tifxyz, unit, write_tifxyz
from sheetstack.volume import Crests, Volume, prediction


def grid_normals(points: np.ndarray, mask: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    p = np.where(mask[..., None], points, np.nan)

    def slope(axis):
        ahead = np.full(p.shape, np.nan)
        behind = np.full(p.shape, np.nan)
        step = np.diff(p, axis=axis)
        first = [slice(None)] * 3
        last = [slice(None)] * 3
        first[axis], last[axis] = slice(0, -1), slice(1, None)
        ahead[tuple(first)], behind[tuple(last)] = step, step
        return np.where(np.isnan(ahead), behind, np.where(np.isnan(behind), ahead, (ahead + behind) / 2))

    n = np.cross(slope(1), slope(0))
    ok = mask & np.isfinite(n).all(-1)
    return unit(np.nan_to_num(n)), ok


def nearest_run(on: np.ndarray, reach: int) -> np.ndarray:
    """on [2 reach + 1, points]: is there a sheet? -> offset of the centre of the nearest run of layers, nan if none."""
    layers, n = on.shape
    best = np.full(n, np.nan)
    start = np.zeros(n, np.int64)
    inside = np.zeros(n, bool)
    for l in range(layers + 1):
        now = on[l] if l < layers else np.zeros(n, bool)
        start = np.where(now & ~inside, l, start)
        ends = inside & ~now
        centre = (start + l - 1) / 2 - reach
        best = np.where(ends & ~(np.abs(best) <= np.abs(centre)), centre, best)
        inside = now
    return best


def nearest(volume: Volume | Crests, points: np.ndarray, mask: np.ndarray, reach: int = 15, jump: float = 6.0, sigma: float = 1.0) -> np.ndarray:
    normal, ok = grid_normals(points, mask)
    offset = np.full(mask.shape, np.nan)
    offset[ok] = nearest_run(volume.layers(points[ok], normal[ok], reach) > 127, reach)
    h, w = mask.shape
    padded = np.pad(offset, 2, constant_values=np.nan)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        median = np.nanmedian(np.stack([padded[i : i + h, j : j + w] for i in range(5) for j in range(5)]), 0)
    offset[np.abs(offset - median) > jump] = np.nan

    def spread_out(a):
        known = np.isfinite(a)
        weight = gaussian_filter(known.astype(np.float64), sigma)
        return np.where(weight > 1e-3, gaussian_filter(np.where(known, a, 0.0), sigma) / np.maximum(weight, 1e-3), np.nan)

    offset = np.where(np.isfinite(offset), offset, spread_out(offset))
    offset = np.clip(spread_out(offset), -reach, reach)
    move = ok & np.isfinite(offset)
    return np.where(move[..., None], points + np.nan_to_num(offset)[..., None] * normal, points)


def twice(volume: Volume | Crests, points: np.ndarray, mask: np.ndarray) -> np.ndarray:
    return nearest(volume, nearest(volume, points, mask), mask)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("scroll")
    p.add_argument("out")
    p.add_argument("surface", nargs="+")
    p.add_argument("--scan", help="number of the scan, if the scroll has several")
    p.add_argument("--surface-voxel-um", type=float, help="voxel size of the grid the surfaces are drawn on (default: that of the scan)")
    a = p.parse_args()
    maps = find(a.scroll, a.scan)
    finer = round(maps.voxel_um / a.surface_voxel_um) if a.surface_voxel_um else maps.finer
    for folder in a.surface:
        points, mask, spacing = read_tifxyz(folder, finer)
        moved = twice(prediction(maps.prediction, maps.larger), points, mask)
        write_tifxyz(os.path.join(a.out, os.path.basename(os.path.normpath(folder))), moved, mask, spacing, maps.voxel_um, finer)


if __name__ == "__main__":
    main()
