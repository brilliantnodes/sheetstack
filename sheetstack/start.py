"""Rough surfaces for places where there are none, from the middle line of the scroll and its density map alone.

The density map says how many windings one crosses per voxel. Added up from the middle of the scroll outwards they give
a number to every place, and where that number is N lies, roughly, turn N. No sheet is looked at, so such a surface
wanders from sheet to sheet, but it is all that sheetstack needs to begin with.

    sheetstack-start rough/PHerc0332 --scroll PHerc0332 --height 16000 --turn 15 25 35
    sheetstack rough/PHerc0332/* sheets/PHerc0332 --scroll PHerc0332
"""
from __future__ import annotations

import argparse
import json
import os
import re

import numpy as np
from scipy.ndimage import gaussian_filter1d

from .surface import write_tifxyz
from .volume import Volume

EVERY = 20  # voxels between the points of the surfaces
ANGLES, STEP = 1024, 8.0  # rays around the middle, and voxels between the places looked up along them
CALM = 60.0  # voxels: the surfaces are smoothed over this distance
INNERMOST = 5  # turn; inside it the scroll is wound too tightly for the maps


def middle_line(text: str, finer: int = 1) -> np.ndarray:
    """The control points of an umbilicus file -> z, y, x in voxels of the prediction, from low to high."""
    points = np.array([[p[k] for k in "zyx"] for p in json.loads(text)["control_points"]], float)
    return (points[np.argsort(points[:, 0])] + 0.5) / finer - 0.5


def rays(density: Volume, coarser: int, middle: np.ndarray, heights: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """-> windings between the middle and every place on the rays [heights, angles, radii]; the radii; and the middle at
    every height [heights, 2]."""
    long = np.arange(heights[0] - 400, heights[-1] + 401, EVERY)
    centre = np.stack([gaussian_filter1d(np.interp(long, middle[:, 0], middle[:, k]), 200 / EVERY) for k in (1, 2)], -1)
    centre = centre[400 // EVERY :][: len(heights)]
    angle = np.linspace(-np.pi, np.pi, ANGLES, endpoint=False)
    radius = np.arange(0, density.shape[1:].max() * coarser / 2 * np.sqrt(2), STEP)
    count = np.zeros((len(heights), ANGLES, len(radius)), np.float32)
    for i, (z, (y, x)) in enumerate(zip(heights, centre)):
        places = np.stack(np.broadcast_arrays(z, y + np.sin(angle)[:, None] * radius, x + np.cos(angle)[:, None] * radius), -1).reshape(-1, 3)
        found = density.smooth_layers((places + 0.5) / coarser - 0.5, np.broadcast_to([1.0, 0, 0], places.shape), 0)
        found = found.reshape(count.shape[1:]).astype(np.float32) / 1000
        count[i, :, 1:] = np.cumsum(0.5 * (found[:, 1:] + found[:, :-1]), -1) * STEP
    return count, radius, centre


def turn(count: np.ndarray, radius: np.ndarray, centre: np.ndarray, heights: np.ndarray, number: float, overlap: float = 0) -> tuple[np.ndarray, np.ndarray] | None:
    """The surface where the count reaches a number, once around the scroll and so many voxels further -> points, mask; or
    nothing, if less than a tenth of the way around the scroll goes that far."""
    inside = count[..., -1] > number + 1
    if inside.mean() < 0.1:
        return None
    at = np.array([[np.interp(number, ray, radius) for ray in row] for row in count])
    usual = np.median(at[inside])
    share = np.where(inside, 1.0, 1e-3)
    calm = lambda a: gaussian_filter1d(gaussian_filter1d(a, CALM / EVERY, axis=0, mode="nearest"), CALM / (2 * np.pi * usual / ANGLES), axis=1, mode="wrap")
    at = calm(np.where(inside, at, usual) * share) / calm(share)
    angle = np.linspace(-np.pi, np.pi, ANGLES, endpoint=False)
    around = np.stack([np.broadcast_to(heights[:, None], at.shape), centre[:, :1] + np.sin(angle) * at, centre[:, 1:] + np.cos(angle) * at], -1)
    around = np.concatenate([around, around], 1)
    long = np.r_[0, np.cumsum(np.linalg.norm(np.diff(around.mean(0), axis=0), axis=-1))]
    column = np.interp(np.arange(0, min(long[ANGLES] + overlap, long[-1]), EVERY), long, np.arange(len(long)))
    low = np.minimum(column.astype(int), len(long) - 2)
    points = around[:, low] + (column - low)[:, None] * (around[:, low + 1] - around[:, low])
    return points, inside[:, np.round(column).astype(int) % ANGLES]


def main():
    p = argparse.ArgumentParser(prog="sheetstack-start", description="Rough surfaces from the middle line of a scroll and its density map, for places where there are none.")
    p.add_argument("out", help="folder for the surfaces")
    p.add_argument("--scroll", help="for example PHerc0332: density map and middle line are looked up in the public data")
    p.add_argument("--scan", help="number of the scan, if the scroll has several")
    p.add_argument("--density", help="or your own: windings per voxel, times 1000 (lasagna grad_mag), one level of a Zarr v2 array")
    p.add_argument("--coarser", type=int, default=4, help="voxels of the scan along one voxel of your density map (default 4)")
    p.add_argument("--middle", help="umbilicus file (default with --scroll: the newest public one)")
    p.add_argument("--surface-voxel-um", type=float, help="voxel size of the grid the surfaces are drawn on (default: that of the scan)")
    p.add_argument("--height", type=float, nargs="*", help="lower edges of the surfaces, in voxels of that grid (default: the whole scroll)")
    p.add_argument("--tall", type=float, default=800, help="height of a surface in voxels of the prediction (default 800)")
    p.add_argument("--turn", type=float, nargs="*", help="counted from the middle outwards (default: every fifth, as five sheets are found around each)")
    p.add_argument("--overlap", type=float, default=200, help="so many voxels of the prediction a surface goes on after a full turn, so that pages close without a gap (default 200)")
    a = p.parse_args()
    from .opendata import Addresses, find, middle_of

    try:
        if bool(a.scroll) == bool(a.density):
            raise ValueError("give either --scroll or --density")
        if a.density and not a.middle:
            raise ValueError("--density needs --middle")
        maps = find(a.scroll, a.scan) if a.scroll else Addresses("", a.surface_voxel_um or 1.0, density=a.density)
        if maps.density is None:
            raise ValueError(f"{a.scroll}: no density map in the public data")
        density, coarser = maps.density, a.coarser
        if a.scroll:  # twice as coarse as for the sheets is enough
            density, coarser = re.sub(r"\d+$", lambda m: str(int(m[0]) + 1), density), 8
        density = Volume(density)
        if a.middle:
            with open(a.middle) as f:
                text = f.read()
        else:
            text = middle_of(a.scroll, maps)
        middle = middle_line(text, maps.finer)
        finer = round(maps.voxel_um / a.surface_voxel_um) if a.surface_voxel_um else maps.finer
    except (ValueError, OSError) as e:
        p.error(str(e))
    lowest, highest = middle[0, 0], min(middle[-1, 0], density.shape[0] * coarser - 1)
    starts = [(h + 0.5) / finer - 0.5 for h in a.height] if a.height else np.arange(lowest, highest - a.tall, 0.75 * a.tall)
    for start in starts:
        heights = np.arange(start, start + a.tall + 1, EVERY)
        count, radius, centre = rays(density, coarser, middle, heights)
        for number in a.turn or np.arange(INNERMOST, count[..., -1].max(), 5):
            surface = turn(count, radius, centre, heights, number, a.overlap)
            if surface is None:
                continue
            name = f"z{round((start + 0.5) * finer - 0.5):05d}_t{number:03g}"
            meta = write_tifxyz(os.path.join(a.out, name), *surface, (EVERY, EVERY), maps.voxel_um, finer, turn=float(number))
            print(f"{name}: {meta['area_cm2']:.1f} cm2", flush=True)


if __name__ == "__main__":
    main()
