"""Does the public density map count the windings right? Asked of sheets that somebody else numbered.

The organisers' lasagna maps say for every place how many windings one crosses per voxel. A straight line through a crop
of KOLLEMA (see numbered.py) crosses sheets that have a number. So the density along the line, summed up, should be the
difference between the numbers at its two ends.

    python compare/density.py PHerc0800 labels_PHerc0800.zip

Prints how many windings the map shows for every one there is, and by how much a single line is off on average: for the map
as it is, and as sheetstack reads it (see sheetstack/counting.py).
"""
from __future__ import annotations

import argparse
import os
import re
import sys
import zipfile

import numpy as np
from numbered import SIZE, Crop

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from sheetstack.counting import sheets_per_voxel
from sheetstack.opendata import Addresses, coarsest, find
from sheetstack.volume import Volume

LEAST = 3  # windings a line must cross


def shown(maps: Addresses, a: np.ndarray, b: np.ndarray, looks: int = 40) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Windings between the points a and b [lines, 3], in voxels of the prediction: by the density map as it is, as sheetstack
    reads it, and whether the line never leaves the map."""
    density, across, coarser = coarsest(maps)
    way = b - a
    long = np.linalg.norm(way, axis=1)
    at = (a[:, None] + way[:, None] * ((np.arange(looks) + 0.5) / looks)[:, None] + 0.5) / coarser - 0.5
    flat = at.reshape(-1, 3)
    values, x, y = (Volume(v).smooth_layers(flat, np.zeros(flat.shape), 0)[0].reshape(at.shape[:2]).astype(float) for v in (density, *across))
    x, y = (x - 128) / 127, (y - 128) / 127  # the direction across the sheets; z is what is left
    lean = np.abs(np.sqrt(np.maximum(1 - x * x - y * y, 0)) * way[:, :1] + y * way[:, 1:2] + x * way[:, 2:]) / long[:, None]
    as_it_is, as_read = (((per_voxel * lean).mean(1) * long) for per_voxel in (values / 1000, sheets_per_voxel(values / 1000, maps.voxel_um)))
    return as_it_is, as_read, (values > 0).all(1)


def lines(crop: Crop, every: int = 16) -> list[tuple[np.ndarray, np.ndarray, int]]:
    """Straight lines through a crop, along the axis that crosses its sheets: from the first to the last sheet of the longest
    run in which all numbers can be trusted, and how many windings that is."""
    places = np.stack(np.meshgrid(*2 * [np.arange(every // 2, SIZE, every)], indexing="ij"), -1).reshape(-1, 2)
    heights = crop.heights[:, places[:, 0], places[:, 1]]
    good = (crop.code[: len(heights) - 1, places[:, 0], places[:, 1]] == 1) & np.isfinite(heights[1:] - heights[:-1])
    found = []
    for place, h, ok in zip(places, heights.T, good.T):
        runs = np.flatnonzero(np.diff(np.r_[0, ok.astype(int), 0])).reshape(-1, 2)
        if len(runs):
            i, j = runs[np.diff(runs)[:, 0].argmax()]
            count = abs(crop.numbers[j] - crop.numbers[i])
            if count >= LEAST:
                found.append((*(crop.low + np.insert(place.astype(float), crop.axis, h[k]) for k in (i, j)), count))
    return found


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("scroll")
    p.add_argument("labels", help="labels_<scroll>.zip of KOLLEMA")
    p.add_argument("--crops", type=int, default=60, help="how many crops, drawn at random (default 60)")
    p.add_argument("--scan", help="number of the scan, if the scroll has several")
    a = p.parse_args()
    found = []
    with zipfile.ZipFile(a.labels) as z:
        names = sorted(n for n in z.namelist() if n.endswith(".npz"))
        for k in np.random.default_rng(0).permutation(len(names))[: a.crops]:
            corner = re.search(r"_z(\d+)_y(\d+)_x(\d+)\.npz$", names[k]).groups()
            found += lines(Crop(z.read(names[k]), [int(c) for c in corner]))
    first, last, count = (np.array(q) for q in zip(*found))
    *both, whole = shown(find(a.scroll, a.scan), first, last)
    count = count[whole]
    print(f"{a.scroll}: {len(count)} lines, {count.sum()} windings")
    for name, windings in zip(("the map as it is", "as sheetstack reads it"), both):
        windings = windings[whole]
        print(f"{name}: {windings.sum() / count.sum():.2f} windings for one, a line is off by {np.abs(windings / count - 1).mean():.0%}")


if __name__ == "__main__":
    main()
