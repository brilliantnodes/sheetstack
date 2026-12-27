"""A strip of papyrus goes round the scroll many times. Does it do so as many times as its pages say?

KOLLEMA (see numbered.py) holds crops of 1.8 mm in which every sheet has a number. Most crops are crossed by several turns of
the strip, and winding.tif says which ones. If the count is right, number minus turn is the same everywhere in a crop. What
it is, and whether the numbers rise or fall outwards, is free in every crop.

    python compare/pages.py labels_PHerc0332.zip pages/PHerc0332

Prints for every strip how many of its certain places lie on the turn that the pages say. Then the same step by step, from
every turn in a crop to the next one that has certain places there. Two neighbouring turns must have neighbouring numbers.
Where turns in between have no certain place in the crop, KOLLEMA may count as many sheets as the pages, or more, or fewer.
More are an error of ours. Fewer may be one, or sheets that are torn away there or too crushed to be told apart.

A sheet may split into its layers at one place, and then KOLLEMA counts one more there. A turn that the pages have missed
would be missing in every crop. So the last line goes along the strip and asks for every step from one turn to the next one
what most of the crops say that show it.
"""
from __future__ import annotations

import argparse
import json
import os
import re
import sys
import zipfile
from collections import defaultdict

import numpy as np
import tifffile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from numbered import SIZE, Crop

UM = 9.6  # KOLLEMA's voxels, in micrometres
ENOUGH = 20  # places that a turn must have in a crop
CROPS = 3  # crops that must show a step from one turn to the next one


def certain(folder: str) -> tuple[int, np.ndarray, np.ndarray]:
    """The number of the strip that a page belongs to, and its certain places: where they are, in KOLLEMA's voxels, and on
    which turn of the strip they lie."""
    with open(os.path.join(folder, "meta.json")) as f:
        meta = json.load(f)
    points, turn = (np.stack([tifffile.imread(os.path.join(folder, f"{k}.tif")) for k in names], -1).astype(np.float64) for names in ("zyx", ["winding"]))
    there = tifffile.imread(os.path.join(folder, "mask.tif")) > 0
    finer = max(round(UM / (1e4 * (meta["area_cm2"] / meta["area_vx2"]) ** 0.5)), 1)  # voxels of the page in one of KOLLEMA
    return meta["strip"], (points[there] + 0.5) / finer - 0.5, turn[there][:, 0]


def compare(number: np.ndarray, turn: np.ndarray) -> tuple[np.ndarray, list] | None:
    """The places of one crop -> places, those that are right, and steps: to the next turn as KOLLEMA says or not, and over a
    gap with as many sheets, more, or fewer. And every step to the next turn: from which one, over how many sheets."""
    middle = np.exp(2j * np.pi * turn).mean()  # all places of a crop are at the same side of the scroll
    if abs(middle) < 0.8:
        return None  # it lies in the middle of the scroll
    which = np.round(turn - np.angle(middle) / (2 * np.pi)).astype(int)
    turns, places = np.unique(which, return_counts=True)
    turns = turns[places >= ENOUGH]
    if len(turns) < 2:
        return None
    use = np.isin(which, turns)
    right, rise = max((np.unique(number[use] - s * which[use], return_counts=True)[1].max(), s) for s in (1, -1))
    sheet = [(lambda n, c: rise * n[c.argmax()])(*np.unique(number[which == t], return_counts=True)) for t in turns]
    between, seen = np.diff(turns), np.diff(sheet)
    next_, gap = between == 1, between > 1
    steps = next_, next_ & (seen == 1), gap & (seen == between), gap & (seen > between), gap & (seen < between)
    return np.array([1, use.sum(), right, *(k.sum() for k in steps)]), list(zip(turns[:-1][next_].tolist(), seen[next_].tolist()))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("labels", help="labels_<scroll>.zip of KOLLEMA")
    p.add_argument("pages", help="folder of the pages written by sheetstack-join")
    a = p.parse_args()
    strips = defaultdict(list)
    for name in sorted(os.listdir(a.pages)):
        strip, *places = certain(os.path.join(a.pages, name))
        strips[strip].append(places)
    labels = zipfile.ZipFile(a.labels)
    crops = {f: np.array([int(k) for k in m.groups()]) for f in sorted(labels.namelist()) if (m := re.search(r"_z(\d+)_y(\d+)_x(\d+)\.npz$", f))}
    everywhere = np.zeros(8, int)
    for strip, places in strips.items():
        points, turn = (np.concatenate(k) for k in zip(*places))
        order = np.argsort(points[:, 0])
        points, turn = points[order], turn[order]
        total, steps = np.zeros(8, int), defaultdict(list)
        for file, low in crops.items():
            here = slice(*np.searchsorted(points[:, 0], [low[0], low[0] + SIZE - 1]))
            inside = ((points[here] >= low) & (points[here] <= low + SIZE - 1)).all(-1)
            if inside.sum() >= 2 * ENOUGH:
                number, known = Crop(labels.read(file), low).number(points[here][inside])
                found = compare(number[known], turn[here][inside][known]) if known.sum() >= 2 * ENOUGH else None
                if found is not None:
                    total += found[0]
                    for one, sheets in found[1]:
                        steps[one].append(sheets)
        everywhere += total
        say(f"strip {strip}, {len(places)} page{'s' * (len(places) > 1)}, {np.ptp(turn):.1f} times round the scroll", total)
        shown = [q for q in steps.values() if len(q) >= CROPS]
        if shown:
            print(f"    step by step along this strip: {len(shown)} times {CROPS} crops or more show a turn and the next one, and {sum(q.count(1) > len(q) / 2 for q in shown)} times most of them say that this is the next sheet")
    if len(strips) > 1:
        say("together", everywhere)


def say(name: str, count: np.ndarray) -> None:
    crops, places, right, next_, one, same, more, fewer = count.tolist()
    if not crops:
        print(f"{name}: in no crop twice")
        return
    print(f"{name}: in {crops} crops {100 * right / places:.1f} % of {places} places on the turn that the pages say; the next turn on the next sheet {one} times of {next_}; "
          f"over gaps as many sheets {same} times of {same + more + fewer}, more {more} times, fewer {fewer} times", flush=True)


if __name__ == "__main__":
    main()
