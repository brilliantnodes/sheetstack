"""Does a surface stay on one sheet? Are our sheets really neighbours? Checked against sheets that somebody else numbered.

KOLLEMA (Andreas Hadjinicolaou, MIT, https://github.com/AndreasHad04/kollema) holds crops of 192 voxels, 1.8 mm, in which
every papyrus sheet has a number, with a mark where the numbers can be trusted. The numbers were made by a computer from
the organisers' winding surface model v3. We do not use that model, and its authors do not use ours, but it is another
model's view and not the truth.

    python compare/numbered.py labels_PHerc0800.zip rough=meshes/PHerc0800 nearest=nearest/PHerc0800 sheets/PHerc0800

Three questions, asked at every grid point with a trusted number:
  along    two points of one surface, 1 mm apart along a row or a column: are they on the same sheet?
  middle   the same, for the middle sheet of a stack alone
  next     two neighbouring sheets of a stack, at the same grid point: are their numbers neighbours too?

And a fourth one: when sheetstack gives a place a chance of 90 %, are nine out of ten such places right? Right is a point
that has the number most points of its sheet have in the crop, one apart from the number of the sheet before it.
"""
from __future__ import annotations

import argparse
import csv
import io
import os
import re
import sys
import zipfile
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import tifffile

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from sheetstack.surface import read_tifxyz

SIZE = 192  # voxels along each side of a crop
FAR = 107  # voxels between the two points of a pair, 1 mm
STACK = ("m2", "m1", "0", "p1", "p2")
CHANCES = (0, 0.5, 0.7, 0.8, 0.9, 0.92, 0.94, 0.95, 0.96, 0.97, 1.01)


class Crop:
    """The sheets of one crop as heights along the axis that crosses them."""

    def __init__(self, data: bytes, low):
        q = np.load(io.BytesIO(data), allow_pickle=False)
        # heights in 1/16 voxel, stored as differences along both sides, low and high bytes apart, sign in the last bit
        v = q["h"][0].astype(np.uint16) | (q["h"][1].astype(np.uint16) << 8)
        steps = (v >> 1) ^ (np.uint16(0) - (v & 1))
        heights = np.cumsum(np.cumsum(steps, 1, dtype=np.uint16), 2, dtype=np.uint16) / np.float32(16) - 32
        self.heights = np.where(np.unpackbits(q["m"]).reshape(-1, SIZE, SIZE) > 0, heights, np.nan)
        self.numbers, self.code, self.axis, self.low = q["number"].astype(int), q["c"], int(q["axis"]), np.array(low)

    def number(self, points: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Number of the sheet nearest to every point, and whether it can be trusted."""
        p = points - self.low
        inside = ((p >= 0) & (p <= SIZE - 1)).all(-1)
        out, known = np.zeros(points.shape[:-1], int), np.zeros(points.shape[:-1], bool)
        p = p[inside]
        u, v = (np.round(p[:, i]).astype(int) for i in range(3) if i != self.axis)
        t, n, ok = p[:, self.axis], np.zeros(len(p), int), np.zeros(len(p), bool)
        for i in range(len(self.numbers) - 1):  # the space between two sheets; code 1 = trusted
            a, b = self.heights[i][u, v], self.heights[i + 1][u, v]
            here = (self.code[i][u, v] == 1) & (t >= np.fmin(a, b)) & (t < np.fmax(a, b))
            n[here] = np.where(np.abs(t - a) <= np.abs(t - b), self.numbers[i], self.numbers[i + 1])[here]
            ok |= here
        out[inside], known[inside] = n, ok
        return out, known


def same(numbers, known, part, steps) -> np.ndarray:
    """How many pairs of points 1 mm apart, on one part of a surface, are on the same sheet -> (these, all)."""
    these = every = 0
    for axis, k in enumerate(steps):
        a, b = (tuple(slice(*s) if i == axis else slice(None) for i in (0, 1)) for s in ((k, None), (None, -k)))
        pair = known[a] & known[b] & (part[a] > 0) & (part[a] == part[b])
        these += int((pair & (numbers[a] == numbers[b])).sum())
        every += int(pair.sum())
    return np.array([these, every])


def honest(numbers, known, inner, chance) -> np.ndarray:
    """Points of a sheet that are right, and all of them, by the chance they were given -> [chances, 2]."""
    out = np.zeros((len(CHANCES) - 1, 2), int)
    if known.sum() >= 50:
        values, counts = np.unique(numbers[known], return_counts=True)
        right = numbers == values[counts.argmax()]
        if inner is not None:
            right &= ~inner[1] | (np.abs(numbers - inner[0]) == 1)
        which = np.digitize(chance[known], CHANCES) - 1
        out[:, 0], out[:, 1] = np.bincount(which, right[known], len(out)), np.bincount(which, minlength=len(out))
    return out


def read(folder: str):
    """Points, papyrus, and the numbers of the certain parts (as saved by sheetstack; other surfaces are one part)."""
    points = np.stack([tifffile.imread(os.path.join(folder, f"{a}.tif")).astype(np.float64) for a in "zyx"], -1)
    whole, spacing = (points > 0).all(-1), read_tifxyz(folder)[2]
    file = os.path.join(folder, "parts.tif")
    return points, whole.astype(int), tifffile.imread(file).astype(int) if os.path.exists(file) else None, spacing


def measure(job) -> tuple[str, dict[str, np.ndarray]]:
    labels, name, others, stack = job
    surfaces = {k: read(os.path.join(v, name)) for k, v in others.items() if os.path.isdir(os.path.join(v, name))}
    folders = [f for f in (os.path.join(stack, f"{name}_{s}") for s in STACK) if os.path.isdir(f)] if stack else []
    sheets, chances = [read(f) for f in folders], [tifffile.imread(os.path.join(f, "chance.tif")) / 255 for f in folders]
    count: dict[str, np.ndarray] = {}

    def add(key, value):
        count[key] = count.get(key, 0) + np.asarray(value)

    every = list(surfaces.values()) + sheets
    low, high = (np.stack([f(p[w > 0], 0) for p, w, _, _ in every]) for f in (np.min, np.max))
    low, high = low.min(0), high.max(0)
    with zipfile.ZipFile(labels) as z:
        for file in z.namelist():
            place = re.search(r"_z(\d+)_y(\d+)_x(\d+)\.npz$", file)
            corner = np.array([int(k) for k in place.groups()]) if place else None
            if corner is None or (corner > high).any() or (corner + SIZE < low).any():
                continue
            crop = Crop(z.read(file), corner)
            for key, (points, whole, _, spacing) in surfaces.items():
                add(key, same(*crop.number(points), whole, [round(FAR / s) for s in spacing]))
            found = [crop.number(points) for points, *_ in sheets]
            half = len(sheets) // 2
            for i, (n, known) in enumerate(found):
                inner = None if i == half else found[i - 1 if i > half else i + 1]
                add("chance", honest(n, known & (sheets[i][1] > 0), inner, chances[i]))
            for kind in (1, 2) if sheets else ():
                suffix = ("", " certain")[kind - 1]
                for i, ((n, known), sheet) in enumerate(zip(found, sheets)):
                    value = same(n, known, sheet[kind], [round(FAR / s) for s in sheet[3]])
                    add("along" + suffix, value)
                    if i == len(sheets) // 2:
                        add("middle" + suffix, value)
                    if i:
                        both = known & found[i - 1][1] & (sheet[kind] > 0) & (sheets[i - 1][kind] > 0)
                        apart = np.abs(n - found[i - 1][0])[both]
                        add("next" + suffix, [(apart == 1).sum(), len(apart)])
    return name, count


def table(found, keys, file=None) -> None:
    """Shares per surface and all together; the counts behind them go to a file."""
    width = max(len(k) for k in keys) + 2 if keys else 0
    share = lambda v: f"{v[0] / v[1]:{width}.4f}" if v[1] else "-".rjust(width)
    print(" " * 14 + "".join(k.rjust(width) for k in keys))
    for name, c in found:
        if any(c[k][1] for k in keys if k in c):
            print(f"{name:14}" + "".join(share(c.get(k, (0, 0))) for k in keys))
    whole = {k: sum(c[k] for _, c in found if k in c) for k in keys}
    print(f"{'all together':14}" + "".join(share(whole[k]) for k in keys))
    print(f"{'counted':14}" + "".join(str(whole[k][1]).rjust(width) for k in keys))
    if file:
        with open(file, "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["surface", *(f"{k}, {what}" for k in keys for what in ("right", "counted"))])
            w.writerows([n, *(int(x) for k in keys for x in c.get(k, (0, 0)))] for n, c in found)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("labels", help="labels_<scroll>.zip of KOLLEMA")
    p.add_argument("folders", nargs="+", help="folder of the stacks written by sheetstack, and name=folder for single surfaces to compare with")
    p.add_argument("--only", nargs="*", help="names of surfaces (default: all)")
    p.add_argument("--csv", help="write the counts of every surface to this file")
    a = p.parse_args()
    others = dict(f.split("=", 1) for f in a.folders if "=" in f)
    stack = next((f for f in a.folders if "=" not in f), None)
    names = {f[: -len("_0")] for f in os.listdir(stack) if f.endswith("_0")} if stack else set(os.listdir(next(iter(others.values()))))
    names = sorted(names & set(a.only) if a.only else names)
    with ProcessPoolExecutor() as pool:
        found = [(n, c) for n, c in pool.map(measure, [(a.labels, n, others, stack) for n in names]) if c]
    keys = [k for k in (*others, "middle", "along", "next", "middle certain", "along certain", "next certain") if any(k in c for _, c in found)]
    table(found, keys, a.csv)
    if stack:
        whole = sum(c["chance"] for _, c in found if "chance" in c)
        print("\nchance given   points   of them right")
        for low, high, (right, every) in zip(CHANCES, CHANCES[1:], whole):
            if every:
                print(f"{low:.2f} to {min(high, 1):.2f} {every:8d}   {right / every:.3f}")


if __name__ == "__main__":
    main()
