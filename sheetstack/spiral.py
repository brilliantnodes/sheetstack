"""Input for the spiral fit: certain parts as surface patches, notes that say how many windings lie between them, and what
the fit has to be told about the scroll as a whole.

The spiral fit of the Vesuvius Challenge (https://github.com/ScrollPrize/villa/tree/main/spiral-fitting) unrolls a whole
scroll at once. Two of the things it feeds on are slow to make by hand: small surfaces that stay on one winding, and
points of which one knows how many windings they are apart. A stack holds both. Its certain parts become patches, and
every few millimetres the certain sheets above each other are noted down. The fit must also be told which way the scroll
winds outwards. The count of turns shows that: where certain parts go once round the scroll, the sheet lies on the next one
from there on, further out or further in.

    sheetstack-spiral sheets/PHerc0800 spiral/PHerc0800

writes `patches`, a folder of tifxyz surfaces, and `relative_windings.json`, a VC3D point collection for every place. Both
count in voxels of the surface prediction, as the organisers' own input for Scroll 1 does: 9.6 micrometres where the scan
has 2.4. With public maps it goes on to number all windings of the scroll and writes the rest of what a fit needs: the
middle line, the outermost winding, the input manifest and the commands (see manifest.py).
"""
from __future__ import annotations

import argparse
import json
import os
from collections import Counter
from itertools import groupby

import numpy as np
from scipy.ndimage import binary_dilation, binary_erosion, find_objects, gaussian_filter1d, label

from . import manifest
from .opendata import Addresses
from .surface import write_tifxyz
from .turns import CLEAR, Count, Sheet, count_turns, longest_strip, read

EDGE = 2  # grid points: the fit cuts off the outermost one of a patch, so notes keep this far away from the edge
CALM = 120.0  # voxels: the way around the scroll is smoothed over this distance before its turning is read off
ROUND = np.pi / 2  # so far a stack must go round the scroll to tell its outside; a shorter piece may lie in a dent
ALIKE = 3  # a stack that does not tell its outside is taken to lie like the others, if so many tell theirs and all say the same


def pieces(sheet: Sheet) -> list[tuple[tuple[slice, slice], np.ndarray]]:
    """The certain parts of a sheet as patches, the largest first: window of the grid, and what belongs to the patch in it. The
    fit cuts off the outermost grid points of every patch and then uses its largest connected piece only. So a part that
    would fall into several pieces is taken apart here, and none of them is lost."""
    core = binary_erosion(sheet.parts > 0)
    cells = np.zeros(core.shape, bool)
    cells[:-1, :-1] = core[:-1, :-1] & core[1:, :-1] & core[:-1, 1:] & core[1:, 1:]
    number, corners = label(cells, np.ones((3, 3)))[0], np.array([[0, 0, 0], [0, 1, 1], [0, 1, 1]], bool)
    found = []
    for k, (r, c) in enumerate(find_objects(number), 1):
        window = slice(r.start - 1, r.stop + 2), slice(c.start - 1, c.stop + 2)
        found.append((window, binary_dilation(binary_dilation(number[window] == k, corners))))
    return sorted(found, key=lambda f: -f[1].sum())


def turning(sheets: list[Sheet]) -> float:
    """The angle by which a stack goes round the scroll, in radians: so far the way along its middle sheet turns from one end
    to the other, whatever dents it has in between. Above zero if the sheets with the higher numbers lie on its outer side."""
    middle, both, found = sheets[len(sheets) // 2].points[..., 1:], sheets[0].mask & sheets[-1].mask, []
    for axis, spacing in enumerate(sheets[0].spacing):
        step = np.moveaxis(np.diff(gaussian_filter1d(middle, CALM / spacing, axis=axis, mode="nearest"), axis=axis), axis, 1)
        far = np.linalg.norm(step, axis=-1)
        moves = far > 0.25 * np.median(far)  # in a hole the way may stand still for a while
        angles = [np.unwrap(np.arctan2(*s[m].T)) for s, m in zip(step, moves) if m.any()]
        turns = np.median([a[-1] - a[0] for a in angles]) if angles else 0.0
        ahead, up = np.gradient(middle, axis=axis), (sheets[-1].points - sheets[0].points)[..., 1:]
        left = np.sign(ahead[..., 1] * up[..., 0] - ahead[..., 0] * up[..., 1])[both].mean()  # that is inside, if the angle grows
        found.append((far.sum(1).mean(), -turns * np.sign(left)))
    return float(max(found)[1])  # the longer way is the one around the scroll


def notes(sheets: list[Sheet], every: tuple[int, int]) -> list[list[tuple[int, np.ndarray]]]:
    """In every block of so many grid points the place where most sheets in a row are certain: [(number of the sheet,
    point), ...]. A sheet that is not certain ends the row: beyond it the count may be off by one."""
    square = np.ones((2 * EDGE + 1,) * 2, bool)
    sure = np.stack([binary_erosion(s.parts > 0, square) for s in sheets])
    row = sure.astype(int)  # how many certain sheets in a row end with this one
    for k in range(1, len(sheets)):
        row[k] = np.where(sure[k], row[k - 1] + 1, 0)
    longest, last = row.max(0), row.argmax(0)
    chance = np.stack([s.chance for s in sheets])
    worth = np.where(longest > 1, longest + 0.99 * np.where(sure, chance, 1).min(0), 0)
    found = []
    for r in range(0, worth.shape[0], every[0]):
        for c in range(0, worth.shape[1], every[1]):
            block = worth[r : r + every[0], c : c + every[1]]
            if block.any():
                at = tuple(np.add(np.unravel_index(block.argmax(), block.shape), (r, c)))
                found.append([(s.number, s.points[at]) for s in sheets[last[at] - longest[at] + 1 : last[at] + 1]])
    return found


def outer_sides(stacks: list[list[Sheet]], count: Count, outside: str | None) -> list[int | None]:
    """For every stack 1 if its sheets with the higher numbers lie further out, -1 if further in, None if that is not clear.
    outside: see --outside. If no sheet goes all the way round the middle, the way that a stack goes has to tell it."""
    if outside:
        return [{"p": 1, "m": -1}[outside]] * len(stacks)
    if count.middle:
        return [side for (_, side), _ in groupby(count.stacks)]
    turns = [turning(sheets) for sheets in stacks]
    tell = [int(np.sign(t)) for t in turns if abs(t) >= ROUND]
    usual = tell[0] if len(tell) >= ALIKE and len(set(tell)) == 1 else None
    sides = [int(np.sign(t)) if abs(t) >= ROUND else usual for t in turns]
    for sheets, turned, side in zip(stacks, turns, sides):
        if side is None:
            print(f"{sheets[0].surface}: goes round the scroll by {np.degrees(abs(turned)):.0f} degrees only, which does not tell its outside; no notes without --outside", flush=True)
    return sides


def collection(name: str, points: list[tuple[float, np.ndarray]], first: int) -> dict:
    """One VC3D point collection; the winding numbers in it count from an unknown start and rise outwards."""
    return {
        "name": name,
        "points": {str(first + i): {"p": [round(float(v), 2) for v in p[::-1]], "wind_a": float(w) + 0.0, "creation_time": 0} for i, (w, p) in enumerate(points)},
        "metadata": {"winding_is_absolute": False},
        "color": [1.0, 0.6, 0.1],
    }


def write_stacks(a: argparse.Namespace) -> tuple[dict, str | None, np.ndarray]:
    """Patches and notes, from what the command was given -> the report of a stack; and if the sheets tell which way the scroll
    winds outwards, that way, and places on their longest strip with the turns that they are on."""
    collections, patches, of_surface, area, points, every_sheet = {}, Counter(), Counter(), 0.0, 1, read(a.sheets, a.only)
    if not every_sheet:
        raise SystemExit(f"no sheets in {a.sheets}")
    every_sheet, _, count = count_turns(every_sheet)
    stacks = [[s for s, _ in stack] for _, stack in groupby(zip(every_sheet, count.stacks), lambda k: k[1])]
    for sheets, side in zip(stacks, outer_sides(stacks, count, a.outside)):
        surface = sheets[0].surface
        with open(os.path.join(a.sheets, f"{surface}.json")) as f:
            report = json.load(f)
        um = report["voxel_um"]
        for s in sheets:
            name = f"{surface}_{'pm'[s.number < 0] if s.number else ''}{abs(s.number)}"
            for window, piece in pieces(s):
                if piece.sum() * np.prod(s.spacing) * (um * 1e-4) ** 2 >= a.least:
                    patches[name] += 1
                    area += write_tifxyz(os.path.join(a.out, "patches", f"{name}_{patches[name]}"), s.points[window], piece, s.spacing, um)["area_cm2"]
        if side is not None:
            for note in notes(sheets, tuple(max(2 * EDGE + 1, round(a.every * 1000 / um / step)) for step in sheets[0].spacing)):
                of_surface[surface] += 1
                collections[str(len(collections) + 1)] = collection(f"{surface} {of_surface[surface]}", [(side * n, q) for n, q in note], points)
                points += len(note)
    os.makedirs(a.out, exist_ok=True)
    with open(os.path.join(a.out, "relative_windings.json"), "w") as f:
        json.dump({"vc_pointcollections_json_version": "1", "collections": collections}, f, indent=1)
    print(f"{patches.total()} patches with {area:.1f} cm2, {len(collections)} notes on {points - 1} points in {a.out}")
    if count.lead >= CLEAR:
        sense = "CW" if count.outward == 1 else "ACW"
        print(f"the scroll winds outwards {sense}: links between sheets that weigh {count.lead:.0f} fit a count of turns that way and not one the other way")
        return report, sense, longest_strip(every_sheet, count)
    print("which way the scroll winds outwards is not clear: the links between the sheets fit a count of turns one way as well as the other")
    return report, None, np.zeros((0, 4))


def main():
    p = argparse.ArgumentParser(prog="sheetstack-spiral", description="Write the certain parts of stacks as input for the spiral fit of the Vesuvius Challenge, and tell which way the scroll winds.")
    p.add_argument("sheets", help="folder with the stacks of one scroll, as sheetstack wrote them")
    p.add_argument("out", help="folder for all that the fit is given")
    p.add_argument("--only", nargs="*", help="names of surfaces (default: all)")
    p.add_argument("--least", type=float, default=0.1, help="size a patch must have, in cm2 (default 0.1)")
    p.add_argument("--every", type=float, default=3.0, help="distance between two notes, in mm (default 3)")
    p.add_argument("--patches-only", action="store_true", help="leave out what says something about the scroll as a whole, such as the middle line and the outermost winding")
    p.add_argument("--outside", choices=("p", "m"), help="the side of the stacks that faces the outside of the scroll (default: the outer side of the way that the sheets go)")
    a = p.parse_args()
    report, sense, strip = write_stacks(a)
    if not a.patches_only:  # by now the sheets are out of the memory, which the whole scroll needs
        manifest.write(a.out, Addresses(**report["maps"], voxel_um=report["voxel_um"], finer=report["finer"]), sense, strip)


if __name__ == "__main__":
    main()
