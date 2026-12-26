"""Input for the spiral fit: certain parts as surface patches, notes that say how many windings lie between them, and what
the fit has to be told about the scroll as a whole.

The spiral fit of the Vesuvius Challenge (https://github.com/ScrollPrize/villa/tree/main/spiral-fitting) unrolls a whole
scroll at once. Two of the things it feeds on are slow to make by hand: small surfaces that stay on one winding, and
points of which one knows how many windings they are apart. A stack holds both. Its certain parts become patches, and
every few millimetres the certain sheets above each other are noted down. The fit must also be told which way the scroll
winds outwards. A stack that has gone once round it shows that: there the end of a sheet lies on the beginning of the next
one, further out or further in.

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
from itertools import groupby

import numpy as np
from scipy.ndimage import binary_dilation, binary_erosion, find_objects, gaussian_filter1d, label

from . import manifest
from .opendata import Addresses
from .surface import write_tifxyz
from .turns import Sheet, meetings, read

EDGE = 2  # grid points: the fit cuts off the outermost one of a patch, so notes keep this far away from the edge
CALM = 120.0  # voxels: the way around the scroll is smoothed over this distance before its turning is read off
ROUND = np.pi / 2  # so far a stack must go round the scroll to tell its outside; a shorter piece may lie in a dent
ALIKE = 3  # a stack that does not tell its outside is taken to lie like the others, if so many tell theirs and all say the same
ENOUGH = 12  # grid points where the ends of a stack meet, before it says which way the scroll winds
CLEAR = 2, 0.75  # so many stacks, and this share of all that say something, must agree on the way a scroll winds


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


def winds(sheets: list[Sheet], outward: float) -> int:
    """Which way the scroll winds outwards: 1 = as atan2(y, x) grows, which the fit calls CW, -1 = the other way, ACW, 0 = the
    stack does not say. It says it only if one certain part goes all the way round the scroll, from the beginning of a sheet
    to its end; across a gap the count can slip. outward: above zero if the sheets with the higher numbers lie further out."""
    votes, grid, meet = np.zeros(2, int), sheets[len(sheets) // 2].points, meetings(sheets)
    for axis, length in enumerate(grid.shape[:2]):
        y, x = np.moveaxis(grid[..., 1:], (-1, axis), (0, 1))
        area = np.median((x * np.roll(y, -1, 0) - y * np.roll(x, -1, 0)).sum(0))  # above zero if the angle grows along this axis
        for (i, j), places in meet.items():
            further = sheets[j].number - sheets[i].number  # who follows the end of sheet i for one turn gets so many sheets further
            if abs(further) == 1:
                here, there, gone = tuple(places[:, :2].T), tuple(places[:, 2:].T), places[:, axis] - places[:, axis + 2]
                whole = np.any([(s.parts[here] > 0) & (s.parts[here] == s.parts[there]) for s in (sheets[i], sheets[j])], 0)
                count = (whole & (gone > length / 2)).sum(), (whole & (gone < -length / 2)).sum()  # here sheet i ends, or begins
                votes += count if further * outward * area > 0 else count[::-1]
    return int(np.sign(votes[0] - votes[1])) if votes.max() > max(3 * votes.min(), ENOUGH) else 0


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


def collection(name: str, points: list[tuple[float, np.ndarray]], first: int) -> dict:
    """One VC3D point collection; the winding numbers in it count from an unknown start and rise outwards."""
    return {
        "name": name,
        "points": {str(first + i): {"p": [round(float(v), 2) for v in p[::-1]], "wind_a": float(w) + 0.0, "creation_time": 0} for i, (w, p) in enumerate(points)},
        "metadata": {"winding_is_absolute": False},
        "color": [1.0, 0.6, 0.1],
    }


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
    collections, patches, area, points, ways = {}, 0, 0.0, 1, []
    every_sheet = read(a.sheets, a.only)
    if not every_sheet:
        p.error(f"no sheets in {a.sheets}")
    stacks = {surface: list(sheets) for surface, sheets in groupby(every_sheet, lambda s: s.surface)}
    turns = {surface: {"p": np.pi, "m": -np.pi, None: turning(sheets)}[a.outside] for surface, sheets in stacks.items()}
    tell = [np.sign(t) for t in turns.values() if abs(t) >= ROUND]
    usual = tell[0] if len(tell) >= ALIKE and len(set(tell)) == 1 else None
    for surface, sheets in stacks.items():
        with open(os.path.join(a.sheets, f"{surface}.json")) as f:
            report = json.load(f)
        um = report["voxel_um"]
        spacing = sheets[0].spacing
        for s in sheets:
            name = f"{surface}_{'pm'[s.number < 0] if s.number else ''}{abs(s.number)}"
            for k, (window, piece) in enumerate(pieces(s), 1):
                if piece.sum() * np.prod(spacing) * (um * 1e-4) ** 2 >= a.least:
                    meta = write_tifxyz(os.path.join(a.out, "patches", f"{name}_{k}"), s.points[window], piece, spacing, um)
                    patches, area = patches + 1, area + meta["area_cm2"]
        outward = np.sign(turns[surface]) if abs(turns[surface]) >= ROUND else usual
        if outward is None:
            print(f"{surface}: goes round the scroll by {np.degrees(abs(turns[surface])):.0f} degrees only, which does not tell its outside; no notes without --outside", flush=True)
            continue
        ways.append(winds(sheets, outward))
        for i, note in enumerate(notes(sheets, tuple(max(2 * EDGE + 1, round(a.every * 1000 / um / s)) for s in spacing)), 1):
            collections[str(len(collections) + 1)] = collection(f"{surface} {i}", [(outward * n, q) for n, q in note], points)
            points += len(note)
    os.makedirs(a.out, exist_ok=True)
    with open(os.path.join(a.out, "relative_windings.json"), "w") as f:
        json.dump({"vc_pointcollections_json_version": "1", "collections": collections}, f, indent=1)
    print(f"{patches} patches with {area:.1f} cm2, {len(collections)} notes on {points - 1} points in {a.out}")
    sense = None
    for name, says, others in (("CW", ways.count(1), ways.count(-1)), ("ACW", ways.count(-1), ways.count(1))):
        if says >= max(CLEAR[0], CLEAR[1] * (says + others)):
            sense = name
            print(f"the scroll winds outwards {sense}: so say {says} of the {says + others} stacks in which one certain part goes all the way round")
    if not sense:
        print(f"which way the scroll winds outwards is not clear: {ways.count(1)} stacks say CW, {ways.count(-1)} ACW")
    if not a.patches_only:
        manifest.write(a.out, Addresses(**report["maps"], voxel_um=report["voxel_um"], finer=report["finer"]), sense)


if __name__ == "__main__":
    main()
