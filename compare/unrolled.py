"""Scroll 1 (PHerc. Paris 4) from its middle to its rim: the count of turns on our pages next to the organisers' own two.

The organisers have unrolled Scroll 1 twice with their spiral fit. The surfaces of July 2026 are published in groups of
windings, 10 to 129, that of September 2026 (spiral-output-generation-19) as a whole, with a number for every winding. As
far as we know nobody has checked them place by place. But the counts were made in different ways, so where two of them agree
on the number of turns between two places, both are probably right.

    python compare/unrolled.py pages/band unrolled

`unrolled` is a folder for the part of the organisers' surfaces at the heights of the pages, which is fetched if it is not
there: about 1.5 GB are read, 0.6 GB are kept. Only the longest strip is looked at.
"""
from __future__ import annotations

import argparse
import io
import json
import os
import re
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import requests
import tifffile
from scroll1 import Checked, fetched

from sheetstack.opendata import BUCKET, inside

SEGMENTS = "PHercParis4/segments/"
JULY = re.compile(r"(\d+)-w(\d+)-(\d+)")
SEPTEMBER = SEGMENTS + "20260926044226-spiral-output-generation-19/mesh/"
EVERY = 3  # grid points between the places of our pages that are looked at
WIDE = 3000  # columns of the surface of September that are looked at together
RANGES = (4, 20), (20, 36), (36, 52), (52, 59), (59, 75), (75, 95)  # turns


class Web(io.RawIOBase):
    """A file on the web, of which only the parts are read that are asked for."""

    def __init__(self, address: str, session: requests.Session):
        self.address, self.session, self.at = address, session, 0
        self.size = int(session.head(address, timeout=60).headers["Content-Length"])

    def seekable(self):
        return True

    def readable(self):
        return True

    def tell(self):
        return self.at

    def seek(self, offset, whence=0):
        self.at = (0, self.at, self.size)[whence] + offset
        return self.at

    def part(self, first: int, count: int) -> bytes:
        for left in (3, 2, 1, 0):
            try:
                answer = self.session.get(self.address, headers={"Range": f"bytes={first}-{first + count - 1}"}, timeout=60)
                answer.raise_for_status()
                return answer.content
            except requests.RequestException:
                if not left:
                    raise

    def readinto(self, room):
        found = self.part(self.at, min(len(room), self.size - self.at)) if self.at < self.size else b""
        room[: len(found)] = found
        self.at += len(found)
        return len(found)


def rows_between(files: list[str], low: float, high: float, finer: int, every: int) -> list[np.ndarray]:
    """The rows of a surface on the web that lie between two heights -> points in voxels of 9.6 micrometres, -1 where there
    are none, and what further files say there. The files are not compressed, so single rows can be read."""
    session = requests.Session()
    session.mount("https://", requests.adapters.HTTPAdapter(pool_maxsize=32))
    webs = [Web(address, session) for address in files]
    pages = [tifffile.TiffFile(io.BufferedReader(web, 1 << 16)).pages[0] for web in webs]
    height, width = pages[0].shape

    def row(k: int, r: int) -> np.ndarray:
        return np.frombuffer(webs[k].part(pages[k].dataoffsets[0] + 4 * r * width, 4 * width), "<f4")[::every]

    with ThreadPoolExecutor(32) as pool:
        some = range(0, height, 16)
        middle = [np.median(z[z > 0]) if (z > 0).any() else np.nan for z in pool.map(lambda r: row(0, r), some)]
        near = [r for r, z in zip(some, middle) if (low - 300) * finer < z < (high + 300) * finer]
        chosen = range(max(min(near) - 16, 0), min(max(near) + 17, height), every)
        z, y, x, *more = [np.stack(list(pool.map(lambda r: row(k, r), chosen))) for k in range(len(webs))]
    points = np.stack([z, y, x], -1)
    there = (points > 0).all(-1, keepdims=True)
    return [np.where(there, (points + 0.5) / finer - 0.5, -1).astype(np.float32), *more]


class Piece(Checked):
    """A part of an unrolled surface with the number of the turn at every grid point."""

    def __init__(self, points: np.ndarray, turn: np.ndarray):
        self.points, self.turn = points, turn
        z = points[..., 0][np.isfinite(turn)]
        self.low, self.high = (z.min(), z.max()) if len(z) else (0, 0)


class Angles(Checked):
    """The angle around the organisers' middle line."""

    def __init__(self, folder: str):
        with open(fetched(folder, "umbilicus.json")) as f:
            middle = np.array([[p[k] for k in "zyx"] for p in json.load(f)["control_points"]], float)
        self.middle, self.out = middle[np.argsort(middle[:, 0])], 1


def july(angles: Angles, points: np.ndarray, first: int) -> list[Piece]:
    """A group of windings: carried on from point to point, and it begins with the winding that its name says."""
    turn = angles.continued(points.astype(float), (points > 0).all(-1))
    return [Piece(points, turn + first - np.round(np.nanpercentile(turn, 0.2)))]


def september(angles: Angles, points: np.ndarray, number: np.ndarray) -> list[Piece]:
    """The whole surface. Where its windings meet, their numbers are left out; there the ones before and after tell them."""
    there, column = (points > 0).all(-1), np.arange(points.shape[1])
    angle, turn = angles.angle(points.astype(float)), np.full(there.shape, np.nan)
    for r in range(len(points)):
        known = there[r] & (number[r] >= 1)
        if known.sum() > 1:
            turn[r, known] = number[r, known] + np.mod(angle[r, known], 1)
            open_ = there[r] & ~known
            turn[r, open_] = angle[r, open_] + np.round(np.interp(column[open_], column[known], turn[r, known]) - angle[r, open_])
    return [Piece(points[:, a : a + WIDE + 1], turn[:, a : a + WIDE + 1]) for a in range(0, points.shape[1] - 1, WIDE)]


def unrollings(folder: str, low: float, high: float) -> dict[str, list[Piece]]:
    """The two unrollings between two heights. What has been fetched is kept in the folder."""
    angles, found = Angles(folder), {"July": [], "September": []}

    def part(name: str, files: list[str], finer: int, every: int) -> list[np.ndarray]:
        file = os.path.join(folder, f"z{low:.0f}-{high:.0f}", f"{name}.npz")
        if not os.path.exists(file):
            os.makedirs(os.path.dirname(file), exist_ok=True)
            np.savez(file, *rows_between(files, low, high, finer, every))
        return list(np.load(file).values())

    for name in inside(SEGMENTS):
        if (m := JULY.fullmatch(name)) and m[1].startswith("20260701"):
            mesh = f"{BUCKET}{SEGMENTS}{name}/mesh/{m[1]}-on-20260411134726-2.4um.tifxyz/"
            found["July"] += july(angles, *part(name, [f"{mesh}{a}.tif" for a in "zyx"], 4, 4), int(m[2]))
    whole = [f"{BUCKET}{SEPTEMBER}intermediate/tifxyz_normalized/{a}.tif" for a in "zyx"]
    found["September"] = september(angles, *part("september", [*whole, f"{BUCKET}{SEPTEMBER}spiral-fit/windings.tif"], 1, 1))
    return found


def strip(folder: str) -> tuple[np.ndarray, np.ndarray]:
    """Certain places of the longest strip, and the turns that they are on."""
    places, turns = [], []
    for page in sorted(os.listdir(folder)):
        with open(os.path.join(folder, page, "meta.json")) as f:
            if json.load(f)["strip"] != 1:
                continue
        files = (os.path.join(folder, page, f"{a}.tif") for a in ("z", "y", "x", "winding", "mask"))
        *points, turn, sure = (tifffile.imread(f)[::EVERY, ::EVERY] for f in files)
        places.append(np.stack(points, -1)[sure > 0].astype(float))
        turns.append(turn[sure > 0])
    return np.concatenate(places), np.concatenate(turns)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("pages", help="folder with the pages of sheetstack-join, drawn on voxels of 9.6 micrometres")
    p.add_argument("unrolled", help="folder for the organisers' surfaces")
    p.add_argument("--json", help="write the numbers to this file")
    a = p.parse_args()
    places, ours = strip(a.pages)
    said = {}
    for name, pieces in unrollings(a.unrolled, places[:, 0].min(), places[:, 0].max()).items():
        said[name] = np.full(len(places), np.nan)
        for piece in pieces:
            left = np.flatnonzero(np.isnan(said[name]))
            said[name][left] = piece.turns(places[left])
        off = np.round(said[name] - ours)
        begin = np.nanmedian(off[ours < RANGES[2][1]])  # every count begins at a turn of its own
        said[name] -= begin
        print(f"{name}: {np.isfinite(off).mean():.0%} of our places lie on it, their turn {begin:.0f} is our 0", flush=True)
    july_, september_ = said.values()
    both, rows = np.isfinite(july_ + september_), []
    print("\n| our turns | places | ours and July | ours and September | July and September |\n|---|---|---|---|---|")
    for first, last in RANGES:
        here = both & (ours >= first) & (ours < last)
        if here.any():
            pairs = (ours, july_), (ours, september_), (july_, september_)
            same = [float((np.round(x - y)[here] == 0).mean()) for x, y in pairs]
            rows.append((first, last - 1, int(here.sum()), *same))
            print("| {} to {} | {:,} | {:.1%} | {:.1%} | {:.1%} |".format(*rows[-1]))
    if a.json:
        with open(a.json, "w") as f:
            json.dump(rows, f, indent=1)


if __name__ == "__main__":
    main()
