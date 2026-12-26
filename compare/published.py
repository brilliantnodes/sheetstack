"""PHerc. 1667, the first scroll that was unrolled and read from end to end: sheets and pages against the published strip.

The organisers' surface is one strip of 1.46 m that goes round the scroll 31 times. Papyrologists read the text on it, line
after line, so it is on the right sheet nearly everywhere. It tells which turn a place near it is on, and so one can ask

  surfaces   two points of one surface, some way apart: are they on the same turn?
  stacks     two neighbouring sheets at the same grid point: are they one turn apart?
  pages      what sheetstack-join wrote: is the count of turns on a strip right, from one end to the other?
  spiral     what sheetstack-spiral wrote: do its patches keep to one turn, and do its notes count them right?

    python compare/published.py strip rough=rough nearest=nearest sheets=sheets pages=pages spiral=spiral

`strip` is a folder for the published surface, which is fetched (70 MB) if it is not there. The questions are those of
scroll1.py, and so are the programs.
"""
from __future__ import annotations

import argparse
import json
import os

import numpy as np
import requests
import tifffile
from scipy.ndimage import gaussian_filter1d
from scroll1 import MM, Checked, Table, notes, numbered, strips, surfaces

FOLDER = "https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc1667/segments/20260612121456-w011_20260108140509268_merged_v4_flatboi_straightened_v4/mesh/20260612121456-on-20251217075048-2.399um-t2.tifxyz/"


class Published(Checked):
    """The strip, its turns counted outwards from its inner end."""

    finer = 4  # it is drawn on the full scan, and so are the sheets

    def __init__(self, folder: str):
        os.makedirs(folder, exist_ok=True)
        for name in ("x.tif", "y.tif", "z.tif"):
            if not os.path.exists(os.path.join(folder, name)):
                with requests.get(FOLDER + name, timeout=300) as r, open(os.path.join(folder, name), "wb") as f:
                    r.raise_for_status()
                    f.write(r.content)
        points = np.stack([tifffile.imread(os.path.join(folder, f"{a}.tif")).astype(float) for a in "zyx"], -1)
        there = (points > 0).all(-1)
        points = np.where(there[..., None], (points + 0.5) / self.finer - 0.5, -1)
        self.middle, self.out = self.inside(points, there), 1
        turn = self.continued(points, there)
        found = np.isfinite(turn)
        radius = np.linalg.norm(points[found][:, 1:] - self.centre(points[found]), axis=-1)
        self.out = int(np.sign(np.polyfit(turn[found], radius, 1)[0]))
        turn = turn * self.out
        self.points, self.turn = points, turn - np.nanmin(turn)
        self.low, self.high = points[found][:, 0].min(), points[found][:, 0].max()
        print(f"the published strip: {np.nanmax(self.turn):.0f} turns, winds outwards {'CW' if self.out > 0 else 'ACW'}, height {self.low:.0f} to {self.high:.0f} voxels")

    @staticmethod
    def inside(points: np.ndarray, there: np.ndarray, every: int = 100) -> np.ndarray:
        """A line that all turns go around: the middle of the innermost turn, for every height."""
        last = np.argsort(np.linalg.norm(points - np.median(points[there], 0), axis=-1) + np.where(there, 0, np.inf), axis=None)[0]
        end = 0 if last % points.shape[1] < points.shape[1] / 2 else 1  # which end of the strip is the inner one
        columns = points.shape[1]
        part = slice(None, columns // 40) if end == 0 else slice(-(columns // 40), None)
        inner = points[:, part][there[:, part]]
        z = np.arange(inner[:, 0].min(), inner[:, 0].max(), every)
        middle = np.array([[h, *(np.percentile(inner[np.abs(inner[:, 0] - h) < every][:, 1:], q, 0) for q in (2, 98))] if (np.abs(inner[:, 0] - h) < every).sum() > 50 else [h, np.full(2, np.nan), np.full(2, np.nan)] for h in z], dtype=object)
        centre = np.stack([(a + b) / 2 for _, a, b in middle])
        good = np.isfinite(centre).all(-1)
        centre = np.stack([gaussian_filter1d(np.interp(z, z[good], centre[good, k]), 3, mode="nearest") for k in (0, 1)], -1)
        return np.c_[z, centre]


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("strip", help="folder for the published surface")
    p.add_argument("folders", nargs="*", help="name=folder: surfaces to compare; sheets=... holds stacks, pages=... what sheetstack-join wrote, spiral=... the output of sheetstack-spiral")
    p.add_argument("--json", help="write the counts behind the tables to this file")
    a = p.parse_args()
    kinds = dict(f.split("=", 1) for f in a.folders)
    pages, spiral = kinds.pop("pages", None), kinds.pop("spiral", None)
    checked, found = Published(a.strip), []

    def show(table: Table, columns: list[str], title: str):
        table.show(columns, title)
        found.append({row: {k: v.tolist() for k, v in cells.items()} for row, cells in table.rows.items()})

    if kinds:
        table = Table()
        surfaces(checked, kinds, table)
        show(table, [f"{mm} mm" for mm in MM] + ["neighbours"], "two points of one surface on the same turn")
    if pages:
        found.append(strips(checked, pages))
    if spiral:
        checked.finer = 1  # it counts in voxels of the prediction
        table, count = Table(), Table()
        surfaces(checked, {"spiral": spiral}, table)
        show(table, [f"{mm} mm" for mm in MM], "two points of one patch on the same turn")
        numbered(checked, count, "notes", *notes(os.path.join(spiral, "relative_windings.json")))
        show(count, ["1 apart", "2 apart", "3 apart", "4 apart", "all of them"], "two places so many turns apart")
    if a.json:
        with open(a.json, "w") as f:
            json.dump(found, f, indent=1)


if __name__ == "__main__":
    main()
