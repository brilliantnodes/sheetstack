"""One plane across a scroll with its strip of papyrus drawn in: does it keep to the sheets, turn after turn?

    python compare/across.py PHerc0332 pages/PHerc0332 all.jpg --height 4300 --flat page001 page002
    python compare/across.py PHerc0332 rough/PHerc0332 rough.jpg --names

The colour of a page changes along the strip and comes back after five turns, so that one can follow the strip round the
scroll, and sheets that lie on each other differ. It is bright where the page is certain. Below, or with --beside on the
right, the pages that --flat names are seen flat, with the same colours along their upper edge. --zoom shows a part of the
plane enlarged. Other surfaces, which know nothing of turns, get one colour each.
"""
from __future__ import annotations

import argparse
import colorsys
import os
import re
import sys

import numpy as np
import tifffile
from PIL import Image, ImageDraw

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from sheetstack.opendata import find
from sheetstack.surface import read_tifxyz
from sheetstack.volume import Volume

GOLDEN = 0.618034  # share of the colour circle from one surface to the next: neighbours get colours far apart
CYCLE = 5  # turns of the strip after which its colours come back
UNSURE = 0.45  # brightness of a line where the page is not certain


def crossing(points: np.ndarray, there: np.ndarray, certain: np.ndarray, hue: np.ndarray, z: float) -> list[tuple[int, float, float, bool, float]]:
    """Where a page meets the plane at height z -> column, y, x, certain, hue; once for every column at most."""
    d = np.where(there, points[..., 0] - z, np.nan)
    hit = np.isfinite(d[:-1]) & np.isfinite(d[1:]) & ((d[:-1] < 0) != (d[1:] < 0))
    out = []
    for column in np.flatnonzero(hit.any(0)):
        row = np.flatnonzero(hit[:, column])[0]
        f = d[row, column] / (d[row, column] - d[row + 1, column])
        y, x = points[row, column, 1:] * (1 - f) + points[row + 1, column, 1:] * f
        out.append((int(column), y, x, bool(certain[row, column] or certain[row + 1, column]), float(hue[row, column])))
    return out


def read(folder: str, finer: int, number: int) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Points in voxels of the surface prediction; where there are any; where they are certain: everywhere, if nothing else is
    said; and their hues."""
    points = np.stack([tifffile.imread(os.path.join(folder, f"{k}.tif")).astype(np.float64) for k in "zyx"], -1)
    there, mask, turns = (points > 0).all(-1), *(os.path.join(folder, f"{k}.tif") for k in ("mask", "winding"))
    hue = tifffile.imread(turns) / CYCLE if os.path.exists(turns) else np.full(there.shape, number * GOLDEN)
    return (points + 0.5) / finer - 0.5, there, tifffile.imread(mask) > 0 if os.path.exists(mask) else there, hue


def colour(share: float, light: float = 1.0) -> tuple[int, int, int]:
    return tuple(round(255 * v) for v in colorsys.hsv_to_rgb(share % 1, 0.8, light))


def plane(maps, z: float, box, width: int) -> Image.Image:
    """The scan at one height, in grey."""
    y0, y1, x0, x1 = box
    scale = width / (x1 - x0)
    level = int(re.search(r"\d+$", maps.scan)[0]) - 2  # the one with the voxels of the prediction
    shift = int(np.clip(np.floor(np.log2(1.4 / scale)), -level, 2))  # so much further up or down is the one that is read
    coarser, scan = 2.0**shift, Volume(re.sub(r"\d+$", str(level + shift), maps.scan))
    rows, columns = np.mgrid[0 : round((y1 - y0) * scale), 0:width]
    q = (np.stack([np.full(rows.size, z), y0 + rows.ravel() / scale, x0 + columns.ravel() / scale], -1) + 0.5) / coarser - 0.5
    grey = np.concatenate([scan.smooth_layers(p, np.tile([1.0, 0, 0], (len(p), 1)), 0)[0] for p in np.array_split(q, len(q) // 1_000_000 + 1)])
    low, high = np.percentile(grey[grey > 0], [2, 99.7])
    return Image.fromarray((np.clip((grey - low) / (high - low), 0, 1) * 200).astype(np.uint8).reshape(rows.shape)).convert("RGB")


def drawn(maps, z: float, box, width: int, lines: list, line: int, names: list[str] | None = None) -> Image.Image:
    """The plane with the lines of all pages in it. names: what is written next to them."""
    out = plane(maps, z, box, width)
    pen, scale, written = ImageDraw.Draw(out), width / (box[3] - box[2]), []
    for number, places in lines:
        for (c0, ya, xa, sure_a, hue), (c1, yb, xb, sure_b, _) in zip(places[:-1], places[1:]):
            if c1 - c0 <= 2 and np.hypot(yb - ya, xb - xa) < 60:
                ends = [((xa - box[2]) * scale, (ya - box[0]) * scale), ((xb - box[2]) * scale, (yb - box[0]) * scale)]
                pen.line(ends, fill=colour(hue, 1.0 if sure_a and sure_b else UNSURE), width=line)
        if names and places:
            wide = pen.textlength(names[number], font_size=24)
            for _, y, x, *_ in [*places[::10], places[0]]:  # as near to the beginning of its line as the other names allow
                left = min(max((x - box[2]) * scale + 8, 4), out.width - wide - 6)
                top = min(max((y - box[0]) * scale - 12, 4), out.height - 32)
                if all(abs(top - t) > 30 or left > l + w + 8 or l > left + wide + 8 for l, t, w in written):
                    break
            written.append((left, top, wide))
            pen.text((left, top), names[number], fill=(255, 255, 255), font_size=24, stroke_width=3, stroke_fill=(0, 0, 0))
    return out


def stacked(pictures: list[Image.Image], gap: int = 8) -> Image.Image:
    """Pictures of one width under each other."""
    out = Image.new("RGB", (pictures[0].width, sum(p.height for p in pictures) + gap * (len(pictures) - 1)), "white")
    y = 0
    for p in pictures:
        out.paste(p, (0, y))
        y += p.height + gap
    return out


def strips(folder: str, spacing: float, there: np.ndarray, hue: np.ndarray, width: int, count: int, bar: int = 8) -> list[Image.Image]:
    """The flat picture of a page cut into strips as wide as the picture, with the colours of its line above them."""
    flat = Image.open(os.path.join(folder, "flat.jpg"))
    columns = np.flatnonzero(there.any(0))
    hues = np.array([np.median(hue[there[:, c], c]) for c in columns])
    out = []
    for k in range(count):
        a, b = round(k * flat.width / count), round((k + 1) * flat.width / count)
        height = round(flat.height * width / (b - a))
        strip = Image.new("RGB", (width, bar + height))
        strip.paste(flat.crop((a, 0, b, flat.height)).resize((width, height), Image.LANCZOS).convert("RGB"), (0, bar))
        pen = ImageDraw.Draw(strip)
        for x in range(width):  # the picture has a pixel every four voxels
            pen.line([(x, 0), (x, bar - 3)], fill=colour(np.interp(columns[0] + (a + x * (b - a) / width) * 4 / spacing, columns, hues)))
        out.append(strip)
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("scroll")
    p.add_argument("pages", help="folder with the pages of a scroll, or with other surfaces")
    p.add_argument("out")
    p.add_argument("--height", type=float, help="of the plane, in voxels of the surface prediction (default: the middle of the pages)")
    p.add_argument("--box", type=float, nargs=4, metavar=("Y0", "Y1", "X0", "X1"), help="part of the plane, in voxels (default: all that the pages reach)")
    p.add_argument("--width", type=int, default=2000, help="of the picture, in pixels")
    p.add_argument("--line", type=int, default=3, help="width of the lines, in pixels")
    p.add_argument("--zoom", type=float, nargs=4, metavar=("Y0", "Y1", "X0", "X1"), help="part of the plane that is shown enlarged below it")
    p.add_argument("--flat", nargs="+", default=[], help="names of pages in the folder that are seen flat below the plane")
    p.add_argument("--strips", type=int, default=1, help="into how many strips each of them is cut (default 1)")
    p.add_argument("--beside", action="store_true", help="put the flat pages to the right of the plane, not below it")
    p.add_argument("--names", action="store_true", help="write the last part of its name next to every line")
    p.add_argument("--scan", help="number of the scan, if the scroll has several")
    p.add_argument("--surface-voxel-um", type=float, help="voxel size of the grid the pages are drawn on (default: that of the scan)")
    a = p.parse_args()
    maps = find(a.scroll, a.scan)
    finer = round(maps.voxel_um / a.surface_voxel_um) if a.surface_voxel_um else maps.finer
    folders = sorted(os.path.join(a.pages, f) for f in os.listdir(a.pages) if os.path.exists(os.path.join(a.pages, f, "x.tif")))
    found = [read(folder, finer, number) for number, folder in enumerate(folders)]
    z = a.height if a.height is not None else float(np.median(np.concatenate([q[c][:, 0] for q, _, c, _ in found])))
    lines = [(k, crossing(*page, z)) for k, page in enumerate(found)]
    at = np.array([(y, x) for _, line in lines for _, y, x, *_ in line])
    if not len(at):
        p.error("no page reaches this height")
    box = a.box or (at[:, 0].min() - 60, at[:, 0].max() + 60, at[:, 1].min() - 60, at[:, 1].max() + 60)
    left = [drawn(maps, z, box, a.width, lines, a.line, [os.path.basename(f).split("_")[-1] for f in folders] if a.names else None)]
    if a.zoom:
        scale = a.width / (box[3] - box[2])
        frame = [(a.zoom[k] - box[k // 2 * 2]) * scale for k in (2, 0, 3, 1)]  # x, y, x, y
        ImageDraw.Draw(left[0]).rectangle(frame, outline=(255, 255, 255), width=3)
        left.append(drawn(maps, z, a.zoom, a.width, lines, 2 * a.line))
    flat = []
    for name in a.flat:
        folder = os.path.join(a.pages, name)
        _, there, _, hue = found[folders.index(folder)]
        flat += strips(folder, read_tifxyz(folder, finer)[2][1], there, hue, a.width, a.strips)
    if a.beside and flat:
        left, right = stacked(left), stacked(flat)
        whole = Image.new("RGB", (left.width + 16 + right.width, max(left.height, right.height)), "white")
        whole.paste(left, (0, 0))
        whole.paste(right, (left.width + 16, 0))
    else:
        whole = stacked(left + flat)
    whole.save(a.out, quality=85)
    print(a.out, whole.size, f"{sum(bool(line) for _, line in lines)} pages at height {z:.0f}")


if __name__ == "__main__":
    main()
