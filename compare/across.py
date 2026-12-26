"""One plane across a scroll with pages drawn in: does every page keep to its turn?

    python compare/across.py PHerc0332 pages/PHerc0332 all.jpg --height 4000
    python compare/across.py PHerc0332 pages/PHerc0332/page001 one.jpg
    python compare/across.py PHerc0332 rough/PHerc0332 rough.jpg --names

With a folder of pages, or of any other surfaces, each gets a colour of its own, bright where it is certain. With a single
page the colour changes from its beginning to its end, so that one can follow it round the scroll; below, the same page is
seen flat, cut into strips, with the same colours along their upper edge.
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

GOLDEN = 0.618034  # share of the colour circle from one page to the next: neighbours get colours far apart
UNSURE = 0.45  # brightness of a line where the page is not certain


def crossing(points: np.ndarray, mask: np.ndarray, certain: np.ndarray, z: float) -> list[tuple[int, float, float, bool]]:
    """Where a page meets the plane at height z -> column, y, x, certain; once for every column at most."""
    d = np.where(mask, points[..., 0] - z, np.nan)
    hit = np.isfinite(d[:-1]) & np.isfinite(d[1:]) & ((d[:-1] < 0) != (d[1:] < 0))
    out = []
    for column in np.flatnonzero(hit.any(0)):
        row = np.flatnonzero(hit[:, column])[0]
        f = d[row, column] / (d[row, column] - d[row + 1, column])
        y, x = points[row, column, 1:] * (1 - f) + points[row + 1, column, 1:] * f
        out.append((int(column), y, x, bool(certain[row, column] or certain[row + 1, column])))
    return out


def read(folder: str, finer: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Points in voxels of the surface prediction, where there are any, and where they are certain: everywhere, if nothing
    else is said."""
    points = np.stack([tifffile.imread(os.path.join(folder, f"{k}.tif")).astype(np.float64) for k in "zyx"], -1)
    there, mask = (points > 0).all(-1), os.path.join(folder, "mask.tif")
    return (points + 0.5) / finer - 0.5, there, tifffile.imread(mask) > 0 if os.path.exists(mask) else there


def colour(share: float, light: float = 1.0) -> tuple[int, int, int]:
    return tuple(round(255 * v) for v in colorsys.hsv_to_rgb(share % 1, 0.8, light))


def plane(maps, z: float, box, width: int) -> Image.Image:
    """The scan at one height, in grey."""
    y0, y1, x0, x1 = box
    scale = width / (x1 - x0)
    coarser = 1 if scale > 0.75 else 2 if scale > 0.35 else 4  # voxels of the prediction along one of the copy that is read
    scan = Volume(re.sub(r"\d+$", lambda m: str(int(m[0]) - 2 + coarser // 2), maps.scan))
    rows, columns = np.mgrid[0 : round((y1 - y0) * scale), 0:width]
    q = (np.stack([np.full(rows.size, z), y0 + rows.ravel() / scale, x0 + columns.ravel() / scale], -1) + 0.5) / coarser - 0.5
    grey = np.concatenate([scan.smooth_layers(p, np.tile([1.0, 0, 0], (len(p), 1)), 0)[0] for p in np.array_split(q, len(q) // 1_000_000 + 1)])
    low, high = np.percentile(grey[grey > 0], [2, 99.7])
    return Image.fromarray((np.clip((grey - low) / (high - low), 0, 1) * 200).astype(np.uint8).reshape(rows.shape)).convert("RGB")


def strips(folder: str, spacing: float, columns: int, first: int, width: int, bar: int = 8) -> list[Image.Image]:
    """The flat picture of a page cut into strips as wide as the picture, with the colours of its line above them."""
    flat = Image.open(os.path.join(folder, "flat.jpg"))
    count = max(round(flat.width / width), 1)
    out = []
    for k in range(count):
        a, b = round(k * flat.width / count), round((k + 1) * flat.width / count)
        height = round(flat.height * width / (b - a))
        strip = Image.new("RGB", (width, bar + height))
        strip.paste(flat.crop((a, 0, b, flat.height)).resize((width, height), Image.LANCZOS).convert("RGB"), (0, bar))
        pen = ImageDraw.Draw(strip)
        for x in range(width):
            pen.line([(x, 0), (x, bar - 3)], fill=colour(0.85 * (first + (a + x * (b - a) / width) * 4 / spacing) / columns))
        out.append(strip)
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("scroll")
    p.add_argument("pages", help="folder with the pages of a scroll, or a single page")
    p.add_argument("out")
    p.add_argument("--height", type=float, help="of the plane, in voxels of the surface prediction (default: the middle of the pages)")
    p.add_argument("--box", type=float, nargs=4, metavar=("Y0", "Y1", "X0", "X1"), help="part of the plane, in voxels (default: all that the pages reach)")
    p.add_argument("--width", type=int, default=2000, help="of the picture, in pixels")
    p.add_argument("--line", type=int, default=3, help="width of the lines, in pixels")
    p.add_argument("--names", action="store_true", help="write the last part of its name next to every line")
    p.add_argument("--scan", help="number of the scan, if the scroll has several")
    p.add_argument("--surface-voxel-um", type=float, help="voxel size of the grid the pages are drawn on (default: that of the scan)")
    a = p.parse_args()
    maps = find(a.scroll, a.scan)
    finer = round(maps.voxel_um / a.surface_voxel_um) if a.surface_voxel_um else maps.finer
    single = os.path.exists(os.path.join(a.pages, "x.tif"))
    folders = [a.pages] if single else sorted(os.path.join(a.pages, f) for f in os.listdir(a.pages) if os.path.exists(os.path.join(a.pages, f, "x.tif")))
    found = [read(folder, finer) for folder in folders]
    z = a.height if a.height is not None else float(np.median(np.concatenate([q[c][:, 0] for q, _, c in found])))
    lines = [(k, q.shape[1], crossing(q, m, c, z)) for k, (q, m, c) in enumerate(found)]
    at = np.array([(y, x) for _, _, line in lines for _, y, x, _ in line])
    if not len(at):
        p.error("no page reaches this height")
    box = a.box or (at[:, 0].min() - 60, at[:, 0].max() + 60, at[:, 1].min() - 60, at[:, 1].max() + 60)
    out = plane(maps, z, box, a.width)
    pen, scale, names = ImageDraw.Draw(out), a.width / (box[3] - box[2]), []
    for number, columns, line in lines:
        for (c0, ya, xa, sure_a), (c1, yb, xb, sure_b) in zip(line[:-1], line[1:]):
            if c1 - c0 <= 2 and np.hypot(yb - ya, xb - xa) < 60:
                ends = [((xa - box[2]) * scale, (ya - box[0]) * scale), ((xb - box[2]) * scale, (yb - box[0]) * scale)]
                pen.line(ends, fill=colour(0.85 * c0 / columns if single else number * GOLDEN, 1.0 if sure_a and sure_b else UNSURE), width=a.line)
        if a.names and line:
            name = os.path.basename(os.path.normpath(folders[number])).split("_")[-1]
            wide = pen.textlength(name, font_size=24)
            for _, y, x, _ in [*line[::10], line[0]]:  # as near to the beginning of its line as the other names allow
                left = min(max((x - box[2]) * scale + 8, 4), out.width - wide - 6)
                top = min(max((y - box[0]) * scale - 12, 4), out.height - 32)
                if all(abs(top - t) > 30 or left > l + w + 8 or l > left + wide + 8 for l, t, w in names):
                    break
            names.append((left, top, wide))
            pen.text((left, top), name, fill=(255, 255, 255), font_size=24, stroke_width=3, stroke_fill=(0, 0, 0))
    if single and os.path.exists(os.path.join(folders[0], "flat.jpg")):
        below = strips(folders[0], read_tifxyz(folders[0], finer)[2][1], found[0][0].shape[1], int(np.flatnonzero(found[0][1].any(0))[0]), a.width)
        whole = Image.new("RGB", (a.width, out.height + sum(s.height + 8 for s in below)), "white")
        whole.paste(out, (0, 0))
        y = out.height
        for s in below:
            whole.paste(s, (0, y + 8))
            y += s.height + 8
        out = whole
    out.save(a.out, quality=85)
    print(a.out, out.size, f"{sum(bool(line) for *_, line in lines)} pages at height {z:.0f}")


if __name__ == "__main__":
    main()
