"""Pictures to judge surfaces by eye: the same place across the scroll and seen flat, for a single surface and for a stack.

    python compare/pictures.py PHerc0800 nearest/PHerc0800/z9872_w040 sheets/PHerc0800/z9872_w040 out.jpg --row 30 --column 150

Left: one plane of the scan (constant z) with the surfaces drawn in. Right: the papyrus seen flat along the surface, the
mean of seven layers of the scan; the line shows where the plane on the left cuts it. Where a surface stays on one sheet
the fibres run on, where it slips to the next one they break off.
Upper row: the single surface, in the colour of that sheet of the stack it is on. Its line is white where it is on none of
them; seen flat it is grey there, and wherever sheetstack is not certain of the sheet.
Lower row: the stack, and its middle sheet seen flat; what sheetstack does not call certain is darker, and its line thin.
"""
from __future__ import annotations

import argparse
import os
import re
import sys

import numpy as np
import tifffile
from PIL import Image, ImageDraw, ImageFont
from scipy.ndimage import map_coordinates
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from sheetstack.opendata import find
from sheetstack.surface import normals, read_tifxyz
from sheetstack.volume import Volume

STACK = ("m2", "m1", "0", "p1", "p2")
COLOURS = [(95, 150, 255), (60, 220, 200), (255, 214, 64), (255, 128, 64), (232, 96, 200)]
WHITE = (255, 255, 255)
ON = 5.0  # voxels: this near to a sheet a surface is on it
UNSURE = 0.45  # brightness of what is not certain
TINT = 0.5  # how strongly a flat view is coloured
EVERY = 4  # pixels: that often one asks which sheet a flat view is on


def read(folder: str, finer: int) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """Points, where there are any, where they are certain (everywhere, if nothing else is said), and their spacing."""
    points = np.stack([tifffile.imread(os.path.join(folder, f"{a}.tif")).astype(np.float64) for a in "zyx"], -1)
    there, mask = (points > 0).all(-1), os.path.join(folder, "mask.tif")
    certain = tifffile.imread(mask) > 0 if os.path.exists(mask) else there
    return (points + 0.5) / finer - 0.5, there, certain, read_tifxyz(folder, finer)[2][0]


def window(points, mask, certain, spacing, centre, size, zoom):
    """A part of a surface with a point for every pixel, where there is any, and where it is certain. centre: row, column;
    size: height and width in voxels."""
    r, c = (m + (np.arange(int(s * zoom)) - s * zoom / 2) / zoom / spacing for m, s in zip(centre, size))
    r, c = np.meshgrid(r, c, indexing="ij")
    at = lambda a: map_coordinates(a, [r, c], order=1, mode="nearest")
    inside = (r >= 0) & (r <= mask.shape[0] - 1) & (c >= 0) & (c <= mask.shape[1] - 1)
    return np.stack([at(points[..., k]) for k in range(3)], -1), inside & (at(mask.astype(np.float32)) > 0.99), at(certain.astype(np.float32)) > 0.5


def cut(points, mask, certain, z) -> list[tuple[float, float, float, float, bool]]:
    """Where a window meets the plane at height z, column by column, nearest to the middle row -> column, row, y, x, and
    whether it is certain there."""
    d = np.where(mask, points[..., 0] - z, np.nan)
    hit = np.isfinite(d[:-1]) & np.isfinite(d[1:]) & (np.sign(d[:-1]) != np.sign(d[1:]))
    out = []
    for x in np.flatnonzero(hit.any(0)):
        rows = np.flatnonzero(hit[:, x])
        r = rows[np.argmin(np.abs(rows - len(points) / 2))]
        f = d[r, x] / (d[r, x] - d[r + 1, x])
        out.append((x, r + f, *(points[r, x, 1:] * (1 - f) + points[r + 1, x, 1:] * f), bool(certain[r, x])))
    return out


def grey(a: np.ndarray, low=1, high=99.7) -> np.ndarray:
    p, q = np.percentile(a[a > 0], [low, high])
    return np.clip((a - p) / max(q - p, 1) * 255, 0, 255).astype(np.uint8)


def draw(image: Image.Image, line: list, place, colours: list):
    """Draw what `cut` found, thick where it is certain, without a stroke where the surface is torn. place: column, row,
    y, x, certain -> pixel."""
    pen, q = ImageDraw.Draw(image), [place(*p) for p in line]
    for p0, p1, (_, r0, *_, sure), (_, r1, *_), k in zip(q, q[1:], line, line[1:], colours):
        if max(abs(p0[0] - p1[0]), abs(p0[1] - p1[1]), abs(r0 - r1)) < 25:
            pen.line([p0, p1], fill=k, width=3 if sure else 1)


def flat(scan, points, mask, certain, zoom) -> Image.Image:
    n, out = normals(points, 20 * zoom), np.zeros(mask.shape)
    for k in range(0, len(mask), 64):
        m = mask[k : k + 64]
        if m.any():
            out[k : k + 64][m] = scan.smooth_layers(points[k : k + 64][m], n[k : k + 64][m], 3).mean(0) + 1
    return Image.fromarray((grey(out) * np.where(certain, 1, UNSURE)).astype(np.uint8)).convert("RGB")


def tinted(image: Image.Image, number: np.ndarray) -> Image.Image:
    """A flat view in the colours of the sheets it is on. number: the sheet for every few pixels, -1 for none."""
    rows, columns = (np.arange(n) // EVERY for n in (image.height, image.width))
    colours = np.array([*COLOURS, WHITE])[number[rows][:, columns]] / 255
    return Image.fromarray((np.asarray(image) * (1 - TINT + TINT * colours)).astype(np.uint8))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("scroll")
    p.add_argument("single", help="tifxyz folder of the single surface")
    p.add_argument("stack", help="the folders that sheetstack wrote, without _0, _p1 ...")
    p.add_argument("out")
    p.add_argument("--row", type=int, help="grid point of the stack in the middle of the picture (default: the middle of the stack)")
    p.add_argument("--column", type=int)
    p.add_argument("--size", type=int, nargs=2, default=(700, 1200), help="height and width of the flat view in voxels")
    p.add_argument("--across", type=int, default=420, help="width of the view across the scroll in voxels")
    p.add_argument("--zoom", type=float, default=1.0, help="pixels per voxel in the flat view")
    p.add_argument("--scan", help="number of the scan, if the scroll has several")
    p.add_argument("--surface-voxel-um", type=float, help="voxel size of the grid the surfaces are drawn on (default: that of the scan)")
    p.add_argument("--names", nargs=2, default=("nearest predicted sheet (the usual step)", "sheetstack, from the same rough surface: five sheets, and the middle one seen flat. Thin or dark: not certain"))
    a = p.parse_args()
    maps = find(a.scroll, a.scan)
    finer = round(maps.voxel_um / a.surface_voxel_um) if a.surface_voxel_um else maps.finer
    single, sheets = read(a.single, finer), [read(f"{a.stack}_{s}", finer) for s in STACK]
    middle = sheets[2]
    a.row, a.column = (n // 2 if k is None else k for k, n in zip((a.row, a.column), middle[1].shape))
    place = middle[0][a.row, a.column]
    # the same place on the single surface
    d = np.where(single[1], np.linalg.norm(single[0] - place, axis=-1), np.inf)
    there = np.unravel_index(d.argmin(), d.shape)
    single = (*single[:2], single[1], single[3])  # it says nothing about what is certain
    views = [window(*single, there, a.size, a.zoom), window(*middle, (a.row, a.column), a.size, a.zoom)]
    z = round(place[0])
    lines = [cut(*v, z) for v in views]
    if not all(lines):
        p.error("one of the two surfaces does not go through this plane here; choose another --row and --column")
    others = [cut(*window(*s, (a.row, a.column), a.size, a.zoom), z) for s in sheets]
    # which sheet is the single surface on?
    fine = [window(*s, (a.row, a.column), (a.size[0] * 1.3, a.size[1] * 1.3), 0.25) for s in sheets]
    on = lambda trees, q: (lambda d: np.where(d.min(0) < ON, d.argmin(0), -1))(np.stack([t.query(q, distance_upper_bound=ON)[0] for t in trees]))
    number = on([cKDTree(q[m]) for q, m, _ in fine], np.array([(z, y, x) for _, _, y, x, _ in lines[0]]))
    colour = [WHITE if k < 0 else COLOURS[k] for k in number]

    scan = Volume(re.sub(r"\d+$", lambda m: str(int(m[0]) - 2), maps.scan))  # the copy with voxels as large as those of the prediction
    height = int(a.size[0] * a.zoom)
    y0, x0 = place[1:] - a.across / 2
    grid = np.mgrid[0:height, 0:height] / height * a.across
    q = np.stack([np.full(grid[0].size, float(z)), y0 + grid[0].ravel(), x0 + grid[1].ravel()], -1)
    plane = Image.fromarray(grey(scan.smooth_layers(q, np.tile([1.0, 0, 0], (len(q), 1)), 0)[0].reshape(grid[0].shape) + 1.0)).convert("RGB")

    scale = height / a.across
    across, along = (lambda c, r, y, x, sure: ((x - x0) * scale, (y - y0) * scale)), (lambda c, r, *_: (c, r))
    upper, lower = plane.copy(), plane.copy()
    draw(upper, lines[0], across, colour)
    for line, k in zip(others, COLOURS):
        draw(lower, line, across, [k] * len(line))
    points, there, _ = (q[::EVERY, ::EVERY] for q in views[0])
    seen = np.where(there, on([cKDTree(q[m & sure]) for q, m, sure in fine], points), -1)
    ours = np.where(views[1][2][::EVERY, ::EVERY], len(STACK) // 2, -1)
    right = [tinted(flat(scan, *v, a.zoom), k) for v, k in zip(views, (seen, ours))]
    draw(right[0], lines[0], along, colour)
    draw(right[1], lines[1], along, [COLOURS[2]] * len(lines[1]))

    gap, head = 8, 30
    out = Image.new("RGB", (plane.width + gap + right[0].width, 2 * (height + head) + gap), "white")
    pen, font = ImageDraw.Draw(out), ImageFont.load_default(20)
    for k, (l, r, name) in enumerate(zip((upper, lower), right, a.names)):
        y = k * (height + head + gap)
        pen.text((2, y + 3), name, fill="black", font=font)
        out.paste(l, (0, y + head))
        out.paste(r, (plane.width + gap, y + head))
    out.save(a.out, quality=82)
    print(a.out, out.size, f"z {z}, the single surface changes sheet {int((np.diff(number) != 0).sum())} times along the line; share on sheet -2 .. 2:",
          np.round([(number == k).mean() for k in range(5)], 2), "on none:", round(float((number < 0).mean()), 2))


if __name__ == "__main__":
    main()
