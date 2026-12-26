"""A moving picture to judge surfaces by eye: a plane across the scroll that rises, with a single surface and a stack drawn in.

    python compare/rising.py PHerc0800 nearest/PHerc0800/z9872_w040 sheets/PHerc0800/z9872_w040 out.webp

Left: the single surface, in the colour of that sheet of the stack it is on, white where it is on none of them.
Right: the five sheets of the stack; the line is thin where sheetstack does not call them certain.
A surface that keeps to its sheet moves with it. One that slips changes its colour or cuts across the papyrus.
"""
from __future__ import annotations

import argparse
import re

import numpy as np
from PIL import Image, ImageDraw, ImageFont
from pictures import COLOURS, ON, STACK, WHITE, cut, draw, find, read, window
from scipy.spatial import cKDTree

from sheetstack.volume import Volume

COARSE = 0.5  # grid points per voxel where the lines are looked for
HEAD, GAP = 26, 8


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("scroll")
    p.add_argument("single", help="tifxyz folder of the single surface")
    p.add_argument("stack", help="the folders that sheetstack wrote, without _0, _p1 ...")
    p.add_argument("out", help=".webp or .gif")
    p.add_argument("--column", type=int, help="grid column of the stack in the middle of the picture (default: the middle of the stack)")
    p.add_argument("--across", type=int, default=320, help="width of the view across the scroll in voxels")
    p.add_argument("--step", type=float, default=16, help="voxels from one picture to the next")
    p.add_argument("--size", type=int, default=420, help="width and height of each of the two views in pixels")
    p.add_argument("--quality", type=int, default=45)
    p.add_argument("--scan", help="number of the scan, if the scroll has several")
    p.add_argument("--surface-voxel-um", type=float, help="voxel size of the grid the surfaces are drawn on (default: that of the scan)")
    p.add_argument("--names", nargs=2, default=("nearest predicted sheet (usual step)", "sheetstack: five sheets, thin = uncertain"))
    a = p.parse_args()
    maps = find(a.scroll, a.scan)
    finer = round(maps.voxel_um / a.surface_voxel_um) if a.surface_voxel_um else maps.finer
    single, sheets = read(a.single, finer), [read(f"{a.stack}_{s}", finer) for s in STACK]
    points, there = sheets[2][:2]
    column = there.shape[1] // 2 if a.column is None else a.column
    way = points[there[:, column], column]  # the middle of the picture follows the middle sheet, evenly
    follow = [np.polynomial.Polynomial.fit(way[:, 0], way[:, k], 2) for k in (1, 2)]
    heights = np.arange(*np.percentile(way[:, 0], [4, 96]), a.step)
    row = np.argmin(np.where(there[:, column], np.abs(points[:, column, 0] - heights.mean()), np.inf))
    d = np.where(single[1], np.linalg.norm(single[0] - points[row, column], axis=-1), np.inf)
    size = np.ptp(heights) * 1.4, a.across * 2.2
    lone = window(*single[:2], single[1], single[3], np.unravel_index(d.argmin(), d.shape), size, COARSE)
    stack = [window(*s, (row, column), size, COARSE) for s in sheets]
    trees = [cKDTree(q[m]) for q, m, _ in stack]

    scan = Volume(re.sub(r"\d+$", lambda m: str(int(m[0]) - 2), maps.scan))  # the copy with voxels as large as those of the prediction
    grid = (np.mgrid[0 : a.size, 0 : a.size] + 0.5) / a.size * a.across - a.across / 2
    corners = np.stack([f(heights) for f in follow], -1) - a.across / 2
    planes = []
    for z, corner in zip(heights, corners):
        q = np.concatenate([np.full((a.size**2, 1), z), corner + a.across / 2 + grid.reshape(2, -1).T], 1)
        planes.append(scan.smooth_layers(q, np.tile([1.0, 0, 0], (len(q), 1)), 0)[0].reshape(grid[0].shape))
    low, high = np.percentile(np.stack(planes)[:, ::4, ::4], [2, 99.7])  # the same brightness all the way up

    font, pictures = ImageFont.load_default(17), []
    for z, plane, corner in zip(heights, planes, corners):
        place = lambda c, r, y, x, sure: tuple((np.array([x, y]) - corner[::-1]) * a.size / a.across)
        left = Image.fromarray((np.clip((plane - low) / (high - low), 0, 1) * 255).astype(np.uint8)).convert("RGB")
        right = left.copy()
        if line := cut(*lone, z):
            near = np.stack([t.query(np.array([(z, y, x) for _, _, y, x, _ in line]))[0] for t in trees])
            draw(left, line, place, [COLOURS[k] if d < ON else WHITE for k, d in zip(near.argmin(0), near.min(0))])
        for s, colour in zip(stack, COLOURS):
            line = cut(*s, z)
            draw(right, line, place, [colour] * len(line))
        ImageDraw.Draw(right).text((a.size - 66, 4), f"{(z - heights[0]) * maps.voxel_um / 1000:.1f} mm", fill="white", font=font)
        out = Image.new("RGB", (2 * a.size + GAP, a.size + HEAD), "white")
        for k, (view, name) in enumerate(zip((left, right), a.names)):
            out.paste(view, (k * (a.size + GAP), HEAD))
            ImageDraw.Draw(out).text((k * (a.size + GAP) + 2, 3), name, fill="black", font=font)
        pictures.append(out)
    pictures += pictures[-2:0:-1]  # and down again
    pictures[0].save(a.out, save_all=True, append_images=pictures[1:], duration=90, loop=0, quality=a.quality, method=4)
    print(a.out, pictures[0].size, len(pictures), "pictures, heights", round(heights[0]), "to", round(heights[-1]))


if __name__ == "__main__":
    main()
