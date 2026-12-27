"""The writing on a page of Scroll 1 (PHerc. Paris 4), from the organisers' three-dimensional ink map.

The ink of Scroll 1 can be seen in the scan itself, and the organisers have published a map of it that knows nothing of any
surface. Along a surface that stays on its sheet it shows lines of writing that run on; where a surface slips to the next
sheet the letters break off, and others begin.

    python compare/writing.py pages/PHercParis4/page004 writing.jpg --from 5 --to 45

The strongest ink within 60 micrometres on either side of the page is drawn, dark on light. What is not certain is paler, and
what is not on the page is grey. The surface may be any tifxyz folder. The map is read from the public bucket.
"""
from __future__ import annotations

import argparse
import os

import numpy as np
import tifffile
from PIL import Image
from scipy.ndimage import distance_transform_edt

from sheetstack.opendata import BUCKET
from sheetstack.surface import at_places, normals, read_tifxyz, unit
from sheetstack.volume import Volume

UM = 9.6  # voxels of the surface prediction
INK = BUCKET + "PHercParis4/representations/predictions/ink-3d/20260411134726-ink3d-20260926084000-student-v12A-25000-c7766be9-L1.zarr/2"
LARGER = 2  # voxels of the prediction along one of this copy of the map


def writing(ink: Volume, points: np.ndarray, mask: np.ndarray, each: int, reach: int = 6, wide: int = 256) -> np.ndarray:
    """The strongest ink near a surface, `each` pixels along the side of every square of its grid [rows, columns]."""
    near = distance_transform_edt(~mask, return_distances=False, return_indices=True)
    points = np.where(mask[..., None], points, points[tuple(near)])
    normal, there = normals(points, 1.0), np.kron(mask, np.ones((each, each), bool))
    out = np.zeros(there.shape, np.uint8)
    for left in range(0, there.shape[1], wide):  # piece by piece, because the map is large
        rows, columns = np.nonzero(there[:, left : left + wide])
        if len(rows):
            r, c = (rows + 0.5) / each - 0.5, (columns + left + 0.5) / each - 0.5
            layers = ink.smooth_layers((at_places(points, r, c) + 0.5) / LARGER - 0.5, unit(at_places(normal, r, c)) / LARGER, reach)
            out[rows, columns + left] = layers.max(0)
            ink.forget()
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("page", help="a page that sheetstack-join wrote, or another tifxyz folder")
    p.add_argument("out", help="for example writing.jpg")
    p.add_argument("--from", dest="first", type=float, default=0, metavar="CM", help="begin so far from the left end")
    p.add_argument("--to", dest="last", type=float, metavar="CM", help="and end here")
    p.add_argument("--rows", type=int, default=1, help="cut the picture into so many rows")
    p.add_argument("--pixel-um", type=float, default=40, help="size of a pixel (default 40)")
    p.add_argument("--surface-voxel-um", type=float, default=UM, help="voxel size of the grid the page is drawn on (default 9.6; 2.4 for the full scan)")
    a = p.parse_args()
    points, mask, spacing = read_tifxyz(a.page, round(UM / a.surface_voxel_um), whole=True)
    sure = tifffile.imread(os.path.join(a.page, "mask.tif")) > 0 if os.path.exists(os.path.join(a.page, "mask.tif")) else mask
    cut = slice(*(None if cm is None else round(cm * 1e4 / UM / spacing[1]) for cm in (a.first, a.last)))
    points, mask, sure = points[:, cut], mask[:, cut], sure[:, cut]
    each = max(1, round(spacing[0] * UM / a.pixel_um))
    found = writing(Volume(INK), points, mask, each).astype(float)
    whole = lambda m: np.kron(m, np.ones((each, each), bool))
    light = np.where(whole(sure), 255 - np.clip(1.3 * found, 0, 255), 255 - np.clip(0.5 * found, 0, 255))
    light = np.where(whole(mask), light, 176).astype(np.uint8)
    long = -(-light.shape[1] // a.rows)
    light = np.pad(light, ((0, 0), (0, long * a.rows - light.shape[1])), constant_values=176)
    gap = np.full((max(4, light.shape[0] // 40), long), 255, np.uint8)
    rows = [part for k in range(a.rows) for part in (light[:, k * long : (k + 1) * long], gap)][:-1]
    Image.fromarray(np.concatenate(rows)).save(a.out, quality=88)
    print(f"{a.out}: {mask.shape[1] * spacing[1] * UM / 1e4:.1f} x {mask.shape[0] * spacing[0] * UM / 1e4:.1f} cm, a pixel is {spacing[0] * UM / each:.0f} micrometres")


if __name__ == "__main__":
    main()
