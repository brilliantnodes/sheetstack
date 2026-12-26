"""The film of a scroll that is unrolled, on a made-up strip that is wound round a bent axis."""
import json
import math
import os
import subprocess
import sys

import numpy as np
import pytest
import tifffile
from PIL import Image
from scipy.ndimage import binary_fill_holes, label

COMPARE = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "compare")
sys.path.insert(0, COMPARE)
import film  # noqa: E402

VOXEL, EVERY = 9.362e-4, 20  # cm, and voxels from point to point
HEIGHT, OUTER, INNER = 2.0, 5.9, 1.1  # cm, and the turns at both ends


def radius(turn):
    return 0.45 + 0.09 * turn


def write_page(folder: str, way: int):
    """One page, its outer end on the left, with a dark square near its upper left corner. `way`: +1 winds outwards against the clock."""
    step = VOXEL * EVERY
    turns = np.linspace(OUTER, INNER, 200_000)
    along = np.cumsum(2 * math.pi * radius(turns)) * (OUTER - INNER) / len(turns)
    turn = np.interp(np.arange(0, along[-1], step), along, turns)
    z, turn = np.meshgrid(5 - way * (np.arange(0, HEIGHT, step) - HEIGHT / 2), turn, indexing="ij")
    x = 3 + 0.2 * np.sin(z) + radius(turn) * np.cos(way * 2 * math.pi * turn)
    y = 4 + 0.3 * z + radius(turn) * np.sin(way * 2 * math.pi * turn)
    os.makedirs(folder)
    for name, a in dict(x=x / VOXEL, y=y / VOXEL, z=z / VOXEL, winding=turn).items():
        tifffile.imwrite(os.path.join(folder, name + ".tif"), a.astype(np.float32))
    tifffile.imwrite(os.path.join(folder, "mask.tif"), np.full(z.shape, 255, np.uint8))
    Image.fromarray(np.full(z.shape, 160, np.uint8)).save(os.path.join(folder, "flat.jpg"))
    with open(os.path.join(folder, "meta.json"), "w") as f:
        json.dump(dict(strip=1, scale=[1 / EVERY] * 2, area_cm2=z.size * step**2, area_vx2=z.size * EVERY**2), f)
    ink = np.zeros(z.shape, np.uint8)
    ink[round(0.3 / step) : round(0.9 / step), round(0.6 / step) : round(1.2 / step)] = 255
    os.makedirs(folder + "_ink")
    Image.fromarray(ink).save(os.path.join(folder + "_ink", os.path.basename(folder) + ".png"))


@pytest.mark.parametrize("way", [1, -1])
def test_the_roll_is_the_strip_wound_up(tmp_path, way):
    write_page(str(tmp_path / "pages" / "page001"), way)
    os.rename(tmp_path / "pages" / "page001_ink", tmp_path / "ink")
    strip = film.Strip(str(tmp_path / "pages"), str(tmp_path / "ink"))
    assert strip.there.all() and abs(strip.there.shape[1] * film.CELL - 2 * math.pi * radius(3.5) * (OUTER - INNER)) < 0.1
    # the bend of the axis is taken out, and every place is as far from the middle as its turn says
    assert np.abs(np.hypot(*np.moveaxis(strip.points[..., :2], -1, 0)) - radius(strip.turn)).max() < 0.02
    assert abs(np.ptp(strip.points[..., 2]) - HEIGHT) < 0.02

    # unrolled up to here, the roll stands on the table, touches it at this place, and the strip goes on from there without a leap
    begin = 9.0
    turn, far, touch, on, inwards = strip.contact(begin / film.CELL)
    first = int(begin / film.CELL)
    film.place(strip.points, first, 10**6, begin, touch, on, inwards, 0.24 * 2 * math.pi * far, strip.high, strip.room)
    roll = strip.room[:, first:]
    assert np.abs(roll[:, 0] - np.stack([np.full(len(roll), begin), strip.high, 0 * strip.high], -1)).max() < 0.03
    assert roll[..., 2].min() > -0.03 and abs(roll[..., 2].max() - 2 * far) < 0.12
    assert np.linalg.norm(np.diff(roll, axis=1), axis=-1).max() < 2.5 * film.CELL

    # seen from above, what is written near the upper left corner stands there, and is not mirrored
    papyrus = film.view(strip, film.ruler(strip.end), 6.0, 2.0, film.HIGH, 8.0, 0.0, (320, 180))[..., 0] > 120
    parts, _ = label(papyrus)
    papyrus = parts == np.bincount(parts[papyrus]).argmax()
    ink = binary_fill_holes(papyrus) & ~papyrus
    rows, columns = np.nonzero(ink)
    left, right = np.flatnonzero(papyrus.any(0))[[0, -1]]
    assert 300 < len(rows) < 600 and 0.12 < (columns.mean() - left) / (right - left) < 0.3
    assert rows.mean() < np.nonzero(papyrus[:, columns.min() : columns.max()])[0].mean() - 5


def test_the_command_writes_a_moving_picture(tmp_path):
    write_page(str(tmp_path / "pages" / "page001"), 1)
    os.rename(tmp_path / "pages" / "page001_ink", tmp_path / "ink")
    out = tmp_path / "unrolling.webp"
    command = [sys.executable, os.path.join(COMPARE, "film.py"), str(tmp_path / "pages"), str(out), "--ink", str(tmp_path / "ink")]
    done = subprocess.run([*command, "--size", "160", "90", "--fps", "2", "--scenes", "0", "--jobs", "2"], capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    with Image.open(out) as shots:
        assert shots.size == (160, 90) and shots.n_frames == 12  # two scenes of seven pictures, of which each hands one over
