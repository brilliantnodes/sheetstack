"""Numbering the windings of a made-up scroll that is squashed, leans and gets narrower, and rough surfaces along them."""
import json
import sys

import numpy as np
import pytest
from made_up import places, write_zarr

from sheetstack import counting, start, windings
from sheetstack.surface import read_tifxyz

COARSER = 8  # voxels along one voxel of the maps
VOXEL_UM = 40.0


def middle(z):
    return np.stack([z, 400 + 0.1 * z, 420 - 0.05 * z], -1)


def number(p):
    """Turns between the middle and places z, y, x: nearly twice as wide as it is high, with a dent on one side, and a third
    narrower at the top than at the bottom."""
    _, y, x = np.moveaxis(p - middle(p[..., 0]), -1, 0)
    return 0.08 * (1 + p[..., 0] / 640) * np.hypot(1.7 * y, x) * (1 + 0.15 * np.cos(3 * np.arctan2(1.7 * y, x)))


@pytest.fixture(scope="module")
def maps(tmp_path_factory):
    """Density and direction maps. A direction points upwards, whether that is out of the scroll or into it."""
    folder, p = tmp_path_factory.mktemp("maps"), places((40, 100, 100), COARSER)
    n = number(p)
    slope = np.stack([number(p + 0.5 * d) - number(p - 0.5 * d) for d in np.eye(3)])
    size = np.linalg.norm(slope, axis=0)
    _, y, x = slope / size * np.where(slope[0] < 0, -1, 1)
    counted = counting.LOOSE * size / (1 - (counting.PRESSED_UM / VOXEL_UM * size) ** 4) ** 0.25  # what the density map counts there
    byte = lambda a: np.where(n < 26, np.clip(np.round(a), 0, 255), 0).astype(np.uint8)
    return [write_zarr(str(folder / k), byte(a), 32) for k, a in (("density", 1000 * counted), ("nx", 128 + 127 * x), ("ny", 128 + 127 * y))]


@pytest.fixture(autouse=True)
def exact(monkeypatch):
    monkeypatch.setattr(windings, "TAKEN", 1)  # the directions of these maps are exact


def test_middle_lines_are_read_from_any_grid():
    line = middle(np.arange(-900.0, 1300, 30))
    points = [dict(zip("zyx", np.round(4 * m + 1.5))) for m in line[::-1]]  # drawn on the full scan, from high to low
    assert np.abs(start.middle_line(json.dumps({"control_points": points}), 4) - line).max() < 0.2


def test_the_middle_is_found_and_the_windings_are_counted(maps):
    density, *across = (windings.Volume(m) for m in maps)
    found = windings.number_windings(*windings.read_slopes(density, across, COARSER, VOXEL_UM))
    p = found.voxels(np.stack(np.indices(found.numbers.shape), -1))
    n = number(p)
    ring = (n > 3) & (n < 24)
    assert found.cell == COARSER and np.median(found.fit) > 0.98
    off = (found.numbers - n)[ring]
    assert np.abs(np.median(off)) < 1.5 and np.abs(off - np.median(off)).max() < 0.5  # it begins a little off, but counts right


@pytest.mark.parametrize("known", [False, True])
def test_surfaces_go_around_along_one_winding(maps, tmp_path, monkeypatch, known):
    more = []
    if known:
        line = middle(np.arange(-900.0, 1300, 30))
        (tmp_path / "line.json").write_text(json.dumps({"control_points": [dict(zip("zyx", m)) for m in line.tolist()]}))
        more = ["--middle", str(tmp_path / "line.json")]
    out = tmp_path / "out"
    monkeypatch.setattr(sys, "argv", ["", str(out), "--density", maps[0], "--across", *maps[1:], "--coarser", str(COARSER), "--voxel-um", str(VOXEL_UM), "--height", "40", "--tall", "200", "--turn", "10", "20", "40", *more])
    start.main()
    assert sorted(f.name for f in out.iterdir()) == ["z00040_t010", "z00040_t020"]  # there is no turn 40
    for turn in (10, 20):
        points, mask, spacing = read_tifxyz(str(out / f"z00040_t{turn:03d}"))
        assert mask.all() and spacing == (20, 20) and points[0, 0, 0] == 40 and points[-1, 0, 0] == 240
        n = number(points)
        assert np.abs(np.median(n) - turn) < 1.5 and np.abs(n - np.median(n)).max() < 1
        long = np.linalg.norm(np.diff(points, axis=1), axis=-1)
        assert np.abs(long / 20 - 1).max() < 0.4 and np.abs(np.linalg.norm(np.diff(points, axis=0), axis=-1) / 20 - 1).max() < 0.1
        assert np.allclose(points[:, -10:], points[:, :10], atol=0.01)  # the last 200 voxels lie on the first ones
