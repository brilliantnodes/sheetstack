"""Numbering the windings of a made-up scroll that is squashed, leans and gets narrower, and rough surfaces along them."""
import json
import sys
from dataclasses import replace

import numpy as np
import pytest
from made_up import places, write_zarr
from test_turns import CLOSE, Spiral, stacks

from sheetstack import counting, start, windings
from sheetstack.surface import read_tifxyz
from sheetstack.turns import WAYS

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


def test_a_long_turn_is_drawn_in_parts(maps, tmp_path, monkeypatch):
    call = ["", str(tmp_path), "--density", maps[0], "--across", *maps[1:], "--coarser", str(COARSER), "--voxel-um", str(VOXEL_UM), "--height", "40", "--tall", "200", "--turn", "20"]
    for more in ([], ["--longest", "0.7"]):
        monkeypatch.setattr(sys, "argv", [*call, *more])
        start.main()
    whole, *parts = (read_tifxyz(str(f))[0] for f in sorted(tmp_path.iterdir()))
    assert len(parts) == len(list(tmp_path.glob("z00040_t020[a-z]"))) > 1 and max(p.shape[1] - 11 for p in parts) * 20 * VOXEL_UM <= 7000
    assert np.allclose(np.concatenate([p[:, :-10] for p in parts] + [parts[-1][:, -10:]], 1), whole)


def test_sheets_correct_the_numbers(maps):
    """The maps miss one winding of eleven, and count fewer and fewer towards the top. The sheets know better, but they are
    certain in one place of three only, and in none of the innermost ones."""
    density, *across = (windings.Volume(m) for m in maps)
    found = windings.number_windings(*windings.read_slopes(density, across, COARSER, VOXEL_UM))
    wrong = replace(found, numbers=found.numbers / 1.1 - 0.1 * np.arange(len(found.numbers))[:, None, None])
    cells = np.argwhere(found.papyrus)
    true = number(found.voxels(cells))
    sure = (true > 6) & ((cells // 4).sum(1) % 3 == 0)
    better = windings.corrected(wrong, np.c_[found.voxels(cells[sure]), true[sure] - true[sure].min()])
    off, ring = better.numbers[tuple(cells.T)] - true, (true > 4) & (true < 24)
    assert np.percentile(np.abs(off - np.median(off))[ring], 95) < 0.5
    assert np.median(off) == pytest.approx(-0.1 * len(found.numbers) / 2 - 1.5, abs=1)  # how many turns are further in, only the maps say
    assert windings.steepness(better) == pytest.approx(1.1 * windings.steepness(wrong), rel=0.03)
    assert windings.corrected(wrong, np.zeros((0, 4))) is wrong


def test_a_second_round_keeps_to_the_turns_of_the_sheets(maps, tmp_path, monkeypatch):
    """They say that there are two turns for every winding that the maps show."""
    p = places((40, 100, 100), COARSER).reshape(-1, 3)
    p, asked = p[(number(p) > 1) & (number(p) < 25)], []
    monkeypatch.setattr(start, "strip_of", lambda *a: asked.append(a) or np.c_[p, 2 * number(p)])
    monkeypatch.setattr(sys, "argv", ["", str(tmp_path), "--density", maps[0], "--across", *maps[1:], "--coarser", str(COARSER), "--voxel-um", str(VOXEL_UM), "--height", "40", "--tall", "200", "--turn", "24", "--found", "sheets", "--outwards", "CW"])
    start.main()
    assert asked == [("sheets", "CW")] and [f.name for f in tmp_path.iterdir()] == ["z00040_u024"]
    n = number(read_tifxyz(str(tmp_path / "z00040_u024"))[0])
    assert np.median(n) == pytest.approx(12, abs=1) and np.abs(n - np.median(n)).max() < 1


@pytest.mark.parametrize("way", WAYS)
def test_what_the_sheets_say_about_the_turns(monkeypatch, way):
    winds, certain = Spiral(WAYS[way]), {"round": slice(None), "side": slice(10, 40)}
    monkeypatch.setattr(start, "read", lambda folder: stacks(winds, ("a", 0, 2.5, certain[folder])) if folder in certain else [])
    for folder, known in (("round", None), ("round", way), ("side", way)):
        strip = start.strip_of(folder, known)
        assert len(strip) > 20 and np.ptp(strip[:, 3] - winds.turn(strip[:, :3])) < 2 * CLOSE
    with pytest.raises(ValueError, match="--outwards"):  # certain on one side of the scroll only
        start.strip_of("side", None)
    with pytest.raises(ValueError, match="no sheets"):
        start.strip_of("nothing", None)
