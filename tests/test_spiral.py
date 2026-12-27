"""What is written for the spiral fit, on a made-up scroll in which the right answer is known."""
import json
import sys
from dataclasses import replace

import numpy as np
import pytest
from made_up import VOXEL_UM, number, rough_surface
from scipy.ndimage import binary_erosion, label
from test_turns import Spiral, forth_and_back, stacks

from sheetstack import spiral
from sheetstack.opendata import Addresses
from sheetstack.pipeline import Maps, run
from sheetstack.surface import normals, read_tifxyz, write_tifxyz
from sheetstack.turns import Sheet, count_turns


def around(radius, degrees, sure=None):
    """A sheet that goes round an axis, with the same grid whatever its radius."""
    a, z = np.meshgrid(np.radians(np.linspace(0, degrees, 90)), np.arange(30) * 20.0)
    points = np.stack([500 + z, 3000 + radius * np.sin(a), 3000 + radius * np.cos(a)], -1)
    mask = np.ones(a.shape, bool)
    return Sheet("a", 0, points, mask, normals(points), np.ones(a.shape, int) if sure is None else sure.astype(int), np.full(a.shape, 0.97), (20.0, 20.0))


def test_the_outer_side_of_a_stack():
    assert np.degrees(spiral.turning([around(r, 330) for r in (300, 311, 323)])) == pytest.approx(330, rel=0.15)
    assert np.degrees(spiral.turning([around(r, 200) for r in (323, 311, 300)])) == pytest.approx(-200, rel=0.15)
    assert abs(spiral.turning([around(r, 60) for r in (300, 311)])) < spiral.ROUND


@pytest.mark.parametrize("side", (1, -1))
def test_the_outer_side_in_a_crushed_scroll(side):
    """Pressed flat, dented, and with an outer sheet that is shorter than the inner one."""
    a, z = np.meshgrid(np.radians(np.linspace(0, 350, 200)), np.arange(30) * 20.0)
    sheets = []
    for k in (-1, 0, 1):
        wide, high = 900 + side * k * 11, 110 + side * k * 11
        waves = (1 - side * k) * 6 * np.sin(23 * a)  # the inner sheet is wrinkled
        points = np.stack([500 + z, 3000 + (high - 70 * np.exp(-((a - 1.6) ** 2) / 0.1)) * np.sin(a) + waves, 3000 + wide * np.cos(a)], -1)
        ones = np.ones(a.shape, int)
        sheets.append(Sheet("a", k, points, ones > 0, normals(points), ones, ones * 0.97, (20.0, 20.0)))
    long = [np.linalg.norm(np.diff(s.points[0], axis=0), axis=1).sum() for s in sheets]
    assert np.sign(long[2] - long[0]) == -side
    assert side * np.degrees(spiral.turning(sheets)) > 200


def test_the_fit_can_use_all_of_every_patch():
    parts = np.zeros((30, 90), int)
    parts[3:27, 5:40], parts[14:16, 40:46], parts[10:20, 46:80], parts[2, 60:70], parts[25:29, 60:62] = 1, 1, 1, 2, 3
    found = spiral.pieces(around(300, 330, parts))  # two blocks with a narrow bridge, and two scraps with nothing inside
    whole = np.zeros((len(found), *parts.shape), bool)
    for patch, (window, piece) in zip(whole, found):
        patch[window] = piece
    assert [p.sum() for p in whole] == [24 * 35 - 4 + 2, 10 * 34 - 4 + 2]  # without its corners, and with the end of the bridge
    assert (parts[whole.any(0)] == 1).all()
    for patch in whole:  # what the fit does
        core = binary_erosion(patch)
        cells = core[:-1, :-1] & core[1:, :-1] & core[:-1, 1:] & core[1:, 1:]
        assert label(cells, np.ones((3, 3)))[1] == 1 and core.sum() >= 0.75 * patch.sum()


def test_a_note_ends_at_a_sheet_that_is_not_certain():
    left = np.arange(90) < 45
    sheets = [around(300 + 11 * k, 330, np.broadcast_to(sure, (30, 90))) for k, sure in enumerate((left | True, left | True, left, left | True, left))]
    for k, s in enumerate(sheets):
        s.number = k - 2
    found = spiral.notes(sheets, (15, 45))
    assert [[n for n, _ in note] for note in found] == [[-2, -1, 0, 1, 2], [-2, -1]] * 2
    for note in found:
        assert np.allclose([np.hypot(*(p[1:] - 3000)) for _, p in note], [300 + 11 * (n + 2) for n, _ in note])


@pytest.mark.parametrize("way", (1, -1))
def test_sheets_that_go_round_tell_which_way_the_scroll_winds(way):
    scroll = Spiral(way)
    told = lambda *rows: count_turns(stacks(scroll, *rows))[2]
    count = told(("a", 0, 0.5, slice(None)))
    assert count.outward == way and count.lead >= spiral.CLEAR
    assert told(("a", 0, 0.5, slice(10, 40))).lead == 0  # certain on one side only


def test_a_stack_that_does_not_tell_its_outside_lies_like_the_others(tmp_path, monkeypatch, capsys):
    stacks = {}
    for name, degrees in (("a", 330), ("b", 300), ("c", 250), ("d", 40)):
        stacks[name] = [replace(around(300 + 11 * k, degrees), surface=name, number=k - 1) for k in range(3)]
        (tmp_path / f"{name}.json").write_text(json.dumps({"voxel_um": VOXEL_UM}))

    def notes_of(names):
        monkeypatch.setattr(spiral, "read", lambda *_: [s for name in names for s in stacks[name]])
        monkeypatch.setattr(sys, "argv", ["", str(tmp_path), str(tmp_path / names), "--patches-only"])
        spiral.main()
        found = json.loads((tmp_path / names / "relative_windings.json").read_text())["collections"].values()
        for c in found:
            assert (np.diff([p["wind_a"] for p in c["points"].values()]) == 1).all()  # the sheets with the higher numbers lie further out
        return {c["name"][0] for c in found}

    assert notes_of("abcd") == {"a", "b", "c", "d"} and "without --outside" not in capsys.readouterr().out
    assert notes_of("abd") == {"a", "b"} and "d: goes round the scroll by" in capsys.readouterr().out  # two others are too few


def test_the_notes_of_a_surface_that_turns_back(tmp_path, monkeypatch):
    """On its way back its sheets are numbered the other way round, but the notes rise towards the outside everywhere."""
    for name in "ab":
        (tmp_path / f"{name}.json").write_text(json.dumps({"voxel_um": VOXEL_UM}))
    monkeypatch.setattr(spiral, "read", lambda *_: forth_and_back(Spiral()))
    monkeypatch.setattr(sys, "argv", ["", str(tmp_path), str(tmp_path / "out"), "--patches-only"])
    spiral.main()
    found = json.loads((tmp_path / "out" / "relative_windings.json").read_text())["collections"].values()
    assert len({c["name"] for c in found}) == len(found) and {c["name"][0] for c in found} == {"a", "b"}
    for c in found:
        wind, x, y = np.array([(p["wind_a"], *p["p"][:2]) for p in c["points"].values()]).T
        assert (np.diff(np.hypot(x - 500, y - 500)[np.argsort(wind)]) > 5).all()
    assert len(list((tmp_path / "out" / "patches").iterdir())) == 3 * 2 + 5


def test_patches_and_notes_of_a_stack(scroll, tmp_path, monkeypatch, capsys):
    points, mask, spacing = rough_surface()
    write_tifxyz(str(tmp_path / "rough"), points, mask, (spacing, spacing))
    maps = Maps.open(Addresses(scroll["prediction"], VOXEL_UM, **{k: scroll[k] for k in ("scan", "phase", "density")}))
    run(str(tmp_path / "rough"), maps, str(tmp_path / "sheets"), log=None)

    call = ["sheetstack-spiral", str(tmp_path / "sheets"), str(tmp_path / "out"), "--least", "0.003", "--every", "1"]
    monkeypatch.setattr(sys, "argv", call)
    spiral.main()  # these sheets do not go round anything
    assert "no notes without --outside" in capsys.readouterr().out
    monkeypatch.setattr(sys, "argv", [*call, "--outside", "m"])
    spiral.main()
    said = capsys.readouterr().out
    assert "is not clear" in said and "need the public maps" in said and not (tmp_path / "out" / "inputs.json").exists()

    patches = [read_tifxyz(str(f)) for f in sorted((tmp_path / "out" / "patches").iterdir())]
    on = [np.round(number(p[m])).astype(int) for p, m, _ in patches]
    assert len(patches) >= 5 and all((n == np.median(n)).mean() > 0.99 for n in on) and len({int(np.median(n)) for n in on}) == 5

    document = json.loads((tmp_path / "out" / "relative_windings.json").read_text())
    assert document["vc_pointcollections_json_version"] == "1" and len(document["collections"]) >= 4
    names, seen, ways = set(), set(), set()
    for c in document["collections"].values():
        assert c["metadata"] == {"winding_is_absolute": False} and len(c["points"]) >= 2
        names.add(c["name"])
        seen |= set(c["points"])
        at, wind = number(np.array([p["p"][::-1] for p in c["points"].values()])), np.array([p["wind_a"] for p in c["points"].values()])
        assert (np.diff(wind) == -1).all()  # m is outside, so the numbers fall from m2 to p2
        assert np.abs(np.abs(np.diff(at)) - 1).max() < 0.3
        ways.add(np.sign(np.diff(at)).mean())
    assert len(ways) == 1 and len(names) == len(document["collections"]) and len(seen) == sum(len(c["points"]) for c in document["collections"].values())
