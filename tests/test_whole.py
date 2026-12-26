"""From a rough surface to files on disk, on a made-up scroll in which the right answer is known."""
import json
import os
import sys

import numpy as np
import pytest
import tifffile
from made_up import VOXEL_UM, number, rough_surface

from sheetstack import __main__
from sheetstack.join import read
from sheetstack.opendata import Addresses
from sheetstack.pipeline import Maps, run, save
from sheetstack.surface import read_tifxyz, write_tifxyz


def on_one_sheet(points, where):
    """The most common sheet number of a surface, and the share of its points that are on it."""
    n = np.round(number(points[where])).astype(int)
    values, counts = np.unique(n, return_counts=True)
    return values[counts.argmax()], counts.max() / counts.sum()


@pytest.mark.parametrize("names, least", [(("scan", "phase", "density"), 0.985), (("scan",), 0.95), ((), 0.95)])
def test_every_sheet_stays_on_one_turn(scroll, tmp_path, names, least):
    points, mask, spacing = rough_surface()
    assert on_one_sheet(points, mask)[1] < 0.6  # the rough surface does not
    write_tifxyz(str(tmp_path / "rough"), points, mask, (spacing, spacing))
    maps = Maps.open(Addresses(scroll["prediction"], VOXEL_UM, **{k: scroll[k] for k in names}))
    result, report = run(str(tmp_path / "rough"), maps, str(tmp_path / "out"), log=None)
    assert result.stack.numbers == [-2, -1, 0, 1, 2]

    sheets = []
    for number_, name in zip(result.stack.numbers, ("m2", "m1", "0", "p1", "p2")):
        folder = tmp_path / "out" / f"rough_{name}"
        whole = np.stack([tifffile.imread(folder / f"{a}.tif") for a in "zyx"], -1).astype(float)
        there = whole[..., 0] > 0
        edges = np.concatenate([np.linalg.norm(np.diff(whole, axis=k), axis=-1)[there.take(range(1, n), k) & there.take(range(n - 1), k)] for k, n in enumerate(there.shape)])
        # an even grid, as wide as that of the rough surface; two sheets further out in a bend it is a little wider
        assert np.abs(edges / 20 - 1).max() < (0.2 if number_ else 0.06)
        sheet, share = on_one_sheet(whole, there)
        assert share > least
        sheets.append(sheet)
        # mask.tif holds the certain parts, and read_tifxyz keeps to it
        sure, certain, steps = read_tifxyz(str(folder))
        assert steps == (20, 20) and 0.3 < certain.mean() < 1
        assert on_one_sheet(sure, certain) == (sheet, pytest.approx(1, abs=0.01))
        assert np.median(np.abs(number(sure[certain]) - sheet)) < 0.12  # and close to its middle
    assert sheets == list(range(sheets[0], sheets[0] + 5)) or sheets == list(range(sheets[0], sheets[0] - 5, -1))

    with open(os.path.join(tmp_path, "out", "rough.json")) as f:
        assert json.load(f) == json.loads(json.dumps(report))
    # the same sheet with a point every 8 voxels goes through the same places
    save(result, str(tmp_path / "finer"), "rough", (8, 8))
    coarse, fine = (np.stack([tifffile.imread(tmp_path / k / "rough_0" / f"{a}.tif") for a in "zyx"], -1)[::n, ::n] for k, n in (("out", 2), ("finer", 5)))
    both = (coarse > 0).all(-1) & (fine > 0).all(-1)
    assert fine.shape == coarse.shape and both.mean() > 0.8 and np.abs(fine - coarse)[both].max() < 0.05

    area = report["sheets"]["+0"]
    assert 0 < area["certain_cm2"] <= area["area_cm2"] < 0.1


def test_a_stack_goes_to_where_most_of_the_rough_surface_is(scroll, tmp_path):
    """One part of this surface lies ten sheets away from the other. Half way between them there is hardly anything of it."""
    points, mask, spacing = rough_surface()
    points[..., 1] = 205 - 110 * np.clip((points[..., 2] - 140) / 180, 0, 1)
    write_tifxyz(str(tmp_path / "rough"), points, mask, (spacing, spacing))
    maps, said = Maps.open(Addresses(scroll["prediction"], VOXEL_UM, **{k: scroll[k] for k in ("scan", "phase", "density")})), []
    run(str(tmp_path / "rough"), maps, str(tmp_path / "out"), log=said.append)
    assert sum("moved as a whole" in s for s in said) == 1
    numbers = []
    for sheet in read(str(tmp_path / "out")):
        number_, share = on_one_sheet(sheet.points, sheet.mask)
        assert share > 0.99
        numbers.append(number_)
    assert np.isin(np.round(number(points[mask])), numbers).mean() > 0.35  # half way there would be 0.2


def test_a_surface_drawn_on_a_finer_grid(scroll, tmp_path):
    """Scans of 2.4 micrometres: four voxels of the grid the surface is drawn on lie along one of the prediction."""
    points, mask, spacing = rough_surface()
    write_tifxyz(str(tmp_path / "in" / "usual"), points, mask, (spacing, spacing))
    write_tifxyz(str(tmp_path / "in" / "finer"), 4 * points + 1.5, mask, (4 * spacing, 4 * spacing))
    maps, folder = Maps.open(Addresses(scroll["prediction"], VOXEL_UM, **{k: scroll[k] for k in ("scan", "phase", "density")})), str(tmp_path / "out")
    _, usual = run(str(tmp_path / "in" / "usual"), maps, folder, log=None)
    maps.finer = 4
    _, finer = run(str(tmp_path / "in" / "finer"), maps, folder, log=None)
    for k, v in usual["sheets"].items():
        assert finer["sheets"][k] == pytest.approx(v, rel=0.03)
    a, b = (np.stack([tifffile.imread(tmp_path / "out" / f"{k}_0" / f"{c}.tif") for c in "zyx"], -1) for k in ("usual", "finer"))
    there = (a > 0).all(-1)
    assert ((b > 0).all(-1) == there).mean() > 0.99 and np.quantile(np.abs(b - (4 * a + 1.5))[there], 0.99) < 0.5
    # and whoever reads them again finds them at the same places
    a, b = (read(folder, [k])[2] for k in ("usual", "finer"))
    assert a.spacing == b.spacing == (spacing, spacing) and np.quantile(np.abs(a.points - b.points)[a.mask & b.mask], 0.99) < 0.15


@pytest.mark.parametrize("change, words", [(lambda p, m: (p[:3, :3], m[:3, :3]), "too small"), (lambda p, m: (p + 5000, m), "hardly any papyrus"), (lambda p, m: (p, m & False), "no point")])
def test_a_surface_that_cannot_work_is_said_so(scroll, tmp_path, change, words):
    points, mask, spacing = rough_surface()
    write_tifxyz(str(tmp_path / "rough"), *change(points, mask), (spacing, spacing))
    with pytest.raises(ValueError, match=words):
        run(str(tmp_path / "rough"), Maps.open(Addresses(scroll["prediction"], VOXEL_UM)), str(tmp_path / "out"), log=None)


def test_with_new_what_is_there_already_is_left_out(scroll, tmp_path, monkeypatch, capsys):
    (tmp_path / "done.json").write_text("{}")
    monkeypatch.setattr(sys, "argv", ["", "rough/done", "rough/missing", str(tmp_path), "--prediction", scroll["prediction"], "--voxel-um", str(VOXEL_UM), "--new"])
    with pytest.raises(SystemExit) as end:
        __main__.main()
    said = capsys.readouterr().err
    assert end.value.code == 1 and "rough/missing" in said and "rough/done" not in said
