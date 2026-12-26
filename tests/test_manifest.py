"""What the spiral fit is told about a scroll as a whole, on the made-up scroll of test_start.py."""
import json
import os
import re
import subprocess
from dataclasses import replace

import numpy as np
import pytest
from made_up import places, write_zarr
from test_start import COARSER, VOXEL_UM, exact, maps, middle, number  # noqa: F401

from sheetstack import manifest, opendata, start
from sheetstack.start import coarse_copy, number_scroll, scanned, within_scan
from sheetstack.surface import read_tifxyz
from sheetstack.volume import Volume
from sheetstack.windings import Windings

SCAN = "20250101000000"
NOWHERE = np.zeros((0, 4))  # sheets that tell nothing about the count of turns


def gone(p, angle, half):
    """The places that lie in this direction from the middle, seen across the scroll."""
    y, x = np.moveaxis((p - middle(p[..., 0]))[..., 1:], -1, 0)
    return np.cos(np.arctan2(y, x) - angle) > np.cos(half)


@pytest.fixture
def bucket(maps, tmp_path, monkeypatch):  # noqa: F811
    """The maps as they lie in the public data, and a scan that is 0 around the scroll, where the maps still go on. On one side
    of the scroll two windings are gone, on another one eight."""
    volume = f"PHerc0001/volumes/{SCAN}-{VOXEL_UM:.3f}um-1.0m-100keV-masked.zarr"
    lasagna = f"PHerc0001/representations/predictions/lasagna/{SCAN}-lasagna-1"
    here = places((40, 100, 100), COARSER)
    scan = np.where(number(here) < np.select([gone(here, 1.0, 1.2), gone(here, -2.0, 0.6)], [18.8, 13], 20.7), 90, 0).astype(np.uint8)
    write_zarr(str(tmp_path / volume / "3"), scan, 32)
    write_zarr(str(tmp_path / volume / "4"), scan[::2, ::2, ::2], 32)  # its voxels are larger than the cells
    for name, folder in zip(("grad_mag", "nx", "ny"), maps):
        os.makedirs(tmp_path / lasagna / f"las_{name}.ome.zarr")
        os.symlink(folder, tmp_path / lasagna / f"las_{name}.ome.zarr" / "3")
    (tmp_path / lasagna / "PHerc0001.lasagna.json").write_text(json.dumps({"groups": {"nx": {"zarr": "las_nx.ome.zarr/3"}}}))
    monkeypatch.setattr(opendata, "read", lambda address: open(address).read())
    monkeypatch.setattr(opendata, "inside", lambda folder: sorted(os.listdir(tmp_path / folder)) if (tmp_path / folder).is_dir() else [])
    for module in (opendata, manifest, start):
        monkeypatch.setattr(module, "BUCKET", f"{tmp_path}/")
        monkeypatch.setattr(module, "inside", opendata.inside)
    monkeypatch.setattr(manifest, "read", opendata.read)
    return opendata.Addresses("", VOXEL_UM, f"{tmp_path}/{volume}/2", density=f"{tmp_path}/{lasagna}/las_grad_mag.ome.zarr/3", finer=4)  # as if the surfaces had been drawn on a finer grid than the scan's


@pytest.mark.parametrize("flags, seen, sense", [((True, False), "CW", "ACW"), ((None, False), "CW", "CW"), ((None, None), None, None)])
def test_all_a_fit_is_told_about_a_scroll(bucket, tmp_path, monkeypatch, capsys, flags, seen, sense):
    known = {"pixel_size_um": VOXEL_UM, "shape": [320, 800, 800], "z_direction_is_top_to_bottom": flags[0], "left_handed_coordinates": flags[1]}
    monkeypatch.setattr(manifest, "facts", lambda scroll, scan: known if (scroll, scan) == ("PHerc0001", SCAN) else None)
    out = tmp_path / "out"
    whole = manifest.write(str(out), bucket, seen, NOWHERE)
    said = capsys.readouterr().out
    assert ("see who is right" in said) == (sense == "ACW") and ("fit.sh begins a fit" in said) == (sense is not None)

    line = np.array([[q[k] for k in "zyx"] for q in json.loads((out / "umbilicus.json").read_text())["control_points"]])
    assert len(line) >= 3 and np.linalg.norm(line - middle(line[:, 0]), axis=1).max() < 2 * COARSER
    points, mask, spacing = whole.shell, whole.there, read_tifxyz(str(out / "outer_shell"))[2]
    n = number(points[mask])
    assert whole.count in (19, 20) and spacing == (20, 20) and np.abs(n - np.median(n)).max() < 2 and np.abs(np.median(n) - whole.count) < 1
    carried = mask & gone(points, 1.0, 1.0)
    assert carried.sum() > 0.9 * gone(points, 1.0, 1.0).sum() and np.median(number(points[carried])) > 19.3
    assert mask.mean() > 0.8 and not mask[gone(points, -2.0, 0.4)].any()
    far = np.linalg.norm((points - middle(points[..., 0]))[mask][:, 1:], axis=1)
    assert whole.pitch == pytest.approx(np.median(far) / whole.count, rel=0.05) and far.max() - 3 * COARSER < whole.reach < 1.2 * far.max()

    inputs = json.loads((out / "inputs.json").read_text())
    assert inputs["volume_uuid"] == SCAN and inputs["scroll"].get("spiral_outward_sense") == sense
    assert inputs["scroll"]["num_windings"] == whole.count and None not in inputs["scroll"].values()
    assert json.loads((out / inputs["lasagna"]["manifest"]).read_text())["groups"]
    script = (out / "fit.sh").read_text()
    assert '"model_flow_bounds_radius": ' in script and "las_$map.ome.zarr/3" in script and "--scale-factor 1 " in script
    assert float(re.search(r'"dense_grad_mag_factor": ([\d.]+)', script)[1]) == pytest.approx(0.25 / 1.08, rel=0.02)  # what this map counts for a winding
    assert subprocess.run(["sh", "-n", str(out / "fit.sh")]).returncode == 0


def test_the_windings_are_counted_on_the_sheets(bucket, tmp_path, monkeypatch):
    """They say that there are three turns for every two windings that the maps show."""
    known = {"pixel_size_um": VOXEL_UM, "shape": [320, 800, 800]}
    monkeypatch.setattr(manifest, "facts", lambda scroll, scan: known)
    p = places((40, 100, 100), COARSER).reshape(-1, 3)
    p = p[(number(p) > 1) & (number(p) < 26)]
    whole, more = (manifest.write(str(tmp_path / name), bucket, "CW", strip) for name, strip in (("maps", NOWHERE), ("sheets", np.c_[p, 1.5 * number(p)])))
    assert more.count == pytest.approx(1.5 * 20, abs=1) and more.pitch * more.count == pytest.approx(whole.pitch * whole.count, rel=0.1)
    factor = [float(re.search(r'"dense_grad_mag_factor": ([\d.]+)', (tmp_path / name / "fit.sh").read_text())[1]) for name in ("maps", "sheets")]
    assert factor[1] == pytest.approx(1.5 * factor[0], rel=0.1)


def test_the_maps_go_on_around_the_scroll_but_its_windings_do_not(bucket):
    maps = replace(bucket, finer=1)
    windings = number_scroll("PHerc0001", maps)
    n = number(windings.voxels(np.argwhere(windings.papyrus)))
    whole, part = within_scan(windings, maps).papyrus, within_scan(windings, maps, (100, 180)).papyrus
    assert n.max() > 23 and n[whole[windings.papyrus]].max() < 22 and whole[windings.papyrus][n < 12].all()
    planes = slice(*np.ceil(windings.cells(np.array([100, 181]))).astype(int))
    assert (part[planes] == whole[planes]).all() and part[planes].any()


@pytest.mark.parametrize("cell, level", ((32, 5), (48, 4), (96, 5), (128, 5), (8, 3)))
def test_whole_voxels_of_the_scan_make_up_a_cell(cell, level):
    assert coarse_copy([0, 1, 2, 3, 4, 5], cell) == level


@pytest.mark.parametrize("each", (2, 3))
def test_the_cells_of_the_scroll(tmp_path, each):
    """A cell may lie in two blocks of the scan, or in eight."""
    at = places((48, 72, 72))
    scan = np.where(np.hypot(*np.moveaxis(at[..., 1:] - 35, -1, 0)) < 20 + 0.2 * at[..., 0], 90, 0).astype(np.uint8)
    cells = scan.reshape([k for n in scan.shape for k in (n // each, each)])
    windings = Windings(np.zeros(cells.shape[::2]), np.ones(cells.shape[::2], bool), np.ones(len(cells)), 4.0 * each)
    assert (scanned(Volume(write_zarr(str(tmp_path / "scan"), scan, 32)), 4.0, windings) == ((cells > 0).mean((1, 3, 5)) > 0.5)).all()


def test_own_maps_are_left_alone(tmp_path, capsys):
    assert manifest.write(str(tmp_path), opendata.Addresses("prediction", 9.6, density="density"), "CW", NOWHERE) is None
    assert "need the public maps" in capsys.readouterr().out and not list(tmp_path.iterdir())
