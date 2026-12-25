"""Finding the maps of a scroll in the public bucket of the Vesuvius Challenge.

    s3://vesuvius-challenge-open-data/PHerc0800/
        volumes/{scan}-8.640um-1.2m-116keV-masked.zarr                                              the scan
        representations/predictions/surfaces/{scan}-surface-{model}-surface-m7-L0-th0.2.zarr        where sheets are, yes or no
        representations/predictions/lasagna/{scan}-lasagna-{model}/{scroll}_cos.ome.zarr            phase of the winding
                                                                  /{scroll}_grad_mag.ome.zarr       windings per voxel

Scans with voxels of 2.4 micrometres were looked at four times coarser: their predictions are called L2 instead of L0, and
the finest of the levels inside has voxels of 9.6 micrometres.
"""
from __future__ import annotations

import re
from dataclasses import dataclass

import requests

BUCKET = "https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/"
PREDICTION = re.compile(r"(\d+)-surface-.*-surface-m7-L(\d)-th0\.2\.zarr")


@dataclass
class Addresses:
    prediction: str
    voxel_um: float
    scan: str | None = None
    phase: str | None = None
    density: str | None = None
    finer: int = 1  # voxels of the full scan, which surfaces are drawn on, along one voxel of the prediction


def _inside(folder: str) -> list[str]:
    """Names of the folders and files in a folder of the bucket."""
    r = requests.get(BUCKET, params={"list-type": 2, "delimiter": "/", "prefix": folder}, timeout=60)
    r.raise_for_status()
    names = re.findall(r"<(?:Prefix|Key)>([^<]+?)/?</", r.text)
    return [name[len(folder) :] for name in names if len(name) > len(folder)]


def find(scroll: str, scan: str | None = None) -> Addresses:
    """Addresses of the maps of a scroll, for example "PHerc0800". scan: the number of the scan the surface was made on
    (such as 20250521135224), needed if there are predictions for several scans."""
    maps = f"{scroll}/representations/predictions/"
    surfaces = {m[1]: (name, int(m[2])) for name in _inside(maps + "surfaces/") if (m := PREDICTION.fullmatch(name))}
    volumes = {name.split("-")[0]: name for name in _inside(f"{scroll}/volumes/") if name.endswith("-masked.zarr")}
    size = {k: float(re.search(r"-([\d.]+)um-", volumes[k])[1]) for k in surfaces if k in volumes}
    known = ", ".join(f"{k} ({um:g} um)" for k, um in sorted(size.items()))
    if not size:
        raise ValueError(f"{scroll}: no surface prediction in the public data")
    if scan is None and len(size) > 1:
        raise ValueError(f"{scroll}: say with --scan which scan the surface was made on; scans with a surface prediction: {known}")
    scan = scan or next(iter(size))
    if scan not in size:
        raise ValueError(f"{scroll}: no surface prediction for scan {scan}; scans that have one: {known}")
    name, level = surfaces[scan]
    out = Addresses(f"{BUCKET}{maps}surfaces/{name}/0", size[scan] * 2**level, f"{BUCKET}{scroll}/volumes/{volumes[scan]}/{level + 2}", finer=2**level)
    waves = sorted(name for name in _inside(maps + "lasagna/") if name.startswith(scan))
    if waves:
        folder = f"{maps}lasagna/{waves[-1]}/"
        for name in _inside(folder):
            if name.endswith("cos.ome.zarr"):
                out.phase = f"{BUCKET}{folder}{name}/{level + 2}"
            elif name.endswith("grad_mag.ome.zarr"):
                out.density = f"{BUCKET}{folder}{name}/{level + 2}"
    return out


def middle_of(scroll: str, maps: Addresses) -> str:
    """The newest public umbilicus file for the scan the maps belong to: its middle line, in voxels of the full scan."""
    folder, scan = f"{scroll}/representations/umbilicus/", maps.scan.split("/volumes/")[1].split("-")[0]
    files = sorted(name for name in _inside(folder) if name.startswith(scan) and name.endswith(".json"))
    if not files:
        raise ValueError(f"{scroll}: no middle line (umbilicus) for scan {scan} in the public data; give one with --middle")
    r = requests.get(BUCKET + folder + files[-1], timeout=60)
    r.raise_for_status()
    return r.text
