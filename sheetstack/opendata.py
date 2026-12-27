"""Finding the maps of a scroll in the public bucket of the Vesuvius Challenge.

    s3://vesuvius-challenge-open-data/PHerc0800/
        volumes/{scan}-8.640um-1.2m-116keV-masked.zarr                                              the scan
        representations/predictions/surfaces/{scan}-surface-{model}-surface-m7-L0-th0.2.zarr        where sheets are, yes or no
        representations/predictions/lasagna/{scan}-lasagna-{model}/{scroll}_cos.ome.zarr            phase of the winding
                                                                  /{scroll}_grad_mag.ome.zarr       windings per voxel
                                                                  /{scroll}_nx.ome.zarr, .._ny..    direction across the sheets

Scans with voxels of 2.4 micrometres were looked at four times coarser: their predictions are called L2 instead of L0, and
the finest of the levels inside has voxels of 9.6 micrometres.
"""
from __future__ import annotations

import json
import re
from dataclasses import dataclass

import requests

from .volume import asked

BUCKET = "https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/"
WINDS = "z_direction_is_top_to_bottom", "left_handed_coordinates"  # the two facts of the catalogue that tell which way a scroll winds
PREDICTION = re.compile(r"(\d+)-surface-.*-surface-m7-L(\d)-th0\.2\.zarr")
WAVES = re.compile(r"(\d+)-lasagna-[^-]*(?:-L(\d))?")


@dataclass
class Addresses:
    prediction: str
    voxel_um: float
    scan: str | None = None
    phase: str | None = None
    density: str | None = None
    finer: int = 1  # voxels of the full scan, which surfaces are drawn on, along one voxel of the prediction
    larger: int = 0  # not 0: there is no prediction, and a phase map with voxels so many times larger stands in for it


def read(address: str, **options) -> str:
    content = asked(requests, address, **options)
    if content is None:
        raise ValueError(f"nothing can be read at {address}")
    return content.decode()


def inside(folder: str) -> list[str]:
    """Names of the folders and files in a folder of the bucket."""
    names = re.findall(r"<(?:Prefix|Key)>([^<]+?)/?</", read(BUCKET, params={"list-type": 2, "delimiter": "/", "prefix": folder}))
    return [name[len(folder) :] for name in names if len(name) > len(folder)]


def find(scroll: str, scan: str | None = None) -> Addresses:
    """Addresses of the maps of a scroll, for example "PHerc0800". scan: the number of the scan the surface was made on
    (such as 20250521135224), needed if there are predictions for several scans."""
    maps = f"{scroll}/representations/predictions/"
    surfaces = {m[1]: (name, int(m[2])) for name in inside(maps + "surfaces/") if (m := PREDICTION.fullmatch(name))}
    waves = {m[1]: (name, int(m[2] or 0)) for name in sorted(inside(maps + "lasagna/")) if (m := WAVES.fullmatch(name))}
    volumes = {name.split("-")[0]: name for name in inside(f"{scroll}/volumes/") if name.endswith("-masked.zarr")}
    size = {k: float(re.search(r"-([\d.]+)um-", volumes[k])[1]) for k in {**surfaces, **waves} if k in volumes}
    first = {k: um for k, um in size.items() if k in surfaces} or size  # one without a prediction has to be asked for, if there is another
    known = ", ".join(f"{k} ({um:g} um)" for k, um in sorted(size.items()))
    if not size:
        raise ValueError(f"{scroll}: no surface prediction in the public data, and no phase map that could stand in for it")
    if scan is None and len(first) > 1:
        raise ValueError(f"{scroll}: say with --scan which scan the surface was made on; scans with a surface prediction or a phase map: {known}")
    scan = scan or next(iter(first))
    if scan not in size:
        raise ValueError(f"{scroll}: no surface prediction for scan {scan}, nor a phase map; scans that have one or the other: {known}")
    name, level = surfaces.get(scan) or waves[scan]
    out = Addresses(f"{BUCKET}{maps}surfaces/{name}/0", size[scan] * 2**level, f"{BUCKET}{scroll}/volumes/{volumes[scan]}/{level + 2}", finer=2**level)
    if scan in waves:
        folder = f"{maps}lasagna/{waves[scan][0]}/"
        for name in inside(folder):
            if name.endswith("cos.ome.zarr"):
                out.phase = f"{BUCKET}{folder}{name}/{level + 2}"
            elif name.endswith("grad_mag.ome.zarr"):
                out.density = f"{BUCKET}{folder}{name}/{level + 2}"
    if scan not in surfaces:
        if out.phase is None:
            raise ValueError(f"{scroll}: no surface prediction for scan {scan}, and no phase map that could stand in for it")
        phase = out.phase.rsplit("/", 1)[0]
        finest = min(int(name) for name in inside(phase[len(BUCKET) :] + "/") if name.isdigit())
        out.prediction, out.larger = f"{phase}/{finest}", 2 ** (finest - level)
    return out


def coarsest(maps: Addresses) -> tuple[str, tuple[str, str], float]:
    """The coarsest copies of the density map and of the two direction maps, and how many voxels of the prediction lie
    along one of theirs."""
    if maps.density is None:
        raise ValueError("no density map of this scan in the public data")
    folder = maps.density.rsplit("/", 1)[0]
    level = max(int(name) for name in inside(folder[len(BUCKET) :] + "/") if name.isdigit())
    return f"{folder}/{level}", tuple(f"{folder.replace('_grad_mag', a)}/{level}" for a in ("_nx", "_ny")), 2**level / maps.finer


def facts(scroll: str, scan: str) -> dict:
    """What the public catalogue says about a scan. None stands for what nobody has settled yet."""
    return json.loads(read(BUCKET + "metadata.json"))["samples"][scroll]["volumes"][scan]["properties"]


def winds(known: dict) -> str | None:
    """Which way a scroll winds outwards on a scan, by what `facts` knows of it: "CW" if its turns get further out as
    atan2(y, x) grows, "ACW" if they do the other way round, None if that is not settled. The catalogue says which end of the
    scan is the top of the scroll, and whether the scan is a mirror image; and seen from their top, all scrolls wind the same way."""
    top_first, mirrored = (known.get(k) for k in WINDS)
    return None if None in (top_first, mirrored) else "CW" if top_first == mirrored else "ACW"


def told(scan: str | None) -> str | None:
    """Which way the scroll winds outwards by the public catalogue. scan: the address of its scan."""
    public = re.match(re.escape(BUCKET) + r"(\w+)/volumes/(\d+)", scan or "")
    try:
        return winds(facts(*public.groups())) if public else None
    except (KeyError, requests.RequestException):  # it is not in there yet, or nobody answers
        return None


def middle_of(scroll: str, maps: Addresses) -> str | None:
    """The newest public umbilicus file for the scan the maps belong to, if there is one: the middle line of the scroll, in
    voxels of the full scan."""
    folder, scan = f"{scroll}/representations/umbilicus/", maps.scan.split("/volumes/")[1].split("-")[0]
    files = sorted(name for name in inside(folder) if name.startswith(scan) and name.endswith(".json"))
    return read(BUCKET + folder + files[-1]) if files else None
