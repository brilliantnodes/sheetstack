"""python -m sheetstack SURFACE OUT --scroll PHerc0800: clean sheets around a rough surface."""
from __future__ import annotations

import argparse
import os

from .check import LEVEL


def main():
    p = argparse.ArgumentParser(prog="sheetstack", description="Clean, separate papyrus sheets around a rough surface of a scroll scan.")
    p.add_argument("surface", nargs="+", help="tifxyz folder of the rough surface, or several of them")
    p.add_argument("out", help="folder for the sheets")
    public = p.add_argument_group("maps from the public data of the Vesuvius Challenge")
    public.add_argument("--scroll", help="for example PHerc0800: the maps are looked up")
    public.add_argument("--scan", help="number of the scan the surface was made on, if the scroll has several")
    own = p.add_argument_group("or your own: one level of a Zarr v2 array each, local path, http(s) or s3 address")
    own.add_argument("--prediction", help="where sheets are, 0 or 255, on the voxel grid of the surface")
    own.add_argument("--voxel-um", type=float, help="voxel size of the prediction in micrometres")
    own.add_argument("--volume", help="the scan itself; a copy 4 times coarser is enough")
    own.add_argument("--phase", help="phase of the winding (lasagna cos)")
    own.add_argument("--density", help="windings per voxel, times 1000 (lasagna grad_mag)")
    p.add_argument("--sheets", type=int, default=5, help="how many neighbouring sheets (default 5)")
    p.add_argument("--level", type=float, default=LEVEL, help=f"least chance of being right for what is called certain (default {LEVEL})")
    p.add_argument("--every", type=float, help="voxels between the points of the sheets (default: as many as the surface has)")
    p.add_argument("--threads", type=int, help="processor cores to use (default all)")
    a = p.parse_args()
    if bool(a.scroll) == bool(a.prediction):
        p.error("give either --scroll or --prediction")
    if a.prediction and not a.voxel_um:
        p.error("--prediction needs --voxel-um")
    if a.threads:
        import numba

        numba.set_num_threads(min(a.threads, os.cpu_count() or 1))
    from .opendata import Addresses, find
    from .pipeline import Maps, run

    maps = Maps.open(find(a.scroll, a.scan) if a.scroll else Addresses(a.prediction, a.voxel_um, a.volume, a.phase, a.density))
    for surface in a.surface:
        run(surface, maps, a.out, a.sheets, a.every, a.level)


if __name__ == "__main__":
    main()
