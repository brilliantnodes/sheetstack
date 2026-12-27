"""sheetstack-scroll PHerc0332 OUT: a whole scroll, from the public maps to its strip of papyrus.

The other commands one after the other, each a program of its own, as one would type them:

    rough/     sheetstack-start            rough surfaces, every third turn at all heights
    sheets/    sheetstack                  the sheets around them, several surfaces at a time
    second/    sheetstack-start --found    the rough surfaces of a second round; their sheets go to the others
    pages/     sheetstack-join
    spiral/    sheetstack-spiral

What is there is left alone, so the same command goes on with a run that was stopped."""
from __future__ import annotations

import argparse
import math
import os
import shlex
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed

from .start import INNERMOST

MEMORY = 2.5e9  # bytes for the sheets around one surface
ONE_CORE = {"OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1"}


def at_a_time() -> int:
    """How many surfaces: one for every processor core, if there is enough memory for all of them."""
    cores = os.cpu_count() or 1
    try:
        return max(1, min(cores, int(os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES") / MEMORY)))
    except (AttributeError, ValueError, OSError):  # Windows does not tell
        return cores


def program(command: str, *words: str) -> list[str]:
    return [sys.executable, "-u", "-m", command.replace("-", "."), *words]


def fill(folder: str, command: str, *words: str) -> None:
    """Let one of the commands fill a folder, which stands as OUT among its words. The folder gets its name when it is
    complete; if it is there, nothing is done."""
    if os.path.isdir(folder):
        return print(f"{folder} is there already", flush=True)
    print("\n$", shlex.join([command, *(folder if w == "OUT" else w for w in words)]), flush=True)
    ran = subprocess.run(program(command, *(f"{folder}.part" if w == "OUT" else w for w in words)))
    if ran.returncode or not os.path.isdir(f"{folder}.part"):
        raise SystemExit(f"{command} did not finish. What is done stays: the same command goes on from here")
    os.replace(f"{folder}.part", folder)


def sheets_around(rough: str, sheets: str, words: list[str], together: int, further: int = 0) -> None:
    """The sheets around every surface in a folder. further: so many stacks more towards the middle from the innermost ones."""
    there = {name[: -len(".json")] for name in os.listdir(sheets) if name.endswith(".json")} if os.path.isdir(sheets) else set()
    surfaces = sorted(entry.name for entry in os.scandir(rough) if entry.is_dir())
    inner = {name for name in surfaces if further and name.partition("_t")[2].startswith(f"{INNERMOST:03g}")}
    names = [name for name in surfaces if name in inner or name not in there]
    print(f"\n$ sheetstack {rough}/* {sheets} {shlex.join(words)} --new   # {len(names)} surfaces to do, {together} at a time", flush=True)

    def one(name: str) -> tuple[str, subprocess.CompletedProcess]:
        more = ["--plus", str(further)] if name in inner else []
        command = program("sheetstack", os.path.join(rough, name), sheets, *words, "--threads", "1", "--new", *more)
        return name, subprocess.run(command, capture_output=True, text=True, env=os.environ | ONE_CORE)

    began, failed = time.monotonic(), 0
    pool = ThreadPoolExecutor(together)
    try:
        for done, ran in enumerate(as_completed([pool.submit(one, name) for name in names]), 1):
            name, ran = ran.result()
            failed += ran.returncode != 0
            said = (ran.stderr if ran.returncode else ran.stdout).strip().splitlines()
            share = (done + min(together, len(names) - done) / 2) / len(names)  # those in work are half done, on average
            left = math.ceil((time.monotonic() - began) / 60 * (1 / share - 1))
            print(f"[{done}/{len(names)}, {left} min to go] {said[-1] if said else name}", flush=True)
    finally:
        pool.shutdown(cancel_futures=True)
    if failed:
        print(f"{failed} of {len(names)} surfaces have no sheets, for the reasons above", flush=True)


def main():
    p = argparse.ArgumentParser(prog="sheetstack-scroll", description="Unroll a whole scroll from the public maps: rough surfaces, their sheets, a second round, pages, input for the spiral fit. If it is stopped, the same command goes on where it was.")
    p.add_argument("scroll", help="for example PHerc0332")
    p.add_argument("out", help="folder for all of it: rough, sheets, second, pages and spiral")
    p.add_argument("--scan", help="number of the scan, if the scroll has several")
    p.add_argument("--height", nargs="*", help="only surfaces with these lower edges, in voxels of the scan (default: the whole scroll)")
    p.add_argument("--turn", nargs="*", help="only surfaces on these turns, counted from the middle outwards (default: every third)")
    p.add_argument("--longest", help="length of a surface, in cm (see sheetstack-start)")
    p.add_argument("--outwards", choices=("CW", "ACW"), help="which way the scroll winds outwards (default: as the public catalogue says, or else as the sheets tell)")
    p.add_argument("--core", type=int, default=0, metavar="N", help="go on from the innermost surfaces towards the middle, N times (see --plus of sheetstack)")
    p.add_argument("--rounds", type=int, choices=(1, 2), default=2, help="with 2, the turns of the first sheets lead to better surfaces, and those to more certain papyrus (default 2)")
    p.add_argument("--together", type=int, default=at_a_time(), metavar="N", help="surfaces to work on at a time, one processor core and up to 2.5 GB of memory each (default: %(default)s on this computer)")
    a = p.parse_args()
    rough, sheets, second, pages, spiral = (os.path.join(a.out, name) for name in ("rough", "sheets", "second", "pages", "spiral"))
    of_scan = ["--scroll", a.scroll, *(["--scan", a.scan] if a.scan else [])]
    way = ["--outwards", a.outwards] if a.outwards else []
    where = [w for option, given in (("--height", a.height), ("--turn", a.turn), ("--longest", a.longest and [a.longest])) if given for w in (option, *given)]
    fill(rough, "sheetstack-start", "OUT", *of_scan, *where)
    sheets_around(rough, sheets, of_scan, a.together, a.core)
    if a.rounds == 2:
        fill(second, "sheetstack-start", "OUT", *of_scan, "--found", sheets, *way, *where)
        sheets_around(second, sheets, of_scan, a.together)
    fill(pages, "sheetstack-join", sheets, "OUT", *way)
    fill(spiral, "sheetstack-spiral", sheets, "OUT")


if __name__ == "__main__":
    main()
