"""Do two runs that know nothing of each other find the same sheets?

Neighbouring rough surfaces of one turn overlap by 200 voxels, 1.9 mm, and sheetstack was run on each of them alone. At
some places in the overlap a certain part of one run lies on a certain part of the other, nearer than half the distance
between two sheets. `sheetstack-join` takes such parts for one sheet, unless other places say that they are different
sheets. If all certain parts were right, no place would ever contradict the others.

    python compare/two_runs.py sheets/PHerc0800 sheets/PHerc0211

Prints for every scroll at how many places two runs lie on each other, and how many of these places agree.
"""
from __future__ import annotations

import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from sheetstack.join import group, read, relations

if __name__ == "__main__":
    everywhere = np.zeros(2, int)
    for folder in sys.argv[1:]:
        sheets = read(folder)
        run = {int(part): s.surface for s in sheets for part in np.unique(s.parts[s.parts > 0])}
        shared, _ = relations(sheets)
        on = sum(int(v[1]) for (a, b), v in shared.items() if run[a] != run[b])
        agree = group(sheets, shared)[1]["joined"]
        couples = len({frozenset((run[a], run[b])) for (a, b), v in shared.items() if run[a] != run[b] and v[1]})
        everywhere += (on, agree)
        print(f"{os.path.basename(folder.rstrip('/'))}: {couples} pairs of runs lie on each other at {on} places, {100 * agree / max(on, 1):.2f} % of them agree", flush=True)
    if len(sys.argv) > 2:
        print(f"together: {everywhere[0]} places, {100 * everywhere[1] / max(everywhere[0], 1):.2f} % agree")
