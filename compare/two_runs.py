"""Do two runs that know nothing of each other find the same sheets? And do pages keep to their turns?

Neighbouring rough surfaces of one turn overlap by 200 voxels, 1.9 mm, and sheetstack was run on each of them alone. At
some places in the overlap a certain part of one run lies on a certain part of the other, nearer than half the distance
between two sheets. `sheetstack-join` takes such parts for one sheet, unless other places say that they are different
sheets. If all certain parts were right, no place would ever contradict the others.

    python compare/two_runs.py sheets/PHerc0800 sheets/PHerc0211

Prints for every scroll at how many places two runs lie on each other, and how many of these places agree.

A page that follows the scroll can be asked one thing more. Take two sheets of one stack, one above the other: if they are
on the same page, they must lie as many turns apart on that page as there are sheets between them. The rough surface goes
once round the scroll, so it tells how long a turn is. This is asked of all pairs of certain places above each other.
"""
from __future__ import annotations

import os
import sys
from collections import defaultdict

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from sheetstack.join import group, read, relations


def one_turn(sheet) -> float | None:
    """After how many columns a sheet that goes once round the scroll is back where it began; a small gap is added."""
    row, end = len(sheet.mask) // 2, np.flatnonzero(sheet.mask.any(0))[-1]
    far = np.linalg.norm(sheet.points[row, : end // 2 + 1] - sheet.points[row, end], axis=-1) / sheet.spacing[1]
    return end - far.argmin() + far.min() if far.min() < 0.1 * end else None


def turns_apart(sheets, pages) -> np.ndarray:
    """For pairs of certain places above each other on one page: sheets between them, turns between them on the page."""
    stacks, out = defaultdict(list), []
    for s in sheets:
        stacks[s.surface].append(s)
    for stack in stacks.values():
        long = one_turn(min(stack, key=lambda s: abs(s.number)))
        for a in stack if long else ():
            for b in stack:
                at = np.argwhere((a.parts > 0) & (b.parts > 0)) if a.number < b.number else np.zeros((0, 2), int)
                one, two = a.parts[tuple(at.T)], b.parts[tuple(at.T)]
                k = pages.page[one] == pages.page[two]
                way = np.einsum("nji,nj->ni", pages.turn[one[k]], pages.place(two[k], at[k]) - pages.place(one[k], at[k]))
                out.append(np.stack([np.full(k.sum(), b.number - a.number), way[:, 1] / long], -1))
    return np.concatenate(out) if out else np.zeros((0, 2))


if __name__ == "__main__":
    everywhere = np.zeros(4, int)
    for folder in sys.argv[1:]:
        sheets = read(folder)
        run = {int(part): s.surface for s in sheets for part in np.unique(s.parts[s.parts > 0])}
        meetings, _ = relations(sheets)
        pages, _ = group(sheets, meetings)
        meetings = [m for m in meetings if m.on and run[m.a] != run[m.b]]
        on = sum(m.on for m in meetings)
        agree = sum(m.on for m in meetings if m.on >= 0.8 * m.places and pages.page[m.a] == pages.page[m.b] and pages.fits(m))
        couples = len({frozenset((run[m.a], run[m.b])) for m in meetings})
        between, turns = turns_apart(sheets, pages).T
        turns *= np.sign(np.median(turns / between)) if len(turns) else 1  # which way the scroll is wound
        right = int((np.abs(turns - between) < 0.5).sum())
        everywhere += (on, agree, len(turns), right)
        print(f"{os.path.basename(folder.rstrip('/'))}: {couples} pairs of runs lie on each other at {on} places, {100 * agree / max(on, 1):.2f} % of them agree; "
              f"{len(turns)} pairs of places above each other are on one page, {100 * right / max(len(turns), 1):.2f} % of them the right number of turns apart", flush=True)
    if len(sys.argv) > 2:
        on, agree, pairs, right = everywhere.tolist()
        print(f"together: {on} places, {100 * agree / max(on, 1):.2f} % agree; {pairs} pairs, {100 * right / max(pairs, 1):.2f} % the right number of turns apart")
