"""Do runs that know nothing of each other find the same sheets? And do stacks count their sheets right?

Neighbouring rough surfaces of one turn overlap by 200 voxels, 1.9 mm, and sheetstack was run on each of them alone. At
some places in the overlap a certain part of one run lies on a certain part of the other, nearer than half the distance
between two sheets. Then both are the same sheet there, and sheetstack-join gives them the same place on the long strip of
the scroll, if everything else that it knows says so too. Two certain sheets of one stack must lie as many turns apart on
that strip as there are sheets between them. If all certain parts were right, nothing would ever contradict the rest.

    python compare/two_runs.py sheets/PHerc0800 sheets/PHerc0211

Prints for every scroll at how many places two runs lie on each other and how many of these places have the same number of
turns; and the same for pairs of certain places above each other in one stack. Places on strips that are not joined, because
too little speaks for one way to do it, are counted apart.
"""
from __future__ import annotations

import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from sheetstack.turns import count_turns, read


def two_runs(sheets, meet, count) -> np.ndarray:
    """Pairs of runs that lie on each other; places: with the same number of turns, with another one, on two strips."""
    pairs, places = set(), np.zeros(3, int)
    for (i, j), at in meet.items():
        if sheets[i].surface != sheets[j].surface:
            pairs.add(frozenset((sheets[i].surface, sheets[j].surface)))
            (a, turn_a), (b, turn_b) = ((t := count.tiles[k][tuple(q.T)], count.number[t] + sheets[k].angle[tuple(q.T)]) for k, q in ((i, at[:, :2]), (j, at[:, 2:])))
            one, same = count.group[a] == count.group[b], np.abs(turn_a - turn_b) < 0.5
            places += [(one & same).sum(), (one & ~same).sum(), (~one).sum()]
    return np.array([len(pairs), *places])


def say(name: str, count: np.ndarray) -> None:
    pairs, *runs = count[:4].tolist()
    print(f"{name}: {pairs} pairs of runs lie on each other at {sum(runs)} places; {100 * runs[0] / max(sum(runs[:2]), 1):.2f} % have the same number of turns, {runs[2]} link strips that are not joined; "
          f"of {count[4:6].sum()} pairs above each other in a stack {100 * count[4] / max(count[4:6].sum(), 1):.2f} % are as many turns apart as sheets, {count[6]} lie on two strips", flush=True)


if __name__ == "__main__":
    everywhere = np.zeros(7, int)
    for folder in sys.argv[1:]:
        sheets, meet, count = count_turns(read(folder))
        found = np.r_[two_runs(sheets, meet, count), np.add(count.links["next"], count.links["beyond"])]
        everywhere += found
        say(os.path.basename(folder.rstrip("/")), found)
    if len(sys.argv) > 2:
        say("together", everywhere)
