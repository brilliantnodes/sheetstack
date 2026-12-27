# Changes

## 1.1.0, 27 December 2026

- **One command for a whole scroll.** `sheetstack-scroll PHerc0332 scroll3` takes all steps, from the public maps to pages and to the input for the spiral fit, works on several surfaces at a time, and goes on where it was if it is stopped.
- **Works where a scan has no surface prediction.** The lasagna phase map stands in for it. That opens three more scrolls to `sheetstack-start`: PHerc. 139, PHerc. 1667 (Scroll 4) and PHerc. Paris 3, 23 in all.
- **A second round.** `sheetstack-start --found SHEETS` corrects the numbers of all windings with the turns that were counted on the sheets, and draws surfaces that keep to one turn.
- **On from the last sheet.** `sheetstack --plus N` walks into the core of a scroll, `--minus N` outwards.
- **A better count of turns.** The middle line stays on the inner side of the innermost sheets, a stack that turns back on its way round the scroll is cut in two where it does, and when all tiles are joined every link is asked once more: a whole region moves by one turn if its links fit better then. The numbers are in [the tests](docs/tests.md#8-the-turns-of-the-strip).
- **Which way a scroll winds** comes from the public catalogue, for `sheetstack-join` too. Where that leaves it open the count of turns decides, over all stacks together. `--outwards` sets it by hand.
- **`sheetstack-spiral`** takes the number of windings, the middle line and the outermost winding from the corrected numbers.
- **`sheetstack-join` needs half the memory,** and leaves out shreds, places of a page with hardly anything around them.
- **Repaired:** around a rough surface that leaps nearly everywhere, `sheetstack` wrote sheets of a single point, and `sheetstack-join` stopped at them. Such a surface is refused now, with a message.
- **Tested on Windows too.** A `*` in the name of a surface works there as well.
- **A film of a scroll that is unrolled.** `compare/film.py` lets it roll over a table, every point where it lies in the scan, and leaves the strip of papyrus behind, laid flat.
- **More comparisons.** `compare/published.py` holds sheets and pages against the published strip of PHerc. 1667, `compare/scroll1.py` takes pages too, `compare/unrolled.py` compares the count of turns with the organisers' own two unrollings of Scroll 1, and `compare/writing.py` draws their three-dimensional ink map of that scroll along any surface.

## 1.0.0, 26 December 2026

The first release: `sheetstack`, `sheetstack-start`, `sheetstack-join` and `sheetstack-spiral`.
