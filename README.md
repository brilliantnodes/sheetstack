# sheetstack

**Unrolls the scans of closed Herculaneum scrolls, from the public maps alone or from any rough surface: clean single sheets, put together to the long strip of papyrus that a scroll is. On an ordinary processor, without a line drawn by hand.**

![PHerc. 332 in a plane across it with its strip of papyrus drawn in, and the strip laid flat](docs/scroll3/whole.jpg)

*PHerc. 332 (Scroll 3), made from the public maps by [three commands](docs/scroll3.md). Nobody picked, drew or repaired anything. Left, a plane across the scroll with its strip of papyrus drawn in, and a part of it enlarged. The colour comes back after every five turns, so one can follow the strip round the scroll, 48 times. Right, the same strip laid flat, 2.2 m long, cut into six pages. Bright: certain, 517 cm². Darker: not certain. Black: gone, or not to be made out. Does it keep to its sheet? Where the strip comes past the [numbered sheets of another team](docs/tests.md#8-the-turns-of-the-strip) turn after turn, the next turn is on the next sheet 572 times of 574.*

Automatic surfaces of the closed scrolls wander: within a centimetre or two they slip from one turn of the papyrus to the next. The usual repair, moving every point to the nearest sheet of a surface prediction, often makes the slip permanent, because the nearest sheet is not always the right one. `sheetstack` looks at the whole pile of sheets around the surface instead. It returns five neighbouring sheets that stay on their own turn, lays them flat, and says for every place how sure it is. Then it counts. A scroll is one long strip of papyrus, wound up, so every certain place belongs to one place on that strip, whatever surface it was found around. That turns the sheets around many surfaces into pages that follow the scroll turn after turn.

![A plane that rises through PHerc. 800: the usual step changes from sheet to sheet, the five sheets of sheetstack do not](docs/rising.webp)

*A plane across PHerc. 800, rising by 5.8 mm. Both sides started from the same public rough surface, `z9872_w020`, which was never looked at during the development. Left, the usual step, in the colour of the sheet it is on: it begins on the yellow sheet and ends on the green one. Right, the five sheets of `sheetstack`, thin where it is not certain. The tests show [one place of every scroll](docs/tests.md#one-place-of-every-scroll), chosen by a rule.*

![Ink on the same place of PHerc. 139, read by the same model on three surfaces](docs/ink_pherc139.jpg)

*PHerc. 139, whose text has been published. The same ink model on three surfaces of the same place. The first two started from the same rough surface: the published one, pushed off its turn by the measured error of an automatic surface. On seven such places the usual step finds 44 % of the ink again, `sheetstack` 87 %. This place is one of the clearer ones; [all seven](docs/tests.md#3-ink-pherc-139).*

How often are two places of one surface still on the same sheet?

| two places of one surface | rough surface | nearest sheet | sheetstack | its certain parts |
|---|---|---|---|---|
| 1 cm apart in Scroll 1, against papyrus checked by hand; 28 surfaces started from the density map alone | 36.5 % | 39.7 % | 93.2 % | 99.6 % |
| 1 cm apart, seven places of PHerc. 139, where the turns are known | 40 % | 31 % | 84 % | 95 % |
| 1 mm apart, 208 surfaces of four scrolls that were never looked at during the development | 79.2 % | 78.2 % | 93.7 % | 99.7 % |
| 4 mm apart, the same surfaces, checked against another reference | 66.9 % | 68.9 % | 88.4 % | 99.5 % |

At some spots of PHerc. 139 two of the published turns run into each other, and from there on the count is off for every method alike. [Without these spots](docs/tests.md#2-traced-turns-pherc-139) that line reads 50, 40, 97 and 99 %.

- **A whole scroll in three commands,** from the public maps to the strip above: rough surfaces, clean sheets, pages. [Step by step](docs/scroll3.md).
- **One command for a single surface, straight from the public data.** Nothing to download first, no graphics card: about a minute for a surface on four processor cores, 600 MB read on the way.
- **Works where there are no surfaces yet.** `sheetstack-start` numbers all windings of a scroll at once, from public maps and without a middle line drawn by hand, and draws rough surfaces along them wherever you want them. That is all the rest needs. Today this works on [20 scrolls](docs/scrolls.md).
- **Knows the turn.** Every place of a page comes with the number of its turn, the same count for the whole strip, also across cracks and holes.
- **Finds the public maps of [36 scrolls](docs/scrolls.md) by itself,** also of the new scans with voxels of 2.4 micrometres.
- **Reads and writes tifxyz**, ready for VC3D, rendering and ink detection.
- **Needs only a surface prediction.** The scan and the lasagna maps are used when they are there, and help.
- **Feeds the [spiral fit](#feed-the-spiral-fit)** with all it needs to begin on a scroll nobody has worked on: patches, winding notes, middle line, outermost winding, the number of windings and the way they wind.
- **Ready-made pages** of 19 closed scrolls: 2,171 cm² of certain papyrus, every place with the number of its turn, and next to them the input for the spiral fit. They were made from 683 rough surfaces, 231 public ones and 452 drawn by `sheetstack-start`. [Download](https://github.com/brilliantnodes/sheetstack/tree/pages).

## Use it

```bash
pip install https://github.com/brilliantnodes/sheetstack/archive/refs/heads/main.zip

git clone https://github.com/pscamillo/vesuvius-eligible-meshes     # 618 rough surfaces, for example
sheetstack vesuvius-eligible-meshes/meshes/PHerc0800/z9872_w040 \
           vesuvius-eligible-meshes/meshes/PHerc0800/z10464_w040 sheets/PHerc0800 --scroll PHerc0800
sheetstack-join sheets/PHerc0800 pages/PHerc0800
sheetstack-spiral sheets/PHerc0800 spiral/PHerc0800
```

The first command makes five sheets around every surface it is given, the second puts them together to pages, the third writes them as [input for the spiral fit](#feed-the-spiral-fit).

**No surface there yet?** This makes three, on turns 15, 25 and 35 of a scroll, 7.7 mm tall from the given height on. Turns are counted from the middle outwards.

```bash
sheetstack-start rough/PHerc0332 --scroll PHerc0332 --height 16000 --turn 15 25 35
sheetstack rough/PHerc0332/* sheets/PHerc0332 --scroll PHerc0332
```

![Rough surfaces in PHerc. 1447 and PHerc. 257, made from the public maps alone](docs/start.jpg)

*PHerc. 1447 and PHerc. 257, two scrolls that `sheetstack` had never been tried on before. From nothing but the public maps, `sheetstack-start` found the middle, numbered all windings and drew these surfaces, turn 10 and every fifteenth from there on. They still slip over a sheet here and there; putting that right is what `sheetstack` is for.*

**A whole scroll:** without `--turn` and `--height`, `sheetstack-start` draws every third turn at all heights, so that the stacks of five sheets overlap on all sides. The second command works on four of them at a time, and with `--new` it goes on where it was if it is started again. PHerc. 332, a small scroll of 8 cm, takes a little over an hour this way on four cores. In a thicker scroll the longest turns need up to 5 GB of memory each, so let fewer of them run at a time.

```bash
sheetstack-start rough/PHerc0332 --scroll PHerc0332
ls -d rough/PHerc0332/* | xargs -P 4 -I{} \
    sheetstack {} sheets/PHerc0332 --scroll PHerc0332 --threads 1 --new
sheetstack-join sheets/PHerc0332 pages/PHerc0332
```

**Surfaces are drawn on the voxels of the scan,** as in VC3D, and the sheets come back on the same ones. If yours are drawn on a coarser copy, say so: `--surface-voxel-um 9.6` for level 2 of a scan of 2.4 micrometres. If a scroll was scanned more than once, `--scan` names the scan; the message you get without it lists them.

**Your own maps** instead of the public ones:

```bash
sheetstack my_surface sheets --prediction prediction.zarr/0 --voxel-um 9.362 \
    --volume scan.zarr/2 --phase cos.zarr/2 --density grad_mag.zarr/2
```

Every map is one level of a Zarr v2 array of bytes, on disk or at an http(s) or s3 address. Only `--prediction` is needed. It may come from any model, as long as it is 0 between the sheets and 255 on them. The other maps may be coarser by a power of two. `sheetstack --help` lists the rest. `sheetstack-start` takes your own maps too: `--density`, `--across` and `--voxel-um`.

From Python:

```python
from sheetstack.opendata import find
from sheetstack.pipeline import Maps, run

result, report = run("z9872_w040", Maps.open(find("PHerc0800")), "sheets")
result.sheet(2)      # points z, y, x of the middle sheet, one every 4 voxels
result.chance[2]     # the chance that a cell of 4 x 4 points is on the right sheet
result.parts[2]      # the parts that are certain, 1 = the largest
```

## What comes out

**Sheets.** One tifxyz folder each: `NAME_m2`, `NAME_m1`, `NAME_0`, `NAME_p1`, `NAME_p2`. `0` is the sheet nearest to the rough surface as a whole, or to the largest part of it where it leaps by many sheets; `p` counts along its normals, `m` against them. For the public rough surfaces and those of `sheetstack-start` that means: `p` towards the middle of the scroll, `m` away from it. All five share one even grid, so the same row and column is the same place one sheet further.

| file | |
|---|---|
| `x.tif` `y.tif` `z.tif` | the whole sheet, carried on through places where nothing can be seen |
| `mask.tif` | **the certain parts**: the chance of being right is 94 % or more (`--level`), not torn, not folded, with the fibres of papyrus, connected. Programs that honour `mask.tif`, such as VC3D, show only these |
| `parts.tif` | the same, with a number for every connected part |
| `chance.tif` | the chance of being right, 0 to 255 |
| `flat.jpg` | the papyrus seen flat, for a quick look; what is not certain is darker |

`NAME.json` lists the areas, the maps that were used and the time.

**Pages** are the strip of papyrus, cut into pieces of at most 40 cm (`--longest`), from the outside of the scroll to its middle as it was read, and the right way up. They have the same files as sheets, and two more:

| file | |
|---|---|
| `winding.tif` | the turn on which a place lies. It grows outwards, a whole number for every time round the scroll, and is one count for all pages of a strip |
| `source.tif` | which sheet a place was taken from: 1 is the first of the `pieces` in `meta.json` |

![The strip of PHerc. 211 in a plane across the middle of the scroll, and the same strip laid flat](docs/page_pherc211.jpg)

*PHerc. 211, one page: ten turns, 47 of its 57 cm² certain, put together from the sheets around 13 rough surfaces. Above, a plane across the middle of the scroll with the page drawn in; further inside there was no rough surface to start from. Below, the page laid flat, its outer end on the left, with the same colours along the edge. It lies in blocks because every turn is broken at its two sharp bends, and the count goes on across them.*

A page shows a sheet up to 3 mm around its certain places. Where papyrus is missing or cannot be made out it stays open, and the gap has its true size as far as the turns above and below it tell. What cannot be linked to the longest strip, because too little speaks for one way to do it, becomes a strip of its own (`strip` in `meta.json`).

To read ink, use the certain parts. The rest of a sheet is a good guess that keeps its neighbours in order, no more. Two certain parts of one sheet that are not connected are on the same turn most of the time, not always; on a page, the count of turns has put them in order.

**Which way up?** Pages are ready to be read: not mirrored, and with the top of the scroll above. For that one has to know which way the scroll winds outwards. `sheetstack-join` takes it from the public catalogue, or else from the sheets, if they go all the way around. If nobody knows, it guesses and says so, and `--outwards CW` or `ACW` sets it right. A sheet lies the way the rough surface did. Those of `sheetstack-start` and the public ones all lie alike: you look at them from the middle of the scroll, as the reader did, so writing is never mirrored. It is upright where the scroll winds outwards `ACW` and stands on its head where it winds `CW`, because the scan then begins at the lower end; [the list](docs/scrolls.md) tells which scroll winds which way. Render them with `vc_render_tifxyz --flip-normals`, and the layers rise towards the middle of the scroll, as in the published renders from which the ink models learned.

## Feed the spiral fit

The [spiral fit](https://scrollprize.org/tutorial_spiral) of the organisers unrolls a whole scroll at once. For a scroll that nobody has worked on yet, its inputs have to be made first, and several of them are slow to make by hand. `sheetstack-spiral` writes all that a first fit needs, for each of the [20 scrolls](docs/scrolls.md) on which `sheetstack-start` works:

| file | |
|---|---|
| `patches/` | the certain parts of 0.1 cm² or more, each as a tifxyz surface of its own. The fit cuts the edge off every patch and then uses its largest piece only, so a part that would fall apart is written as several patches |
| `relative_windings.json` | every 3 mm, the certain sheets above each other as a VC3D point collection, with winding numbers that rise outwards |
| `umbilicus.json` | the middle line of the scroll; VC3D imports it too |
| `outer_shell/` | the outermost winding as a tifxyz surface. The fit throws away what lies outside of it, so this is the last winding of which a quarter is still there. Where one or two windings are gone it is carried on, where more are gone it is masked |
| `inputs.json` | the input manifest: the size of the scan, how many windings there are and **which way they wind outwards**, where the public maps lie |
| `fit.sh` | the commands, from fetching the maps to the fit itself, with the settings for this scroll. One of them corrects the public density map, which [shows 1.1 to 1.6 windings for every one there is](docs/tests.md#how-many-windings-does-the-density-map-show) |

```bash
sheetstack-spiral sheets/PHerc0332 spiral/PHerc0332
VILLA=~/villa sh spiral/PHerc0332/fit.sh 4000 5000    # from one height to another, in voxels of 9.6 µm
```

Which way a scroll winds outwards the fit has to be told. For most scrolls the public catalogue has the answer, and `sheetstack-spiral` takes it from there. For the others a person had to read it off the scan so far. Now the sheets tell: where one certain part goes all the way around the scroll, its end lies on the beginning of the next sheet, further out or further in, and that settles it. Inner turns are the best for this: `sheetstack-start --turn 5 8 11`. [The list](docs/scrolls.md) has the answer for 19 of the 20 scrolls, among them PHerc. 332, 1203 and 1451, for which the catalogue leaves it open.

How good are these inputs? For Scroll 1 the organisers have made their own, and there is a long piece of papyrus that people checked. All of them can be [held against it](docs/tests.md#1-scroll-1-papyrus-checked-by-hand):

| made by computer | question | right |
|---|---|---|
| the organisers' fibre traces | two places 5 mm apart: on the same turn? | 91.5 % |
| patches of `sheetstack` | the same | 99.4 % |
| the organisers' winding inference | two places up to four turns apart: does the number fit? | 96.7 % |
| notes of `sheetstack` | the same | 98.6 % |

As for the scroll as a whole: the middle line runs 0.35 mm from the organisers', the outermost winding 0.22 mm from theirs, which is one turn, and the way it winds is right.

We have no graphics card, so we could only try the fit on a processor: on 2 mm of PHerc. 332, for 3,000 of its 30,000 steps. It takes all files, and after this tenth of the way 49.9 % of the places on its spiral are on the numbered sheet that they claim to be on, against 36.9 % with the public maps alone. That is far from a finished fit, but it pulls the right way. [More](docs/scroll3.md#7-input-for-the-spiral-fit).

## How it works

1. **Number the windings,** where there is no surface yet. The density map tells how many windings one crosses per voxel, the direction maps tell which way across, and how far the sheets lean. Together they are the slope of the winding number, all but its sign: a direction across a sheet does not say which way is out. So a place is taken for the middle of the scroll, and the ways out of it that cross the fewest windings settle the signs; then the numbers that fit all slopes best follow from least squares. If nobody has drawn a middle line, many places are tried, and the one whose numbers fit best is kept. In the end the numbers of the whole scroll are found at once. The maps know much better which way the sheets run than how many of them there are, so a number that changes along a sheet, around the scroll or upwards, counts as ten times as wrong as one that changes too fast or too slowly across them. A rough surface runs where the number is, say, 25. It goes along the sheets, but still slips over one or two of them on its way around the scroll.
2. **Straighten.** Along the normals of the rough surface, the prediction shows many sheets, close together and roughly parallel. Which of them the surface is on may be hopeless to say, but how the whole pile rises and falls can be measured well. The slopes are put together into one height field, and the surface is moved until the pile lies flat. A rough surface that leaps by many sheets would leave the stack half way between its parts, where hardly anything of it is; such a stack goes on to the place where it holds most of the surface.
3. **Follow.** A column of the pile (prediction, scan, phase map) looks like the columns next to it, only shifted. Sheets differ in thickness, brightness and spacing, so the shift at which two columns look most alike tells how a sheet goes on, even where the prediction has a hole there. All these steps are solved for together; steps that contradict the rest lose their weight.
4. **Lay flat.** Every time the surface has been bent it is laid flat with as little stretching as possible and gets a new, even grid. Letters keep their shape, also in sharp bends. Where the surface is torn it leaps from one sheet to another; a leap gets no more room than a single step, so tears neither grow nor eat the papyrus beside them.
5. **Count.** The next sheet is looked for about one sheet further, where prediction and phase map show one. Two signs tell one sheet from two: the distance, and the winding density summed along the way. What distance is usual depends on the scroll: 107 µm where it is tight (the same within 6 % in the four papyri it was measured on), more where it is loose, which the density map tells as well. Some sheets touch even in a loose scroll, so every distance in between passes for usual, and there the density decides. The new sheet is then followed like the first.
6. **Look again.** Up to here the columns ran along the sheet in the middle of the pile, and that one is seen best. Now every sheet gets columns of its own, laid along itself, and is followed once more, still held to one sheet further than the last one. A sixth more of the papyrus becomes certain that way.
7. **Doubt.** How well the maps show a sheet around a place, and how well it keeps to the measured steps, give the chance that it is right there. The chances are honest: on the 208 surfaces that were never looked at, 98.3 % of the places with a chance of 94 % or more were right. A sheet that shows no fibres is not papyrus: around a scroll, the maps take the wall of its container for one.
8. **Count the turns.** Two stacks that were made around different surfaces know nothing of each other. But the scroll is one strip, and where a place lies on it is told by a whole number of turns and the angle around the middle. The angle can be read off. The whole number follows from how the certain parts lie to each other: it is the same where a sheet of one stack lies on a sheet of another, or where a stack has gone once round the scroll and the end of one sheet lies on the beginning of the next; it differs by one between two sheets of a stack that lie above each other. None of this is right everywhere. So all parts are cut into tiles of 6 mm, and the tiles are joined to groups, the surest first. What speaks for or against is added up over all pairs of tiles, and large groups are joined only if much speaks for one way to do it and little for all others. That carries the count over cracks and holes: the sheets above and below know the way.
9. **Unroll.** Now every certain place has its place on the strip. All pieces of a page are laid flat together, so that they meet without a seam, and what does not hang together keeps the distance that the turns demand.

## How it was tested

Nobody knows the true course of every sheet in a closed scroll, so the sheets were checked in nine ways that fail for different reasons:

- against a long piece of papyrus in Scroll 1 (PHerc. Paris 4) that the organisers unrolled and people checked, on 28 surfaces made from the density map alone;
- against the traced turns of PHerc. 139, over distances of up to 3 cm;
- by the ink that has to appear again in the same places there;
- against the numbered sheets of another team ([KOLLEMA](https://github.com/AndreasHad04/kollema)), on 208 surfaces of four scrolls that were never looked at during the development: 1 mm further on, 79.2 % of the rough surface are still on the same sheet, 78.2 % after the usual step, 93.7 % with `sheetstack`, 99.7 % in its certain parts;
- the same in thirteen more scrolls, again from the public maps alone: 63.8 % after the usual step, 93.4 % with `sheetstack`, 99.6 % in its certain parts;
- against small clean surfaces of a third team ([ATLAS-15k](https://huggingface.co/datasets/Qualzz20/ATLAS-15k));
- by two runs that know nothing of each other: where certain parts of two overlapping runs lie on each other, 99.8 % of the places agree on which sheet is which;
- by the turns of the strip: in five scrolls it comes past the same numbered sheets turn after turn, and the next turn is on the next sheet 3,013 times of 3,054;
- in a made-up scroll in which everything is known (this is what the automatic tests use).

[docs/tests.md](docs/tests.md) has the tables and the commands to repeat them, [docs/results](docs/results) one line per surface.

## Limits

- **Crushed papyrus stays hard.** Where the scan shows no separate sheets, nothing here can count them. In the outer turns of PHerc. 125 and in much of PHerc. 813 only a small part is certain. Over all scrolls 27 % of the sheets are.
- **`sheetstack-start` needs a scroll that is still wound.** PHerc. 268 was crushed along its axis. The middle found there lies 4 mm from the one a person drew, and the inner surfaces are poor. The number that `sheetstack-start` prints, how well its windings fit the maps, is a warning: 0.89 there, 0.93 to 0.98 in all other scrolls.
- **Outside the certain parts a sheet is a guess.** It is a good one more often than not, but do not read ink there without a second look.
- **Certain is not proven.** About one certain place in 300 is on another sheet than its neighbours, going by the numbered sheets, and most of those lie in crushed papyrus.
- **Five sheets hold only so much.** A rough surface that cuts through twenty sheets does not fit into five. The stack around the median public surface holds 69 % of its area, from turn 75 outwards in PHerc. 125 it is only 29 %. `--sheets 9` holds more.
- **Sheets are counted from the rough surface, not from the middle of the scroll.** `_0` of one stack may be `_p1` of the next. Pages have one count for all.
- **The count of turns can slip where papyrus is crushed.** Where two certain turns of PHerc. 332 have others between them that are not certain, the pages count as many sheets in between as the other team 73 times of 129, more 49 times and fewer 7 times. Its count may be off there as well. Neighbouring turns hardly ever slip.
- **Most references are models too.** KOLLEMA and ATLAS-15k were made by computers, from maps of the same scans. Only the piece of Scroll 1 was checked by people, and only the turns of PHerc. 139 were read as text.
- **The usual step is our own version of it,** written from a public description. The original may do a little better or worse.
- **Tried with the public m7 prediction,** whose voxels have 8.6 to 9.6 micrometres. Other predictions should work, and have not been tested.

## Credits

- Scans, surface predictions and lasagna maps: [Vesuvius Challenge](https://scrollprize.org) and EduceLab, read from the public bucket, CC BY-NC 4.0. None of them are in this repository.
- Rough surfaces: [vesuvius-eligible-meshes](https://github.com/pscamillo/vesuvius-eligible-meshes), MIT.
- References for the tests: [KOLLEMA](https://github.com/AndreasHad04/kollema) by Andreas Hadjinicolaou and [ATLAS-15k](https://huggingface.co/datasets/Qualzz20/ATLAS-15k) by Qual, both MIT. Ink model: [Rectina m6](https://huggingface.co/evilaliv3/rectina) by Giovanni Pellerano, MIT.
- Middle lines drawn by hand, against which the middles found by `sheetstack-start` were checked: [herculaneum-umbilici](https://github.com/AlexeyDrobkovStrikesBack/herculaneum-umbilici) by Alexey Drobkov, MIT.
- The step this is compared with was described in [pherc343-first-letters](https://github.com/Nieuwlaar/pherc343-first-letters) by Erwin Nieuwlaar, MIT.
- The solver in `cheapest.py` passes messages the way Kolmogorov described (TRW-S, IEEE PAMI 28, 2006); laying flat follows Liu et al. (as rigid as possible, SGP 2008).

The code is under the Apache License 2.0. Built by Brilliant Nodes for the Vesuvius Challenge.
