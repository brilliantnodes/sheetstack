"""A film of a scroll that is unrolled: it rolls over a table and leaves its strip of papyrus behind, laid flat.

    python compare/film.py pages/PHerc0332 unrolling.webp
    python compare/film.py pages/PHerc0332 unrolling.mp4 --size 1920 1080 --fps 30 --jobs 4

The roll is not a drawing. Every point of the longest strip stands where it lies in the scan, only the bend of the axis is taken
out, and the roll is turned as a whole, so that the place up to which it is unrolled touches the table. What lies behind this
place is the same strip laid flat; over the quarter of a turn ahead of it the one goes over into the other. The parts that are
not certain are darker, and what is not on the strip is missing on the roll too. So it is something for a strip that goes round
the scroll again and again; a few small pieces hang in the air.

The film has some scenes and leaves out what is between them: the first one shows the closed roll, the last one the core.
--scenes says where all but the last one begin, in cm on the ruler. --ink names a folder with a picture PAGE.png or PAGE.jpg for every
page, as large as its flat.jpg or in the same proportion, bright where there is ink. For .mp4 it takes ffmpeg.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import subprocess
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import tifffile
from numba import njit
from PIL import Image, ImageDraw, ImageFont
from scipy.ndimage import distance_transform_edt, gaussian_filter1d, minimum_filter, uniform_filter1d

CELL = 0.012  # cm: a pixel of the strip
TURN = 2 * math.pi
SECONDS = 3.6  # length of a scene
MELT = 0.45  # seconds in which one scene goes over into the next
BEHIND = 46.0  # cm from the camera to the table
LOW, HIGH = 22.0, 47.0  # degrees above the table: the camera in front of the closed roll, and later on
LIGHT = np.array([-0.42, -0.30, 0.86]) / np.linalg.norm([-0.42, -0.30, 0.86])
RULER = 60  # pixels of the ruler to a cm


def grey(folder: str | None, names: tuple[str, ...], shape: tuple[int, int]) -> np.ndarray:
    """The first of these pictures that is there, in this shape; black if there is none."""
    file = next((f for name in names if folder and os.path.exists(f := os.path.join(folder, name))), None)
    return np.asarray(Image.open(file).convert("L").resize(shape[::-1], Image.BOX)) if file else np.zeros(shape, np.uint8)


def nearest(a: np.ndarray, shape: tuple[int, int]) -> np.ndarray:
    rows, columns = (np.arange(n) * old // n for n, old in zip(shape, a.shape))
    return a[rows][:, columns]


def between(a: np.ndarray, shape: tuple[int, int]) -> np.ndarray:
    """The same grid with other squares, linear between its points."""
    for axis, n in enumerate(shape):
        at = np.clip((np.arange(n) + 0.5) * a.shape[axis] / n - 0.5, 0, a.shape[axis] - 1.001)
        share = (at % 1).astype(a.dtype).reshape([-1 if k == axis else 1 for k in range(a.ndim)])
        a = a.take(at.astype(int), axis) * (1 - share) + a.take(at.astype(int) + 1, axis) * share
    return a


def middle(points: np.ndarray, turn: np.ndarray, every: float) -> tuple[np.ndarray, np.ndarray]:
    """The line in the middle of the turns -> heights, x and y. The part of a turn behind the point is the angle about it."""
    z = points[:, 2]
    knots = np.arange(z.min(), z.max() + every, every)
    hat = np.maximum(0, 1 - np.abs(z[:, None] - knots) / every)
    bend = np.diff(np.eye(len(knots)), 2, axis=0) * 0.05 * math.sqrt(len(z))
    best = None
    for sign in (1, -1):
        s, c = np.sin(sign * TURN * turn), np.cos(sign * TURN * turn)
        a = np.vstack([np.hstack([hat * s[:, None], -hat * c[:, None]]), np.kron(np.eye(2), bend)])
        b = np.concatenate([points[:, 0] * s - points[:, 1] * c, np.zeros(2 * len(bend))])
        line = np.linalg.lstsq(a, b, rcond=None)[0].reshape(2, -1)
        out = points[:, :2] - (hat @ line.T)
        right = np.mean(out[:, 0] * c + out[:, 1] * s > 0)  # and not on the other side of it
        if best is None or right > best[0]:
            best = right, line
    return knots, best[1]


class Strip:
    """The longest strip of a folder of pages on one canvas: papyrus, ink, and the place of every pixel in the roll."""

    def __init__(self, folder: str, ink: str | None = None):
        pages = []
        for name in sorted(os.listdir(folder)):
            files = os.path.join(folder, name)
            with open(os.path.join(files, "meta.json")) as f:
                meta = json.load(f)
            if meta["strip"] != 1:
                continue
            x, y, z, turn, mask = (tifffile.imread(os.path.join(files, f"{k}.tif")) for k in ("x", "y", "z", "winding", "mask"))
            voxel = math.sqrt(meta["area_cm2"] / meta["area_vx2"])
            points, there = np.stack([x, y, z], -1).astype(np.float32) * voxel, z > 0
            shape = tuple(round(n * voxel / meta["scale"][0] / CELL) for n in there.shape)
            rows = np.broadcast_to(np.arange(there.shape[0])[:, None], there.shape)[there]
            rise, low = np.polyfit(rows * voxel / meta["scale"][0], points[..., 2][there], 1)  # the height of a row
            near = tuple(distance_transform_edt(~there, return_distances=False, return_indices=True))
            pages.append((between(points[near], shape), *(nearest(k, shape) for k in (there, mask > 0, turn[near].astype(np.float32))),
                          grey(files, ("flat.jpg",), shape), grey(ink, (name + ".png", name + ".jpg"), shape), points[..., 2][there].mean(), low, rise))
        self.lay_out(pages)

    def lay_out(self, pages: list):
        """All pages at their height, and each next to the one before it."""
        level = np.mean([page[-3] for page in pages])  # every page has a row at this height
        top = [(low - level) / rise / CELL for *_, low, rise in pages]
        top = [round(t - min(top)) for t in top]
        high = max(t + len(page[0]) for t, page in zip(top, pages))
        left, end = [], np.full(high, -1)
        for t, (_, there, *_) in zip(top, pages):
            some, wide = there.any(1), there.shape[1]
            first, last = np.where(some, there.argmax(1), 0), np.where(some, wide - 1 - there[:, ::-1].argmax(1), 0)
            before = end[t : t + len(there)]
            both = some & (before >= 0)
            gap = np.sort((before - first)[both])[::-1]  # most rows go on without a gap
            left.append(int(np.median(gap[: max(len(gap) * 2 // 5, 1)])) if both.any() else max(end.max(), 0))
            before[some] = left[-1] + last[some]
        shape = high, max(a + page[1].shape[1] for a, page in zip(left, pages))
        points = np.zeros((*shape, 3), np.float32)
        there, sure = np.zeros(shape, bool), np.zeros(shape, bool)
        turn, light, ink = np.zeros(shape, np.float32), np.zeros(shape, np.uint8), np.zeros(shape, np.uint8)
        for t, a, (p, k, s, w, f, i, *_) in zip(top, left, pages):
            box = slice(t, t + k.shape[0]), slice(a, a + k.shape[1])
            for whole, part in ((points, p), (turn, w), (light, f), (ink, i), (there, k), (sure, s & k)):
                whole[box][k] = part[k]
        use = slice(*(np.flatnonzero(there.any(1))[[0, -1]] + [0, 1]))
        self.there, self.sure, self.turn = there[use], sure[use], turn[use]
        self.colours(light[use].astype(np.float32) / 255, ink[use].astype(np.float32) / 255)
        self.roll(points[use])

    def colours(self, light: np.ndarray, ink: np.ndarray):
        """Brightness of the side that was written on, and of the back, which is burnt."""
        light = np.clip((light - 0.08) / 0.78, 0, 1)
        bright = np.where(self.sure, 172 + 75 * light, 92 + 45 * light) / 255
        self.front = np.where(self.there, bright * (1 - ink) + 0.05 * ink, 0).astype(np.float32)
        self.back = np.where(self.there, 0.20 + 0.34 * light, 0).astype(np.float32)

    def roll(self, points: np.ndarray):
        """From places in the scan to (across, across, along): the middle at 0, along the axis towards the upper edge."""
        there, columns = self.there, np.arange(self.there.shape[1])
        rows, some = np.nonzero(there)[0], there.sum(0) > 12
        up = -np.sign(np.polyfit(rows[::7], points[there][::7, 2], 1)[0])
        heights, line = middle(points[there][:: max(there.sum() // 100_000, 1)].astype(float), self.turn[there][:: max(there.sum() // 100_000, 1)].astype(float), 0.5)
        for k in (0, 1):
            points[..., k] -= np.interp(points[..., 2], heights, line[k])
        points[..., 1] *= up
        points[..., 2] *= up
        points[~there] = 0
        self.points = points
        # the turn of every column, and how far out the strip lies there, smoothed: along this outline the roll touches the table
        turn = np.array([np.median(self.turn[there[:, c], c]) if some[c] else np.nan for c in columns])
        turn = np.minimum.accumulate(np.interp(columns, columns[some], turn[some]))
        self.turns = uniform_filter1d(turn, 41, mode="nearest")
        out = np.hypot(points[..., 0], points[..., 1])[there]
        part = np.floor(self.turn[there] * 36).astype(int)
        order = np.argsort(part, kind="stable")
        begin = np.flatnonzero(np.diff(part[order], prepend=-1))
        far = [np.median(q) for q in np.split(out[order], begin[1:])]
        self.steps = (np.arange(part.max() + 2) + 0.5) / 36
        self.far = gaussian_filter1d(np.interp(self.steps, self.steps[part[order][begin]], far), 4, mode="nearest")
        self.rise = np.gradient(self.far, 1 / 36)  # cm a turn
        self.lower = np.interp(columns, columns[some], (len(there) - 1 - there[::-1].argmax(0))[some]).astype(np.float32)
        self.high = (np.mean(points[there][:, 2]) + (rows.mean() - np.arange(len(there))) * CELL).astype(np.float32)
        # heights and angles, in which one looks up what lies further out
        self.wide = np.where(there, np.arctan2(points[..., 1], points[..., 0]) / TURN * 180 % 180, 0).astype(np.int16)
        self.tall = np.where(there, (points[..., 2] - points[there][:, 2].min()) / 0.05, 0).astype(np.int16)
        full = np.flatnonzero(np.bincount(self.turn[self.sure].astype(int)) * CELL**2 >= 0.3)  # turns with some certain papyrus
        self.begin, self.end = (np.searchsorted(-self.turns, -t) * CELL for t in (full[-1] + 1, full[0]))
        self.room = np.zeros_like(points)

    def contact(self, column: float):
        """Unrolled up to here: the turn, the distance from the middle, the place, the way of the strip and the way to the middle."""
        turn = np.interp(column, np.arange(len(self.turns)), self.turns)
        far, rise = np.interp(turn, self.steps, self.far), np.interp(turn, self.steps, self.rise) / TURN
        out = np.array([math.cos(TURN * turn), math.sin(TURN * turn)])  # seen this way every strip winds outwards against the clock
        way = -rise * out - far * np.array([-out[1], out[0]])
        way /= np.linalg.norm(way)
        inwards = np.array([way[1], -way[0]])
        return turn, far, far * out, way, inwards if inwards @ out < 0 else -inwards


@njit(fastmath=True, cache=True)
def place(points, first, fine, begin, touch, way, inwards, over, high, out):
    """Where everything from the column `first` on is. Beyond `fine` columns every second one, and every second row, is enough."""
    for c in range(first, points.shape[1]):
        k = c - first
        if k > fine and (k - fine) % 2:
            continue
        s = (c + 0.5) * CELL
        q = min(max((s - begin) / over, 0.0), 1.0)
        q = q * q * (3 - 2 * q)
        for r in range(0, points.shape[0], 2 if k > fine else 1):
            u, v = points[r, c, 0] - touch[0], points[r, c, 1] - touch[1]
            out[r, c, 0] = (1 - q) * s + q * (u * way[0] + v * way[1] + begin)
            out[r, c, 1] = (1 - q) * high[r] + q * points[r, c, 2]
            out[r, c, 2] = q * (u * inwards[0] + v * inwards[1])


@njit(fastmath=True, cache=True)
def covering(wide, tall, turn, there, first, now, shape):
    """The outermost turn that is still on the roll, by height and angle."""
    out = np.full(shape, -1.0, np.float32)
    for r in range(there.shape[0]):
        for c in range(first, there.shape[1]):
            if there[r, c]:
                out[tall[r, c], wide[r, c]] = max(out[tall[r, c], wide[r, c]], min(turn[r, c], now))
    return out


@njit(fastmath=True, cache=True)
def draw_roll(at, first, fine, there, front, back, turn, cover, wide, tall, lower, eye, axes, focus, light, picture, depth):
    """Everything that is not on the table yet, in small squares, the nearest one last."""
    rows, columns, high, broad = *there.shape, *depth.shape
    px, py, pz, tone = np.empty(4), np.empty(4), np.empty(4), np.empty(4)
    c = first
    while c + 2 < columns:
        step = 1 if c - first < fine else 2
        for r in range(0, rows - step, step):
            if not (there[r, c] and there[r + step, c] and there[r, c + step] and there[r + step, c + step]):
                continue
            corners = at[r, c], at[r, c + step], at[r + step, c + step], at[r + step, c]
            along, up = corners[1] - corners[0], corners[0] - corners[3]
            if (along**2).sum() > 0.0016 * step**2 or (up**2).sum() > 0.0016 * step**2:
                continue  # torn
            n = np.array([along[1] * up[2] - along[2] * up[1], along[2] * up[0] - along[0] * up[2], along[0] * up[1] - along[1] * up[0]])
            n /= math.sqrt((n**2).sum()) + 1e-9
            to = eye - corners[0]
            to /= math.sqrt((to**2).sum())
            written = (n * to).sum() > 0
            n = n if written else -n
            shine = max(0.0, (n * light).sum())
            half = to + light
            if written:
                face, shade, gloss = front, 0.36 + 0.72 * shine, 0.0
            else:
                face, shade, gloss = back, 0.30 + 0.95 * shine, 0.10 * max(0.0, (n * half).sum() / math.sqrt((half**2).sum())) ** 18
            edge = (lower[c] - r) * CELL
            if turn[r, c] < cover[tall[r, c], wide[r, c]] - 0.45:  # something lies further out: light comes in from the end only
                deep = 0.16 + 0.84 * math.exp(-max(edge, 0.0) / 0.30)
                shade, gloss = shade * deep, gloss * deep
            least = 0.65 if edge < 0.035 else 0.0
            tone[0], tone[1], tone[2], tone[3] = face[r, c], face[r, c + step], face[r + step, c + step], face[r + step, c]
            for i in range(4):
                x, y, z = corners[i] - eye
                pz[i] = axes[2, 0] * x + axes[2, 1] * y + axes[2, 2] * z
                px[i] = broad / 2 + focus * (axes[0, 0] * x + axes[0, 1] * y + axes[0, 2] * z) / pz[i]
                py[i] = high / 2 - focus * (axes[1, 0] * x + axes[1, 1] * y + axes[1, 2] * z) / pz[i]
            x0, x1 = max(int(math.floor(px.min())), 0), min(int(math.ceil(px.max())), broad - 1)
            y0, y1 = max(int(math.floor(py.min())), 0), min(int(math.ceil(py.max())), high - 1)
            for j in (1, 2):
                ax, ay, bx, by = px[j] - px[0], py[j] - py[0], px[j + 1] - px[0], py[j + 1] - py[0]
                area = ax * by - bx * ay
                if abs(area) < 1e-9:
                    continue
                for y in range(y0, y1 + 1):
                    for x in range(x0, x1 + 1):
                        dx, dy = x + 0.5 - px[0], y + 0.5 - py[0]
                        a, b = (dx * by - bx * dy) / area, (ax * dy - dx * ay) / area
                        if a >= -0.02 and b >= -0.02 and a + b <= 1.02:
                            z = pz[0] + a * (pz[j] - pz[0]) + b * (pz[j + 1] - pz[0])
                            if z < depth[y, x]:
                                depth[y, x] = z
                                value = max(shade * (tone[0] + a * (tone[j] - tone[0]) + b * (tone[j + 1] - tone[0])) + gloss, least)
                                picture[y, x, 0] = value
                                picture[y, x, 1] = value * (0.94 if written else 0.90)
                                picture[y, x, 2] = value * (0.82 if written else 0.80)
        c += step


@njit(fastmath=True, cache=True)
def draw_table(picture, depth, eye, axes, focus, front, there, begin, far, full, high, light, ruler, zero):
    """The table, the ruler, and the strip as far as it is laid flat. The roll takes away a part of the light."""
    rows, columns, tall, broad = *there.shape, *depth.shape
    for i in range(tall):
        for j in range(broad):
            ray = axes[0] * ((j + 0.5 - broad / 2) / focus) + axes[1] * ((tall / 2 - i - 0.5) / focus) + axes[2]
            if ray[2] >= -1e-4:
                continue
            t = -eye[2] / ray[2]
            x, y = eye[0] + t * ray[0], eye[1] + t * ray[1]
            depth[i, j] = t
            beside = full * min(max((y - high[-1]) / 1.2 + 1.25, 0.0), 1.0) * min(max((high[0] - y) / 1.2 + 1.25, 0.0), 1.0)
            sky = 1 - beside * 0.5 * (1 - math.cos(2 * math.atan(far / (abs(x - begin) + 1e-3))))
            if x > begin:
                sky = min(sky, 1 - beside * 0.55 * min(max(1 - (x - begin - 1.1 * far) / (1.6 * far), 0.0), 1.0))
            glow = 0.45 + 0.75 * math.exp(-((x - begin + 3) ** 2) / 260 - (y - high[0] + 4) ** 2 / 190)
            red, green, blue = 0.118 * glow, 0.110 * glow, 0.104 * glow
            r, c = (high[0] - y) / CELL, x / CELL - 0.5
            if x < begin + 0.02 and 0 <= r < rows - 1 and 0 <= c < columns - 1:
                r0, c0, value, weight = int(r), int(c), 0.0, 0.0
                for m in range(2):
                    for n in range(2):
                        if there[r0 + m, c0 + n]:
                            w = (r - r0 if m else 1 - r + r0) * (c - c0 if n else 1 - c + c0)
                            value, weight = value + w * front[r0 + m, c0 + n], weight + w
                if weight > 0.5:
                    red = value / weight * (0.36 + 0.72 * light[2])
                    green, blue = red * 0.94, red * 0.82
            else:
                m, n = int((high[-1] - 0.35 - y) * RULER), int((x - zero) * RULER) + RULER
                if 0 <= m < ruler.shape[0] and 0 <= n < ruler.shape[1]:
                    red, green, blue = red + 0.55 * ruler[m, n], green + 0.53 * ruler[m, n], blue + 0.50 * ruler[m, n]
            picture[i, j, 0], picture[i, j, 1], picture[i, j, 2] = red * sky, green * sky, blue * sky


def ruler(long: float) -> np.ndarray:
    out = Image.new("L", (int(long * RULER) + 3 * RULER, int(1.1 * RULER)), 0)
    pen, font = ImageDraw.Draw(out), ImageFont.load_default(0.6 * RULER)
    for cm in range(int(long) + 1):
        x = RULER + cm * RULER
        pen.line([(x, 0), (x, RULER * (0.13 if cm % 5 else 0.22 if cm % 10 else 0.34))], fill=150 if cm % 10 else 255, width=2)
        if cm % 10 == 0:
            pen.text((x, 0.38 * RULER), f"{cm} cm", fill=235, font=font, anchor="mt")
    return np.asarray(out, np.float32) / 255


def view(strip: Strip, marks: np.ndarray, begin: float, camera: float, tilt: float, across: float, down: float, size: tuple[int, int]) -> np.ndarray:
    """The strip unrolled up to `begin` (cm from the left end of the canvas), seen from above at an angle of `tilt` degrees."""
    broad, tall = size[0] * 2, size[1] * 2  # drawn twice as large
    tilt, side = math.radians(tilt), math.radians(-8)
    look = np.array([math.sin(side) * math.cos(tilt), math.cos(side) * math.cos(tilt), -math.sin(tilt)])
    right = np.cross(look, [0, 0, 1.0])
    right /= np.linalg.norm(right)
    axes, focus = np.stack([right, np.cross(right, look), look]), broad * BEHIND / across
    eye = np.array([camera, strip.high.mean() + down, 0.5]) - BEHIND * look
    picture, depth = np.zeros((tall, broad, 3), np.float32), np.full((tall, broad), 1e9, np.float32)
    turn, far, touch, way, inwards = strip.contact(begin / CELL)
    first = max(int(begin / CELL) - 1, 0)
    cover = minimum_filter(covering(strip.wide, strip.tall, strip.turn, strip.there, first, turn, (int(strip.tall.max()) + 1, 180)), 3)
    full = min(1.3 * np.mean(cover > 0), 1.0)  # what has holes throws a weaker shadow
    draw_table(picture, depth, eye, axes, focus, strip.front, strip.there, begin, far, full, strip.high, LIGHT, marks, strip.begin)
    fine = int(np.searchsorted(-strip.turns, 2.05 - turn)) - first  # only the two outermost turns are seen from near
    place(strip.points, first, fine, begin, touch, way, inwards, min(0.24 * TURN * far, 1.5), strip.high, strip.room)
    draw_roll(strip.room, first, fine, strip.there, strip.front, strip.back, strip.turn, cover, strip.wide, strip.tall, strip.lower, eye, axes, focus, LIGHT, picture, depth)
    return (np.clip(picture, 0, 1).reshape(size[1], 2, size[0], 2, 3).mean((1, 3)) * 255 + 0.5).astype(np.uint8)


def framing(strip: Strip, tilt: float, size: tuple[int, int]) -> tuple[float, float]:
    """How wide the view must be, seen at this angle, to show the strip, the roll and the ruler, and how far below the middle
    of the strip it is centred, in cm."""
    s, c, far = math.sin(math.radians(tilt)), math.cos(math.radians(tilt)), strip.far.max()
    return 1.1 * ((strip.high[0] - strip.high[-1] + 0.9) * s + 2 * far * c) * size[0] / size[1], 0.7 * (far - 0.5) * c / s - 1.45


def scenes(strip: Strip, starts: list[float] | None, across: float) -> list[tuple[float, float, float]]:
    """Of every scene: from where to where the roll goes, and where the camera stands. It crosses three quarters of the view."""
    long, way = strip.end - strip.begin, 0.78 * across
    if starts is None:
        starts = [0, *(long * s for s in (0.32, 0.55, 0.72) if way < long * s < long - 2 * way)]
    last = max(long - 0.82 * across, 0)
    return [(strip.begin + s, strip.begin + min(s + way, long), strip.begin + s + 0.36 * across) for s in sorted(starts)] + [(strip.begin + last, strip.end, strip.begin + last + 0.40 * across)]


def moment(scene: int, plan: list[tuple], t: float, wide: tuple[float, float], near: tuple[float, float]) -> tuple[float, float, float, float, float]:
    """What `view` is given at time t of a scene, from 0 to 1. `wide` and `near`: the framing from above, and from the front."""
    begin, end, camera = plan[scene]
    if scene == 0:  # the closed roll from the front; then the camera rises, and the roll sets off
        t = max(t - 0.10, 0) / 0.90
        ease, first = t * t * (3 - 2 * t), begin + 0.10 * near[0]
        return begin + t * t * (2 - t) * (end - begin), first + ease * (camera - first), LOW + ease * (HIGH - LOW), *(n + ease * (w - n) for n, w in zip(near, wide))
    if scene == len(plan) - 1:
        t = 1 - (1 - min(t / 0.8, 1)) ** 1.6
    return begin + t * (end - begin), camera, HIGH, *wide


def ready(folder: str, ink: str | None):
    global STRIP, MARKS
    STRIP = Strip(folder, ink)
    MARKS = ruler(STRIP.end - STRIP.begin)


def picture(job: tuple) -> np.ndarray:
    """One picture of the film: a moment of a scene, and where two scenes go over into each other a share of the next one."""
    now, late, share, size, note = job
    out = view(STRIP, MARKS, *now, size)
    if late:
        out = (out * (1 - share) + view(STRIP, MARKS, *late, size) * share + 0.5).astype(np.uint8)
    out = Image.fromarray(out)
    ImageDraw.Draw(out).text((size[0] - 12, 10), note, fill=(125, 118, 108), font=ImageFont.load_default(max(11, size[0] / 80)), anchor="ra")
    return np.asarray(out)


def counted(film, many: int):
    """The same pictures, and now and then a line that says how far it is."""
    for n, shot in enumerate(film, 1):
        if n % 25 == 0:
            print(f"{n} of {many}", flush=True)
        yield shot


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("pages", help="folder that sheetstack-join wrote")
    p.add_argument("out", help="unrolling.webp, a moving picture that repeats, unrolling.mp4, or a folder for the single pictures")
    p.add_argument("--ink", metavar="FOLDER", help="PAGE.png or PAGE.jpg for every page, bright where there is ink")
    p.add_argument("--scenes", nargs="+", type=float, metavar="CM", help="where the scenes before the last one begin")
    p.add_argument("--size", nargs=2, type=int, default=(960, 540), metavar=("WIDTH", "HEIGHT"))
    p.add_argument("--fps", type=float, default=15, help="pictures a second (default 15)")
    p.add_argument("--quality", type=int, help="of .webp from 0 to 100 (default 65), or the crf of .mp4 (default 20)")
    p.add_argument("--note", default="", help="a line in the corner, for example whose scan and whose ink it is")
    p.add_argument("--jobs", type=int, default=1, help="so many pictures at a time; each takes about 1 GB of memory")
    a = p.parse_args()
    ready(a.pages, a.ink)
    many, melt, jobs = round(SECONDS * a.fps), max(round(MELT * a.fps), 1), []
    wide, near = framing(STRIP, HIGH, a.size), framing(STRIP, LOW, a.size)
    plan = scenes(STRIP, a.scenes, wide[0])
    for k in range(len(plan)):  # the beginning of a scene is seen in the one before it, that of the first scene in the last one
        for i in range(melt, many):
            late = i - (many - melt)
            after = moment((k + 1) % len(plan), plan, late / (many - 1), wide, near) if late >= 0 else None
            jobs.append((moment(k, plan, i / (many - 1), wide, near), after, (late + 1) / (melt + 1), tuple(a.size), a.note))
    print(f"{STRIP.end - STRIP.begin:.0f} cm of papyrus, {len(plan)} scenes, {len(jobs)} pictures", flush=True)
    with ProcessPoolExecutor(a.jobs, initializer=ready, initargs=(a.pages, a.ink)) as pool:
        film = counted(pool.map(picture, jobs) if a.jobs > 1 else map(picture, jobs), len(jobs))
        if not os.path.splitext(a.out)[1]:
            os.makedirs(a.out, exist_ok=True)
            for n, shot in enumerate(film):
                Image.fromarray(shot).save(os.path.join(a.out, f"{n:04d}.png"))
            return
        if a.out.endswith(".mp4"):
            command = ["ffmpeg", "-y", "-loglevel", "error", "-f", "rawvideo", "-pix_fmt", "rgb24", "-s", "{}x{}".format(*a.size), "-r", str(a.fps), "-i", "-"]
            command += ["-c:v", "libx264", "-crf", str(a.quality or 20), "-pix_fmt", "yuv420p", "-movflags", "+faststart", a.out]
            with subprocess.Popen(command, stdin=subprocess.PIPE) as writer:
                for shot in film:
                    writer.stdin.write(shot.tobytes())
        else:
            first, *more = (Image.fromarray(shot) for shot in film)
            first.save(a.out, save_all=True, append_images=more, duration=round(1000 / a.fps), loop=0, quality=a.quality or 65, method=4)
    print(f"{a.out}: {len(jobs) / a.fps:.0f} seconds, {os.path.getsize(a.out) / 1e6:.1f} MB")


if __name__ == "__main__":
    main()
