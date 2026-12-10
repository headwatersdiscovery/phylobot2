"""The Work Estimate page's figure: how the estimate compares with what jobs used.

Two panels from the jobs the calibration learns from (`workload.calibration_jobs`):
a scatter of estimated work units against the CPU time each job used (log scales, so
"twice the estimate" is the same distance anywhere), with the calibration's line and
lines at 2x and 1/2 of it; and a histogram of used / expected, in half-octave bins,
centred on 1 by construction (the calibration is the median ratio). Colour is the job's
kind, in My usage's slots (`usage.KINDS`), so the two pages agree.

Geometry only, for server-drawn SVG (as `usage`); the template draws it. Nothing here
names another user's job: the view decides what a point's tooltip may say.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

from phylobot import usage, workload

WIDTH, HEIGHT = 400, 300
LEFT, RIGHT, TOP, BOTTOM = 58, 386, 26, 262  # the plot area, in viewBox units
WITHIN = 2.0  # the band the figure and its sentence count as close
TIME_TICKS = [(1, "1 s"), (10, "10 s"), (60, "1 min"), (600, "10 min"), (3600, "1 h"),
              (36000, "10 h"), (360000, "100 h"), (3600000, "1000 h")]  # fmt: skip
BINS_PER_OCTAVE = 2


@dataclass
class Point:
    x: float
    y: float
    slot: int
    name: str  # the job's name, or its kind where the viewer may not see it named
    kind: str  # the kind's label
    units: float
    used: str
    ratio: float  # used / expected

    @property
    def value(self) -> str:  # the tooltip's first line
        return self.name

    @property
    def label(self) -> str:  # its second
        ratio = ratio_label(round(self.ratio, 2))
        return f"{self.kind} · {self.units:,.1f} units, used {self.used} ({ratio} expected)"


@dataclass
class Bar:
    x: float
    y: float
    width: float
    height: float
    slot: int
    value: str
    label: str


@dataclass
class Line:
    x1: float
    y1: float
    x2: float
    y2: float
    main: bool  # the calibration's own line (the others are WITHIN x and 1/WITHIN x)


@dataclass
class Figure:
    points: list[Point] = field(default_factory=list)
    lines: list[Line] = field(default_factory=list)
    xticks: list[tuple[float, str]] = field(default_factory=list)
    yticks: list[tuple[float, str]] = field(default_factory=list)
    bars: list[Bar] = field(default_factory=list)
    hxticks: list[tuple[float, str]] = field(default_factory=list)
    hyticks: list[tuple[float, str]] = field(default_factory=list)
    one_x: float = 0.0  # the histogram's 1x line
    band: tuple[float, float] = (0.0, 0.0)  # its 1/2x-2x band, x from and to
    kinds: list[tuple[str, int]] = field(default_factory=list)  # (label, slot) shown
    jobs: int = 0
    within: int = 0  # jobs within WITHIN x either way
    quartiles: tuple[float, float] = (1.0, 1.0)  # of used / expected
    width: int = WIDTH
    height: int = HEIGHT
    left: int = LEFT
    right: int = RIGHT
    top: int = TOP
    bottom: int = BOTTOM
    plot_width: int = RIGHT - LEFT
    plot_height: int = BOTTOM - TOP
    tick_x: int = LEFT - 6  # the y axis' labels end here
    xlabel_y: int = BOTTOM + 18
    title_y: int = 12  # the y axis' name, above the plot from its left edge
    caption_y: int = HEIGHT - 4  # the x axis' name

    @property
    def band_width(self) -> float:
        return self.band[1] - self.band[0]


def units_label(value: float) -> str:
    if value >= 1000:
        return f"{value / 1000:g}k"
    return f"{value:g}"


def ratio_label(ratio: float) -> str:
    return f"{ratio:g}×" if ratio >= 1 else f"1/{1 / ratio:g}×"


def quartile(values: list[float], q: float) -> float:
    ordered = sorted(values)
    position = (len(ordered) - 1) * q
    low, high = math.floor(position), math.ceil(position)
    return ordered[low] + (ordered[high] - ordered[low]) * (position - low)


def scale(lo: float, hi: float, a: float, b: float):  # type: ignore[no-untyped-def]
    span = (hi - lo) or 1.0
    return lambda v: a + (v - lo) / span * (b - a)


def figure(jobs: list[workload.Calibrated], seconds_per_unit: float,
           describe: dict[str, str]) -> Figure:  # fmt: skip
    """`describe`: job ID -> name, for the jobs the viewer may see named; the others
    show only their kind and figures."""
    out = Figure(jobs=len(jobs))
    if not jobs:
        return out
    slots = {key: slot for key, (_, slot) in usage.KINDS.items()}
    labels = {key: label for key, (label, _) in usage.KINDS.items()}
    kinds = [usage.kind_of(c.job.params or {}) for c in jobs]
    ratios = [c.ratio / seconds_per_unit for c in jobs]
    out.within = sum(1 / WITHIN <= r <= WITHIN for r in ratios)
    out.quartiles = (quartile(ratios, 0.25), quartile(ratios, 0.75))
    out.kinds = [(labels[k], slots[k]) for k in usage.KINDS if k in kinds]

    # Scatter: log10 units across, log10 CPU-seconds up; the diagonal's band always shows.
    xs = [math.log10(c.units) for c in jobs]
    ys = [math.log10(float(c.job.cpu_seconds or 0)) for c in jobs]
    k = math.log10(seconds_per_unit)
    x_lo, x_hi = math.floor(min(xs)), math.ceil(max(xs))
    if x_hi == x_lo:
        x_hi += 1
    y_lo = math.floor(min(min(ys), x_lo + k - math.log10(WITHIN)))
    y_hi = math.ceil(max(max(ys), x_hi + k + math.log10(WITHIN)))
    sx, sy = scale(x_lo, x_hi, LEFT, RIGHT), scale(y_lo, y_hi, BOTTOM, TOP)
    out.xticks = [(sx(e), units_label(10.0**e)) for e in range(x_lo, x_hi + 1)]
    out.yticks = [(sy(math.log10(s)), text) for s, text in TIME_TICKS
                  if y_lo <= math.log10(s) <= y_hi]  # fmt: skip
    for factor in (1.0, WITHIN, 1 / WITHIN):
        shift = k + math.log10(factor)
        # Clip y = x + shift to the plot: enter at the left or bottom, leave right or top.
        a = max(x_lo, y_lo - shift)
        b = min(x_hi, y_hi - shift)
        if b <= a:
            continue
        out.lines.append(Line(sx(a), sy(a + shift), sx(b), sy(b + shift), factor == 1.0))
    for c, kind, x, y, r in zip(jobs, kinds, xs, ys, ratios, strict=True):
        name = describe.get(str(c.job.id), "Another user's job")
        used = format_seconds(float(c.job.cpu_seconds or 0))
        out.points.append(Point(sx(x), sy(y), slots[kind], name, labels[kind], c.units, used, r))

    # Histogram of log2(used / expected), half-octave bins, stacked by kind.
    bins = [math.floor(math.log2(r) * BINS_PER_OCTAVE) for r in ratios]
    b_lo, b_hi = min(min(bins), -2 * BINS_PER_OCTAVE), max(max(bins), 2 * BINS_PER_OCTAVE - 1)
    counts: dict[int, dict[str, int]] = {b: {} for b in range(b_lo, b_hi + 1)}
    for b, kind in zip(bins, kinds, strict=True):
        counts[b][kind] = counts[b].get(kind, 0) + 1
    tallest = max(sum(c.values()) for c in counts.values())
    step = 1 if tallest <= 6 else 2 if tallest <= 12 else 5 if tallest <= 30 else 10
    top_count = math.ceil(tallest / step) * step
    hx = scale(b_lo, b_hi + 1, LEFT, RIGHT)
    hy = scale(0, top_count, BOTTOM, TOP)
    out.hyticks = [(hy(n), str(n)) for n in range(0, top_count + 1, step)]
    octaves = range(math.ceil(b_lo / BINS_PER_OCTAVE), math.floor((b_hi + 1) / BINS_PER_OCTAVE) + 1)
    every = 1 if len(octaves) <= 7 else 2  # labels about 45 units wide at most
    out.hxticks = [(hx(o * BINS_PER_OCTAVE), ratio_label(2.0**o)) for o in octaves
                   if o % every == 0]  # fmt: skip
    out.one_x = hx(0)
    out.band = (hx(-BINS_PER_OCTAVE), hx(BINS_PER_OCTAVE))
    gap = 2.0
    for b, by_kind in counts.items():
        low, high = 2.0 ** (b / BINS_PER_OCTAVE), 2.0 ** ((b + 1) / BINS_PER_OCTAVE)
        span = f"{low:.2g}–{high:.2g}× the estimate"
        base = 0
        for kind in usage.KINDS:
            n = by_kind.get(kind, 0)
            if not n:
                continue
            y0, y1 = hy(base), hy(base + n)
            top_gap = gap if base + n < sum(by_kind.values()) else 0.0
            jobs_text = f"{n} job{'s' if n != 1 else ''}"
            out.bars.append(Bar(hx(b) + gap / 2, y1 + top_gap, hx(b + 1) - hx(b) - gap,
                                max(y0 - y1 - top_gap, 1.0), slots[kind], jobs_text,
                                f"{labels[kind]}, {span}"))  # fmt: skip
            base += n
    return out


def format_seconds(total: float) -> str:
    from phylobot.templatetags.phylobot_extras import duration

    return duration(total)
