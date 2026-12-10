"""The summary's figure: where each kind of site falls, as bars of one length.

One bar for the chain's own residues (the background), then one per category of marked
site (changes, sites that differ from the structure, uncertain sites), each split into
core, surface and interface in proportion. Guides drop from the background's boundaries
through every bar, so a category that leans to a region shows as a boundary that moves.
Beside the bars, for each ligand, the share of each bar's sites within reach of it, with
the background's share as a reference line.

Pure: the rows of `environment.tally` come in; the template draws what comes out.
"""

from collections.abc import Sequence
from dataclasses import dataclass, field

from phylobot.structures import colours, doubt, environment

REGIONS = (environment.CORE, environment.SURFACE, environment.INTERFACE)
MAX_LIGANDS = 2  # columns of ligand shares; more would crowd the figure


@dataclass
class Segment:
    x: float
    width: float
    colour: str
    text: str  # the count, where it fits
    text_colour: str
    enriched: bool
    title: str


@dataclass
class Share:
    """One bar's share within reach of one ligand."""

    x: float
    width: float
    text: str
    enriched: bool
    title: str

    @property
    def text_x(self) -> float:
        return self.x + self.width + 5


@dataclass
class Bar:
    label: str
    total: int
    y: float
    segments: list[Segment] = field(default_factory=list)
    shares: list[Share] = field(default_factory=list)


@dataclass
class LigandColumn:
    name: str
    x: float
    width: float
    reference_x: float  # the background's share
    reference: str


@dataclass
class Figure:
    width: int = 680
    label_width: int = 190
    bar_left: int = 196
    bar_width: int = 300
    bar_height: int = 20
    gap: int = 12
    top: int = 30
    height: int = 0
    bars: list[Bar] = field(default_factory=list)
    guides: list[float] = field(default_factory=list)  # x of the background's boundaries
    ligands: list[LigandColumn] = field(default_factory=list)
    legend: list[tuple[str, str]] = field(default_factory=list)

    @property
    def any_enriched(self) -> bool:
        return any(
            any(s.enriched for s in b.segments) or any(s.enriched for s in b.shares)
            for b in self.bars
        )

    @property
    def bar_right(self) -> int:
        return self.bar_left + self.bar_width

    @property
    def bottom(self) -> float:
        return self.height - 6


def figure(
    rows: Sequence[environment.Tally], categories: Sequence[tuple[str, str, int]]
) -> Figure | None:
    """The figure for one panel, or None without regions to divide."""
    regions = {row.key: row for row in rows if row.key in REGIONS}
    ligands = [row for row in rows if row.key.startswith("ligand:")][:MAX_LIGANDS]
    background = sum(row.sites for row in regions.values())
    if not background:
        return None
    out = Figure()
    if not ligands:
        out.width = out.bar_right + 70
    column_width = 110
    for i, row in enumerate(ligands):
        left = out.bar_right + 80 + i * (column_width + 30)
        share = row.sites / background
        out.ligands.append(LigandColumn(row.key.split(":", 1)[1], left, column_width, 0.0,
                                        f"{share:.0%}"))  # fmt: skip
    if ligands:
        out.width = int(out.ligands[-1].x + column_width + 46)

    # The largest share drawn sets the ligand columns' scale, so a small one still shows.
    def shares_of(counts: dict[str, int], total: int) -> list[float]:
        return [counts.get(row.key, 0) / total if total else 0.0 for row in ligands]

    lines: list[tuple[str, int, dict[str, int], dict[str, environment.Count | None]]] = [
        ("All residues", background, {k: r.sites for k, r in regions.items()},
         dict.fromkeys(regions)),
    ]  # fmt: skip
    for key, label, _total in categories:
        by_region = {k: r.counts[key].observed for k, r in regions.items()}
        found: dict[str, environment.Count | None] = {k: r.counts[key] for k, r in regions.items()}
        for row in ligands:
            by_region[row.key] = row.counts[key].observed
            found[row.key] = row.counts[key]
        total = sum(by_region[k] for k in regions)
        lines.append((label, total, by_region, found))
    for row in ligands:
        lines[0][2][row.key] = row.sites
    scale = max(
        [0.1] + [s for _label, total, counts, _found in lines for s in shares_of(counts, total)]
    )
    scale = min(1.0, -(-scale * 10 // 1) / 10)  # up to the next tenth

    for i, (label, total, counts, found) in enumerate(lines):
        bar = Bar(label, total, out.top + i * (out.bar_height + out.gap))
        x = float(out.bar_left)
        for region in REGIONS:
            if region not in regions:
                continue
            n = counts.get(region, 0)
            width = out.bar_width * n / total if total else 0.0
            colour = doubt.REGION_COLOURS[region]
            count = found.get(region)
            what = "residues" if count is None else f"of these {total} sites"
            title = f"{doubt.REGION_LABELS[region]}: {n} {what}"
            if total:
                title += f" ({n / total:.0%})"
            if count is not None:
                title += f"; {count.expected:.1f} expected"
            bar.segments.append(
                Segment(x, width, colour, str(n) if width >= 22 else "",
                        colours.text_colour(colour), bool(count and count.enriched), title)
            )  # fmt: skip
            x += width
        for column, row in zip(out.ligands, ligands, strict=True):
            n = counts.get(row.key, 0)
            share = n / total if total else 0.0
            count = found.get(row.key)
            title = f"Within {environment.NEAR:g} Å of {column.name}: {n} of {total}"
            if count is not None:
                title += f"; {count.expected:.1f} expected"
            bar.shares.append(
                Share(column.x, column.width * share / scale, f"{share:.0%}",
                      bool(count and count.enriched), title)
            )  # fmt: skip
        out.bars.append(bar)
    for column, row in zip(out.ligands, ligands, strict=True):
        column.reference_x = column.x + column.width * (row.sites / background) / scale
    first = out.bars[0]
    out.guides = [s.x + s.width for s in first.segments[:-1]]
    out.height = int(out.top + len(lines) * (out.bar_height + out.gap) + 4)
    out.legend = [
        (doubt.REGION_LABELS[region], doubt.REGION_COLOURS[region])
        for region in REGIONS
        if region in regions
    ]
    return out
