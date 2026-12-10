"""Doubtful sites that matter: where an ancestor's uncertain residues sit in the fold.

Most uncertain sites of a reconstruction are on the surface, where a wrong call seldom
changes what the protein does (Eick et al. 2017 make that argument for robustness). The
ones worth an experiment are the exceptions: doubtful sites in the core, at an interface
with another chain, or beside a ligand. This module finds them (`rows`), with the
runner-up state that an AltAll reconstruction or a library would try, and draws every
site's probability against its burial (`plot`), so the exceptions show at a glance.

Pure: sites (`mapping.Site`), places (`environment.Place`) and each column's runner-up
state come in; nothing is read here.
"""

from collections.abc import Sequence
from dataclasses import dataclass, field

from phylobot.structures import environment, mapping

DOUBTFUL = 0.8
REGION_COLOURS = {  # Okabe-Ito, as the page's other categorical colours
    environment.CORE: "#0072b2",
    environment.SURFACE: "#e69f00",
    environment.INTERFACE: "#009e73",
}
REGION_LABELS = {
    environment.CORE: "Core",
    environment.SURFACE: "Surface",
    environment.INTERFACE: "Interface",
}


@dataclass(frozen=True)
class Row:
    column: int  # from 0
    key: str
    residue: str  # "A HIS 87"
    own: str  # the structure's own residue there (one letter)
    state: str
    pp: float
    alternative: str  # the runner-up state ("" if none)
    alternative_pp: float
    place: environment.Place
    reasons: tuple[str, ...]  # why it matters: "core", "interface", "HEM 3.2 Å"

    @property
    def rank(self) -> tuple[int, float]:
        """Beside a ligand first, then interfaces, then the core; least sure first."""
        order = 0 if self.place.near_ligand else 1 if self.place.partners else 2
        return (order, self.pp)


def matters(place: environment.Place) -> tuple[str, ...]:
    """Why a site in this place matters, if it does."""
    reasons = []
    if place.near_ligand:
        reasons.append(f"{place.ligand_name} {place.distance:.1f} Å")
    if place.region == environment.INTERFACE:
        reasons.append("interface with " + ", ".join(place.partners))
    elif place.region == environment.CORE:
        reasons.append("core")
    return tuple(reasons)


def rows(
    sites: Sequence[mapping.Site],
    places: dict[str, environment.Place],
    alternatives: Sequence[tuple[str, float]] | None,
    threshold: float = DOUBTFUL,
) -> list[Row]:
    """The doubtful sites (the ancestor's state under `threshold`) that are buried, at an
    interface or beside a ligand, most telling first."""
    out = []
    for site in sites:
        if site.pp is None or site.pp >= threshold or site.column is None:
            continue
        place = places.get(site.key)
        if place is None:
            continue
        reasons = matters(place)
        if not reasons:
            continue
        alt, alt_pp = ("", 0.0)
        if alternatives is not None and site.column < len(alternatives):
            alt, alt_pp = alternatives[site.column]
        r = site.residue
        out.append(
            Row(
                site.column,
                site.key,
                f"{site.chain} {r.name} {r.label}",
                r.aa,
                site.state,
                site.pp,
                alt,
                alt_pp,
                place,
                reasons,
            )  # fmt: skip
        )
    return sorted(out, key=lambda row: row.rank)


# ---------------------------------------------------------------------------------------
# The figure: probability against burial


@dataclass
class Dot:
    x: float
    y: float
    colour: str
    ring: bool  # beside a ligand
    column: int
    title: str


@dataclass
class Plot:
    width: int = 520
    height: int = 300
    left: int = 62
    right: int = 16
    top: int = 14
    bottom: int = 44
    dots: list[Dot] = field(default_factory=list)
    x_ticks: list[dict[str, object]] = field(default_factory=list)
    y_ticks: list[dict[str, object]] = field(default_factory=list)
    threshold_y: float = 0.0
    core_x: float = 0.0
    legend: list[tuple[str, str]] = field(default_factory=list)
    counts: dict[str, tuple[int, int]] = field(default_factory=dict)  # region: (doubtful, all)

    @property
    def plot_right(self) -> int:
        return self.width - self.right

    @property
    def plot_bottom(self) -> int:
        return self.height - self.bottom


def plot(
    sites: Sequence[mapping.Site],
    places: dict[str, environment.Place],
    threshold: float = DOUBTFUL,
) -> Plot | None:
    """One dot per reconstructed residue: its burial (RSA, across) against the ancestor's
    probability (up), coloured by region, ringed beside a ligand."""
    found = [
        (s, places[s.key])
        for s in sites
        if s.pp is not None and s.column is not None and s.key in places
        and places[s.key].rsa is not None and places[s.key].region
    ]  # fmt: skip
    if len(found) < 5:
        return None
    out = Plot()
    w = out.plot_right - out.left
    h = out.plot_bottom - out.top

    def x(rsa: float) -> float:
        return out.left + min(max(rsa, 0.0), 1.0) * w

    def y(pp: float) -> float:
        return out.plot_bottom - min(max(pp, 0.0), 1.0) * h

    out.x_ticks = [{"x": x(t / 4), "label": f"{t * 25}%"} for t in range(5)]
    out.y_ticks = [{"y": y(t / 4), "label": f"{t / 4:g}"} for t in range(5)]
    out.threshold_y = y(threshold)
    out.core_x = x(environment.CORE_RSA)
    for site, place in found:
        assert site.pp is not None and place.rsa is not None and site.column is not None
        r = site.residue
        title = (
            f"{site.chain} {r.name} {r.label} · column {site.column + 1} · {site.state} "
            f"(probability {site.pp:.2f}) · {place.describe()}"
        )
        out.dots.append(
            Dot(
                x(place.rsa),
                y(site.pp),
                REGION_COLOURS[place.region],
                place.near_ligand,
                site.column,
                title,
            )  # fmt: skip
        )
        doubtful, every = out.counts.get(place.region, (0, 0))
        out.counts[place.region] = (doubtful + (site.pp < threshold), every + 1)
    out.counts = {region: out.counts[region] for region in REGION_COLOURS if region in out.counts}
    out.legend = [
        (REGION_LABELS[region], colour)
        for region, colour in REGION_COLOURS.items()
        if region in out.counts
    ]
    return out
