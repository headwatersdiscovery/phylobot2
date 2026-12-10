"""The "Sequence on the structure" strip as a figure: an SVG file, wrapped into lines.

On the page the strip is one scrolling row of HTML cells; a download wants something
that fits a page, so the same cells are laid out `WRAP` to a line, every track kept
(helix / strand, where, the structure's residue, the sequences, the other states).
Colours are attributes in the light values, so the file looks the same anywhere.

Pure: the panel's cells come in (as `structure_views.board` builds them), text goes out.
"""

from collections.abc import Sequence
from dataclasses import dataclass
from html import escape
from typing import Any

from phylobot.structures import colours, doubt

WRAP = 50  # cells to a line
CELL = 13  # width of a cell
ROW = 16  # height of a residue row
THIN = 10  # height of the helix / strand and where rows
TICKS = 12  # the residue numbers above each line
GAP = 14  # between lines
INK = "#1d2330"
MUTED = "#6b7280"
FONT = "ui-monospace, SFMono-Regular, Menlo, Consolas, monospace"


@dataclass(frozen=True)
class Tracks:
    """Which rows the strip has, and their names, top to bottom."""

    structure: str  # the structure's label
    first: str
    second: str  # "" with one sequence
    painted: str
    secondary: bool
    secondary_note: str  # "*" when worked out from the C-alphas
    measured: bool
    other_rows: int
    which: str  # "a" or "b": which sequence the panel paints


def _text(x: float, y: float, text: str, size: float = 10, **attributes: str) -> str:
    extra = "".join(f' {k.replace("_", "-")}="{escape(v)}"' for k, v in attributes.items())
    return f'<text x="{x:g}" y="{y:g}" font-size="{size:g}"{extra}>{escape(text)}</text>'


def _rect(x: float, y: float, w: float, h: float, fill: str, opacity: str = "") -> str:
    faded = f' fill-opacity="{opacity}"' if opacity else ""
    return f'<rect x="{x:g}" y="{y:g}" width="{w:g}" height="{h:g}" fill="{fill}"{faded}/>'


def _cell(x: float, y: float, height: float, fill: str, letter: str, title: str = "") -> str:
    out = ""
    if fill:
        out += (
            f'<rect x="{x:g}" y="{y:g}" width="{CELL - 1}" height="{height - 1:g}" fill="{fill}"/>'
        )
    if letter:
        ink = colours.text_colour(fill) if fill else INK
        out += _text(x + (CELL - 1) / 2, y + height - 4.5, letter, 10, text_anchor="middle",
                     fill=ink)  # fmt: skip
    if title and out:
        out = f"<g><title>{escape(title)}</title>{out}</g>"
    return out


def svg(cells: Sequence[dict[str, Any]], tracks: Tracks, title: str) -> str:
    """The strip as a standalone SVG document."""
    units: list[tuple[str, Any]] = []  # ("site", cell) or ("between", Between)
    for cell in cells:
        units.append(("site", cell))
        if cell.get("between"):
            units.append(("between", cell["between"]))
    names = ["", *(["Helix / strand" + tracks.secondary_note] if tracks.secondary else []),
             *(["Where"] if tracks.measured else []), tracks.structure, tracks.first,
             *([tracks.second] if tracks.second else [])]  # fmt: skip
    if tracks.other_rows:
        names.append(f"{tracks.painted}: other" if tracks.second else "Other states")
    left = min(170, 12 + 6.2 * max(len(n) for n in names))
    heights = [TICKS]
    if tracks.secondary:
        heights.append(THIN)
    if tracks.measured:
        heights.append(THIN + 2)
    heights += [ROW] * (2 + bool(tracks.second))
    other_top = sum(heights) + (4 if tracks.other_rows else 0)
    block = other_top + ROW * tracks.other_rows
    lines = [units[i : i + WRAP] for i in range(0, len(units), WRAP)] or [[]]
    width = int(left + CELL * min(WRAP, max(len(units), 1)) + 10)
    top = 26
    key_top = top + len(lines) * (block + GAP) + 4
    height = int(key_top + 22)

    out = [_text(4, 16, title, 12, fill=INK, font_family="system-ui, sans-serif")]
    for n, line in enumerate(lines):
        y0 = top + n * (block + GAP)
        # The rows' names, then the cells, column by column.
        y = y0
        for name, h in zip(names, heights, strict=False):
            if name:
                out.append(_text(left - 6, y + h - 4, name, 9 if h < ROW else 10,
                                 text_anchor="end", fill=MUTED if h < ROW else INK))  # fmt: skip
            y += h
        if tracks.other_rows:
            out.append(_text(left - 6, y0 + other_top + ROW - 4, names[-1], 10,
                             text_anchor="end", fill=MUTED))  # fmt: skip
        for i, (kind, unit) in enumerate(line):
            x = left + i * CELL
            y = y0
            if kind == "site":
                residue = unit["site"].residue
                if unit.get("tick") or (n == 0 and i == 0):
                    out.append(_text(x, y + TICKS - 3, residue.label, 8, fill=MUTED))
            y += TICKS
            if tracks.secondary:
                ss = unit.get("ss", "") if kind == "site" else ""
                if ss in ("H", "E"):
                    inset = 1.5 if ss == "H" else 3.2
                    opacity = ".6" if ss == "H" else ".4"
                    out.append(_rect(x, y + inset, CELL, THIN - 2 * inset, INK, opacity))
                y += THIN
            if tracks.measured:
                place = unit.get("place") if kind == "site" else None
                if place is not None and place.region:
                    fill = doubt.REGION_COLOURS[place.region]
                    out.append(_rect(x, y + 1, CELL - 1, THIN - 1, fill, ".85"))
                    if place.near_ligand:
                        cx, cy = x + (CELL - 1) / 2, y + 1 + (THIN - 1) / 2
                        out.append(f'<circle cx="{cx:g}" cy="{cy:g}" r="2.5" fill="{INK}" '
                                   'stroke="#ffffff" stroke-width="1"/>')  # fmt: skip
                y += THIN + 2
            if kind == "site":
                site = unit["site"]
                out.append(_cell(x, y, ROW, "", site.residue.aa))
                y += ROW
                colour = unit.get("colour", "")
                for which, state in (("a", unit["a"]), ("b", unit["b"]))[: 1 + bool(tracks.second)]:
                    fill = colour if colour and (tracks.which == which or site.change) else ""
                    out.append(_cell(x, y, ROW, fill, state or "·"))
                    y += ROW
                y = y0 + other_top
                for tile in unit.get("others", []):
                    if tile:
                        out.append(_cell(x, y, ROW, tile["colour"], tile["state"], tile["tip"]))
                    y += ROW
            else:
                y += ROW
                counts = (
                    (unit.count, unit.other) if tracks.which == "a" else (unit.other, unit.count)
                )
                for count in counts[: 1 + bool(tracks.second)]:
                    out.append(f'<rect x="{x:g}" y="{y:g}" width="{CELL - 1}" height="{ROW - 1}" '
                               f'fill="{colours.INSERTION}"/>')  # fmt: skip
                    out.append(_text(x + (CELL - 1) / 2, y + ROW - 5, f"+{count}", 7,
                                     text_anchor="middle", fill=INK))  # fmt: skip
                    y += ROW
    # The key.
    x = 4.0
    y = key_top
    items: list[str] = []
    if tracks.secondary:
        items.append(
            f'<rect x="{x}" y="{y + 3}" width="16" height="7" fill="{INK}" fill-opacity=".6"/>'
        )
        items.append(_text(x + 20, y + 10, "Helix", 10, fill=INK))
        x += 58
        items.append(_rect(x, y + 4.7, 16, 3.6, INK, ".4"))
        items.append(_text(x + 20, y + 10, "Strand", 10, fill=INK))
        x += 64
    if tracks.measured:
        for region, label in doubt.REGION_LABELS.items():
            items.append(f'<rect x="{x}" y="{y + 2}" width="10" height="10" '
                         f'fill="{doubt.REGION_COLOURS[region]}" fill-opacity=".85"/>')  # fmt: skip
            items.append(_text(x + 14, y + 10, label, 10, fill=INK))
            x += 22 + 6.2 * len(label)
        items.append(f'<circle cx="{x + 5}" cy="{y + 7}" r="2.5" fill="{INK}"/>')
        items.append(_text(x + 14, y + 10, "Near a ligand", 10, fill=INK))
        x += 104
    items.append(f'<rect x="{x}" y="{y + 2}" width="10" height="10" fill="{colours.INSERTION}"/>')
    items.append(_text(x + 14, y + 10, "Residues the structure has no place for", 10, fill=INK))
    out += items
    width = max(width, int(x + 14 + 6.2 * 40))
    head = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {height}" '
        f'width="{width}" height="{height}" font-family="{FONT}">',
        f'<rect width="{width}" height="{height}" fill="#ffffff"/>',
    ]
    return "\n".join([*head, *out, "</svg>"])
