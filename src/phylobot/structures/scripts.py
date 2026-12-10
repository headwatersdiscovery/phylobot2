"""A panel of the structure page as scripts for PyMOL and ChimeraX.

The page is a place to find things, not the best place to look at them: a reader who has
found the sites that matter takes them to their own viewer. Each panel downloads as a ZIP
of the structure file, a PyMOL script (`.pml`), a ChimeraX script (`.cxc`) and a table of
every residue (`sites.tsv`). The scripts colour residues as the page does and name the
sites worth looking at as selections, in the structure's own residue numbering, so
nobody translates alignment columns by hand.

Pure: everything comes in as `Row`s, decided by the page. Nothing from the structure file
reaches a script except chain identifiers and residue numbers, which `structures.pdb` has
already held to letters, digits and insertion codes; labels are made of residue letters
and column numbers only. Text the user wrote (an ancestor's name) goes into comments,
cleaned to one printable line.
"""

from collections.abc import Sequence
from dataclasses import dataclass

from phylobot.structures.doubt import DOUBTFUL  # below it a reconstructed residue is uncertain

STRUCTURE = "structure"  # the file's name in the ZIP, before its extension

# Selection names, the same in both programs.
SELECTIONS = {
    "pb_changes": "sites that differ between the page's two sequences",
    "pb_differs": "sites where the ancestor differs from this structure's own residue",
    "pb_uncertain": f"reconstructed residues with posterior probability below {DOUBTFUL:g}",
    "pb_uncertain_matters": "uncertain sites in the core, at an interface or beside a ligand",
    "pb_absent": "sites where the ancestor has no residue (a gap)",
    "pb_unmapped": "residues outside the job's alignment",
    "pb_near_ligand": "residues within 5 A of a ligand (crystallisation additives left out)",
}


@dataclass(frozen=True)
class Row:
    """One residue of the structure, as the page sees it."""

    chain: str
    number: int
    icode: str
    name: str  # three-letter name in the file
    colour: str  # "#rrggbb", the page's colour in its scheme
    column: int | None  # from 0
    state: str = ""  # the painted sequence's residue at the column ("-" for none)
    pp: float | None = None
    other: str = ""  # the second sequence's residue, when two are compared
    other_pp: float | None = None
    label: str = ""  # the page's label for a marked site: K300R
    selections: tuple[str, ...] = ()  # keys of SELECTIONS
    order: int = -1  # the residue's place in the file (-1: unknown, never part of a range)
    region: str = ""  # core | surface | interface (structures.environment)
    rsa: float | None = None
    ligand: str = ""  # the nearest ligand ("HEM A142")
    distance: float | None = None  # to it, in angstroms


@dataclass(frozen=True)
class Header:
    """What the scripts say about where they came from (comments only)."""

    title: str  # "Node12 on 2DN2"
    scheme: str  # the colour scheme in words
    job: str
    combination: str
    file_format: str  # pdb | cif

    @property
    def file_name(self) -> str:
        return f"{STRUCTURE}.{self.file_format}"


def clean(text: str) -> str:
    """User text made safe for a comment line in either script."""
    kept = "".join(c if c.isprintable() and c not in "\r\n" else " " for c in text)
    return " ".join(kept.split())[:200]


BLANK = "_"  # structures.pdb's name for a chain the file leaves blank
PER_LINE = 150  # residue terms per command, so no line is enormous


def _pymol_chain(chain: str) -> str:
    return 'chain ""' if chain == BLANK else f"chain {chain}"


def _chimerax_chain(chain: str) -> str:
    return "" if chain == BLANK else f"/{chain}"


def _pymol_number(number: int) -> str:
    # PyMOL reads a leading minus as a range unless it is escaped.
    return f"\\{number}" if number < 0 else str(number)


def _runs(rows: Sequence[Row]) -> list[tuple[Row, Row]]:
    """Rows as runs of residues that follow each other in the file with consecutive
    numbers (no insertion codes, nothing negative), so a run can be written "84-257"
    without taking in a residue between them that is not in `rows`."""
    runs: list[tuple[Row, Row]] = []
    for row in rows:
        if runs:
            first, last = runs[-1]
            if (
                last.order >= 0
                and row.order == last.order + 1
                and row.number == last.number + 1
                and not row.icode
                and not last.icode
                and last.number >= 0
            ):
                runs[-1] = (first, row)
                continue
        runs.append((row, row))
    return runs


def _terms(rows: Sequence[Row], pymol: bool) -> list[tuple[str, str]]:
    """(chain, residue term) for every run: "52A", "84-257", PyMOL's "\\-3"."""
    out = []
    for first, last in _runs(rows):
        if pymol:
            term = _pymol_number(first.number) + first.icode
        else:
            term = f"{first.number}{first.icode}"
        if last is not first:
            term += f"-{last.number}"
        out.append((first.chain, term))
    return out


def _by_chain(terms: Sequence[tuple[str, str]]) -> dict[str, list[str]]:
    found: dict[str, list[str]] = {}
    for chain, term in terms:
        found.setdefault(chain, []).append(term)
    return found


def _pymol_spec(terms: Sequence[tuple[str, str]]) -> str:
    parts = [
        f"({_pymol_chain(chain)} and resi {'+'.join(of_chain)})"
        for chain, of_chain in _by_chain(terms).items()
    ]
    return " or ".join(parts) if parts else "none"


def _chimerax_spec(terms: Sequence[tuple[str, str]]) -> str:
    return " ".join(
        f"{_chimerax_chain(chain)}:{','.join(of_chain)}"
        for chain, of_chain in _by_chain(terms).items()
    )


def _chunks(terms: list[tuple[str, str]]) -> list[list[tuple[str, str]]]:
    return [terms[i : i + PER_LINE] for i in range(0, len(terms), PER_LINE)]


def pymol_spec(rows: Sequence[Row]) -> str:
    """`(chain A and resi 1-4+52A) or (chain B and resi 7)`, or `none`."""
    return _pymol_spec(_terms(rows, pymol=True))


def chimerax_spec(rows: Sequence[Row]) -> str:
    """`/A:1-4,52A /B:7`, or "" for nothing."""
    return _chimerax_spec(_terms(rows, pymol=False))


def _pymol_resi(row: Row) -> str:
    return _pymol_number(row.number) + row.icode


def _chimerax_resi(row: Row) -> str:
    return f"{row.number}{row.icode}"


def _by_colour(rows: Sequence[Row]) -> dict[str, list[Row]]:
    found: dict[str, list[Row]] = {}
    for row in rows:
        found.setdefault(row.colour.lower(), []).append(row)
    return found


def _rgb(colour: str) -> tuple[float, float, float]:
    return tuple(int(colour[i : i + 2], 16) / 255 for i in (1, 3, 5))  # type: ignore[return-value]


def _preamble(header: Header, comment: str) -> list[str]:
    return [
        f"{comment} PhyloBot: {clean(header.title)}",
        f"{comment} Coloured by: {clean(header.scheme)}",
        f"{comment} Job {clean(header.job)}, combination {clean(header.combination)}",
        f"{comment} Residues are numbered as in {header.file_name}. The coordinates are the",
        f"{comment} structure's own: the ancestor is painted on it, never modelled.",
        f"{comment} Run this script from the folder it was unpacked in.",
        f"{comment}",
        f"{comment} Selections:",
        *(f"{comment}   {name}: {about}" for name, about in SELECTIONS.items()),
        "",
    ]


def pymol(header: Header, rows: Sequence[Row]) -> str:
    lines = _preamble(header, "#")
    lines += [
        f"load {header.file_name}, pb",
        "hide everything, pb",
        "show cartoon, pb and polymer.protein",
        "show sticks, pb and organic",
        "show spheres, pb and inorganic",
        "color grey80, pb and polymer.protein",
        "",
    ]
    for i, (colour, of_colour) in enumerate(_by_colour(rows).items()):
        r, g, b = _rgb(colour)
        lines.append(f"set_color pb_c{i}, [{r:.3f}, {g:.3f}, {b:.3f}]")
        for chunk in _chunks(_terms(of_colour, pymol=True)):
            lines.append(f"color pb_c{i}, pb and ({_pymol_spec(chunk)})")
    lines.append("")
    for name in SELECTIONS:
        chosen = [r for r in rows if name in r.selections]
        lines.append(f"select {name}, none")
        for chunk in _chunks(_terms(chosen, pymol=True)):
            lines.append(f"select {name}, {name} or (pb and ({_pymol_spec(chunk)}))")
    labelled = [r for r in rows if r.label]
    if labelled:
        lines += ["", "# The page's labels, on the C-alphas"]
        for row in labelled:
            where = f"{_pymol_chain(row.chain)} and resi {_pymol_resi(row)}"
            lines.append(f'label pb and {where} and name CA, "{row.label}"')
        lines.append("show sticks, (pb_changes or pb_differs) and not name N+C+O")
    lines += ["deselect", "orient pb", ""]
    return "\n".join(lines)


def chimerax(header: Header, rows: Sequence[Row]) -> str:
    lines = _preamble(header, "#")
    lines += [
        f"open {header.file_name}",
        "cartoon",
        "hide atoms",
        "show ligand",
        "color protein lightgray",
        "",
    ]
    for colour, of_colour in _by_colour(rows).items():
        for chunk in _chunks(_terms(of_colour, pymol=False)):
            lines.append(f"color {_chimerax_spec(chunk)} {colour} target ac")
    lines.append("")
    for name in SELECTIONS:
        spec = chimerax_spec([r for r in rows if name in r.selections])
        if spec:
            lines.append(f"name {name} {spec}")
    labelled = [r for r in rows if r.label]
    if labelled:
        lines += ["", "# The page's labels"]
        lines += [
            f'label {_chimerax_chain(r.chain)}:{_chimerax_resi(r)} residues text "{r.label}"'
            for r in labelled
        ]
        lines.append(f"show {chimerax_spec(labelled)} atoms")
    lines += [
        "",
        "# Every residue's posterior probability is the attribute pb_pp (phylobot.defattr):",
        "# open phylobot.defattr ; color byattribute r:pb_pp palette 0.5,red:0.8,white:1,blue",
        "view",
        "",
    ]
    return "\n".join(lines)


def defattr(rows: Sequence[Row]) -> str:
    """ChimeraX's attribute file: the painted sequence's posterior probability per residue."""
    lines = ["attribute: pb_pp", "match mode: 1-to-1", "recipient: residues"]
    lines += [
        f"\t{_chimerax_chain(r.chain)}:{_chimerax_resi(r)}\t{r.pp:.4f}"
        for r in rows
        if r.pp is not None
    ]
    return "\n".join(lines) + "\n"


def _cell(value: float | None) -> str:
    return "" if value is None else f"{value:.4f}"


def table(rows: Sequence[Row], first: str, second: str = "") -> str:
    """Every residue: where it is in the structure, its column, and the page's states."""
    heads = ["chain", "residue", "name", "column", first, f"{first} pp"]
    if second:
        heads += [second, f"{second} pp"]
    heads += ["label", "selections", "colour", "region", "rsa", "nearest ligand", "distance"]
    lines = ["\t".join(clean(h) for h in heads)]
    for r in rows:
        cells = [r.chain, f"{r.number}{r.icode}", r.name,
                 "" if r.column is None else str(r.column + 1), r.state, _cell(r.pp)]  # fmt: skip
        if second:
            cells += [r.other, _cell(r.other_pp)]
        cells += [r.label, ",".join(r.selections), r.colour, r.region]
        cells += ["" if r.rsa is None else f"{r.rsa:.3f}", r.ligand]
        cells.append("" if r.distance is None else f"{r.distance:.2f}")
        lines.append("\t".join(cells))
    return "\n".join(lines) + "\n"


README = """PhyloBot: a panel of the structure page, for PyMOL or ChimeraX
================================================================

{title}
Coloured by: {scheme}

Unpack this folder and, from inside it:
  PyMOL:    pymol phylobot.pml        (or File > Run Script)
  ChimeraX: open phylobot.cxc         (from ChimeraX's command line, in this folder)

{file_name}   the structure, as attached to the job
phylobot.pml     PyMOL: the page's colours, labels and named selections
phylobot.cxc     ChimeraX: the same
phylobot.defattr ChimeraX attribute file: each residue's posterior probability (pb_pp)
sites.tsv        every residue of the structure: its alignment column (from 1), the
                 sequences' residues and probabilities there, its selections, and
                 where it sits (core, surface or interface; relative accessibility;
                 the nearest ligand and its distance in angstroms)

The structure's coordinates are its own: the ancestor is painted on it, never modelled.
A residue takes the ancestor's state at its alignment column, through the job's extant
sequence most like the chain.
"""


def readme(header: Header) -> str:
    return README.format(
        title=clean(header.title), scheme=clean(header.scheme), file_name=header.file_name
    )
