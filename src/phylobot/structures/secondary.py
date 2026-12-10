"""Each residue's secondary structure: helix (H), strand (E) or neither.

From the file where it says (PDB's HELIX and SHEET records; mmCIF's `_struct_conf` and
`_struct_sheet_range`, which RCSB and AlphaFold DB write), otherwise from the C-alphas'
geometry (`from_geometry`, after P-SEA: Labesse et al. 1997), which needs nothing but the
trace, so a predictor's model that carries no annotation still gets one.

The file is hostile: only chain identifiers and residue numbers are taken from these
records, and a residue is marked only if the page already knows it (`pdb.key`).
"""

from collections.abc import Iterable, Sequence

import numpy as np

from phylobot.structures import pdb

HELIX, STRAND = "H", "E"
FROM_FILE, FROM_GEOMETRY = "file", "geometry"


def _span(chain: pdb.Chain, first: str, last: str, state: str, out: dict[str, str]) -> None:
    """Mark residues from `first` to `last` (labels: number + insertion code) inclusive,
    in file order; nothing if either end is not in the chain."""
    labels = [r.label for r in chain.residues]
    if first not in labels or last not in labels:
        return
    a, b = labels.index(first), labels.index(last)
    if b < a or b - a > 500:
        return
    for r in chain.residues[a : b + 1]:
        out.setdefault(pdb.key(chain.id, r), state)


def _ends_pdb(text: str) -> Iterable[tuple[str, str, str, str]]:
    """(state, chain, first label, last label) from HELIX and SHEET records."""
    for line in text.splitlines():
        record = line[:6]
        if record == "HELIX ":
            chain, end_chain = line[19:20].strip() or "_", line[31:32].strip() or "_"
            first, last = line[21:26].strip(), line[33:38].strip()
            state = HELIX
        elif record == "SHEET ":
            chain, end_chain = line[21:22].strip() or "_", line[32:33].strip() or "_"
            first, last = line[22:27].strip(), line[33:38].strip()
            state = STRAND
        elif record in ("ATOM  ", "HETATM"):
            break  # the records come before the coordinates
        else:
            continue
        first, last = first.replace(" ", ""), last.replace(" ", "")
        if chain == end_chain and first and last:
            yield state, chain, first, last


def cif_category(text: str, category: str) -> list[dict[str, str]]:
    """The rows of one mmCIF category, in either of its forms (a `loop_`, or one row as
    `_category.item value` lines). Values are tokens; a loop's row may span lines."""
    lines = text.splitlines()
    prefix = f"_{category}."
    rows: list[dict[str, str]] = []
    for i, line in enumerate(lines):
        if line.strip() == "loop_" and lines[i + 1 : i + 2] and lines[i + 1].startswith(prefix):
            names = []
            j = i + 1
            while j < len(lines) and lines[j].startswith(prefix):
                names.append(lines[j].split()[0][len(prefix) :])
                j += 1
            pending: list[str] = []
            while j < len(lines):
                row = lines[j]
                if not row.strip() or row.startswith(("#", "_", "loop_", "data_")):
                    break
                if row.startswith(";"):
                    break  # a multi-line text value: not in the items read here
                pending += pdb._tokens(row)  # noqa: SLF001
                while len(pending) >= len(names):
                    rows.append(dict(zip(names, pending[: len(names)], strict=True)))
                    pending = pending[len(names) :]
                j += 1
            return rows
        if line.startswith(prefix) and not rows:
            one: dict[str, str] = {}
            j = i
            while j < len(lines) and lines[j].startswith(prefix):
                parts = pdb._tokens(lines[j])  # noqa: SLF001
                if len(parts) >= 2:
                    one[parts[0][len(prefix) :]] = parts[1]
                j += 1
            return [one]
    return rows


def _ends_cif(text: str) -> Iterable[tuple[str, str, str, str]]:
    for row in cif_category(text, "struct_conf"):
        kind = row.get("conf_type_id", "").upper()
        state = HELIX if kind.startswith("HELX") else STRAND if kind.startswith("STRN") else ""
        if state:
            yield from _cif_end(row, state)
    for row in cif_category(text, "struct_sheet_range"):
        yield from _cif_end(row, STRAND)


def _cif_end(row: dict[str, str], state: str) -> Iterable[tuple[str, str, str, str]]:
    chain = row.get("beg_auth_asym_id") or row.get("beg_label_asym_id", "")
    end_chain = row.get("end_auth_asym_id") or row.get("end_label_asym_id", "") or chain
    first = row.get("beg_auth_seq_id") or row.get("beg_label_seq_id", "")
    last = row.get("end_auth_seq_id") or row.get("end_label_seq_id", "")
    if chain and chain == end_chain and first and last:
        yield state, chain, first, last


def from_file(data: bytes, parsed: pdb.Parsed) -> dict[str, str]:
    text = pdb._text(data)  # noqa: SLF001
    ends = _ends_cif(text) if parsed.format == pdb.CIF else _ends_pdb(text)
    out: dict[str, str] = {}
    for state, chain_id, first, last in ends:
        chain = parsed.chain(chain_id)
        if chain is not None:
            _span(chain, first, last, state, out)
    return out


# P-SEA's ranges (Labesse et al. 1997): distances between C-alphas i and i+2, i+3, i+4.
_HELIX = ((5.5, 0.5), (5.3, 0.5), (6.4, 0.6))
_STRAND = ((6.7, 0.6), (9.9, 0.9), (12.4, 1.1))
PAIRED = 5.5  # C-alphas of paired strands lie 4.4 to 5.5 Å apart


def from_geometry(chain: pdb.Chain) -> dict[str, str]:
    """Helices and strands from the C-alphas alone: residue i starts a helical (or
    extended) step when its distances to i+2, i+3 and i+4 fall in P-SEA's ranges, and
    runs of such steps are marked (at least 5 residues for a helix, 3 for a strand). An
    extended residue counts as strand only in a ladder: beside another extended residue,
    with the pair two along beside each other too (DSSP's ladders, from C-alphas only).
    Residues must follow each other (a break in numbering ends a run)."""
    residues = chain.residues
    n = len(residues)
    xyz = np.array([(r.x, r.y, r.z) for r in residues])
    numbers = [r.number for r in residues]

    def steps(ranges: Sequence[tuple[float, float]]) -> list[bool]:
        out = []
        for i in range(n):
            ok = i + 4 < n and numbers[i + 4] - numbers[i] == 4
            if ok:
                for gap, (mean, tolerance) in zip((2, 3, 4), ranges, strict=True):
                    if abs(float(np.linalg.norm(xyz[i + gap] - xyz[i])) - mean) > tolerance:
                        ok = False
                        break
            out.append(ok)
        return out

    def extended_and_paired() -> list[bool]:
        """Residues in an extended step whose C-alpha lies beside another such residue's,
        at least three along: a strand has a partner, an extended loop does not."""
        extended = [False] * n
        for i, ok in enumerate(steps(_STRAND)):
            if ok:
                for j in range(i, min(i + 5, n)):
                    extended[j] = True
        paired = [False] * n
        if not any(extended):
            return paired
        d = np.linalg.norm(xyz[:, None, :] - xyz[None, :, :], axis=2)
        close = d < PAIRED
        ext = np.array(extended)
        near = close & ext[:, None] & ext[None, :]
        rows = np.arange(n)
        near &= np.abs(rows[:, None] - rows[None, :]) >= 3
        # A ladder: the pair two along is paired too, running the same way or the other.
        for i, j in zip(*np.nonzero(near), strict=True):
            if i + 2 >= n:
                continue
            ladder = (j + 2 < n and near[i + 2, j + 2]) or (j >= 2 and near[i + 2, j - 2])
            if ladder:
                for k in (i, i + 1, i + 2):
                    paired[k] = True
        return paired

    states = [""] * n
    for state, shortest in ((STRAND, 3), (HELIX, 5)):
        if state == STRAND:
            marked = extended_and_paired()
        else:
            marked = [False] * n
            for i, ok in enumerate(steps(_HELIX)):
                if ok:
                    for j in range(i, min(i + 5, n)):
                        marked[j] = True
        i = 0
        while i < n:
            if not marked[i]:
                i += 1
                continue
            j = i
            while j < n and marked[j]:
                j += 1
            if j - i >= shortest:
                for k in range(i, j):
                    states[k] = state  # a helix wins over a strand
            i = j
    return {pdb.key(chain.id, r): s for r, s in zip(residues, states, strict=True) if s}


def assign(data: bytes, parsed: pdb.Parsed) -> tuple[dict[str, str], str]:
    """Every residue's state, and where it came from (FROM_FILE or FROM_GEOMETRY)."""
    found = from_file(data, parsed)
    if found:
        return found, FROM_FILE
    out: dict[str, str] = {}
    for chain in parsed.chains:
        out |= from_geometry(chain)
    return out, FROM_GEOMETRY
