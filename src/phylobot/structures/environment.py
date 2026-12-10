"""Where each residue of a structure sits: buried or exposed, against another chain, near a
ligand. From the structure's own atoms (`pdb.atoms`), never from the ancestor: the page
then asks where the ancestor's changes and doubtful sites fall.

- **Burial**: relative solvent accessibility (RSA), each residue's accessible area
  (Shrake & Rupley 1973) in its own chain, divided by the most that residue type can have
  (Tien et al. 2013, theoretical). A residue under `CORE_RSA` is in the core (Levy 2010's
  cut between interior and surface). Computed in the chain alone, so a residue buried only
  by another chain counts as interface, not core.
- **Interface**: a heavy atom within `CONTACT` of another protein (or nucleic-acid) chain's.
- **Ligands**: every group that is not protein or water (small molecules, ions, nucleic
  acids), less the usual crystallisation additives (`ADDITIVES`, said on the page); each
  residue's distance to the nearest ligand atom, and which ligand that is.

All of it is the structure as deposited or predicted: the assembly in the file (the
asymmetric unit, for a crystal structure), not necessarily the biological one.
"""

from collections.abc import Iterator
from dataclasses import dataclass, field

import numpy as np

from phylobot.structures import pdb

PROBE = 1.4
POINTS = 96  # test points per atom sphere
RADII = {"C": 1.7, "N": 1.55, "O": 1.52, "S": 1.8, "SE": 1.9, "P": 1.8}
DEFAULT_RADIUS = 1.8
CONTACT = 4.5  # heavy atoms closer than this are in contact
NEAR = 5.0  # a residue this close to a ligand is "at" it
CORE_RSA = 0.25
MAX_PROTEIN_ATOMS = 80_000  # larger structures are not measured on a web request
# Tien et al. 2013, theoretical maximum accessible surface area (square angstroms).
MAX_ASA = {
    "A": 129.0, "R": 274.0, "N": 195.0, "D": 193.0, "C": 167.0, "E": 223.0, "Q": 225.0,
    "G": 104.0, "H": 224.0, "I": 197.0, "L": 201.0, "K": 236.0, "M": 224.0, "F": 240.0,
    "P": 159.0, "S": 155.0, "T": 172.0, "W": 285.0, "Y": 263.0, "V": 174.0,
}  # fmt: skip
# Crystallisation and buffer additives: groups that are in the crystal, not the biology.
ADDITIVES = frozenset(
    "GOL EDO PEG PG4 PGE 1PE P6G 2PE MPD DMS ACT ACY FMT SO4 PO4 CL NA IOD BR TRS MES EPE "
    "BME IMD NO3 CIT MLI SCN AZI IPA EOH MOH BU3 PGO DTT FLC TAR NH4 UNX UNL".split()
)
CORE, SURFACE, INTERFACE = "core", "surface", "interface"
REGIONS = (CORE, SURFACE, INTERFACE)


@dataclass(frozen=True)
class Place:
    """One residue's surroundings."""

    rsa: float | None  # None: too few atoms to say (a C-alpha-only model)
    partners: tuple[str, ...] = ()  # the other chains it touches
    ligand: str = ""  # the nearest ligand's label ("HEM A142"), "" if none
    ligand_name: str = ""  # its residue name ("HEM")
    distance: float | None = None  # to the nearest ligand atom, in angstroms

    @property
    def region(self) -> str:
        if self.partners:
            return INTERFACE
        if self.rsa is None:
            return ""
        return CORE if self.rsa < CORE_RSA else SURFACE

    @property
    def near_ligand(self) -> bool:
        return self.distance is not None and self.distance <= NEAR

    def describe(self) -> str:
        """For a tooltip: "core (RSA 8%) · 4.1 Å from HEM A142"."""
        parts = []
        if self.region:
            text = self.region
            if self.rsa is not None:
                text += f" (RSA {round(self.rsa * 100)}%)"
            if self.partners:
                text += " with chain " + ", ".join(self.partners)
            parts.append(text)
        if self.distance is not None and self.distance <= 2 * NEAR:
            parts.append(f"{self.distance:.1f} Å from {self.ligand}")
        return " · ".join(parts)


@dataclass(frozen=True)
class Environment:
    places: dict[str, Place]  # by pdb.key
    ligands: tuple[str, ...] = ()  # labels of the groups measured to
    left_out: tuple[str, ...] = ()  # additive names present and left out
    note: str = ""  # why there is nothing, when there is nothing
    secondary: dict[str, str] = field(default_factory=dict)  # key: H or E (secondary.py)
    secondary_source: str = ""  # secondary.FROM_FILE or FROM_GEOMETRY

    @property
    def measured(self) -> bool:
        return bool(self.places)


def _sphere(n: int = POINTS) -> np.ndarray:
    """`n` points spread evenly over the unit sphere (golden spiral)."""
    i = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * i / n)
    theta = np.pi * (1 + 5**0.5) * i
    return np.stack([np.cos(theta) * np.sin(phi), np.sin(theta) * np.sin(phi), np.cos(phi)], axis=1)


def _cells(xyz: np.ndarray, size: float) -> Iterator[tuple[np.ndarray, np.ndarray]]:
    """Each occupied grid cell of side `size`: (its atoms, the atoms of it and its 26
    neighbours). Anything within `size` of an atom is among its cell's neighbours."""
    if not len(xyz):
        return
    cell = np.floor((xyz - xyz.min(axis=0)) / size).astype(np.int64)
    index: dict[tuple[int, int, int], list[int]] = {}
    for i, (cx, cy, cz) in enumerate(cell.tolist()):
        index.setdefault((cx, cy, cz), []).append(i)
    offsets = [(a, b, c) for a in (-1, 0, 1) for b in (-1, 0, 1) for c in (-1, 0, 1)]
    for (x, y, z), members in index.items():
        near: list[int] = []
        for dx, dy, dz in offsets:
            near += index.get((x + dx, y + dy, z + dz), [])
        yield np.array(members), np.array(near)


def sasa(xyz: np.ndarray, radii: np.ndarray) -> np.ndarray:
    """Each atom's solvent-accessible area (Shrake-Rupley), in square angstroms."""
    out = np.zeros(len(xyz))
    if not len(xyz):
        return out
    sphere = _sphere()
    reach = radii + PROBE
    size = 2 * float(reach.max())
    for members, near in _cells(xyz, size):
        m = len(members)
        points = (xyz[members, None, :] + reach[members, None, None] * sphere[None]).reshape(-1, 3)
        others = xyz[near]
        # Squared distances from every point to every neighbour, (m * P, n), by one product.
        d2 = (points**2).sum(axis=1)[:, None] + (others**2).sum(axis=1)[None, :]
        d2 -= 2.0 * points @ others.T
        inside = d2 < (reach[near] ** 2)[None, :]
        owner = np.repeat(members, len(sphere))
        inside &= near[None, :] != owner[:, None]  # not the atom itself
        free = ~inside.any(axis=1)
        out[members] = free.reshape(m, -1).mean(axis=1) * 4 * np.pi * reach[members] ** 2
    return out


def _radii(elements: tuple[str, ...]) -> np.ndarray:
    return np.array([RADII.get(e, DEFAULT_RADIUS) for e in elements])


def measure(atoms: pdb.Atoms, parsed: pdb.Parsed) -> Environment:
    """Every residue of `parsed`'s chains, placed."""
    residue = np.array(atoms.residue, dtype=object)
    chain = np.array(atoms.chain, dtype=object)
    group_name = np.array(atoms.group_name, dtype=object)
    protein = residue != ""
    if protein.sum() > MAX_PROTEIN_ATOMS:
        return Environment({}, note="The structure is too large to measure here.")
    keys = [pdb.key(c.id, r) for c in parsed.chains for r in c.residues]
    counts = {k: 0 for k in keys}
    for k in residue[protein]:
        counts[k] = counts.get(k, 0) + 1
    if not keys or np.median([counts[k] for k in keys]) < 4:
        return Environment(
            {}, note="The structure has too few atoms per residue (a trace) to measure burial."
        )

    # Burial: each chain alone.
    area: dict[str, float] = {}
    radii = _radii(atoms.element)
    for one in parsed.chains:
        mine = protein & (chain == one.id)
        found = sasa(atoms.xyz[mine], radii[mine])
        for k, a in zip(residue[mine], found, strict=True):
            area[k] = area.get(k, 0.0) + float(a)

    # Contacts with other chains (protein or nucleic acid).
    partners: dict[str, set[str]] = {}
    polymer = protein | (group_name == "nucleic acid")
    index = np.flatnonzero(polymer)
    for members, near in _cells(atoms.xyz[index], CONTACT):
        a, b = index[members], index[near]
        close = ((atoms.xyz[a, None, :] - atoms.xyz[None, b, :]) ** 2).sum(axis=2) < CONTACT**2
        other = chain[a][:, None] != chain[b][None, :]
        for i, j in zip(*np.nonzero(close & other), strict=True):
            if residue[a[i]]:
                partners.setdefault(residue[a[i]], set()).add(chain[b[j]])

    # Ligands: the nearest atom of any group that is not an additive.
    ligand = ~protein & (group_name != "nucleic acid") & (group_name != "")
    left_out = sorted({n for n in group_name[ligand] if n in ADDITIVES})
    ligand &= ~np.isin(group_name, list(ADDITIVES))
    ligand_index = np.flatnonzero(ligand)
    nearest: dict[str, tuple[float, int]] = {}
    if len(ligand_index):
        protein_index = np.flatnonzero(protein)
        lxyz = atoms.xyz[ligand_index]
        for start in range(0, len(protein_index), 2000):
            chunk = protein_index[start : start + 2000]
            d = np.sqrt(((atoms.xyz[chunk, None, :] - lxyz[None, :, :]) ** 2).sum(axis=2))
            best = d.argmin(axis=1)
            for atom, j, dist in zip(chunk, best, d[np.arange(len(chunk)), best], strict=True):
                k = residue[atom]
                if k not in nearest or dist < nearest[k][0]:
                    nearest[k] = (float(dist), int(ligand_index[j]))

    places = {}
    for one in parsed.chains:
        for r in one.residues:
            k = pdb.key(one.id, r)
            top = MAX_ASA.get(r.aa)
            rsa = min(area.get(k, 0.0) / top, 1.0) if top and counts.get(k, 0) >= 4 else None
            close_to = nearest.get(k)
            places[k] = Place(
                rsa,
                tuple(sorted(partners.get(k, ()))),
                atoms.group[close_to[1]] if close_to else "",
                atoms.group_name[close_to[1]] if close_to else "",
                round(close_to[0], 2) if close_to else None,
            )
    ligands = tuple(sorted({atoms.group[i] for i in ligand_index}))
    return Environment(places, ligands, tuple(left_out))


# ---------------------------------------------------------------------------------------
# Where marked sites fall, against where all sites are


def hypergeometric_sf(k: int, population: int, marked: int, drawn: int) -> float:
    """P(X >= k) when `drawn` of `population` sites are a region and `marked` of the
    population are marked: the chance of k or more marked sites in the region by luck."""
    from math import exp, lgamma

    def log_comb(n: int, r: int) -> float:
        return lgamma(n + 1) - lgamma(r + 1) - lgamma(n - r + 1)

    low, high = max(k, 0, drawn + marked - population), min(marked, drawn)
    if low > high:
        return 0.0 if k > high else 1.0
    total = log_comb(population, drawn)
    return min(
        1.0,
        sum(
            exp(log_comb(marked, i) + log_comb(population - marked, drawn - i) - total)
            for i in range(low, high + 1)
        ),
    )


@dataclass(frozen=True)
class Count:
    observed: int
    expected: float
    p: float  # one-sided: this many or more by chance

    @property
    def ratio(self) -> float | None:
        return self.observed / self.expected if self.expected else None

    @property
    def enriched(self) -> bool:
        """Worth the reader's eye: at least twice what is expected, and unlikely by chance."""
        return self.observed >= 2 and self.p < 0.05 and (self.ratio or 0) >= 1.5


@dataclass(frozen=True)
class Tally:
    key: str  # core | surface | interface | ligand:<name>
    label: str
    sites: int  # sites of the background in this region
    counts: dict[str, Count]  # by category


def tally(
    places: dict[str, Place], background: list[str], marked: dict[str, set[str]]
) -> list[Tally]:
    """For each region (core, surface, interface; then each ligand's neighbourhood), how
    many of each category's marked sites fall there, against how many would if they fell
    like the `background` sites (keys). Regions are disjoint; ligand neighbourhoods
    overlap them."""
    sites = [k for k in background if k in places and places[k].region]
    population = len(sites)
    regions: list[tuple[str, str, set[str]]] = [
        (CORE, "Core", {k for k in sites if places[k].region == CORE}),
        (SURFACE, "Surface", {k for k in sites if places[k].region == SURFACE}),
        (INTERFACE, "Interface with another chain",
         {k for k in sites if places[k].region == INTERFACE}),
    ]  # fmt: skip
    names = sorted({places[k].ligand_name for k in sites if places[k].near_ligand})
    for name in names:
        near = {k for k in sites if places[k].near_ligand and places[k].ligand_name == name}
        regions.append((f"ligand:{name}", f"Within {NEAR:g} Å of {name}", near))
    out = []
    for key, label, members in regions:
        if not members and key == INTERFACE:
            continue
        counts = {}
        for category, chosen in marked.items():
            total = len(chosen & set(sites))
            k = len(chosen & members)
            expected = total * len(members) / population if population else 0.0
            p = hypergeometric_sf(k, population, total, len(members)) if total else 1.0
            counts[category] = Count(k, expected, p)
        out.append(Tally(key, label, len(members), counts))
    return out
