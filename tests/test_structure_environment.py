"""Where residues sit in a structure (phylobot.structures.environment, pdb.atoms):
burial, interfaces, ligands, and where marked sites fall against all of them."""

import math

import numpy as np
import pytest

from phylobot.structures import environment, pdb
from phylobot.structures.environment import Place


def record(serial: int, name: str, comp: str, chain: str, number: int, xyz: tuple[float, ...],
           element: str, hetatm: bool = False, altloc: str = " ") -> str:  # fmt: skip
    kind = "HETATM" if hetatm else "ATOM  "
    x, y, z = xyz
    return (
        f"{kind}{serial:5d} {name:<4}{altloc}{comp:>3} {chain}{number:4d}    "
        f"{x:8.3f}{y:8.3f}{z:8.3f}{1.0:6.2f}{20.0:6.2f}          {element:>2}"
    )


def chain_atoms(chain: str, count: int, origin: tuple[float, float, float]) -> list[str]:
    """`count` alanines in a line along x, four backbone atoms and a CB each."""
    lines: list[str] = []
    ox, oy, oz = origin
    for i in range(count):
        x = ox + 3.8 * i
        for name, element, (dx, dy, dz) in (
            ("N", "N", (-1.2, 0.3, 0.0)), ("CA", "C", (0.0, 0.0, 0.0)), ("C", "C", (1.2, 0.4, 0.0)),
            ("O", "O", (1.4, 1.6, 0.0)), ("CB", "C", (0.0, -1.0, 1.2)),
        ):  # fmt: skip
            lines.append(
                record(
                    len(lines) + 1, name, "ALA", chain, i + 1, (x + dx, oy + dy, oz + dz), element
                )
            )
    return lines


def two_chains_and_a_heme() -> bytes:
    lines = chain_atoms("A", 8, (0.0, 0.0, 0.0))
    lines += chain_atoms("B", 8, (0.0, 0.0, 4.0))  # B lies 4 Å above A: they touch
    lines += chain_atoms("C", 8, (0.0, 40.0, 0.0))  # C is far away
    lines.append(record(900, "FE", "HEM", "C", 200, (11.4, 43.0, 0.0), "FE", hetatm=True))
    lines.append(record(901, "S", "SO4", "C", 201, (0.0, 43.0, 0.0), "S", hetatm=True))
    lines.append(record(902, "O", "HOH", "C", 300, (3.8, 43.0, 0.0), "O", hetatm=True))
    lines.append(record(903, "H", "ALA", "C", 1, (0.0, 39.0, 0.0), "H"))  # hydrogens are dropped
    lines.append(
        record(904, "CB", "ALA", "C", 1, (9.0, 9.0, 9.0), "C", altloc="B")
    )  # second altloc
    return ("\n".join(lines) + "\nEND\n").encode()


def test_atoms_keeps_heavy_atoms_and_groups_the_rest() -> None:
    data = two_chains_and_a_heme()
    parsed = pdb.parse(data)
    atoms = pdb.atoms(data, parsed)
    assert len(atoms.xyz) == 3 * 8 * 5 + 2  # no water, no hydrogen, one location per atom
    assert atoms.residue[0] == "A:1" and atoms.group[0] == ""
    assert atoms.group[-2:] == ("HEM C200", "SO4 C201") and atoms.group_name[-1] == "SO4"
    assert atoms.element[-2] == "FE"


def test_a_lone_atom_has_its_whole_sphere() -> None:
    area = environment.sasa(np.zeros((1, 3)), np.array([1.7]))
    assert area[0] == pytest.approx(4 * math.pi * 3.1**2)
    # two atoms almost on top of each other hide most of each other
    pair = environment.sasa(np.array([[0.0, 0, 0], [0.5, 0, 0]]), np.array([1.7, 1.7]))
    assert pair.sum() < 4 * math.pi * 3.1**2 * 1.3


def test_places_interfaces_and_ligands() -> None:
    data = two_chains_and_a_heme()
    parsed = pdb.parse(data)
    env = environment.measure(pdb.atoms(data, parsed), parsed)
    assert env.ligands == ("HEM C200",) and env.left_out == ("SO4",)
    a1 = env.places["A:1"]
    assert a1.partners == ("B",) and a1.region == environment.INTERFACE
    assert "with chain B" in a1.describe()
    c4 = env.places["C:4"]
    assert c4.region in (environment.SURFACE, environment.CORE) and not c4.partners
    c3 = env.places["C:3"]  # the iron sits 3 Å from residue 4's atoms, further from 3's
    assert env.places["C:4"].near_ligand and env.places["C:4"].ligand == "HEM C200"
    assert c3.distance is not None and c3.distance > env.places["C:4"].distance  # type: ignore[operator]
    assert env.places["C:1"].distance is not None and not env.places["C:1"].near_ligand


def test_a_trace_is_not_measured() -> None:
    lines = [record(i + 1, "CA", "ALA", "A", i + 1, (3.8 * i, 0, 0), "C") for i in range(10)]
    data = ("\n".join(lines) + "\n").encode()
    parsed = pdb.parse(data)
    env = environment.measure(pdb.atoms(data, parsed), parsed)
    assert not env.measured and "trace" in env.note


def test_hypergeometric_tail_matches_counting() -> None:
    population, marked, drawn = 12, 5, 4
    for k in range(6):
        ways = sum(
            math.comb(marked, i) * math.comb(population - marked, drawn - i)
            for i in range(k, min(marked, drawn) + 1)
        )
        expected = ways / math.comb(population, drawn)
        assert environment.hypergeometric_sf(k, population, marked, drawn) == pytest.approx(
            expected
        )


def test_tally_sets_marked_sites_against_all_sites() -> None:
    places = {f"A:{i}": Place(0.1 if i < 6 else 0.6) for i in range(20)}  # 6 core, 14 surface
    places |= {
        f"A:{i}": Place(0.1, ligand="HEM A99", ligand_name="HEM", distance=3.0) for i in (0, 1)
    }
    places["A:19"] = Place(0.5, partners=("B",))
    rows = environment.tally(places, list(places), {"changes": {"A:0", "A:1", "A:2", "A:3"}})
    by = {row.key: row for row in rows}
    assert [row.key for row in rows] == ["core", "surface", "interface", "ligand:HEM"]
    core = by["core"].counts["changes"]
    assert (by["core"].sites, core.observed) == (6, 4)
    assert core.expected == pytest.approx(4 * 6 / 20) and core.enriched
    assert by["surface"].counts["changes"].observed == 0
    assert by["ligand:HEM"].sites == 2 and by["ligand:HEM"].counts["changes"].observed == 2
    # no interface residues: no interface row
    del places["A:19"]
    keys = [row.key for row in environment.tally(places, list(places), {"x": set()})]
    assert "interface" not in keys


def test_composition_figure_divides_each_row_by_region() -> None:
    from phylobot.structures import composition

    places = {f"A:{i}": Place(0.1 if i < 6 else 0.6) for i in range(20)}  # 6 core, 14 surface
    places |= {
        f"A:{i}": Place(0.1, ligand="HEM A99", ligand_name="HEM", distance=3.0) for i in (0, 1)
    }
    marked = {"changes": {"A:0", "A:1", "A:2", "A:3"}, "differs": set()}
    rows = environment.tally(places, list(places), marked)
    figure = composition.figure(rows, [("changes", "Changes", 4), ("differs", "Differs", 0)])
    assert figure is not None
    every, changes, differs = figure.bars
    assert (every.label, every.total, changes.total, differs.total) == ("All residues", 20, 4, 0)
    # bars are one length: the background is 6 core to 14 surface, the changes all core
    assert [s.width for s in every.segments] == pytest.approx([90.0, 210.0])
    assert [s.width for s in changes.segments] == pytest.approx([300.0, 0.0])
    assert changes.segments[0].enriched and not every.segments[0].enriched
    assert figure.guides == pytest.approx([figure.bar_left + 90.0])
    # the ligand column: 2 of 20 residues, 2 of 4 changes; scaled to the largest share
    (heme,) = figure.ligands
    assert heme.name == "HEM" and heme.reference == "10%"
    assert [b.shares[0].text for b in figure.bars] == ["10%", "50%", "0%"]
    assert changes.shares[0].width == pytest.approx(heme.width)
    assert figure.any_enriched


def test_doubtful_sites_that_matter() -> None:
    from phylobot.structures import doubt, mapping

    def site(n: int, pp: float | None, state: str = "K") -> mapping.Site:
        residue = pdb.Residue(n, "", "LYS", "K", 20.0)
        return mapping.Site(f"A:{n}", "A", residue, n - 1, state, pp)

    sites = [site(1, 0.5), site(2, 0.6), site(3, 0.7), site(4, 0.95), site(5, 0.4), site(6, None)]
    places = {
        "A:1": Place(0.6),  # surface: doubtful, but does not matter
        "A:2": Place(0.1),  # core
        "A:3": Place(0.5, partners=("B",)),  # interface
        "A:4": Place(0.1),  # core, but sure
        "A:5": Place(0.5, ligand="HEM A9", ligand_name="HEM", distance=3.2),  # by the heme
        "A:6": Place(0.1),  # extant: no probability
    }
    alternatives = [("R", 0.4), ("A", 0.3), ("S", 0.2), ("", 0.0), ("E", 0.5), ("", 0.0)]
    found = doubt.rows(sites, places, alternatives)
    assert [row.key for row in found] == ["A:5", "A:3", "A:2"]  # ligand, interface, core
    assert found[0].reasons == ("HEM 3.2 Å",) and (
        found[0].alternative,
        found[0].alternative_pp,
    ) == ("E", 0.5)
    assert found[1].reasons == ("interface with B",) and found[2].reasons == ("core",)

    figure = doubt.plot(sites, places)
    assert figure is not None and len(figure.dots) == 5  # every site with a probability
    assert list(figure.counts) == ["core", "surface", "interface"]
    assert figure.counts["core"] == (1, 2) and figure.counts["surface"] == (2, 2)
    ringed = [d for d in figure.dots if d.ring]
    assert len(ringed) == 1 and ringed[0].column == 4 and "HEM A9" in ringed[0].title
    assert figure.dots[0].y > figure.threshold_y  # 0.5 is below the 0.8 line (y grows down)
    assert doubt.plot(sites[:3], places) is None  # too few to draw


def test_secondary_structure_from_pdb_records() -> None:
    from phylobot.structures import secondary
    from tests.test_structures import pdb_text

    body = pdb_text({"A": "MKTAYIAKQRQISFVKSHFS"}, start=1)
    records = (
        "HELIX    1   1 THR A    3  ALA A    8  1                                   6\n"
        "SHEET    1   A 2 SER A  13  VAL A  15  0\n"
        "HELIX    2   2 THR B    3  ALA B    8  1\n"  # no chain B: nothing
    )
    data = records.encode() + body
    parsed = pdb.parse(data)
    states = secondary.from_file(data, parsed)
    assert [states.get(f"A:{n}", "-") for n in range(1, 17)] == list("--HHHHHH----EEE-")
    assert secondary.assign(data, parsed)[1] == secondary.FROM_FILE


def test_secondary_structure_from_mmcif_categories() -> None:
    from phylobot.structures import secondary
    from tests.test_structures import cif_text

    model = cif_text("MKTAYIAKQRQISFVKSHFS").decode()
    loop = (
        "loop_\n_struct_conf.conf_type_id\n_struct_conf.id\n_struct_conf.beg_auth_asym_id\n"
        "_struct_conf.beg_auth_seq_id\n_struct_conf.end_auth_asym_id\n"
        "_struct_conf.end_auth_seq_id\nHELX_P HELX_P1 A 2 A 5\nSTRN STRN1\nA 10 A 12\n#\n"
    )
    single = (
        "_struct_sheet_range.sheet_id A\n_struct_sheet_range.beg_auth_asym_id A\n"
        "_struct_sheet_range.beg_auth_seq_id 15\n_struct_sheet_range.end_auth_seq_id 16\n#\n"
    )
    data = model.replace("#\nloop_", "#\n" + loop + single + "loop_", 1).encode()
    parsed = pdb.parse(data)
    states = secondary.from_file(data, parsed)
    # a loop row may run over two lines; a one-row category has no loop at all
    assert "".join(states.get(f"A:{n}", "-") for n in range(1, 18)) == "-HHHH----EEE--EE-"


def test_secondary_structure_from_c_alphas() -> None:
    from phylobot.structures import secondary
    from tests.test_structures import pdb_text

    # the test structures' C-alphas lie on an ideal helix: every residue but the ends
    parsed = pdb.parse(pdb_text({"A": "A" * 20}))
    found = secondary.from_geometry(parsed.chains[0])
    assert len(found) >= 16 and set(found.values()) == {secondary.HELIX}

    # a pleated strand (3.3 Å along, ±0.95 Å across) is extended, but alone: no strand
    def pleat(i: int) -> float:
        return 0.95 if i % 2 else -0.95

    lines = [record(i + 1, "CA", "ALA", "A", i + 1, (3.3 * i, 0, pleat(i)), "C") for i in range(12)]
    straight = pdb.parse(("\n".join(lines) + "\n").encode())
    assert secondary.from_geometry(straight.chains[0]) == {}
    # two such strands side by side, 4.8 Å apart: a ladder
    lines += [
        record(20 + i, "CA", "ALA", "A", 20 + i, (3.3 * (11 - i), 4.8, pleat(i + 1)), "C")
        for i in range(12)
    ]
    hairpin = pdb.parse(("\n".join(lines) + "\n").encode())
    strands = secondary.from_geometry(hairpin.chains[0])
    assert set(strands.values()) == {secondary.STRAND} and len(strands) >= 16


def test_uncertain_rows_for_download() -> None:
    from phylobot.structure_views import UNCERTAIN_COLUMNS, Shown, uncertain_rows
    from phylobot.structures import doubt, mapping

    residue = pdb.Residue(87, "", "HIS", "H", 20.0)
    site = mapping.Site("A:87", "A", residue, 4, "Q", 0.55)
    place = Place(0.5, ligand="HEM A142", ligand_name="HEM", distance=3.25)
    found = doubt.rows([site], {"A:87": place}, [("", 0.0)] * 4 + [("H", 0.4)])
    painted = Shown("a", "Node1", "AncBeta", "KKKKQ", [0.9] * 4 + [0.55], False)
    rows = uncertain_rows({"doubtful": found, "painted": painted})
    assert len(rows) == 1 and len(rows[0]) == len(UNCERTAIN_COLUMNS)
    row = dict(zip(UNCERTAIN_COLUMNS, rows[0], strict=True))
    assert (row["column"], row["chain"], row["number"], row["structure_residue"]) == (
        5,
        "A",
        "87",
        "H",
    )
    assert row["ligand"] == "HEM A142" and row["ligand_distance"] == 3.25  # unrounded
    assert (row["ancestor"], row["state"], row["pp"]) == ("AncBeta", "Q", 0.55)
    assert (row["runner_up"], row["runner_up_pp"]) == ("H", 0.4)
