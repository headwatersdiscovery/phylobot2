"""Structure panels as PyMOL and ChimeraX scripts (phylobot.structures.scripts)."""

from phylobot.structures import scripts
from phylobot.structures.scripts import Header, Row

HEADER = Header("Node3 on 2DN2\nload evil.py", "Changes between the two sequences", "j", "k", "cif")
ROWS = [
    Row(
        "A", 10, "", "LYS", "#D55E00", 4, "K", 0.62, "R", 0.9, "K5R", ("pb_changes", "pb_uncertain")
    ),
    Row("A", 52, "A", "GLY", "#b4bac4", 5, "G", 0.99),
    Row(
        "B", -3, "", "ALA", "#d55e00", 9, "-", None, "A", None, "-10A", ("pb_changes", "pb_absent")
    ),
    Row("_", 7, "", "SER", "#f1f2f4", None, selections=("pb_unmapped",)),
]


def test_selections_name_residues_as_the_structure_numbers_them() -> None:
    assert scripts.pymol_spec(ROWS[:3]) == "(chain A and resi 10+52A) or (chain B and resi \\-3)"
    assert scripts.chimerax_spec(ROWS) == "/A:10,52A /B:-3 :7"
    assert scripts.pymol_spec([ROWS[3]]) == '(chain "" and resi 7)'
    assert scripts.pymol_spec([]) == "none" and scripts.chimerax_spec([]) == ""


def test_neighbours_in_the_file_are_written_as_ranges() -> None:
    rows = [Row("A", n, "", "GLY", "#000000", n, order=i) for i, n in enumerate([1, 2, 3, 5, 6])]
    rows.append(Row("A", 6, "A", "GLY", "#000000", 9, order=5))  # an insertion code: alone
    rows.append(Row("A", 7, "", "GLY", "#000000", 10, order=6))
    assert scripts.pymol_spec(rows) == "(chain A and resi 1-3+5-6+6A+7)"
    assert scripts.chimerax_spec(rows) == "/A:1-3,5-6,6A,7"
    # consecutive numbers, but a residue between them in the file is not in the list
    apart = [
        Row("A", 52, "", "GLY", "#000000", 1, order=0),
        Row("A", 53, "", "GLY", "#000000", 2, order=2),
    ]
    assert scripts.chimerax_spec(apart) == "/A:52,53"
    negative = [Row("A", n, "", "GLY", "#000000", 1, order=i) for i, n in enumerate([-2, -1, 0])]
    assert scripts.pymol_spec(negative) == "(chain A and resi \\-2+\\-1+0)"


def test_pymol_script_colours_selects_and_labels() -> None:
    text = scripts.pymol(HEADER, ROWS)
    # user text stays on one comment line
    assert "# PhyloBot: Node3 on 2DN2 load evil.py" in text
    assert not any(line.startswith("load evil") for line in text.splitlines())
    assert "load structure.cif, pb" in text
    # one colour per distinct colour, case-folded
    assert text.count("set_color") == 3
    assert "color pb_c0, pb and ((chain A and resi 10) or (chain B and resi \\-3))" in text
    both = "(chain A and resi 10) or (chain B and resi \\-3)"
    assert f"select pb_changes, pb_changes or (pb and ({both}))" in text
    assert "select pb_differs, none" in text  # every selection exists, empty or not
    assert 'label pb and chain A and resi 10 and name CA, "K5R"' in text


def test_chimerax_script_and_attributes() -> None:
    text = scripts.chimerax(HEADER, ROWS)
    assert "open structure.cif" in text
    assert "color /A:10 /B:-3 #d55e00 target ac" in text
    assert "name pb_changes /A:10 /B:-3" in text and "name pb_differs" not in text
    assert 'label /A:10 residues text "K5R"' in text
    attributes = scripts.defattr(ROWS)
    assert attributes.splitlines()[:3] == [
        "attribute: pb_pp",
        "match mode: 1-to-1",
        "recipient: residues",
    ]
    assert "\t/A:52A\t0.9900" in attributes and "/B:-3" not in attributes


def test_table_lists_every_residue() -> None:
    lines = scripts.table(ROWS, "Node3", "Node\t4").splitlines()
    assert lines[0].split("\t")[:8] == ["chain", "residue", "name", "column", "Node3", "Node3 pp",
                                        "Node 4", "Node 4 pp"]  # fmt: skip
    first = ["A", "10", "LYS", "5", "K", "0.6200", "R", "0.9000", "K5R", "pb_changes,pb_uncertain"]
    assert lines[1].split("\t") == [*first, "#D55E00", "", "", "", ""]
    assert lines[4].split("\t")[3] == ""  # no column
    assert len(lines) == 5
