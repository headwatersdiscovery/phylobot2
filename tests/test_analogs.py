"""The same ancestor across combinations (phylobot.analogs, phylobot.analog_views): the
matching, the tree viewer's popovers, the ancestor viewer's comparison and "Add all"."""

import csv
import io
import json
import uuid
from collections.abc import Mapping

import pytest
from django.test import Client

from phylobot import analog_views, analogs, jobs
from phylobot.models import Job, Library
from phylobot.modes import local_user
from phylobot.pipeline import ancestor_map
from tests.conftest import FakeStorage

LG, WAG, MUSCLE = "mafft/iqtree/LG", "mafft/iqtree/WAG", "muscle/iqtree/LG"
# Outgroup e. MAFFT's two trees agree, named differently; MUSCLE's resolves the ingroup
# as ((a,b),c),d: the same ingroup clade (Node9) by another history, and no (c,d) clade.
TREES = {
    LG: ("(e:0.1,(a:0.1,b:0.1)Node2:0.1,(c:0.1,d:0.1)Node3:0.1)Node1;",
         "(e:0.05,((a:0.1,b:0.1)Node2:0.1,(c:0.1,d:0.1)Node3:0.1)Node1:0.05);"),
    WAG: ("(e:0.1,(c:0.1,d:0.1)Node7:0.1,(a:0.1,b:0.1)Node8:0.1)Node6;",
          "(e:0.05,((c:0.1,d:0.1)Node7:0.1,(a:0.1,b:0.1)Node8:0.1)Node6:0.05);"),
    MUSCLE: ("(e:0.1,((a:0.1,b:0.1)Node5:0.1,c:0.1)Node4:0.1,d:0.1)Node9;",
             "(e:0.05,(((a:0.1,b:0.1)Node5:0.1,c:0.1)Node4:0.1,d:0.1)Node9:0.05);"),
}  # fmt: skip
ALIGNMENTS = {
    "mafft": {"a": "MKL", "b": "MKL", "c": "MRL", "d": "MRL", "e": "MKV"},
    "muscle": {"a": "MK-L", "b": "MK-L", "c": "MR-L", "d": "MR-L", "e": "MKV-"},
}
ANCESTORS = {
    LG: {"Node1": "MKL", "Node2": "MKL", "Node3": "MRL"},
    WAG: {"Node6": "MKL", "Node7": "MRL", "Node8": "MKL"},
    MUSCLE: {"Node9": "MR-L", "Node4": "MK-L", "Node5": "MK-L"},
}


def places() -> dict[str, dict[str, analogs.Place]]:
    return {key: analogs.places(rooted) for key, (_, rooted) in TREES.items()}


def test_matched_by_clade_flagging_a_different_history() -> None:
    found = analogs.index(places(), LG, by_clade=True)
    assert found["Node1"] == [
        analogs.Analog(WAG, "Node6", alike=True),
        analogs.Analog(MUSCLE, "Node9", alike=False),  # same clade, other branching inside
    ]
    assert found["Node2"] == [
        analogs.Analog(WAG, "Node8", True),
        analogs.Analog(MUSCLE, "Node5", True),
    ]
    assert found["Node3"] == [analogs.Analog(WAG, "Node7", True)]
    assert analogs.missing(places(), LG, found["Node3"]) == [MUSCLE]
    assert analogs.find(places(), LG, "NodeX", by_clade=True) == []


def test_unrooted_trees_match_by_partition_wherever_their_files_root_them() -> None:
    unrooted = {key: analogs.places(newick) for key, (newick, _) in TREES.items()}
    # The same tree rooted elsewhere: its nodes still match, by the subtrees meeting there.
    unrooted["other"] = analogs.places(
        "((a:0.1,b:0.1)NodeB:0.1,c:0.1,(d:0.1,e:0.1)NodeA:0.1)NodeC;"
    )
    found = analogs.index(unrooted, LG, by_clade=False)
    assert analogs.Analog("other", "NodeB", True) in found["Node2"]
    # Node1 (a,b | c,d | e) has no counterpart in MUSCLE's tree: it needs the same
    # branching on every side, which is the price of having no root.
    assert [a.combination for a in found["Node1"]] == [WAG]


def map_rows(rooted: bool) -> list[analogs.MapRow]:
    """ancestor_map.tsv for TREES, as ANCESTOR_MAP writes and the viewers read it."""
    lines = [
        f"{key}\t{'rooted' if rooted else 'unrooted'}\t{pair[1] if rooted else pair[0]}"
        for key, pair in TREES.items()
    ]
    return analogs.read_map(ancestor_map.build("\n".join(lines)))


@pytest.mark.parametrize("by_clade", [True, False])
def test_the_map_matches_exactly_as_the_trees_do(by_clade: bool) -> None:
    """The IDs stand in for the leaf sets: every node's analogs, alike flags included, are
    those of matching on the parsed trees."""
    trees = {
        key: analogs.places(rooted if by_clade else newick)
        for key, (newick, rooted) in TREES.items()
    }
    mapped = analogs.placed(map_rows(by_clade), by_clade)
    for combination in TREES:
        assert analogs.index(mapped, combination, by_clade) == analogs.index(
            trees, combination, by_clade
        )


def test_map_ids_name_the_sequences_not_their_order() -> None:
    """The same tree written another way round (input reordered, "Duplicate and run
    again") gives the same IDs; another clade gives another."""
    one = analogs.map_rows("x", "(e,((a,b)N2,(c,d)N3)N1);", rooted=True)
    two = analogs.map_rows("y", "(((d,c)M3,(b,a)M2)M1,e);", rooted=True)
    assert {r.place for r in one} == {r.place for r in two}
    assert analogs.clade_id(["a", "b"]) == analogs.clade_id(["b", "a"]) != analogs.clade_id(["a"])
    assert {r.place.leaves for r in one} == {2, 4}
    unrooted = analogs.map_rows("x", "(e,(a,b)N2,(c,d)N3)N1;", rooted=False)
    assert all(r.place.below == "" for r in unrooted)  # no clades without a root


def test_the_map_reads_back_what_it_wrote() -> None:
    rows = map_rows(rooted=True)
    text = analogs.write_map(rows)
    assert text.splitlines()[0] == "combination\tnode\tclade\tparts\tleaves"
    assert sorted(analogs.read_map(text), key=str) == sorted(rows, key=str)
    with pytest.raises(ValueError):
        analogs.read_map("node\tclade\n")


def test_identity_counts_against_the_longer_ancestor() -> None:
    assert analogs.identity("MKL", "MKL", 3, 3).percent == 100.0
    assert analogs.identity("MK-L", "MR-L", 3, 3).percent == pytest.approx(66.7)
    # A residue the frame could not draw still lengthens the ancestor it belongs to.
    assert analogs.identity("MKL", "MKL", 3, 4).fraction == 0.75
    assert analogs.identity("", "", 0, 0).fraction == 0.0


def finished_job(fake_storage: FakeStorage, ranks: Mapping[str, int | None] | None = None) -> Job:
    """The job of TREES; every combination ranked 1 by BIC unless `ranks` says otherwise
    (None: no rank, as a combination without a fit)."""
    job = Job.objects.create(
        owner=local_user(), name="analogs", params={"outgroup": ["e"], "gap_methods": []}
    )
    assert jobs.mark(job.id, Job.Status.RUNNING) and jobs.mark(job.id, Job.Status.SUCCEEDED)
    prefix = f"jobs/{job.id}/results/"
    combos: list[dict[str, object]] = []
    for key, (newick, rooted) in TREES.items():
        aligner, tree, model = key.split("/")
        combos.append(
            {"key": key, "aligner": aligner, "tree": tree, "model": model,
             "aligner_label": aligner.upper(), "model_label": model,
             "label": f"{aligner.upper()} · IQ-TREE · {model}"}
        )  # fmt: skip
        rank = (ranks or {}).get(key, 1)
        if rank is not None:
            combos[-1]["rank_bic"] = rank
        rows = ANCESTORS[key]
        posteriors = "node\tsite\tK\tL\tM\tR\n" + "".join(
            f"{node}\t{site}\t" + "\t".join("1.0" if s == c else "0.0" for s in "KLMR") + "\n"
            for node, seq in rows.items()
            for site, c in enumerate(seq, start=1)
        )
        files = {
            "tree.nwk": newick,
            "tree.rooted.nwk": rooted,
            "alignment.fasta": "".join(f">{n}\n{s}\n" for n, s in ALIGNMENTS[aligner].items()),
            "ancestors.fasta": "".join(f">{n}\n{s}\n" for n, s in rows.items()),
            "ancestors_posteriors.tsv": posteriors,
        }
        for name, text in files.items():
            fake_storage.objects[f"{prefix}{key}/{name}"] = text.encode()
    summary = {"primary": LG, "combinations": combos}
    fake_storage.objects[prefix + "summary.json"] = json.dumps(summary).encode()
    fake_storage.map_ancestors(job)
    return job


@pytest.mark.django_db
def test_tree_viewer_popovers_list_the_same_ancestor_elsewhere(
    client: Client, fake_storage: FakeStorage
) -> None:
    job = finished_job(fake_storage)
    page = client.get(f"/jobs/{job.id}/tree/", {"combination": LG}).content.decode()
    assert 'class="tree-node" data-node="Node1"' in page and "phylobot/tree.js" in page
    popover = page.split('class="node-popover" data-node="Node1"', 1)[1].split("</div>", 1)[0]
    assert "The same ancestor in 2 of 2 other combinations:" in popover
    assert "<strong>Node6</strong>" in popover and "<strong>Node9</strong>" in popover
    assert popover.count('class="pop-flag"') == 1  # Node9: same clade, another history
    assert "#analogs" not in popover  # no "Compare them" link (owner, 2026-10-30)
    lacking = page.split('class="node-popover" data-node="Node3"', 1)[1].split("</div>", 1)[0]
    assert "1 of 2" in lacking and "Not in MUSCLE · LG: its tree lacks this clade." in lacking


@pytest.mark.django_db
def test_ancestor_viewer_compares_and_measures_identity(
    client: Client, fake_storage: FakeStorage
) -> None:
    job = finished_job(fake_storage)
    page = client.get(
        f"/jobs/{job.id}/ancestors/", {"combination": LG, "node": "Node1"}
    ).content.decode()
    section = page.split('id="analogs"', 1)[1].split("</section>", 1)[0]
    rows = section.split("<tbody>", 1)[1].split("</tbody>", 1)[0].split("<tr")[1:]
    assert len(rows) == 3 and "<strong>Node1</strong>" in rows[0]
    assert "Node6" in rows[1] and "100.0%" in rows[1]
    # MUSCLE's Node9 differs at one residue of three, placed through the extant residues.
    assert "Node9" in rows[2] and "66.7%" in rows[2] and 'class="pop-flag"' in rows[2]
    assert ">Add all 3 to a new library</button>" in section
    assert 'form="library-add-analogs"' in section and 'id="library-add-analogs"' in page
    data = json.loads(
        section.split('id="aln-data-c0" type="application/json">', 1)[1].split("<", 1)[0]
    )
    # One tree source, so rows name the model alone; ◂ marks the ancestor shown.
    assert data["names"][-3:] == ["MAFFT Node1 · LG ◂", "MAFFT Node6 · WAG", "MUSCLE Node9 · LG"]
    # Another layout comes from the menu; anything else falls back to this alignment.
    each = client.get(
        f"/jobs/{job.id}/ancestors/", {"combination": LG, "node": "Node1", "compare_on": "own"}
    ).content.decode()
    assert 'id="aln-data-c1"' in each
    junk = client.get(
        f"/jobs/{job.id}/ancestors/", {"combination": LG, "node": "Node1", "compare_on": "x"}
    ).content.decode()
    assert 'id="aln-data-c1"' not in junk and "On MAFFT columns" in junk


@pytest.mark.django_db
def test_switching_combination_keeps_the_ancestor(
    client: Client, fake_storage: FakeStorage
) -> None:
    job = finished_job(fake_storage)
    page = client.get(
        f"/jobs/{job.id}/ancestors/",
        {"aligner": "muscle", "combination": MUSCLE, "node": "Node1", "shown": LG},
    ).content.decode()
    assert '<option value="Node9" selected>' in page


@pytest.mark.django_db
def test_add_all_puts_every_analog_in_the_library(
    client: Client, fake_storage: FakeStorage
) -> None:
    job = finished_job(fake_storage)
    url = f"/jobs/{job.id}/library/add-analogs/"
    data = {"combination": LG, "gaps": "original", "node": "Node1"}
    response = client.post(url, data | {"next": f"/jobs/{job.id}/ancestors/"})
    assert response.status_code == 302
    targets = Library.objects.get().targets
    assert [(t["combination"], t["node"]) for t in targets] == [
        (LG, "Node1"), (WAG, "Node6"), (MUSCLE, "Node9"),
    ]  # fmt: skip
    assert all(t["version"] == "original" for t in targets)
    client.post(url, data)  # again: nothing new
    assert len(Library.objects.get().targets) == 3
    # Only the job's own values; the analogs are found on the server, never posted.
    assert client.post(url, data | {"node": "Node99"}).status_code == 404
    assert client.post(url, data | {"combination": "x/y/z"}).status_code == 404
    assert client.post(url, data | {"gaps": "fitch"}).status_code == 404


# MAFFT has two models, WAG the worse by BIC; MUSCLE one.
RANKED = {LG: 1, WAG: 2, MUSCLE: 1}


def best_counts(page: str) -> dict[str, int]:
    """The tree viewer's {ancestor: reconstructions "best of each alignment" adds}."""
    marker = 'id="tree-select-best" type="application/json">'
    return dict(json.loads(page.split(marker, 1)[1].split("<", 1)[0]))


def test_best_of_each_alignment_is_rank_one_with_modelfinder_standing_for_its_twin() -> None:
    def combo(key: str, rank: int | None, fitted: str) -> dict[str, object]:
        aligner, tree, model = key.split("/")
        found = {"key": key, "aligner": aligner, "tree": tree, "model": model,
                 "fit": {"model": fitted}}  # fmt: skip
        return found | ({} if rank is None else {"rank_bic": rank})

    combos = [
        combo("mafft/iqtree/LG_G4", 1, "LG+G4"),  # the same fit as ModelFinder's pick
        combo("mafft/iqtree/modelfinder", 1, "LG+G4"),
        combo("mafft/iqtree/WAG_G4", 2, "WAG+G4"),
        combo("mafft/raxml/LG_G4", 3, "LG+G4"),  # another tree: its own fit
        combo("muscle/iqtree/LG_G4", 1, "LG+G4"),
        combo("prank/iqtree/LG_G4", None, ""),  # no fit, so not ranked
    ]
    assert analog_views.best_combinations(combos) == {
        "mafft/iqtree/modelfinder", "muscle/iqtree/LG_G4",
    }  # fmt: skip


@pytest.mark.django_db
def test_tree_viewer_offers_select_ancestors_with_best_of_each_alignment(
    client: Client, fake_storage: FakeStorage
) -> None:
    job = finished_job(fake_storage, RANKED)
    page = client.get(f"/jobs/{job.id}/tree/", {"combination": LG}).content.decode()
    assert "data-tree-select" in page and "Select Ancestors" in page
    assert "phylobot/tree_select.js" in page
    bar = page.split("data-tree-select-bar", 1)[1].split("</div>", 1)[0]
    assert f'data-combination="{LG}"' in bar and 'data-gaps="original"' in bar
    assert 'data-select-add="tree"' in bar and 'data-select-add="best"' in bar
    # Its controls have no names, so the tree's GET form never sends them.
    assert 'name="library"' not in bar
    assert 'id="library-add-selected"' in page and 'id="library-add-best"' in page
    # Per ancestor, what "best of each alignment" adds: MAFFT's LG and MUSCLE's, where its
    # tree has the clade (MUSCLE has no (c,d)); never MAFFT's WAG, ranked second.
    assert best_counts(page) == {"Node1": 2, "Node2": 2, "Node3": 1}
    # From WAG's tree its own ancestors are not the best: MAFFT's LG stands for MAFFT.
    page = client.get(f"/jobs/{job.id}/tree/", {"combination": WAG}).content.decode()
    assert best_counts(page) == {"Node6": 2, "Node7": 1, "Node8": 2}


@pytest.mark.django_db
def test_without_ranks_there_is_no_best_of_each_alignment(
    client: Client, fake_storage: FakeStorage
) -> None:
    job = finished_job(fake_storage, {LG: None, WAG: None, MUSCLE: None})
    page = client.get(f"/jobs/{job.id}/tree/", {"combination": LG}).content.decode()
    assert "Select Ancestors" in page and 'data-select-add="tree"' in page
    assert 'data-select-add="best"' not in page


@pytest.mark.django_db
def test_add_best_of_each_alignment_puts_the_selection_in_the_library(
    client: Client, fake_storage: FakeStorage
) -> None:
    job = finished_job(fake_storage, RANKED)
    url = f"/jobs/{job.id}/library/add-best/"
    back = f"/jobs/{job.id}/tree/?combination={LG}"
    data = {"combination": WAG, "gaps": "original", "node": ["Node6", "Node7"], "next": back}
    response = client.post(url, data)
    assert response.status_code == 302 and response["Location"] == back
    targets = Library.objects.get().targets
    # Found again on the server from WAG's tree: each alignment's best, WAG's own left out.
    assert [(t["combination"], t["node"]) for t in targets] == [
        (LG, "Node1"), (MUSCLE, "Node9"), (LG, "Node3"),
    ]  # fmt: skip
    assert all(t["version"] == "original" for t in targets)
    said = [str(m) for m in client.get(back).context["messages"]]
    assert said == [
        "Added 3 reconstructions of 2 ancestors (the best model of each alignment) to Library 1."
    ]
    client.post(url, data | {"node": ["Node6", "Node8"]})  # Node6's are in already
    assert len(Library.objects.get().targets) == 5
    # Only the job's own values.
    assert client.post(url, data | {"node": ["Node6", "Node99"]}).status_code == 404
    assert client.post(url, data | {"node": []}).status_code == 404
    assert client.post(url, data | {"combination": "x/y/z"}).status_code == 404
    assert client.post(url, data | {"gaps": "fitch"}).status_code == 404
    assert client.post(url, data | {"library": str(uuid.uuid4())}).status_code == 404


@pytest.mark.django_db
def test_add_best_with_nothing_to_add_makes_no_library(
    client: Client, fake_storage: FakeStorage
) -> None:
    # MAFFT's best is ranked as no combination here has it (none ranked 1), and MUSCLE's
    # tree has no (c,d) clade: WAG's Node7 is on no alignment's best tree.
    job = finished_job(fake_storage, {LG: 2, WAG: 3, MUSCLE: 1})
    back = f"/jobs/{job.id}/tree/?combination={WAG}"
    data = {"combination": WAG, "gaps": "original", "node": "Node7", "library": "new", "next": back}
    response = client.post(f"/jobs/{job.id}/library/add-best/", data)
    assert response.status_code == 302 and response["Location"] == back
    assert not Library.objects.exists()
    said = [str(m) for m in client.get(back).context["messages"]]
    assert said == [
        "None of the selected ancestors is on an alignment's best tree by BIC: nothing added."
    ]


@pytest.mark.django_db
def test_the_comparison_table_downloads_as_csv_and_excel(
    client: Client, fake_storage: FakeStorage
) -> None:
    """The table's own downloads (analog_views.comparison_export): a row per combination,
    with the counts behind each rounded identity."""
    job = finished_job(fake_storage)
    query = {"combination": LG, "node": "Node1", "gaps": "original"}
    page = client.get(f"/jobs/{job.id}/ancestors/", query).content.decode()
    assert f"/jobs/{job.id}/ancestors/combinations.csv" in page

    csv_response = client.get(f"/jobs/{job.id}/ancestors/combinations.csv", query)
    assert csv_response.status_code == 200
    assert csv_response["Content-Type"].startswith("text/csv")
    assert "Node1" in csv_response["Content-Disposition"]
    rows = list(csv.reader(io.StringIO(csv_response.content.decode())))
    assert rows[0][:2] == ["Combination", "Node"]
    assert [r[1] for r in rows[1:]] == ["Node1", "Node6", "Node9"]
    shown = rows[1]
    assert shown[rows[0].index("Shown")] == "yes"
    # The identity columns agree: matching residues over length is the percent shown.
    percent = rows[0].index("Identity to the ancestor shown (%)")
    matched = rows[0].index("Matching residues")
    over = rows[0].index("Over length")
    for row in rows[1:]:
        assert round(100 * int(row[matched]) / int(row[over]), 1) == float(row[percent])

    excel = client.get(f"/jobs/{job.id}/ancestors/combinations.xlsx", query)
    assert excel.status_code == 200
    assert excel["Content-Type"].startswith("application/vnd.openxmlformats")
    assert excel.content[:2] == b"PK"  # a zip: openpyxl wrote a workbook

    # Only the two formats, and only a job the user may see.
    assert client.get(f"/jobs/{job.id}/ancestors/combinations.tsv", query).status_code == 404
    assert client.get(f"/jobs/{uuid.uuid4()}/ancestors/combinations.csv", query).status_code == 404
    # An unknown combination falls back to one of this job's, exactly as the viewer does,
    # so the file still describes this job and never another.
    stray = client.get(
        f"/jobs/{job.id}/ancestors/combinations.csv", query | {"combination": "x/y/z"}
    )
    assert stray.status_code == 200
    assert [r[1] for r in list(csv.reader(io.StringIO(stray.content.decode())))[1:]] == [
        "Node1", "Node6", "Node9",
    ]  # fmt: skip


def rank_wag_second(fake_storage: FakeStorage, job: Job) -> None:
    """MAFFT's two models ranked 1 (LG) and 2 (WAG) by BIC; MUSCLE's one model 1."""
    name = f"jobs/{job.id}/results/summary.json"
    summary = json.loads(fake_storage.objects[name])
    for combo in summary["combinations"]:
        combo["rank_bic"] = 2 if combo["key"] == WAG else 1
    fake_storage.objects[name] = json.dumps(summary).encode()


@pytest.mark.django_db
def test_the_comparison_takes_each_alignments_best_models(
    client: Client, fake_storage: FakeStorage
) -> None:
    """`compare_top`: each alignment's best N by BIC (default 3), the ancestor shown
    always; the slider's end means every combination."""
    job = finished_job(fake_storage)
    rank_wag_second(fake_storage, job)
    url = f"/jobs/{job.id}/ancestors/"
    query = {"combination": MUSCLE, "aligner": "muscle", "node": "Node9"}

    def compared(page: str) -> list[str]:
        section = page.split('id="analogs"', 1)[1]
        rows = section.split("<tbody>", 1)[1].split("</tbody>", 1)[0].split("<tr")[1:]
        cells = [r.split("<td>", 2)[2] for r in rows]  # the Node column
        return ["shown" if c.startswith("<strong>") else c.split(">", 2)[1].split("<")[0]
                for c in cells]  # fmt: skip

    best = client.get(url, query | {"compare_top": "1"}).content.decode()
    assert 'name="compare_top" min="1" max="2" value="1"' in best
    assert "best model</output>" in best and "2 of the job's 2" not in best
    assert "by BIC: 1 of the job's 2 other combinations" in best
    assert compared(best) == ["shown", "Node1"]  # WAG's Node6 left out
    assert "compare_top=1" in best.split("combinations-alignment.csv?", 1)[1].split('"', 1)[0]
    # Default 3 is past the end (2): every combination, and the slider at its end.
    every = client.get(url, query).content.decode()
    assert compared(every) == ["shown", "Node1", "Node6"]
    assert 'value="2"' in every and "every model</output>" in every
    # The ancestor shown is always there, however low it ranks.
    low = client.get(
        url, {"combination": WAG, "node": "Node6", "compare_top": "1"}
    ).content.decode()
    assert compared(low) == ["shown", "Node1", "Node9"]
    # Junk falls back to the default.
    assert compared(client.get(url, query | {"compare_top": "x"}).content.decode()) == [
        "shown", "Node1", "Node6",
    ]  # fmt: skip
    # "Add all" adds what is compared.
    add = f"/jobs/{job.id}/library/add-analogs/"
    client.post(add, {"combination": MUSCLE, "gaps": "original", "node": "Node9",
                      "compare_top": "1"})  # fmt: skip
    assert [t["node"] for t in Library.objects.get().targets] == ["Node9", "Node1"]


@pytest.mark.django_db
def test_the_comparison_alignment_downloads(client: Client, fake_storage: FakeStorage) -> None:
    """The alignment drawn under the table (analog_views.alignment_export): CSV of its
    states or probabilities, Excel coloured as on the page; with an overview strip."""
    job = finished_job(fake_storage)
    query = {"combination": LG, "node": "Node1", "gaps": "original"}
    page = client.get(f"/jobs/{job.id}/ancestors/", query).content.decode()
    section = page.split('id="analogs"', 1)[1]
    assert 'class="aln-overview"' in section
    assert f"/jobs/{job.id}/ancestors/combinations-alignment.xlsx?" in section

    url = f"/jobs/{job.id}/ancestors/combinations-alignment"
    states = list(csv.reader(io.StringIO(client.get(f"{url}.csv", query).content.decode())))
    assert states[0][:4] == ["Frame", "Name", "Ancestor", "1"]
    ancestors = [r for r in states[1:] if r[2] == "yes"]
    assert [r[1] for r in ancestors] == [
        "Node1 · MAFFT · LG (shown)", "Node6 · MAFFT · WAG", "Node9 · MUSCLE · LG",
    ]  # fmt: skip
    pp = list(csv.reader(io.StringIO(
        client.get(f"{url}.csv", query | {"values": "pp"}).content.decode()
    )))  # fmt: skip
    for row_states, row_pp in zip(states[1:], pp[1:], strict=True):
        assert row_states[:3] == row_pp[:3]
        for state, value in zip(row_states[3:], row_pp[3:], strict=True):
            assert (value == "") == (state == "-" or row_states[2] == "no")
            assert value == "" or 0 <= float(value) <= 1
    excel = client.get(f"{url}.xlsx", query)
    assert excel.status_code == 200 and excel.content[:2] == b"PK"
    assert "Node1" in excel["Content-Disposition"]
    assert client.get(f"{url}.tsv", query).status_code == 404
    assert (
        client.get(f"/jobs/{uuid.uuid4()}/ancestors/combinations-alignment.csv", query).status_code
        == 404
    )
