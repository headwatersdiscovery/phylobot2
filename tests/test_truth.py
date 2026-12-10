"""A job on a simulated replicate, its ancestors scored against the truth (truth_views):
the job page's "Accuracy Against Simulated Truth"."""

import json

import pytest
from django.test import Client

from phylobot import jobs, truth_views
from phylobot.models import Job
from phylobot.modes import local_user
from tests.conftest import FakeStorage

AA = "ARNDCQEGHILKMFPSTWYV"
KEY = "provided1/provided1/LG+G4"
EXTANT = {"sim001": "MKL", "sim002": "MKL", "sim003": "MRL", "sim004": "MRI", "sim005": "MRI"}
TRUE_TREE = (
    "((sim001:0.1,sim002:0.1)Node2:0.1,(sim003:0.1,(sim004:0.1,sim005:0.1)Node4:0.1)Node3:0.1)"
    "Node1;\n"
)
# IQ-TREE's unrooted tree of the same topology, its own node names.
JOB_TREE = "(sim001:0.1,sim002:0.1,(sim003:0.1,(sim004:0.1,sim005:0.1)Node3:0.1)Node2:0.2)Node1;\n"
TRUE_ANCESTORS = {"Node1": "MKL", "Node2": "MKL", "Node3": "MRL", "Node4": "MRI"}


def row(node: str, site: int, state: str, pp: float) -> str:
    rest = (1 - pp) / 19
    return "\t".join([node, str(site)] + [f"{pp if a == state else rest:.5f}" for a in AA])


def setup(fake_storage: FakeStorage) -> Job:
    """A simulation (replicate 3) and a job on it: Node3 (true Node4) wrong at site 3 with
    PP 0.95, every other call right at PP 0.9."""
    simulation = Job.objects.create(owner=local_user(), name="sims", params={"simulate": True})
    for job in (simulation,):
        assert jobs.mark(job.id, Job.Status.RUNNING) and jobs.mark(job.id, Job.Status.SUCCEEDED)
    truth = f"jobs/{simulation.id}/results/replicates/3/"
    fake_storage.objects[truth + "true_tree.nwk"] = TRUE_TREE.encode()
    fake_storage.objects[truth + "true_alignment.fasta"] = "".join(
        f">{n}\n{s}\n" for n, s in EXTANT.items()
    ).encode()
    fake_storage.objects[truth + "true_ancestors.fasta"] = "".join(
        f">{n}\n{s}\n" for n, s in TRUE_ANCESTORS.items()
    ).encode()
    job = Job.objects.create(owner=local_user(), name="recon", params={
        "simulated": True, "simulated_from": {"job": str(simulation.id), "seed": 3, "name": "sims"},
    })  # fmt: skip
    assert jobs.mark(job.id, Job.Status.RUNNING) and jobs.mark(job.id, Job.Status.SUCCEEDED)
    prefix = f"jobs/{job.id}/results/"
    calls = {"Node1": "MKL", "Node2": "MRL", "Node3": "MRL"}  # Node3's site 3: L, truly I
    posteriors = ["node\tsite\t" + "\t".join(AA)] + [
        row(node, i + 1, state, 0.95 if (node, i) == ("Node3", 2) else 0.9)
        for node, seq in calls.items() for i, state in enumerate(seq)
    ]  # fmt: skip
    combo = {"key": KEY, "aligner": "provided1", "tree": "provided1", "model": "LG+G4",
             "label": "true alignment × true tree × LG+G4", "rank_bic": 1}  # fmt: skip
    files = {
        "summary.json": json.dumps({"combinations": [combo]}),
        f"{KEY}/alignment.fasta": "".join(f">{n}\n{s}\n" for n, s in EXTANT.items()),
        f"{KEY}/tree.nwk": JOB_TREE,
        f"{KEY}/ancestors_posteriors.tsv": "\n".join(posteriors) + "\n",
    }
    for name, text in files.items():
        fake_storage.objects[prefix + name] = text.encode()
    truth_views.score.cache_clear()
    return Job.objects.get(id=job.id)  # as marked


@pytest.mark.django_db
def test_scored_against_the_truth(client: Client, fake_storage: FakeStorage) -> None:
    job = setup(fake_storage)
    page = client.get(f"/jobs/{job.id}/").content.decode()
    assert f'hx-get="/jobs/{job.id}/truth/" hx-trigger="load"' in page
    assert 'href="#truth">Accuracy Against Simulated Truth</a>' in page

    found = truth_views.context(job)
    assert found is not None
    score = found["rows"][0]["score"]
    # Node1, Node2, Node3 of the job are the true Node2... rooted on sim001: every node
    # but the true root matches; 3 columns each.
    assert score.nodes == 3 and score.calls == 9
    assert score.confident_wrong == 1  # Node3, site 3, at 0.95
    assert score.accuracy == pytest.approx(8 / 9)
    assert score.mean_pp == pytest.approx((8 * 0.9 + 0.95) / 9)
    assert score.gap == pytest.approx(score.mean_pp - score.accuracy)
    # The one wrong call's true residue had (1 - 0.95) / 19: below AltAll's 0.2.
    assert score.caught == 0

    section = client.get(f"/jobs/{job.id}/truth/").content.decode()
    assert "Accuracy Against Simulated Truth" in section and "Replicate 3 of" in section
    assert "0.889" in section and "<circle" in section and "This job" in section


@pytest.mark.django_db
def test_without_the_simulation(client: Client, fake_storage: FakeStorage) -> None:
    """The simulation deleted: said, never an error."""
    job = setup(fake_storage)
    Job.objects.filter(id=job.params["simulated_from"]["job"]).update(
        deleted_at="2026-11-26T00:00Z"
    )
    assert truth_views.context(job) is None
    section = client.get(f"/jobs/{job.id}/truth/").content.decode()
    assert "Not available" in section
    # A job not on simulated data offers none.
    plain = Job.objects.create(owner=local_user(), params={})
    assert jobs.mark(plain.id, Job.Status.RUNNING) and jobs.mark(plain.id, Job.Status.SUCCEEDED)
    assert f"/jobs/{plain.id}/truth/" not in client.get(f"/jobs/{plain.id}/").content.decode()


@pytest.mark.django_db
def test_overlaid_reliability_and_depth(client: Client, fake_storage: FakeStorage) -> None:
    """Several combinations on one reliability diagram: "show plot below" plots one,
    "Plot All Combinations Together" every one (a colour and a line style each, a key),
    each series removable, "Remove All but One" keeps the first; and accuracy by depth."""
    job = setup(fake_storage)
    prefix = f"jobs/{job.id}/results/"
    other = "mafft/provided1/LG+G4"
    summary = json.loads(fake_storage.objects[prefix + "summary.json"])
    summary["combinations"].append(dict(summary["combinations"][0], key=other, aligner="mafft",
                                        label="MAFFT × true tree × LG+G4"))  # fmt: skip
    fake_storage.objects[prefix + "summary.json"] = json.dumps(summary).encode()
    for name in ("alignment.fasta", "tree.nwk", "ancestors_posteriors.tsv"):
        fake_storage.objects[f"{prefix}{other}/{name}"] = fake_storage.objects[
            f"{prefix}{KEY}/{name}"
        ]
    url = f"/jobs/{job.id}/truth/"
    first = client.get(url).content.decode()
    assert "Accuracy Against Simulated Truth" in first and ">show plot below</button>" in first
    assert first.count('class="this"') == 1 and "Plot All Combinations Together" in first
    assert "Remove All but One" not in first and "legend-remove" not in first
    # Reliability's reading is a "?" by its heading.
    assert 'popovertarget="help-reliability-truth"' in first
    # Both, overlaid: each its own colour, a key with a remove button per series.
    both = client.get(url, {"plot": "all"}).content.decode()
    assert both.count('class="this"') == 2 and "Remove All but One" in both
    # The plot's key, right of it, is the selector: a row per series, each with a ×
    # (class "hover", so downloads leave it out) that plots the others without it.
    assert both.count('class="hover legend-remove"') == 2
    remove_mafft = f"{url}?plot={KEY.replace('/', '%2F').replace('+', '%2B')}"
    assert f'hx-get="{remove_mafft}"' in both
    assert 'stroke="#2a78d6"' in both and 'stroke="#eb6834"' in both
    assert 'class="truth-legend"' not in both  # no second, separate key
    one = client.get(url, {"plot": [other]}).content.decode()
    assert one.count('class="this"') == 1 and "MAFFT × true tree" in one.split("By Depth")[1]
    # By depth: three ancestors, too few for quarters; the scatters still drawn.
    assert "By Depth" in first and "no quarters" in first and "Accuracy per ancestor" in first
    assert "Distance to the nearest tip" in first and "Average distance to tips" in first
    assert first.count('data-filename="truth.') >= 5  # the diagram and a 2 x 2 grid
    # The ESR-style 8-colour overlay styles cycle into dashes after the eighth.
    from phylobot import esr_views

    assert esr_views.overlay_style(0) == ("#2a78d6", "")
    assert esr_views.overlay_style(8) == ("#2a78d6", "7 4")


def test_average_distance_to_tips() -> None:
    """Below a node on a rooted tree (its height), or to every tip without a root."""
    tree = "((a:1,b:3)X:2,c:4)R;"
    below = truth_views.mean_tip_distances(tree, below=True)
    assert below["X"] == pytest.approx(2) and below["R"] == pytest.approx((3 + 5 + 4) / 3)
    every = truth_views.mean_tip_distances(tree, below=False)
    assert every["X"] == pytest.approx((1 + 3 + 6) / 3)
