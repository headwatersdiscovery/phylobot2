"""Users' simulations (phylobot.simulations, simulation_views): the Simulations page's
form, the jobs it queues, the replicates' registration as simulated alignments, the job
page, and "use in a new job" marking jobs on simulated data."""

import json
import re
from pathlib import Path
from typing import Any

import pytest
from django.contrib.auth.models import User
from django.test import Client

from phylobot import alignments, drafts, filelist, jobs, simulations
from phylobot.executors import build_params, expected_tasks
from phylobot.models import Alignment, Job, JobDraft
from phylobot.modes import local_user
from phylobot.simulate import parse
from tests.conftest import FakeStorage

ROOTED = "((a:0.1,b:0.2)Node2:0.15,(c:0.3,d:0.4)Node3:0.15)Node1;"
COMBO = "mafft/iqtree/modelfinder"


def finished_job(fake_storage: FakeStorage, owner: User | None = None) -> Job:
    """A finished analysis: one combination with a rooted tree and masked ancestors."""
    job = Job.objects.create(
        owner=owner or local_user(), name="ime2", params={"gap_methods": ["fitch"]}
    )
    assert jobs.mark(job.id, Job.Status.RUNNING) and jobs.mark(job.id, Job.Status.SUCCEEDED)
    prefix = f"jobs/{job.id}/results/"
    combo = {"key": COMBO, "aligner": "mafft", "tree": "iqtree", "model": "modelfinder",
             "label": "MAFFT · IQ-TREE · ModelFinder"}  # fmt: skip
    files = {
        "summary.json": json.dumps({"combinations": [combo]}),
        f"{COMBO}/tree.nwk": "(a:0.1,b:0.2,(c:0.3,d:0.4)Node3:0.3)Node1;",
        f"{COMBO}/tree.rooted.nwk": ROOTED,
        f"{COMBO}/ancestors.fasta": ">Node1\nMKLV\n>Node2\nMKLA\n>Node3\nMKLW\n",
        f"{COMBO}/ancestors.gaps-fitch.fasta": ">Node1\nMK-V\n>Node2\nMKLA\n>Node3\nM-LW\n",
    }
    for name, text in files.items():
        fake_storage.objects[prefix + name] = text.encode()
    return job


def form(**changes: Any) -> dict[str, Any]:
    data = {
        "name": "test", "seed": 7, "tree_source": "random", "shape": "yh", "taxa": 10,
        "length_min": 0.02, "length_mean": 0.1, "length_max": 0.3, "birth": 0.1, "death": 0.05,
        "root_source": "random", "root_length": 200, "matrix": "LG", "rate": "G4",
        "alpha": 0.5, "invariant": 0.1, "insertion_rate": 0.03, "deletion_rate": 0.03,
        "indel_mean": 3, "replicates": 3,
    }  # fmt: skip
    return data | changes


@pytest.mark.django_db
def test_page_and_a_random_simulation(client: Client, fake_storage: FakeStorage) -> None:
    page = client.get("/simulations/").content.decode()
    assert "<h1>Simulations</h1>" in page
    assert 'aria-current="page" title="Evolve sequences on a known tree' in page
    # AliSim is a link to its paper; the long blurb is gone; an "On this page" sidebar.
    assert 'href="https://doi.org/10.1093/molbev/msac092"' in page and ">AliSim</a>" in page
    assert "keep the truth" not in page
    assert 'data-toc aria-label="On this page"' in page and 'href="#my-simulations"' in page
    response = client.post("/simulations/", form(indels="on"))
    job = Job.objects.get()
    assert response.status_code == 302 and response["Location"] == f"/jobs/{job.id}/"
    spec = parse(job.params["spec"])  # the stored spec is a valid spec
    assert job.params["simulate"] and spec.seeds == (7, 8, 9) and spec.names == "neutral"
    assert job.params["spec"]["tree"] == {"random": "yh", "taxa": 10, "lengths": [0.02, 0.1, 0.3]}
    assert job.params["spec"]["model"] == {"substitution": "LG+G4{0.5}"}
    assert job.params["spec"]["indels"] == {"rates": "0.03,0.03", "sizes": "GEO{3},GEO{3}"}
    inputs = f"jobs/{job.id}/inputs/"
    assert fake_storage.list_keys(inputs) == [inputs + "spec.json"]
    assert json.loads(fake_storage.objects[inputs + "spec.json"]) == job.params["spec"]
    assert job.work_units is not None and expected_tasks(job.params) == 9


@pytest.mark.django_db
def test_simulation_on_a_job_tree(client: Client, fake_storage: FakeStorage) -> None:
    source = finished_job(fake_storage)
    options = client.get("/simulations/trees/", {"job": str(source.id)}).content.decode()
    assert f'value="{COMBO}" selected' in options and '<option value="Node2"' in options
    data = form(tree_source="job", job=source.id, combination=COMBO, root_source="ancestor",
                node="Node3", rate="I+G4", invariant=0.2)  # fmt: skip
    assert client.post("/simulations/", data).status_code == 302
    job = Job.objects.exclude(id=source.id).get()
    inputs = f"jobs/{job.id}/inputs/"
    # Leaves renamed sim001...; the job's node names kept; the real names beside it.
    tree = fake_storage.objects[inputs + "sim_tree.nwk"].decode()
    assert "a:" not in tree and "sim001" in tree and "Node2" in tree
    names = fake_storage.objects[inputs + "names.tsv"].decode()
    assert names == "simulated\toriginal\nsim001\ta\nsim002\tb\nsim003\tc\nsim004\td\n"
    # The root: Node3 with the job's own gap placement (Fitch), gaps removed.
    assert fake_storage.objects[inputs + "sim_root.fasta"] == b">root\nMLW\n"
    assert job.params["spec"]["model"] == {"substitution": "LG+I{0.2}+G4{0.5}"}
    assert job.params["spec"]["simulation"]["names"] == "keep"
    assert job.params["simulation_of"] == {
        "kind": "job", "job": str(source.id), "combination": COMBO,
        "label": "ime2 · MAFFT · IQ-TREE · ModelFinder", "node": "Node3", "version": "fitch",
    }  # fmt: skip
    plan = simulations.describe(job.params)
    assert plan[0].startswith("simulate 3 replicates on the tree of ime2") and "Node3" in plan[1]


@pytest.mark.django_db
def test_build_params_passes_the_staged_files_only(tmp_path: Path) -> None:
    for name in ("spec.json", "sim_tree.nwk", "sim_root.fasta"):
        (tmp_path / name).write_text("x")
    job = Job.objects.create(owner=local_user(), params={
        "simulate": True, "spec": {"simulation": {"seeds": [1]}}, "simulation_of": {"x": 1},
    })  # fmt: skip
    params = build_params(job, tmp_path, tmp_path / "out")
    assert params["simulate"] == str(tmp_path / "spec.json")  # a path, never the stored True
    assert params["sim_tree"] == str(tmp_path / "sim_tree.nwk")
    assert params["sim_root"] == str(tmp_path / "sim_root.fasta")
    assert "spec" not in params and "simulation_of" not in params


@pytest.mark.django_db
@pytest.mark.parametrize(
    ("changes", "message"),
    [
        ({"root_source": "ancestor"}, "A random tree has no ancestors"),
        ({"length_min": 0.1, "length_max": 0.1, "length_mean": 0.1}, "minimum below"),
        ({"shape": "bd", "birth": 0.1, "death": 0.2}, "death rate must be below"),
        ({"root_source": "paste", "root_text": ">x\nMKLB"}, "20 amino acids"),
        ({"replicates": 101}, "100"),
        ({"taxa": 400, "root_length": 5000, "replicates": 100}, "the limit is"),
        ({"tree_source": "job"}, "Choose one of your finished jobs"),
    ],
)
def test_bad_simulations_are_refused(
    client: Client, fake_storage: FakeStorage, changes: dict[str, Any], message: str
) -> None:
    page = client.post("/simulations/", form(**changes)).content.decode()
    assert message in page and not Job.objects.exists()


@pytest.mark.django_db
def test_another_users_job_tree_is_refused(client: Client, fake_storage: FakeStorage) -> None:
    other = finished_job(fake_storage, User.objects.create(username="other"))
    data = form(tree_source="job", job=other.id, combination=COMBO, root_source="random")
    assert "Choose one of your finished jobs" in client.post("/simulations/", data).content.decode()
    options = client.get("/simulations/trees/", {"job": str(other.id)}).content.decode()
    assert COMBO not in options


def finished_simulation(fake_storage: FakeStorage) -> Job:
    spec = simulations.build_spec(
        description="", tree={"random": "yh", "taxa": 3, "lengths": [0.1, 0.2, 0.3]},
        root={"length": 4}, model="LG", indels=None, seed=5, replicates=2,
    )  # fmt: skip
    job = Job.objects.create(owner=local_user(), name="sims", params={"simulate": True,
                             "spec": spec, "simulation_of": {"kind": "random"}})  # fmt: skip
    assert jobs.mark(job.id, Job.Status.RUNNING) and jobs.mark(job.id, Job.Status.SUCCEEDED)
    for seed in (5, 6):
        folder = f"jobs/{job.id}/results/replicates/{seed}/"
        unaligned = b">sim001\nMKL\n>sim002\nMQL\n>sim003\nMKQL\n"
        fake_storage.objects[folder + "input.fasta"] = unaligned
        fake_storage.objects[folder + "true_alignment.fasta"] = (
            b">sim001\nMK-L\n>sim002\nM-QL\n>sim003\nMKQL\n"
        )
        fake_storage.objects[folder + "true_tree.nwk"] = b"(sim001:0.1,sim002:0.2,sim003:0.3)4;\n"
        fake_storage.objects[folder + "provenance.json"] = b"{}"
    job.refresh_from_db()
    return job


@pytest.mark.django_db
def test_replicates_join_my_alignments_as_simulated(fake_storage: FakeStorage) -> None:
    job = finished_simulation(fake_storage)
    records = alignments.register_job(job)
    assert [(r.job_key, r.simulated, r.sequences, r.columns) for r in records] == [
        ("replicate5", True, 3, 4), ("replicate6", True, 3, 4),
    ]  # fmt: skip
    assert alignments.register_job(job) == records  # idempotent
    rows = [alignments.Row("sim001", "", "MKL")]
    copy = alignments.store(local_user(), "edited", rows, "protein", 1,
                            origin=Alignment.Origin.EDIT, derived_from=records[0])  # fmt: skip
    assert copy.simulated  # a copy of simulated data is simulated too


@pytest.mark.django_db
def test_job_page_and_use_in_a_new_job(client: Client, fake_storage: FakeStorage) -> None:
    job = finished_simulation(fake_storage)
    alignments.register_job(job)
    page = client.get(f"/jobs/{job.id}/").content.decode()
    assert "Simulated Replicates" in page and "Duplicate and run again" not in page
    assert client.get("/jobs/new/", {"from": str(job.id)}).status_code == 404
    # "Reconstruct From Sequences Alone": New Job with the replicate's sequences only.
    assert re.search(
        rf'name="simulation" value="{job.id}"><input type="hidden" name="replicate" value="6">',
        page,
    )
    assert ">Reconstruct From Sequences Alone</button>" in page
    assert "true_alignment.fasta" in page and "View alignment" in page

    new = client.get("/jobs/new/", {"simulation": str(job.id), "replicate": "6"}).content.decode()
    assert "Step 3 holds replicate 6" in new and "&gt;sim001" in new
    assert f'name="simulated_from" value="{job.id}:6"' in new
    response = client.post("/jobs/new/", {
        "sequences_text": ">sim001\nMKLAAAAAAAA\n>sim002\nMQLAAAAAAAA\n>sim003\nMKQLAAAAAAA\n"
                          ">sim004\nMKQLAAAAAAW\n",
        "simulated_from": f"{job.id}:6", "aligners": ["mafft"], "seed": 1, "seqtype": "auto",
        "analyses": "both", "stop_after": "alignments",
    })  # fmt: skip
    assert response.status_code == 302, response.content.decode()[:2000]
    analysis = Job.objects.exclude(id=job.id).get()
    assert analysis.params["simulated"] is True
    assert analysis.params["simulated_from"] == {"job": str(job.id), "seed": 6, "name": "sims"}
    banner = client.get(f"/jobs/{analysis.id}/").content.decode()
    assert "This job ran on simulated sequences" in banner and "replicate\n    6" in banner


@pytest.mark.django_db
def test_simulated_from_must_be_the_users_simulation(
    client: Client, fake_storage: FakeStorage
) -> None:
    owner = User.objects.create(username="other")
    other = Job.objects.create(owner=owner, params={"simulate": True})
    query = {"simulation": str(other.id), "replicate": "1"}
    assert client.get("/jobs/new/", query).status_code == 404
    page = client.post("/jobs/new/", {
        "sequences_text": ">a\nMKL\n>b\nMKL\n>c\nMKL\n>d\nMKL\n", "simulated_from": f"{other.id}:1",
        "aligners": ["mafft"], "seed": 1,
    }).content.decode()  # fmt: skip
    assert "That simulation is not one of yours." in page and Job.objects.count() == 1


def test_replicate_files_are_described() -> None:
    keys = [f"replicates/5/{name}" for name in filelist.SIMULATION]
    tables = filelist.file_tables(keys)
    assert [t.title for t in tables] == ["Replicate (seed 5)"]
    assert all(description for _, _, description in tables[0].rows)


def test_model_strings() -> None:
    assert simulations.model_string("WAG", "", 0.5, 0.1) == "WAG"
    assert simulations.model_string("LG", "G4", 0.75, 0.1) == "LG+G4{0.75}"
    assert simulations.model_string("LG", "I+G4", 1, 0.25) == "LG+I{0.25}+G4{1}"
    with pytest.raises(ValueError):
        simulations.model_string("LG; rm", "G4", 1, 0)


@pytest.mark.django_db
def test_job_picker_lists_finished_jobs_with_trees(
    client: Client, monkeypatch: pytest.MonkeyPatch
) -> None:
    owner = local_user()
    made = {}
    for name, params, status in (
        ("ime2 full", {}, Job.Status.SUCCEEDED),
        ("ime2 aligned", {"stop_after": "alignments"}, Job.Status.SUCCEEDED),
        ("ime2 failed", {}, Job.Status.FAILED),
        ("a simulation", {"simulate": True}, Job.Status.SUCCEEDED),
        ("lysin trees", {"stop_after": "trees"}, Job.Status.SUCCEEDED),
    ):
        made[name] = Job.objects.create(owner=owner, name=name, params=params, status=status)
    Job.objects.create(owner=User.objects.create_user("eve"), name="ime2 theirs",
                       status=Job.Status.SUCCEEDED)  # fmt: skip

    def picked(query: str = "") -> list[str]:
        page = client.get(f"/simulations/jobs/?{query}").content.decode()
        return re.findall(r'data-label="([^"·]*) ·', page)

    assert picked() == ["lysin trees", "ime2 full"]  # newest first
    assert picked("q=IME2") == ["ime2 full"]
    assert picked(f"q={str(made['lysin trees'].id)[:6]}") == ["lysin trees"]
    assert (
        "No finished job with trees matches"
        in client.get("/simulations/jobs/?q=zz").content.decode()
    )

    page = client.get("/simulations/").content.decode()
    assert 'name="job" id="sim-job" value=""' in page and "Choose a job…" in page
    assert '<select name="job"' not in page  # no long menu

    monkeypatch.setattr("phylobot.simulation_views.PICKER_PAGE", 1)
    first = client.get("/simulations/jobs/").content.decode()
    assert first.count("data-pick=") == 1 and "page=1" in first
    assert picked("page=1") == ["ime2 full"]


@pytest.mark.django_db
def test_my_simulations_sort_and_search(client: Client) -> None:
    Job.objects.create(owner=local_user(), name="sim A", params={"simulate": True})
    page = client.get("/simulations/").content.decode()
    assert 'id="simulations-table"' in page and 'data-table-search="simulations-table"' in page
    assert '<button type="button" class="sort">Submitted</button>' in page


def ranked_job(fake_storage: FakeStorage) -> Job:
    """MAFFT with protein models (WAG+G4 best, LG+G4 2) and a codon one (its own rank 1),
    and MUSCLE with one protein model; MUSCLE's has no ancestors."""
    job = Job.objects.create(owner=local_user(), name="ranked", params={})
    assert jobs.mark(job.id, Job.Status.RUNNING) and jobs.mark(job.id, Job.Status.SUCCEEDED)
    prefix = f"jobs/{job.id}/results/"
    rows = [("mafft", "LG+G4", "amino", 2), ("mafft", "WAG+G4", "amino", 1),
            ("mafft", "GY+F3X4+G4", "codon", 1), ("muscle", "JTT+G4", "amino", 1)]  # fmt: skip
    combos = []
    for aligner, model, data, rank in rows:
        key = f"{aligner}/iqtree/{model}"
        combos.append({"key": key, "aligner": aligner, "tree": "iqtree", "model": model,
                       "aligner_label": aligner.upper(), "model_label": model, "data": data,
                       "label": f"{aligner.upper()} · IQ-TREE · {model}", "rank_bic": rank,
                       "fit": {"model": model}})  # fmt: skip
        fake_storage.objects[f"{prefix}{key}/tree.rooted.nwk"] = ROOTED.encode()
        if aligner == "mafft":
            fake_storage.objects[f"{prefix}{key}/ancestors.fasta"] = (
                b">Node1\nMKLV\n>Node2\nMKLA\n>Node3\nMKLW\n"
            )
    summary = {"primary": "mafft/iqtree/WAG+G4", "combinations": combos}
    fake_storage.objects[prefix + "summary.json"] = json.dumps(summary).encode()
    return job


@pytest.mark.django_db
def test_tree_by_alignment_then_model(client: Client, fake_storage: FakeStorage) -> None:
    """The tree is chosen as on the ESR page: an alignment (protein and codon apart, as
    BIC ranks them), then its models with the best by BIC first, marked and chosen."""
    source = ranked_job(fake_storage)
    url = "/simulations/trees/"
    page = client.get(url, {"job": str(source.id)}).content.decode()
    aligners = page.split('name="sim_aligner"', 1)[1].split("</select>", 1)[0]
    assert re.findall(r'<option value="([^"]+)"', aligners) == [
        "mafft/amino", "mafft/codon", "muscle/amino",
    ]  # fmt: skip
    assert '<option value="mafft/amino" selected>MAFFT · protein</option>' in aligners
    models = page.split('name="combination"', 1)[1].split("</select>", 1)[0]
    assert re.findall(r'<option value="([^"]+)"', models) == [
        "mafft/iqtree/WAG+G4", "mafft/iqtree/LG+G4",
    ]  # fmt: skip
    assert 'value="mafft/iqtree/WAG+G4" selected>★ WAG+G4 (best fit by BIC)' in models
    assert "LG+G4 · BIC rank 2" in models and "best-fitting model" in page
    assert '<option value="Node2"' in page  # the chosen tree's ancestors
    # Another alignment: its own best, and the ancestor menu follows the tree.
    muscle = client.get(url, {"job": str(source.id), "sim_aligner": "muscle/amino"})
    text = muscle.content.decode()
    assert 'value="muscle/iqtree/JTT+G4" selected>★ JTT+G4' in text
    assert "this tree has no ancestors" in text
    # A model asked for keeps its alignment, and is not marked best.
    lg = client.get(url, {"job": str(source.id), "combination": "mafft/iqtree/LG+G4"})
    assert 'value="mafft/iqtree/LG+G4" selected>LG+G4 · BIC rank 2' in lg.content.decode()
    assert "best-fitting model" not in lg.content.decode()


FITTED = Path(__file__).parent / "fixtures" / "iqtree" / "model_parameters"


def submitted_model(client: Client, **changes: Any) -> tuple[int, str]:
    """(status, the queued spec's substitution or the page's errors)."""
    before = set(Job.objects.values_list("id", flat=True))
    response = client.post("/simulations/", form(**changes))
    if response.status_code != 302:
        errors = re.findall(r"<p>(Substitution model[^<]*|[^<]*fill in every value[^<]*)</p>",
                            response.content.decode())  # fmt: skip
        return response.status_code, " ".join(errors)
    job = Job.objects.exclude(id__in=before).get()
    return 302, job.params["spec"]["model"]["substitution"]


@pytest.mark.django_db
def test_the_model_menus_and_values(client: Client, fake_storage: FakeStorage) -> None:
    """Section 4: site profiles, given frequencies and FreeRate, written as one AliSim
    model with every value fixed (phylobot.fitted_model)."""
    page = client.get("/simulations/").content.decode()
    assert (
        "The Job&#x27;s Fitted Model Settings" in page or "The Job's Fitted Model Settings" in page
    )
    assert '<option value="C20">C20: 20 site profiles</option>' in page
    assert 'name="weight_60"' in page and 'data-show-upto="profiles" data-index="20"' in page
    assert 'name="freq_V"' in page and 'name="free_rate_10"' in page

    assert submitted_model(client, profiles="C20") == (302, "LG+C20+G4{0.5}")
    freqs = {f"freq_{a}": 0.05 for a in "ARNDCQEGHILKMFPSTWYV"}
    status, model = submitted_model(client, frequencies="given", **freqs)
    assert status == 302 and model.startswith("LG+F{0.05,") and model.endswith("+G4{0.5}")
    # C20 with a +F class and given weights: MIX{...}, the +F class first.
    weights = {f"weight_{k}": 0.1 if k == 0 else 0.045 for k in range(21)}
    status, model = submitted_model(client, profiles="C20", profile_weights="given",
                                    frequencies="given", **freqs, **weights)  # fmt: skip
    assert status == 302 and model.startswith("MIX{LG+F{0.05,") and model.count(":1:") == 21
    # FreeRate with invariant sites.
    rates = {"free_categories": 2, "free_weight_1": 0.4, "free_rate_1": 0.5,
             "free_weight_2": 0.5, "free_rate_2": 1.5}  # fmt: skip
    assert submitted_model(client, rate="I+R", **rates) == (
        302, "LG+I{0.1}+R2{0.4,0.5,0.5,1.5}",
    )  # fmt: skip
    # Missing values are asked for; a +F class needs every class's weight.
    status, errors = submitted_model(client, profiles="C20", profile_weights="given")
    assert status == 200 and "Class weights: fill in every value" in errors
    status, errors = submitted_model(client, profiles="C20", frequencies="given", **freqs)
    assert status == 200 and "needs every class" in errors


def store_parameters(fake_storage: FakeStorage, job: Job, fixture: str) -> None:
    key = f"jobs/{job.id}/results/{COMBO}/model_parameters.txt"
    fake_storage.objects[key] = (FITTED / f"{fixture}.txt").read_bytes()


@pytest.mark.django_db
def test_the_jobs_fitted_model_settings(client: Client, fake_storage: FakeStorage) -> None:
    """The button's answer: the form values for the model the job fitted on that tree,
    every value from model_parameters.txt; and they make the same model when posted."""
    source = finished_job(fake_storage)
    store_parameters(fake_storage, source, "LG+C20+F+G4")
    url = "/simulations/fitted-model/"
    answer = client.get(url, {"job": str(source.id), "combination": COMBO}).json()
    values = answer["values"]
    assert answer["exact"] and "every value as IQ-TREE fitted it" in answer["note"]
    assert (values["matrix"], values["profiles"], values["frequencies"]) == ("LG", "C20", "given")
    assert values["profile_weights"] == "given" and values["weight_0"] == "0.6372"
    assert values["weight_19"] == "0" and values["rate"] == "G4" and values["alpha"] == "0.6709"
    assert values["freq_A"] == "0.0575"
    # Posting those values queues the job's own model.
    data = form(tree_source="job", job=source.id, combination=COMBO, root_source="random",
                **values)  # fmt: skip
    assert client.post("/simulations/", data).status_code == 302
    queued = Job.objects.filter(params__simulate=True).latest("created_at")
    assert queued.params["spec"]["model"]["substitution"] == answer["model"]
    assert answer["model"].startswith("MIX{LG+F{")

    store_parameters(fake_storage, source, "JTT+I+R3")
    values = client.get(url, {"job": str(source.id), "combination": COMBO}).json()["values"]
    assert (values["rate"], values["free_categories"], values["free_rate_3"]) == (
        "I+R",
        "3",
        "3.1733",
    )
    # Not the user's job, or not one of its trees.
    assert "error" in client.get(url, {"job": str(source.id), "combination": "x/y/z"}).json()
    assert "error" in client.get(url, {"job": "nonsense"}).json()


@pytest.mark.django_db
def test_fitted_settings_of_a_job_from_before(client: Client, fake_storage: FakeStorage) -> None:
    """A job from before model_parameters.txt: the model's parts from its name, +F counted
    from its alignment, the rest defaults, and the note says which."""
    source = finished_job(fake_storage)
    prefix = f"jobs/{source.id}/results/{COMBO}/"
    fake_storage.objects[prefix + "model.txt"] = b"LG+F+I+G4\n"
    fake_storage.objects[prefix + "alignment.fasta"] = b">a\nAARN-\n>b\nAXRC\n"
    answer = client.get("/simulations/fitted-model/",
                        {"job": str(source.id), "combination": COMBO}).json()  # fmt: skip
    assert not answer["exact"] and "ran before PhyloBot kept its fitted values" in answer["note"]
    assert "the gamma shape" in answer["note"] and "proportion of invariant sites" in answer["note"]
    assert "counted from its alignment" in answer["note"]
    values = answer["values"]
    assert (values["frequencies"], values["freq_A"], values["freq_R"]) == (
        "given",
        "0.4286",
        "0.2857",
    )
    assert values["rate"] == "I+G4"
    # A mixture's +F class cannot be kept without its weight: said, and left out.
    fake_storage.objects[prefix + "model.txt"] = b"LG+C20+F+G4\n"
    answer = client.get("/simulations/fitted-model/",
                        {"job": str(source.id), "combination": COMBO}).json()  # fmt: skip
    assert "the +F class (left out)" in answer["note"] and answer["values"]["frequencies"] == ""
    assert answer["model"] == "LG+C20+G4{1}"


@pytest.mark.parametrize(
    ("simulated", "model", "changes"),
    [
        ("LG+C20+G4{1}", "LG+C20+G4", ()),
        ("LG+G4{0.5}", "LG+G4", ()),
        ("WAG", "WAG", ()),
        ("LG+I{0.1}+G4{0.5}", "LG+I+G4", ()),
        ("JTT+I{0.05}+R3{0.3,0.2,0.4,0.8,0.25,3}", "JTT+I+R4", ("FreeRate with 4",)),
        ("LG+C60+G4{0.5}", "LG+C20+G4", ("C20 site profiles, not C60",)),
        ("LG+F{" + ",".join(["0.05"] * 20) + "}+I{0.05}+G4{1.2}", "LG+F+G4", ("no invariant",)),
        ("MIX{LG+F{" + ",".join(["0.05"] * 20) + "}:1:0.6,LG+FC20pi1:1:0.4}+G4{0.67}",
         "LG+C20+F+G4", ()),
        ("MIX{LG+FC20pi1:1:0.5,LG+FC20pi2:1:0.5}+G4{0.4}", "LG+C20+G4", ()),
        ("LG+C20", "LG+C20+G4", ("gamma rates added",)),
    ],
)  # fmt: skip
def test_the_catalog_model_a_reconstruction_fits(
    simulated: str, model: str, changes: tuple[str, ...]
) -> None:
    """Same model, refit (owner, 2026-11-26): the simulation's structure from the catalog,
    the nearest where the catalog lacks it, each difference named."""
    found = simulations.catalog_model(simulated)
    assert found.model == model
    assert len(found.changes) == len(changes)
    for said, expected in zip(found.changes, changes, strict=True):
        assert said.startswith(expected)


def realistic_replicate(fake_storage: FakeStorage, job: Job, seed: int) -> None:
    """Five sequences with indels and a rooted true tree with labelled internal nodes, as
    AliSim writes them."""
    folder = f"jobs/{job.id}/results/replicates/{seed}/"
    aligned = {"sim001": "MKLV-AW", "sim002": "MKLVQAW", "sim003": "MRL--AW",
               "sim004": "MRLIQSW", "sim005": "MKLIQSW"}  # fmt: skip
    fake_storage.objects[folder + "true_alignment.fasta"] = "".join(
        f">{n}\n{s}\n" for n, s in aligned.items()
    ).encode()
    fake_storage.objects[folder + "input.fasta"] = "".join(
        f">{n}\n{s.replace('-', '')}\n" for n, s in aligned.items()
    ).encode()
    fake_storage.objects[folder + "true_tree.nwk"] = (
        b"((sim001:0.1,sim002:0.2)Node2:0.1,(sim003:0.3,(sim004:0.1,sim005:0.1)Node4:0.2)"
        b"Node3:0.1)Node1;\n"
    )


@pytest.mark.django_db
def test_reconstruct_a_replicate(client: Client, fake_storage: FakeStorage) -> None:
    """The "Reconstruct Ancestors" button: New Job prepared as a draft with the true
    alignment and tree, the simulation's model as the one fixed model, no tree search; as
    submitted, a job marked simulated and linked to the replicate."""
    job = finished_simulation(fake_storage)
    spec = dict(job.params["spec"], model={"substitution": "LG+C20+G4{0.7}"})
    job.params = dict(job.params, spec=spec)
    job.save()
    realistic_replicate(fake_storage, job, 6)
    page = client.get(f"/jobs/{job.id}/").content.decode()
    assert f'action="/simulations/{job.id}/reconstruct/6/"' in page
    assert ">Reconstruct Under Simulated Conditions</button>" in page

    response = client.post(f"/simulations/{job.id}/reconstruct/6/")
    draft = JobDraft.objects.get()
    assert response.status_code == 302 and response["Location"] == f"/jobs/new/?draft={draft.id}"
    new = client.get(response["Location"]).content.decode()
    assert "set to reconstruct it" in new and "LG+C20+G4 fitted" in new
    # The true alignment and tree kept as the user's own, said in steps 4 and 5.
    assert "Kept: true alignment" in new
    assert "Kept: true tree" in new and "no tree search runs" in new
    # The outgroup: a random tree's smaller side of the root.
    assert "Outgroup: sim001, sim002 (the smaller side of the true tree" in new
    for name in ("sim001", "sim002"):
        assert re.search(rf'name="outgroup" value="{name}"\s+checked', new)
    assert not re.search(r'name="outgroup" value="sim003"\s+checked', new)
    # Not for simulated data: reconciliation, and the homolog search (folded).
    assert '<input type="checkbox" name="reconcile" id="id_reconcile">' in new
    assert 'id="step-homologs-body" hidden' in new

    # Submit the draft as it stands.
    restored = drafts.load(draft)
    data = {k: restored.data.getlist(k) for k in restored.data} | {"draft": str(draft.id)}
    submitted = client.post("/jobs/new/", data)
    assert submitted.status_code == 302, submitted.content.decode()[-3000:]
    analysis = Job.objects.exclude(id=job.id).get()
    params = analysis.params
    assert params["models"] == ["LG+C20+G4"] and params["fixed_models"] is True
    assert params["modelfinder"] is False and params["tree_builders"] == ["none"]
    assert params["aligners"] == ["none"]  # a random tree: no job's aligner to tick
    assert params["alignment_labels"] == ["true alignment"]  # so every label says so
    assert params["outgroup"] == ["sim001", "sim002"] and not params.get("reconcile")
    assert params["tree_labels"] == ["true tree"] and params["stop_after"] == "ancestors"
    assert params["simulated"] is True and params["simulated_from"]["seed"] == 6
    inputs = f"jobs/{analysis.id}/inputs/"
    assert b"MKLV-AW" in fake_storage.objects[inputs + "alignment1.fasta"]  # the true one
    assert b"Node4" in fake_storage.objects[inputs + "tree1.nwk"]
    assert not JobDraft.objects.exists()  # Submit deletes the draft

    # Only a finished simulation of the user's, and one of its seeds.
    assert client.post(f"/simulations/{job.id}/reconstruct/99/").status_code == 404
    assert client.get(f"/simulations/{job.id}/reconstruct/6/").status_code == 405


@pytest.mark.django_db
def test_reconstruct_a_simulation_on_a_jobs_tree(client: Client, fake_storage: FakeStorage) -> None:
    """On a job's tree: that job's aligner ticked beside the true alignment, and its
    outgroup, renamed to the simulated names."""
    source = finished_job(fake_storage)
    source.params = dict(source.params, outgroup=["c", "d"])
    source.save()
    job = finished_simulation(fake_storage)
    job.params = dict(job.params, simulation_of={"kind": "job", "job": str(source.id),
                      "combination": COMBO, "label": "ime2"})  # fmt: skip
    job.save()
    realistic_replicate(fake_storage, job, 5)
    fake_storage.objects[f"jobs/{job.id}/inputs/names.tsv"] = (
        b"simulated\toriginal\nsim001\ta\nsim002\tb\nsim003\tc\nsim004\td\nsim005\te\n"
    )
    response = client.post(f"/simulations/{job.id}/reconstruct/5/")
    new = client.get(response["Location"]).content.decode()
    assert re.search(r'name="aligners" value="mafft"[^>]*checked', new)
    assert "and MAFFT&#x27;s alignment of its sequences" in new or "and MAFFT's alignment" in new
    assert "Outgroup: sim003, sim004 (the outgroup of the job it simulated on)" in new


@pytest.mark.django_db
def test_from_sequences_alone_ticks_an_outgroup(client: Client, fake_storage: FakeStorage) -> None:
    job = finished_simulation(fake_storage)
    realistic_replicate(fake_storage, job, 6)
    page = client.get("/jobs/new/", {"simulation": str(job.id), "replicate": "6"}).content.decode()
    assert "The outgroup is" in page and "ticked for you" in page
    for name in ("sim001", "sim002"):
        assert re.search(rf'name="outgroup" value="{name}"\s+checked', page)
    assert '<input type="checkbox" name="reconcile" id="id_reconcile">' in page
    assert 'id="step-homologs-body" hidden' in page
