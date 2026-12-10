"""The Simulations page: a form that queues a simulation job, the
user's simulations beneath it, and the simulation's section of the job page.

The form's six steps mirror New Job's: name and seed; a tree (one of the user's jobs'
trees, or a random one with the user's parameters); the root sequence (an ancestor of
that job, a random one of a given length, or pasted); the model (a catalog matrix with
its rate variation); indels; and replicates. Everything the user chooses ends up on
AliSim's command line, so the form bounds every number and the spec is checked again by
`phylobot.simulate.parse` before the job is queued.
"""

import dataclasses
import json
from dataclasses import dataclass
from typing import Any

from django import forms
from django.contrib import messages
from django.contrib.auth.models import User
from django.db import transaction
from django.http import Http404, HttpRequest, HttpResponse, JsonResponse
from django.shortcuts import get_object_or_404, redirect, render
from django.urls import reverse
from django.views.decorators.http import require_GET, require_POST

from phylobot import (
    ancestors,
    drafts,
    fitted_model,
    job_types,
    jobs,
    manifest,
    model_menus,
    simulations,
    site_settings,
    storage,
    workload,
)
from phylobot import forms as forms_module
from phylobot.forms import is_uuid
from phylobot.models import Job, Limits, limits_for
from phylobot.simulate import SpecError, parse
from phylobot.simulate.spec import SHAPES

TREE_SOURCES = [("job", "A tree from one of my jobs"), ("random", "A random tree")]
ROOT_SOURCES = [
    ("ancestor", "An ancestor from that job"),
    ("random", "A random sequence, of a length I choose"),
    ("paste", "A sequence I paste"),
]


PROFILE_CHOICES = [("", "none")] + [
    (p, f"{p}: {p[1:]} site profiles") for p in fitted_model.PROFILES
]
FREQUENCY_CHOICES = [("", "the matrix's own"), ("given", "given (+F)")]
WEIGHT_CHOICES = [("published", "IQ-TREE's published weights"), ("given", "given")]
# The values table's fields: frequencies in IQ-TREE's order; class weights, weight_0 the
# +F class's and weight_k the k-th profile's; FreeRate's proportion and rate per category.
FREQUENCY_FIELDS = [f"freq_{a}" for a in fitted_model.AMINO_ACIDS]
MAX_PROFILES = max(int(p[1:]) for p in fitted_model.PROFILES)
WEIGHT_FIELDS = [f"weight_{k}" for k in range(MAX_PROFILES + 1)]
FREE_WEIGHT_FIELDS = [f"free_weight_{k}" for k in range(1, fitted_model.MAX_FREE_RATES + 1)]
FREE_RATE_FIELDS = [f"free_rate_{k}" for k in range(1, fitted_model.MAX_FREE_RATES + 1)]


def current_user(request: HttpRequest) -> User:
    """The signed-in user (local mode: the local user); middleware guarantees one."""
    assert isinstance(request.user, User)
    return request.user


class SimulationForm(forms.Form):
    name = forms.CharField(max_length=100, required=False, label="Simulation name (optional)")
    seed = forms.IntegerField(min_value=1, max_value=2**31 - 1_001, initial=1)

    tree_source = forms.ChoiceField(choices=TREE_SOURCES, initial="job", widget=forms.RadioSelect)
    job = forms.UUIDField(required=False)
    combination = forms.CharField(required=False, max_length=200)
    shape = forms.ChoiceField(choices=[(k, v) for k, v in SHAPES.items()], initial="yh")
    taxa = forms.IntegerField(min_value=3, initial=20, required=False, label="Sequences")
    length_min = forms.FloatField(min_value=0.0001, max_value=10, initial=0.02, required=False)
    length_mean = forms.FloatField(min_value=0.0001, max_value=10, initial=0.1, required=False)
    length_max = forms.FloatField(min_value=0.0001, max_value=10, initial=0.3, required=False)
    birth = forms.FloatField(min_value=0.0001, max_value=100, initial=0.1, required=False)
    death = forms.FloatField(min_value=0, max_value=100, initial=0.05, required=False)

    root_source = forms.ChoiceField(
        choices=ROOT_SOURCES, initial="ancestor", widget=forms.RadioSelect
    )
    node = forms.CharField(required=False, max_length=100)
    root_length = forms.IntegerField(min_value=10, initial=300, required=False)
    root_text = forms.CharField(required=False, widget=forms.Textarea(attrs={"rows": 4}))

    matrix = forms.ChoiceField(choices=[(m, m) for m in simulations.MATRICES], initial="LG")
    profiles = forms.ChoiceField(choices=PROFILE_CHOICES, initial="", required=False,
                                 label="Site profiles")  # fmt: skip
    frequencies = forms.ChoiceField(choices=FREQUENCY_CHOICES, initial="", required=False,
                                    label="Amino acid frequencies")  # fmt: skip
    profile_weights = forms.ChoiceField(choices=WEIGHT_CHOICES, initial="published",
                                        required=False, label="Class weights")  # fmt: skip
    rate = forms.ChoiceField(choices=list(simulations.RATES.items()), initial="G4")
    alpha = forms.FloatField(min_value=0.01, max_value=100, initial=0.5, required=False,
                             label="Gamma shape (alpha)")  # fmt: skip
    invariant = forms.FloatField(min_value=0, max_value=0.99, initial=0.1, required=False,
                                 label="Proportion of invariant sites")  # fmt: skip
    free_categories = forms.IntegerField(min_value=2, max_value=fitted_model.MAX_FREE_RATES,
                                         initial=4, required=False,
                                         label="FreeRate categories")  # fmt: skip

    indels = forms.BooleanField(required=False, initial=False, label="Simulate indels")
    insertion_rate = forms.FloatField(min_value=0.0001, max_value=1, initial=0.03, required=False)
    deletion_rate = forms.FloatField(min_value=0.0001, max_value=1, initial=0.03, required=False)
    indel_mean = forms.FloatField(min_value=1, max_value=50, initial=3, required=False,
                                  label="Mean indel length")  # fmt: skip

    replicates = forms.IntegerField(min_value=1, initial=1)

    def __init__(self, *args: Any, owner: User, limits: Limits, **kwargs: Any) -> None:
        super().__init__(*args, **kwargs)
        # The values table (section 4): every value of the model, written in by the
        # fitted-model button or by hand. Read only for the parts the model has.
        for name in FREQUENCY_FIELDS + WEIGHT_FIELDS:
            self.fields[name] = forms.FloatField(min_value=0, max_value=1, required=False)
        for name in FREE_WEIGHT_FIELDS:
            self.fields[name] = forms.FloatField(min_value=0, max_value=1, required=False)
        for name in FREE_RATE_FIELDS:
            self.fields[name] = forms.FloatField(min_value=0, max_value=100, required=False)
        self.owner, self.limits = owner, limits
        self.max_replicates = site_settings.simulation_max_replicates()
        replicates = self.fields["replicates"]
        assert isinstance(replicates, forms.IntegerField)
        replicates.max_value = self.max_replicates
        replicates.validators.append(_at_most(self.max_replicates))
        taxa = self.fields["taxa"]
        assert isinstance(taxa, forms.IntegerField)
        taxa.validators.append(_at_most(limits.max_sequences))
        length = self.fields["root_length"]
        assert isinstance(length, forms.IntegerField)
        length.validators.append(_at_most(limits.max_length))
        self.files_out: dict[str, bytes] = {}  # input file name -> content
        self.spec: dict[str, Any] = {}
        self.source: dict[str, Any] = {}  # what the simulation was built on (display only)
        self.size = workload.Size(0, 0)

    def clean(self) -> dict[str, Any]:
        data = super().clean() or {}
        if self.errors:
            return data
        tree, taxa = self._tree(data)
        root, length = self._root(data)
        model = self._model(data)
        indels = None
        if data.get("indels"):
            indels = (
                _given(data, "insertion_rate", 0.03),
                _given(data, "deletion_rate", 0.03),
                _given(data, "indel_mean", 3.0),
            )
        replicates = data["replicates"]
        written = simulations.residues_written(taxa, length, replicates)
        cap = site_settings.simulation_max_residues()
        if written > cap:
            raise forms.ValidationError(
                f"That would write {written:,} residues ({replicates} replicate(s) x "
                f"{2 * taxa - 1} rows, ancestors included, x {length} sites); the limit is "
                f"{cap:,}. Use fewer replicates, sequences or sites."
            )
        try:
            self.spec = simulations.build_spec(
                description=data.get("name") or "",
                tree=tree,
                root=root,
                model=model,
                indels=indels,
                seed=data["seed"],
                replicates=replicates,
            )
        except (SpecError, ValueError) as error:
            raise forms.ValidationError(str(error)) from error
        self.files_out["spec.json"] = json.dumps(self.spec, indent=2).encode()
        self.size = workload.Size(taxa, length)
        return data

    def _model(self, data: dict[str, Any]) -> str:
        """The substitution model as an AliSim string with every value fixed
        (phylobot.fitted_model), from the menus and, for the parts that need them, the
        values table."""

        def values(names: list[str], what: str) -> tuple[float, ...]:
            found = [data.get(n) for n in names]
            if any(v is None for v in found):
                raise forms.ValidationError(
                    f"{what}: fill in every value in the table (All the Values), or use "
                    "The Job's Fitted Model Settings."
                )
            return tuple(float(v) for v in found if v is not None)

        rate = data["rate"]
        profiles = data.get("profiles") or ""
        frequencies = (
            values(FREQUENCY_FIELDS, "Amino acid frequencies")
            if data.get("frequencies") == "given"
            else ()
        )
        weights: tuple[float, ...] = ()
        if profiles and data.get("profile_weights") == "given":
            named = WEIGHT_FIELDS[0 if frequencies else 1 : int(profiles[1:]) + 1]
            weights = values(named, "Class weights")
        free: tuple[tuple[float, float], ...] = ()
        if rate in ("R", "I+R"):
            k = data.get("free_categories") or 4
            pairs = zip(
                values(FREE_WEIGHT_FIELDS[:k], "FreeRate proportions"),
                values(FREE_RATE_FIELDS[:k], "FreeRate rates"),
                strict=True,
            )
            free = tuple(pairs)
        model = fitted_model.FittedModel(
            data["matrix"], profiles, frequencies, weights,
            invariant=_given(data, "invariant", 0.1) if "I" in rate.split("+") else None,
            alpha=_given(data, "alpha", 0.5) if "G4" in rate else None,
            free_rates=free,
        )  # fmt: skip
        try:
            return fitted_model.substitution(model)
        except ValueError as error:
            raise forms.ValidationError(f"Substitution model: {error}.") from error

    def _tree(self, data: dict[str, Any]) -> tuple[dict[str, Any], int]:
        if data["tree_source"] == "random":
            taxa = data.get("taxa")
            if not taxa:
                raise forms.ValidationError("Say how many sequences the random tree has.")
            low, mean, high = (_given(data, f"length_{k}", 0.1) for k in ("min", "mean", "max"))
            if not low <= mean <= high or low == high:
                raise forms.ValidationError(
                    "Branch lengths: minimum <= mean <= maximum, the minimum below the maximum."
                )
            tree: dict[str, Any] = {"random": data["shape"], "taxa": taxa,
                                    "lengths": [low, mean, high]}  # fmt: skip
            if data["shape"] == "bd":
                birth, death = _given(data, "birth", 0.1), data.get("death") or 0
                if death >= birth:
                    raise forms.ValidationError("The death rate must be below the birth rate.")
                tree |= {"birth": birth, "death": death}
            if data["root_source"] == "ancestor":
                raise forms.ValidationError(
                    "A random tree has no ancestors to start from: choose a random or pasted "
                    "root sequence."
                )
            self.source = {"kind": "random"}
            return tree, taxa
        job = self._job(data)
        choice = next(
            (c for c in simulations.tree_choices(job) if c.key == data.get("combination")), None
        )
        if choice is None:
            raise forms.ValidationError("Choose one of that job's trees.")
        newick = storage.read_bytes(f"{job.storage_prefix}results/{choice.path}").decode()
        renamed, names = simulations.rename_tree(newick)
        if len(names) > self.limits.max_sequences:
            raise forms.ValidationError(
                f"That tree has {len(names)} sequences; your limit is {self.limits.max_sequences}."
            )
        self.files_out["sim_tree.nwk"] = renamed.encode()
        self.files_out["names.tsv"] = (
            "simulated\toriginal\n" + "".join(f"{s}\t{o}\n" for s, o in names.items())
        ).encode()
        self.source = {"kind": "job", "job": str(job.id), "combination": choice.key,
                       "label": f"{job.name or 'job'} · {choice.label}"}  # fmt: skip
        return {}, len(names)

    def _job(self, data: dict[str, Any]) -> Job:
        job = None
        if data.get("job"):
            job = Job.objects.for_user(self.owner).filter(id=data["job"]).first()
        if job is None or job.status != Job.Status.SUCCEEDED:
            raise forms.ValidationError("Choose one of your finished jobs.")
        return job

    def _root(self, data: dict[str, Any]) -> tuple[dict[str, Any], int]:
        source = data["root_source"]
        if source == "random":
            length = data.get("root_length")
            if not length:
                raise forms.ValidationError("Say how long the random root sequence is.")
            return {"length": length}, length
        if source == "paste":
            try:
                sequence = simulations.clean_root(_fasta_body(data.get("root_text") or ""))
            except ValueError as error:
                raise forms.ValidationError(str(error)) from error
        else:
            job = self._job(data)
            versions = simulations.ancestor_versions(job, data.get("combination") or "")
            version = simulations.default_version(job, versions)
            node = data.get("node") or ""
            if node not in versions.get(version, {}):
                raise forms.ValidationError("Choose one of the tree's ancestors as the root.")
            sequence = simulations.clean_root(versions[version][node])
            self.source |= {"node": node, "version": version}
        if len(sequence) > self.limits.max_length:
            raise forms.ValidationError(
                f"The root sequence has {len(sequence)} residues; your limit is "
                f"{self.limits.max_length}."
            )
        self.files_out["sim_root.fasta"] = f">root\n{sequence}\n".encode()
        return {"name": "root"}, len(sequence)

    def params(self) -> dict[str, Any]:
        """Job.params: the spec, and what it was built on (display only)."""
        return {"simulate": True, "spec": self.spec, "simulation_of": self.source}


def _at_most(limit: int) -> Any:
    def check(value: int | None) -> None:
        if value is not None and value > limit:
            raise forms.ValidationError(f"At most {limit}.")

    return check


def _given(data: dict[str, Any], key: str, default: float) -> float:
    value = data.get(key)
    return float(default if value is None else value)


def _fasta_body(text: str) -> str:
    """A pasted sequence, with or without a FASTA header (one sequence only)."""
    lines = [line.strip() for line in text.strip().splitlines()]
    if sum(line.startswith(">") for line in lines) > 1:
        raise ValueError("paste one sequence")
    return "".join(line for line in lines if not line.startswith(">"))


@dataclass
class NodeOption:
    name: str
    label: str


def node_options(job: Job, combination: str) -> list[NodeOption]:
    """A combination's ancestors, root first, for the root-sequence menu."""
    choice = next((c for c in simulations.tree_choices(job) if c.key == combination), None)
    if choice is None:
        return []
    versions = simulations.ancestor_versions(job, combination)
    version = simulations.default_version(job, versions)
    names = list(versions.get(version, {}))
    newick = storage.read_bytes(f"{job.storage_prefix}results/{choice.path}").decode()
    return [NodeOption(c.name, c.label) for c in ancestors.node_choices(newick, names, {})]


def simulations_page(request: HttpRequest) -> HttpResponse:
    owner = current_user(request)
    limits = limits_for(owner)
    if request.method == "POST":
        form = SimulationForm(request.POST, owner=owner, limits=limits)
        if form.is_valid():
            with transaction.atomic():
                params = form.params()
                job = Job.objects.create(
                    owner=owner,
                    name=form.cleaned_data["name"],
                    params=params,
                    work_units=workload.estimate(params, form.size).units,
                    input_size=workload.size_record(form.size),
                )
                for filename, content in form.files_out.items():
                    storage.put_bytes(f"{job.storage_prefix}inputs/{filename}", content)
                transaction.on_commit(lambda: jobs.enqueue(job))
            return redirect("job_detail", job_id=job.id)
    else:
        initial: dict[str, Any] = {}
        if (job_id := request.GET.get("job")) and is_uuid(job_id):
            initial["job"] = job_id
            initial["combination"] = request.GET.get("combination", "")
        form = SimulationForm(initial=initial, owner=owner, limits=limits)
    chosen = _chosen_job(owner, form)
    choices = simulations.tree_choices(chosen) if chosen else []
    asked = request.POST.get(ALIGNER_PARAM, "") if request.method == "POST" else ""
    menus = model_menus.menus(choices, str(form["combination"].value() or ""), asked)
    combination = menus.combination
    context = {
        "form": form,
        "has_jobs": simulations.jobs_with_trees(owner).exists(),
        "chosen_job": chosen,
        "tree_choices": choices,
        "menus": menus,
        "aligner_param": ALIGNER_PARAM,
        "combination": combination,
        "nodes": node_options(chosen, combination) if chosen and combination else [],
        "node": str(form["node"].value() or ""),
        "shapes": simulations.SHAPE_HELP,
        "model_table": model_table(form),
        "max_replicates": form.max_replicates,
        "limits": limits,
        "simulations": Job.objects.for_user(owner).filter(params__simulate=True)[:100],
    }
    return render(request, "phylobot/simulations.html", context)


def model_table(form: SimulationForm) -> dict[str, list[Any]]:
    """Section 4's values table: its rows and their bound fields."""
    return {
        "frequencies": [
            (a, form[f]) for a, f in zip(fitted_model.AMINO_ACIDS, FREQUENCY_FIELDS, strict=True)
        ],
        "weights": [
            (k, "the +F class" if k == 0 else f"profile {k}", form[f])
            for k, f in enumerate(WEIGHT_FIELDS)
        ],
        "free": [
            (k, form[w], form[r])
            for k, (w, r) in enumerate(zip(FREE_WEIGHT_FIELDS, FREE_RATE_FIELDS, strict=True), 1)
        ],
    }


def _chosen_job(owner: User, form: SimulationForm) -> Job | None:
    value = str(form["job"].value() or "")
    if not is_uuid(value):
        return None
    job = Job.objects.for_user(owner).filter(id=value, status=Job.Status.SUCCEEDED).first()
    return job


# The alignment menu's name: only steers the model menu (the form posts `combination`).
ALIGNER_PARAM = "sim_aligner"


@require_GET
def tree_options(request: HttpRequest) -> HttpResponse:
    """The tree and ancestor menus for the chosen job (HTMX, as the job or tree changes)."""
    owner = current_user(request)
    job_id = request.GET.get("job", "")
    job = None
    if is_uuid(job_id):
        job = Job.objects.for_user(owner).filter(id=job_id, status=Job.Status.SUCCEEDED).first()
    choices = simulations.tree_choices(job) if job else []
    menus = model_menus.menus(
        choices, request.GET.get("combination", ""), request.GET.get(ALIGNER_PARAM, "")
    )
    combination = menus.combination
    nodes = node_options(job, combination) if job and combination else []
    context = {"tree_choices": choices, "menus": menus, "aligner_param": ALIGNER_PARAM,
               "combination": combination, "nodes": nodes,
               "node": request.GET.get("node", ""), "chosen_job": job}  # fmt: skip
    return render(request, "phylobot/_simulation_tree_options.html", context)


def rate_choice(model: fitted_model.FittedModel) -> str:
    """The Rate variation menu's key for a model's rate parts."""
    rate = "G4" if model.alpha is not None else "R" if model.free_rates else ""
    if model.invariant is not None:
        return f"I+{rate}" if rate else "I"
    return rate


def form_values(model: fitted_model.FittedModel) -> dict[str, str]:
    """A model as the Simulations form's field values (section 4 and its table)."""
    out = {
        "matrix": model.matrix,
        "profiles": model.profiles,
        "frequencies": "given" if model.frequencies else "",
        "profile_weights": "given" if model.weights else "published",
        "rate": rate_choice(model),
    }
    out |= {n: f"{v:g}" for n, v in zip(FREQUENCY_FIELDS, model.frequencies, strict=False)}
    if model.weights:
        first = 0 if model.frequencies else 1
        out |= {WEIGHT_FIELDS[first + i]: f"{w:g}" for i, w in enumerate(model.weights)}
    if model.alpha is not None:
        out["alpha"] = f"{model.alpha:g}"
    if model.invariant is not None:
        out["invariant"] = f"{model.invariant:g}"
    if model.free_rates:
        out["free_categories"] = str(len(model.free_rates))
        for k, (w, r) in enumerate(model.free_rates):
            out[FREE_WEIGHT_FIELDS[k]], out[FREE_RATE_FIELDS[k]] = f"{w:g}", f"{r:g}"
    return out


def alignment_frequencies(fasta: str) -> tuple[float, ...]:
    """Each amino acid's share of the alignment's residues (gaps and ambiguity codes left
    out): IQ-TREE's empirical +F, near enough, for a job without its report."""
    counts = dict.fromkeys(fitted_model.AMINO_ACIDS, 0)
    for line in fasta.splitlines():
        if not line.startswith(">"):
            for residue in line.strip().upper():
                if residue in counts:
                    counts[residue] += 1
    total = sum(counts.values())
    return tuple(round(counts[a] / total, 4) for a in fitted_model.AMINO_ACIDS) if total else ()


def fitted_settings_for(job: Job, combination: str) -> dict[str, Any]:
    """The form values for the model a combination fitted, with what the reader needs to
    know: from `model_parameters.txt` (every value), else (jobs from before it) from the
    model's name, the +F frequencies counted from its alignment and the rest defaults."""
    choice = next((c for c in simulations.tree_choices(job) if c.key == combination), None)
    if choice is None:
        return {"error": "Choose one of the job's trees in step 2 first."}
    prefix = f"{job.storage_prefix}results/{combination}/"
    keys = manifest.paths(job)
    if f"{combination}/model_parameters.txt" in keys:
        try:
            model = fitted_model.parse(storage.read_bytes(prefix + "model_parameters.txt").decode())
        except ValueError as error:
            return {"error": f"This model cannot be simulated here: {error}."}
        note = "The job's fitted model, with every value as IQ-TREE fitted it."
        unknown: list[str] = []
    else:
        name = ""
        if f"{combination}/model.txt" in keys:
            name = storage.read_bytes(prefix + "model.txt").decode().strip()
        try:
            model = fitted_model.from_name(name)
        except ValueError as error:
            return {"error": f"This model cannot be simulated here: {error}."}
        unknown = list(model.unknown)
        if "the +F frequencies" in unknown:
            if model.profiles:
                unknown[unknown.index("the +F frequencies")] = "the +F class (left out)"
            elif f"{combination}/alignment.fasta" in keys:
                fasta = storage.read_bytes(prefix + "alignment.fasta").decode()
                if freqs := alignment_frequencies(fasta):
                    model = dataclasses.replace(model, frequencies=freqs)
                    unknown.remove("the +F frequencies")
        note = (
            "This job ran before PhyloBot kept its fitted values: the model's parts are "
            "the job's"
            + (", the +F frequencies counted from its alignment," if model.frequencies else "")
            + " but these are defaults, not the job's: "
            + "; ".join(unknown)
            + ". "
            "Run the job again (Duplicate and run again) to have every value."
            if unknown
            else "The job's model; its frequencies counted from its alignment."
        )
    if model.matrix not in simulations.MATRICES:
        return {"error": f"The job's model ({model.matrix}) is not one this page simulates "
                         "(protein matrices only)."}  # fmt: skip
    return {"values": form_values(model), "note": note, "exact": not unknown,
            "model": fitted_model.substitution(model)}  # fmt: skip


@require_GET
def fitted_settings(request: HttpRequest) -> JsonResponse:
    """Section 4's "The Job's Fitted Model Settings": the form values for the chosen job
    and tree, as JSON."""
    owner = current_user(request)
    job_id = request.GET.get("job", "")
    job = None
    if is_uuid(job_id):
        job = Job.objects.for_user(owner).filter(id=job_id, status=Job.Status.SUCCEEDED).first()
    if job is None:
        return JsonResponse({"error": "Choose a job in step 2 first."})
    return JsonResponse(fitted_settings_for(job, request.GET.get("combination", "")))


PICKER_PAGE = 30


@require_GET
def job_picker(request: HttpRequest) -> HttpResponse:
    """The job picker's rows (HTMX): finished jobs with trees, newest first, filtered as
    the user types (`q`), a page at a time as the list scrolls (`page`)."""
    text = request.GET.get("q", "").strip()[:100]
    page = request.GET.get("page", "0")
    number = int(page) if page.isdigit() and len(page) < 6 else 0
    start = number * PICKER_PAGE
    found = simulations.jobs_with_trees(current_user(request), text).prefetch_related("tags")
    rows = list(found[start : start + PICKER_PAGE + 1])
    context = {
        "rows": [(job, job_types.types_of(job.params)) for job in rows[:PICKER_PAGE]],
        "next_page": number + 1 if len(rows) > PICKER_PAGE else None,
        "q": text,
        "first": number == 0,
    }
    return render(request, "phylobot/_simulation_job_rows.html", context)


def job_prefill(request: HttpRequest) -> dict[str, Any] | None:
    """For the New Job page opened with ?simulation=<job>&replicate=<seed>: that
    replicate's unaligned sequences as step 2 (submitted through the normal form)."""
    job_id, seed = request.GET.get("simulation", ""), request.GET.get("replicate", "")
    if not job_id:
        return None
    if not is_uuid(job_id) or not seed.isdigit():
        raise Http404
    job = get_object_or_404(Job.objects.for_user(request.user), id=job_id)
    if not simulations.is_simulation(job) or job.status != Job.Status.SUCCEEDED:
        raise Http404
    try:
        fasta = simulations.replicate_input(job, int(seed))
        tree = storage.read_bytes(
            f"{job.storage_prefix}results/replicates/{int(seed)}/true_tree.nwk"
        ).decode()
    except Exception as error:
        raise Http404 from error
    outgroup, rooted_by = simulations.true_outgroup(job, tree)
    return {"job": job, "seed": int(seed), "fasta": fasta, "outgroup": outgroup,
            "rooted_by": rooted_by,
            "back_url": reverse("job_detail", args=[job.id])}  # fmt: skip


def reconstruction_draft(job: Job, seed: int) -> tuple[dict[str, list[str]], dict[str, Any]]:
    """New Job's fields and kept files for reconstructing one replicate (owner,
    2026-11-26: "a surgical re-inference ... using the simulated conditions"):

    - its true alignment as the user's own, labelled "true alignment", and the aligner of
      the job the simulation ran on, so the job compares the two;
    - its true tree as the user's own (topology kept, branch lengths fitted), no search;
    - the simulation's model structure as the one fixed model (`simulations.catalog_model`,
      values re-estimated), no ModelFinder;
    - an outgroup (`simulations.true_outgroup`), for rooting and gap placement;
    - ancestors on; supports, properties and reconciliation off.

    Its unaligned sequences fill step 3 (the aligner's input). Raises ValueError for a
    model the catalog cannot approach."""
    spec = parse(job.params["spec"])
    fitted = simulations.catalog_model(spec.model.substitution or "")
    folder = f"{job.storage_prefix}results/replicates/{int(seed)}/"
    true_tree = storage.read_bytes(folder + "true_tree.nwk")
    data = drafts.default_data()
    for off in ("modelfinder", "sh_alrt", "ufboot", "properties", "reconcile"):
        data.pop(off, None)
    source = job.params.get("simulation_of") or {}
    aligner = str(source.get("combination") or "").split("/")[0]
    outgroup, rooted_by = simulations.true_outgroup(job, true_tree.decode())
    data |= {
        "name": [f"{job.name or 'Simulation'} · replicate {seed} · reconstruction"],
        "sequences_text": [simulations.replicate_input(job, seed)],
        "aligners": [aligner] if aligner in dict(forms_module.ALIGNERS) else [],
        "tree_builders": [], "candidates": [],
        "run_trees": ["on"], "run_ancestors": ["on"],
        "fixed_models": ["on"], "models": [fitted.model],
        "outgroup": outgroup,
        "simulated_from": [f"{job.id}:{seed}"],
    }  # fmt: skip
    # Both kept as the user's own files, labelled so that every combination built on
    # them says so ("true alignment × true tree × ..."): beside the aligner's, the true
    # alignment's better accuracy then explains itself (owner, 2026-11-26).
    uploads: dict[str, list[tuple[str, bytes]]] = {
        "alignment": [("true alignment", storage.read_bytes(folder + "true_alignment.fasta"))],
        "tree": [("true tree", true_tree)],
    }
    made = {"uploads": uploads, "model": fitted, "aligner": data["aligners"],
            "outgroup": outgroup, "rooted_by": rooted_by}  # fmt: skip
    return data, made


@require_POST
def reconstruct(request: HttpRequest, job_id: str, seed: int) -> HttpResponse:
    """A replicate's "Reconstruct": New Job prepared as a draft (`reconstruction_draft`),
    for the user to check and submit (Submit deletes the draft)."""
    owner = current_user(request)
    job = get_object_or_404(Job.objects.for_user(owner), id=job_id)
    if not simulations.is_simulation(job) or job.status != Job.Status.SUCCEEDED:
        raise Http404
    if seed not in ((job.params.get("spec") or {}).get("simulation") or {}).get("seeds", []):
        raise Http404
    try:
        data, made = reconstruction_draft(job, seed)
    except (ValueError, SpecError) as error:
        messages.error(request, f"This replicate cannot be reconstructed from here: {error}.")
        return redirect("job_detail", job_id=job.id)
    except Exception as error:  # a truth file missing from storage
        raise Http404 from error
    draft = drafts.store(owner, None, data, made["uploads"])
    fitted = made["model"]
    aligned = (
        f" and {dict(forms_module.ALIGNERS)[made['aligner'][0]]}'s alignment of its sequences"
        if made["aligner"]
        else ""
    )
    outgroup = sorted(made["outgroup"])
    named = (
        ", ".join(outgroup)
        if len(outgroup) <= 4
        else f"{len(outgroup)} sequences ({', '.join(outgroup[:3])}, …)"
    )
    rooted = (
        f" Outgroup: {named} ({made['rooted_by']})."
        if made["outgroup"]
        else " No outgroup could be read from the true tree: choose one in step 5."
    )
    said = (
        f"New Job holds replicate {seed} of “{job.name or 'the simulation'}”, set to "
        f"reconstruct it: its true alignment{aligned}, its true tree (no tree search), "
        f"{fitted.model} fitted with its values re-estimated.{rooted} Check it and submit."
    )
    if fitted.changes:
        said += (
            f" The simulation used {fitted.simulated}, which the catalog does not have: "
            + "; ".join(fitted.changes)
            + "."
        )
    messages.info(request, said)
    return redirect(f"{reverse('submit')}?draft={draft.id}")


def context(job: Job, keys: set[str]) -> dict[str, Any]:
    """The job page's simulation section: the replicates and their files."""
    replicates = simulations.replicates(job, keys) if job.status == Job.Status.SUCCEEDED else []
    names = simulations.original_names(job)
    return {
        "simulation": {
            "source": job.params.get("simulation_of") or {},
            "spec": job.params.get("spec") or {},
            "replicates": replicates,
            "names": sorted(names.items()),
            "new_job": reverse("submit"),
        }
    }
