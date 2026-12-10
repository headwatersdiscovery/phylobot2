"""A job on simulated data, its ancestors scored against the simulation's truth: the job
page's "Accuracy Against Simulated Truth" (owner, 2026-11-26: streamline simulation -> job ->
estimates of PP calibration).

A job knows its replicate through `params.simulated_from` ({job, seed}: "Reconstruct
Ancestors" or "Sequences only" on a simulation's page). Each combination with ancestors
is scored by `phylobot.evaluation.records.truth_records`, the golden scorer's matching:
nodes by clade, columns through the extant residues; only calls whose true state is a
residue count (a true gap is a gap error, not a residue call). Both trees are rooted on
the same sequence, so every node matches but the true root, which an unrooted tree has
no node for.

Computed at view time from published files (results never change, so each score is
kept per process), and asked for by the job page after it has loaded: a combination
takes about a second.
"""

from __future__ import annotations

import functools
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Any
from urllib.parse import urlencode

import numpy as np
from django.http import HttpRequest, HttpResponse
from django.shortcuts import get_object_or_404, render
from django.urls import reverse
from django.views.decorators.http import require_GET

from phylobot import esr_lengths, esr_views, joined, manifest, storage
from phylobot.evaluation import metrics, records
from phylobot.models import Job
from phylobot.seqio import read_fasta
from phylobot.trees import load_tree

CONFIDENT = 0.9  # "confidently wrong": the most probable residue had at least this
ALTALL = 0.2  # AltAll's threshold (Eick et al. 2017), as the ESR page's "AltAll catches"
PER_ALIGNMENT = 4  # combinations scored per alignment, best by BIC first
MAX_SCORED = 24  # and on one page
COMBINATION_FILES = ("alignment.fasta", "tree.nwk", "ancestors_posteriors.tsv")
TRUTH = ("true_tree.nwk", "true_ancestors.fasta", "true_alignment.fasta")


@dataclass(frozen=True)
class Score:
    nodes: int  # ancestors matched to a true one
    calls: int  # residue calls scored
    accuracy: float
    mean_pp: float
    ece: float
    confident_wrong: int
    bins: tuple[dict[str, float], ...]  # esr_views.chart's: low, high, pp, accuracy, sites
    # Per ancestor: node, depth (path to its nearest extant sequence, substitutions per
    # site), calls, accuracy, mean PP; and the ancestors in quarters by depth (`by_depth`).
    ancestors: tuple[dict[str, Any], ...] = ()
    quarters: tuple[dict[str, Any], ...] = ()
    caught: float = float("nan")  # of the wrong calls, the share whose truth had >= ALTALL
    # The same ancestors in quarters by their average distance to tips (the scatters' line),
    # and which tips: "below" (on the outgroup-rooted tree) or "all" (no rooted tree).
    average_quarters: tuple[dict[str, Any], ...] = ()
    average_of: str = ""

    @property
    def gap(self) -> float:
        """Mean PP minus accuracy: above 0, overconfident."""
        return self.mean_pp - self.accuracy


def source(job: Job) -> tuple[Job, int] | None:
    """The finished simulation (the same owner's) and replicate a job ran on, if any."""
    of = job.params.get("simulated_from") or {}
    if not isinstance(of, dict) or not of.get("job") or not isinstance(of.get("seed"), int):
        return None
    simulation = Job.objects.filter(
        id=of["job"], owner_id=job.owner_id, status=Job.Status.SUCCEEDED,
        deleted_at__isnull=True,
    ).first()  # fmt: skip
    if simulation is None or not simulation.params.get("simulate"):
        return None
    keys = manifest.paths(simulation, f"replicates/{of['seed']}/")
    if any(f"replicates/{of['seed']}/{name}" not in keys for name in TRUTH):
        return None
    return simulation, of["seed"]


def scorable(job: Job) -> list[dict[str, Any]]:
    """The job's combinations with ancestors, grouped by alignment in the job's order,
    best by BIC first within each (`rank_bic` ranks within an alignment), at most
    PER_ALIGNMENT of each."""
    if job.status != Job.Status.SUCCEEDED:
        return []
    files = joined.cached(job)
    combos = [
        c for c in files.summary.get("combinations", [])
        if all(f"{c['key']}/{name}" in files.keys for name in COMBINATION_FILES)
    ]  # fmt: skip
    order = {a: i for i, a in enumerate(dict.fromkeys(c.get("aligner", "") for c in combos))}

    def rank(c: dict[str, Any]) -> int:
        return c["rank_bic"] if isinstance(c.get("rank_bic"), int) else 999

    combos.sort(key=lambda c: (order[c.get("aligner", "")], rank(c), c["key"]))
    kept: dict[str, int] = {}
    out = []
    for c in combos:
        aligner = c.get("aligner", "")
        kept[aligner] = kept.get(aligner, 0) + 1
        if kept[aligner] <= PER_ALIGNMENT:
            out.append(c)
    return out


@functools.lru_cache(maxsize=64)
def score(job_id: str, combination: str, simulation_id: str, seed: int) -> Score | None:
    """One combination against the replicate's truth (kept per process: neither changes).
    None when no call could be matched."""
    job = Job.objects.get(id=job_id)
    simulation = Job.objects.get(id=simulation_id)
    files = joined.cached(job)
    with tempfile.TemporaryDirectory() as tmp:
        folder, truth = Path(tmp, "c"), Path(tmp, "t")
        folder.mkdir()
        truth.mkdir()
        for name in (*COMBINATION_FILES, "site_rates.tsv"):
            if f"{combination}/{name}" in files.keys:
                (folder / name).write_bytes(files.read_bytes(f"{combination}/{name}"))
        prefix = f"{simulation.storage_prefix}results/replicates/{seed}/"
        for name in TRUTH:
            (truth / name).write_bytes(storage.read_bytes(prefix + name))
        # Both trees rooted on one sequence the two share (the clades then match).
        shared = sorted(set(read_fasta(truth / "true_alignment.fasta"))
                        & set(read_fasta(folder / "alignment.fasta")))  # fmt: skip
        if not shared:
            return None
        rows = list(records.truth_records(folder, truth, shared[0]))
        rooted = f"{combination}/tree.rooted.nwk" in files.keys
        newick = files.read(
            f"{combination}/tree.rooted.nwk" if rooted else f"{combination}/tree.nwk"
        )
    if not rows:
        return None
    average = mean_tip_distances(newick, below=rooted)
    pp = np.array([float(str(r["pp_ml"])) for r in rows])
    right = np.array([int(str(r["correct"])) for r in rows])
    bins = tuple(
        {"low": b.low, "high": b.high, "pp": b.mean_pp, "accuracy": b.accuracy, "sites": b.count}
        for b in metrics.reliability(pp, right)
    )
    truth_pp = np.array([float(str(r[str(r["true"])])) for r in rows])
    ancestors, quarters, average_quarters = by_depth(rows, pp, right, truth_pp, average)
    return Score(
        nodes=len({r["node"] for r in rows}), calls=len(rows),
        accuracy=float(right.mean()), mean_pp=float(pp.mean()), ece=metrics.ece(pp, right),
        confident_wrong=int(((pp >= CONFIDENT) & (right == 0)).sum()), bins=bins,
        ancestors=ancestors, quarters=quarters, caught=caught(right, truth_pp),
        average_quarters=average_quarters, average_of="below" if rooted else "all",
    )  # fmt: skip


def caught(right: Any, truth_pp: Any) -> float:
    """Of the wrong calls, the share where the true residue had a posterior of ALTALL or
    more: those AltAll (or a library sampling such alternatives) would have included."""
    wrong = right == 0
    return float((truth_pp[wrong] >= ALTALL).mean()) if wrong.any() else float("nan")


QUARTERS = ("Nearest quarter", "Second quarter", "Third quarter", "Deepest quarter")
MIN_QUARTER_NODES = 8  # fewer matched ancestors than this: no quarters


def mean_tip_distances(newick: str, below: bool) -> dict[str, float]:
    """{named node: its average path length to tips}: to the tips below it (`below`, on a
    rooted tree: the node's height), else to every tip (a tree with no root has no
    "below")."""
    tree = load_tree(newick)
    from_root: dict[Any, float] = {}
    for node in tree.preorder_node_iter():
        parent = node.parent_node
        length = node.edge.length or 0.0
        from_root[node] = (from_root[parent] + length) if parent is not None else 0.0
    leaves = list(tree.leaf_node_iter())
    out: dict[str, float] = {}
    for node in tree.preorder_node_iter():
        if node.is_leaf() or not node.label:
            continue
        if below:
            heights = [from_root[leaf] - from_root[node] for leaf in node.leaf_iter()]
        else:
            heights = [_path(node, leaf, from_root) for leaf in leaves]
        out[str(node.label)] = sum(heights) / len(heights)
    return out


def _path(a: Any, b: Any, from_root: dict[Any, float]) -> float:
    """The path length between two nodes, through their last common ancestor."""
    seen = set()
    node = a
    while node is not None:
        seen.add(node)
        node = node.parent_node
    node = b
    while node not in seen:
        node = node.parent_node
    return from_root[a] + from_root[b] - 2 * from_root[node]


def by_depth(
    rows: list[dict[str, object]],
    pp: Any,
    right: Any,
    truth_pp: Any,
    average: dict[str, float],
) -> tuple[tuple[dict[str, Any], ...], tuple[dict[str, Any], ...], tuple[dict[str, Any], ...]]:
    """Accuracy against depth, as the ESR page's "By branch length": each ancestor's
    distance to its nearest extant sequence (`calibration`'s tip_distance covariate, the
    same figure the viewer's calibration reads), its calls' accuracy and mean PP; then the
    ancestors in four groups of (nearly) equal number by that distance, nearest first,
    their calls pooled. Deep ancestors are far from any data."""
    nodes: dict[str, list[int]] = {}
    depth: dict[str, float] = {}
    for i, r in enumerate(rows):
        node = str(r["node"])
        nodes.setdefault(node, []).append(i)
        # log10 of the distance relative to 0.1 substitutions per site.
        depth[node] = 0.1 * 10 ** float(str(r["tip_distance"]))
    ancestors = tuple(
        sorted(
            (
                {"node": node, "depth": depth[node], "average": average.get(node, float("nan")),
                 "calls": len(at),
                 "accuracy": float(right[at].mean()), "mean_pp": float(pp[at].mean())}
                for node, at in nodes.items()
            ),
            key=lambda a: (a["depth"], a["node"]),
        )
    )  # fmt: skip
    if len(ancestors) < MIN_QUARTER_NODES:
        return ancestors, (), ()

    def quarters_by(key: str, labels: tuple[str, ...]) -> tuple[dict[str, Any], ...]:
        ranked = sorted(
            (a for a in ancestors if a[key] == a[key]), key=lambda a: float(str(a[key]))
        )
        n = len(ranked)
        if n < MIN_QUARTER_NODES:
            return ()
        out = []
        for q, label in enumerate(labels):
            members = ranked[q * n // 4 : (q + 1) * n // 4]
            at = [i for a in members for i in nodes[str(a["node"])]]
            p, y = pp[at], right[at]
            values = sorted(float(str(a[key])) for a in members)
            out.append({
                "label": label, "low": values[0], "high": values[-1],
                "median": values[len(values) // 2], "ancestors": len(members), "calls": len(at),
                "accuracy": float(y.mean()), "mean_pp": float(p.mean()),
                "gap": float(p.mean() - y.mean()), "ece": metrics.ece(p, y),
                "confident_wrong": int(((p >= CONFIDENT) & (y == 0)).sum()),
                "caught": caught(y, truth_pp[at]),
            })  # fmt: skip
        return tuple(out)

    return ancestors, quarters_by("depth", QUARTERS), quarters_by("average", QUARTERS)


ALL = "all"


def plot_url(job: Job, keys: list[str]) -> str:
    """The section's own address with these combinations plotted."""
    query = urlencode([("plot", k) for k in keys])
    return reverse("truth_section", args=[job.id]) + (f"?{query}" if query else "")


def context(job: Job, plotted: list[str] | None = None) -> dict[str, Any] | None:
    """The section: a row per combination (each alignment's best PER_ALIGNMENT by BIC);
    the reliability diagram of the combinations `plotted` (by key, in order; "all" for
    every one scored; else the first), overlaid, each with the address that removes it;
    and accuracy by depth for the first plotted."""
    found = source(job)
    combos = scorable(job)
    every = len(joined.cached(job).summary.get("combinations", []))
    if found is None or not combos:
        return None
    simulation, seed = found
    rows: list[dict[str, Any]] = []
    for combo in combos[:MAX_SCORED]:
        result = score(str(job.id), combo["key"], str(simulation.id), seed)
        rows.append({"combo": combo, "score": result, "url": plot_url(job, [combo["key"]])})
    scored = {r["combo"]["key"]: r for r in rows if r["score"] is not None}
    asked = list(scored) if plotted == [ALL] else [k for k in plotted or [] if k in scored]
    keys = list(dict.fromkeys(asked)) or list(scored)[:1]
    shown = [scored[k] for k in keys]
    chart = None
    if shown:
        chart = esr_views.reliability(
            [
                (r["combo"]["key"], r["combo"].get("label") or r["combo"]["key"],
                 list(r["score"].bins))
                for r in shown
            ],
            side=True,
        )  # fmt: skip
        if len(keys) > 1:  # the key is the selector: each series can be taken off
            for series in chart.series:
                series.remove = plot_url(job, [k for k in keys if k != series.key])
    depth = depth_figures(shown[0]) if shown else None
    return {
        "simulation": simulation, "seed": seed, "rows": rows, "chart": chart,
        "plotted": set(keys),
        "all_url": plot_url(job, [ALL]) if len(scored) > len(keys) else "",
        "keep_one_url": plot_url(job, keys[:1]) if len(keys) > 1 else "",
        "depth": depth,
        "more": max(0, every - len(rows)), "confident": CONFIDENT, "altall": ALTALL,
    }  # fmt: skip


NEAREST = "Distance to the nearest tip"
AVERAGE = "Average distance to tips"


def depth_figures(row: dict[str, Any]) -> dict[str, Any]:
    """Accuracy by depth for one combination: its quarters by distance to the nearest tip,
    and four scatters, a 2 x 2 grid: each ancestor's accuracy and its gap (mean PP minus
    accuracy) against its distance to the nearest tip, then against its average distance
    to tips; each with its quarters' figures as a line."""
    result: Score = row["score"]
    label = row["combo"].get("label") or row["combo"]["key"]

    def title(a: dict[str, Any]) -> str:
        return (f"{a['node']}: {a['depth']:.3g} to the nearest tip, {a['average']:.3g} to "
                f"tips on average; {a['calls']} calls, accuracy {a['accuracy']:.3f}, mean PP "
                f"{a['mean_pp']:.3f}")  # fmt: skip

    def figures(key: str, x_label: str, quarters: tuple[dict[str, Any], ...]) -> list[Any]:
        found = [a for a in result.ancestors if a[key] == a[key]]
        accuracy = esr_lengths.scatter(
            f"accuracy-{key}", "Accuracy",
            {"truth": [(a[key], a["accuracy"], title(a)) for a in found]},
            {"truth": [(q["median"], q["accuracy"]) for q in quarters]},
            0.05, x_label=x_label, unit=True,
        )  # fmt: skip
        gap = esr_lengths.scatter(
            f"gap-{key}", "Mean PP − accuracy",
            {"truth": [(a[key], a["mean_pp"] - a["accuracy"], title(a)) for a in found]},
            {"truth": [(q["median"], q["gap"]) for q in quarters]},
            0.05, x_label=x_label,
        )  # fmt: skip
        return [accuracy, gap]

    nearest = figures("depth", NEAREST, result.quarters)
    average = figures("average", AVERAGE, result.average_quarters)
    return {"label": label, "quarters": result.quarters, "min_nodes": MIN_QUARTER_NODES,
            "nearest": nearest, "average": average, "average_of": result.average_of,
            "average_hint": f"Each dot is one ancestor: the share of its calls that are right, "
            f"against its average distance to {_tips(result.average_of)} (log scale). The "
            "line joins the quarters by that distance.",
            "average_gap_hint": f"Each dot is one ancestor: its mean PP minus its accuracy, "
            f"against its average distance to {_tips(result.average_of)} (log scale). The "
            "line joins the quarters by that distance. Above 0, overconfident."}  # fmt: skip


def _tips(of: str) -> str:
    return (
        "the tips below it (outgroup-rooted tree)" if of == "below" else "every tip (no outgroup)"
    )


@require_GET
def truth_section(request: HttpRequest, job_id: str) -> HttpResponse:
    """The job page's "Accuracy Against Simulated Truth" (asked for once the page has
    loaded; ?plot= names the combinations in the reliability diagram, "all" for every one)."""
    job = get_object_or_404(Job.objects.for_user(request.user), id=job_id)
    truth = context(job, request.GET.getlist("plot"))
    return render(request, "phylobot/_truth_result.html", {"job": job, "truth": truth})
