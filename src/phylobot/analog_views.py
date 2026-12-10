"""The same ancestor across the job's combinations, in the viewers (`phylobot.analogs`).

The tree viewer shows each node's analogs in a popover; the ancestor viewer lists them
with their identity to the ancestor shown, draws them on one frame with the library's
alignment viewer (`library_glyphs.frames`), and adds them all to a library at once.
Matched on the job's `ancestor_map.tsv` (written by the pipeline; an extension's joined
with its parent's), one read instead of every combination's tree: parsing 285 trees
took 2.7 s per page.
"""

from __future__ import annotations

import csv
import dataclasses
import io
import re
from dataclasses import dataclass
from typing import Any
from urllib.parse import urlencode

from django.contrib import messages
from django.http import Http404, HttpRequest, HttpResponse
from django.shortcuts import redirect
from django.urls import reverse
from django.utils import timezone
from django.views.decorators.http import require_GET, require_POST

from phylobot import (
    analogs,
    ancestors,
    catalog,
    library,
    library_glyphs,
    library_views,
    results,
)

GAP = analogs.GAP


def by_clade(selection: Any) -> bool:
    """Match by clade on the outgroup-rooted trees, or (no outgroup) by partition."""
    return bool(selection.job.params.get("outgroup"))


def combinations(selection: Any) -> list[dict[str, Any]]:
    """The job's combinations with ancestors, in the viewers' menu order."""
    return sorted(
        (c for c in selection.summary.get("combinations", [])
         if f"{c['key']}/ancestors.fasta" in selection.keys),
        key=results.combination_order(selection.summary.get("primary", "")),
    )  # fmt: skip


def trees(selection: Any) -> dict[str, dict[str, analogs.Located]]:
    """{combination: its nodes' IDs}, for every combination with ancestors, from the
    job's ancestor map. Matching by clade needs the rooted tree; a combination without
    one is left out rather than matched on a root that means nothing. Cached on the
    selection's Results (one request)."""
    files = selection.results  # an extension's map is joined with its parent's
    rows = files.memo.get(analogs.MAP)
    if rows is None:
        rows = analogs.read_map(files.read(analogs.MAP)) if analogs.MAP in files.keys else []
        files.memo[analogs.MAP] = rows
    placed = analogs.placed(rows, by_clade(selection))
    return {c["key"]: placed[c["key"]] for c in combinations(selection) if c["key"] in placed}


def short_label(combo: dict[str, Any], several_trees: bool) -> str:
    """Tree (when the job has several) and model: what tells a combination's ancestor
    from the others on the same alignment."""
    fitted = combo.get("fit", {}).get("model", "")
    model = (
        f"ModelFinder → {fitted}"
        if catalog.is_modelfinder(combo["model"]) and fitted
        else combo.get("model_label", combo["model"])
    )
    return f"{combo.get('tree_label', combo['tree'])} · {model}" if several_trees else model


def row_name(combo: dict[str, Any], several_trees: bool) -> str:
    """`short_label` for the viewer's row names, which are cut at about 40 characters:
    ModelFinder's pick alone, without saying it was ModelFinder's."""
    model = combo.get("fit", {}).get("model", "") if catalog.is_modelfinder(combo["model"]) else ""
    model = model or combo.get("model_label", combo["model"])
    return f"{combo.get('tree_label', combo['tree'])} · {model}" if several_trees else model


def compact(combo: dict[str, Any], several_trees: bool) -> str:
    """`label` with ModelFinder's pick alone (`row_name`), for the tree's popovers."""
    return f"{combo.get('aligner_label', combo['aligner'])} · {row_name(combo, several_trees)}"


def label(combo: dict[str, Any], several_trees: bool) -> str:
    """The combination in full: alignment, then `short_label`."""
    return f"{combo.get('aligner_label', combo['aligner'])} · {short_label(combo, several_trees)}"


def match_note(clade: bool) -> str:
    if clade:
        return (
            "Matched by clade: the node with the same sequences below it on each "
            "combination's outgroup-rooted tree."
        )
    return (
        "No outgroup, so the trees are unrooted: matched where the same subtrees meet, "
        "which needs the same branching on every side of the node."
    )


# Branch supports a popover lists, as supports.tsv names them. Agreement (k/n) is left
# out: it is counted against the tree on screen, so means nothing for another tree's node.
POPOVER_SUPPORTS = (("sh_alrt", "SH-aLRT"), ("ufboot", "UFBoot"))


@dataclass(frozen=True)
class Link:
    label: str
    node: str
    url: str
    alike: bool
    supports: tuple[str, ...] = ()  # one per Popover.measures column ("–" where none)


@dataclass(frozen=True)
class Popover:
    """What the tree viewer shows on clicking a node: the way to its ancestor, the same
    ancestor in other combinations, and (where the job's ancestor map places it) its
    name, which can be changed there."""

    node: str
    url: str  # this ancestor
    found: list[Link]
    missing: list[str]  # combinations whose trees lack the node
    nameable: bool = False  # in the ancestor map, so it can be named
    called: str = ""  # the user's name for this ancestor (set by the view)
    measures: tuple[str, ...] = ()  # support columns: those any of its rows has
    own: tuple[tuple[str, str], ...] = ()  # (measure, value): this node's own supports

    @property
    def others(self) -> int:
        return len(self.found) + len(self.missing)


def popovers(selection: Any, nodes: set[str]) -> list[Popover]:
    """A popover for each of `nodes` (the drawing's linked nodes) in the tree viewer's
    combination, in the reconstruction's order; the same ancestor elsewhere only where
    the job's ancestor map has this combination."""
    shown = selection.combination["key"]
    placed = trees(selection)
    combos = {c["key"]: c for c in combinations(selection)}
    several = len({c["tree"] for c in combos.values()}) > 1
    clade = by_clade(selection)
    viewer = reverse("ancestor_viewer", args=[selection.job.id])
    matched = analogs.index(placed, shown, clade) if shown in placed else {}
    # Each listed combination's supports.tsv, read together: a few hundred small files
    # on a large job.
    needed = {shown} | {a.combination for found in matched.values() for a in found}
    names = [f"{k}/supports.tsv" for k in sorted(needed) if f"{k}/supports.tsv" in selection.keys]
    supports = {
        name.rsplit("/", 1)[0]: {row["node"]: row for row in results.read_tsv(text)}
        for name, text in selection.results.read_many(names).items()
    }

    def support(key: str, node: str) -> dict[str, str]:
        return supports.get(key, {}).get(node, {})

    def url(key: str, node: str) -> str:
        query = {"aligner": combos[key]["aligner"], "combination": key, "node": node}
        return f"{viewer}?{urlencode(query)}"

    out = []
    for node in selection.node_names:
        if node not in nodes or shown not in combos:
            continue
        found = matched.get(node, [])
        own = support(shown, node)
        rows = [support(a.combination, a.node) for a in found]
        columns = [(c, n) for c, n in POPOVER_SUPPORTS if any(r.get(c) for r in rows)]
        links = [
            Link(
                compact(combos[a.combination], several), a.node, url(a.combination, a.node),
                a.alike, tuple(row.get(c) or "–" for c, _ in columns),
            )
            for a, row in zip(found, rows, strict=True)
        ]  # fmt: skip
        lacking = (
            [label(combos[k], several) for k in analogs.missing(placed, shown, found)]
            if node in matched
            else []
        )
        out.append(
            Popover(
                node, url(shown, node), links, lacking, nameable=node in placed.get(shown, {}),
                measures=tuple(n for _, n in columns),
                own=tuple((n, own[c]) for c, n in POPOVER_SUPPORTS if own.get(c)),
            )
        )  # fmt: skip
    return out


@dataclass(frozen=True)
class Row:
    """One ancestor in the comparison table."""

    label: str
    node: str
    url: str
    this: bool
    alike: bool
    rank: int | None
    length: int | None  # None where the combination lacks this reconstruction
    identity: float | None  # percent; None where it could not be placed beside this one
    anchor: str
    # The counts behind `identity`, which is rounded to a tenth for the page: the
    # downloads give these so the reader can recompute it at full precision.
    matches: int | None = None
    over: int | None = None  # the longer ancestor's residue count


COMPARE_PARAM = "compare_on"
# How many of each alignment's combinations the comparison takes, best by BIC first
# (owner, 2026-11-26): a job of a few hundred combinations drew every one of them, and
# loading them was most of the page's time. The ancestor shown is always included.
TOP_PARAM = "compare_top"
DEFAULT_TOP = 3
ALL = "all"


def most_ranked(combos: list[dict[str, Any]]) -> int:
    """The largest BIC rank among `combos` (`rank_bic` ranks within each alignment and
    data type): the slider's end, where every combination is compared. 0 when none has
    a fit, so there is nothing to rank by."""
    return max((c["rank_bic"] for c in combos if isinstance(c.get("rank_bic"), int)), default=0)


def top_of(asked: object, most: int) -> int | None:
    """Combinations per alignment to compare, None for all (raw request text). Asking
    for `most` or more is asking for all, so combinations without a fit come too."""
    if most == 0 or asked == ALL:
        return None
    try:
        n = int(str(asked))
    except ValueError:
        n = DEFAULT_TOP
    return None if n >= most else max(1, n)


def within_top(combo: dict[str, Any], top: int | None) -> bool:
    """Whether a combination is among its alignment's `top` by BIC (one without a fit is
    left out unless every combination is compared)."""
    rank = combo.get("rank_bic")
    return top is None or (isinstance(rank, int) and rank <= top)


def comparison(
    selection: Any, node: str, query: Any, palette: str, threshold: float, extant: str
) -> dict[str, Any] | None:
    """The ancestor viewer's comparison: this ancestor and its analogs, the same
    reconstruction version (gap method) throughout. None when the job has a single
    combination with ancestors, where there is nothing to compare."""
    combos = {c["key"]: c for c in combinations(selection)}
    if len(combos) < 2:
        return None
    shown = selection.combination["key"]
    most = most_ranked(list(combos.values()))
    top = top_of(query.get(TOP_PARAM, DEFAULT_TOP), most)

    def compared(key: str) -> bool:
        return key == shown or within_top(combos[key], top)

    placed = trees(selection)
    clade = by_clade(selection)
    every = analogs.find(placed, shown, node, clade) if shown in placed else []
    lacking = [combos[k] for k in analogs.missing(placed, shown, every)]
    lacking += [c for k, c in combos.items() if k not in placed and k != shown]
    found = [a for a in every if compared(a.combination)]
    lacking = [c for c in lacking if compared(c["key"])]
    several = len({c["tree"] for c in combos.values()}) > 1
    version = selection.version
    members = [(shown, node, True)] + [(a.combination, a.node, a.alike) for a in found]
    targets = [{"combination": k, "node": n, "version": version} for k, n, _ in members]
    loaded = library_views.load_targets(selection.job, targets, selection)

    entries: list[library_glyphs.Entry] = []
    for index, ((key, member, _), data) in enumerate(zip(members, loaded, strict=True)):
        if data is None:
            continue
        combo = combos[key]
        this = " ◂" if index == 0 else ""  # the ancestor shown (the table's bold row)
        entries.append(
            library_glyphs.Entry(
                f"{member} · {row_name(combo, several)}{this}", f"analog-{index}",
                f"{member} · {label(combo, several)}", data.template, data.dists,
                combo["aligner"], combo.get("aligner_label", combo["aligner"]), data.alignment,
            )
        )  # fmt: skip

    # Identity is always measured on this ancestor's alignment, whatever the layout shown,
    # so the numbers do not change with the menu.
    identities: dict[str, analogs.Identity] = {}
    if entries and entries[0].anchor == "analog-0":
        reference = library_glyphs.Layout(entries[0].aligner)
        frame = library_glyphs.frames(entries, reference)[0]
        rows = {r.anchor: r for r in frame.rows if r.ancestor}
        mine = rows.get("analog-0")
        lengths = {e.anchor: len(e.template.replace(GAP, "")) for e in entries}
        for anchor, row in rows.items():
            if mine is not None:
                identities[anchor] = analogs.identity(
                    mine.states, row.states, lengths["analog-0"], lengths[anchor]
                )

    viewer = reverse("ancestor_viewer", args=[selection.job.id])
    table = []
    for index, ((key, member, alike), data) in enumerate(zip(members, loaded, strict=True)):
        combo = combos[key]
        here = {"aligner": combo["aligner"], "combination": key, "node": member, "gaps": version}
        anchor = f"analog-{index}"
        length = None if data is None else len(data.template.replace(GAP, ""))
        shared = identities.get(anchor)
        table.append(
            Row(
                label(combo, several), member, f"{viewer}?{urlencode(here)}", index == 0, alike,
                combo.get("rank_bic"), length, None if shared is None else shared.percent, anchor,
                None if shared is None else shared.matches,
                None if shared is None else shared.length,
            )
        )  # fmt: skip

    layout = None
    frames: list[tuple[library_glyphs.Frame, dict[str, Any]]] = []
    options = library_glyphs.alignment_options(entries) if entries else []
    if entries:
        chosen = str(query.get(COMPARE_PARAM, ""))
        if chosen not in dict(options):
            chosen = entries[0].aligner
        layout = library_glyphs.resolve_layout(entries, chosen, [extant])
        least = max(library_glyphs.threshold_percent(threshold), library_glyphs.FLOOR)
        cell = library_glyphs.parse_zoom(query.get("zoom", "fit"))
        drawn = library_glyphs.frames(entries, layout)
        frames = [
            (f, f.data(palette, least, cell))
            for f in (dataclasses.replace(f, index=i, group="c") for i, f in enumerate(drawn))
        ]
    addable = sum(1 for data in loaded if data is not None)
    return {
        "rows": table,
        "found": len(found),
        "others": sum(1 for k in combos if k != shown and compared(k)),
        "all_others": len(combos) - 1,
        "top": top,
        "top_param": TOP_PARAM,
        "top_value": most if top is None else top,
        "most": most,
        "missing": [label(c, several) for c in lacking],
        "by_clade": clade,
        "add_label": f"Add all {addable} to" if addable > 1 else "Add to",
        "note": match_note(clade),
        "frames": frames,
        "layout": layout.alignment if layout else "",
        "layouts": [
            (
                key,
                "Each alignment separately"
                if key == library_glyphs.OWN
                else f"On {extant}'s residues"
                if key == library_glyphs.ON_SEQUENCE
                else f"On the {text} alignment",
            )
            for key, text in options
        ],  # fmt: skip
        "param": COMPARE_PARAM,
        "zoom": query.get("zoom", "fit"),
        "version_label": ancestors.version_label(version),
    }


#: The comparison table's columns, in the order the page shows them.
EXPORT_COLUMNS = [
    "Combination", "Node", "BIC rank", "Length", "Identity to the ancestor shown (%)",
    "Matching residues", "Over length", "Shown", "Same branching inside the clade",
    "Ancestor shown", "Gap version",
]  # fmt: skip


def export_rows(comparison: dict[str, Any], node: str, version: str) -> list[list[str]]:
    """The comparison table as rows of text: the page's numbers unrounded, plus the
    provenance needed to read the file later (which ancestor, which reconstruction)."""
    rows = []
    for row in comparison["rows"]:
        rows.append([
            row.label, row.node, "" if row.rank is None else str(row.rank),
            "" if row.length is None else str(row.length),
            "" if row.identity is None else f"{row.identity:g}",
            "" if row.matches is None else str(row.matches),
            "" if row.over is None else str(row.over),
            "yes" if row.this else "no", "" if row.this else ("yes" if row.alike else "no"),
            node, version,
        ])  # fmt: skip
    return rows


def _comparison_for(
    request: HttpRequest, job_id: str
) -> tuple[Any, Any, dict[str, Any], dict[str, Any]]:
    """(job, selection, the viewer's context, its comparison) for the address the viewer
    is at, so a download is built from what the page itself renders."""
    from phylobot.views import ancestor_context, select_ancestor  # views imports this module

    job = library_views.owned_job(request, job_id)
    selection = select_ancestor(job, request.GET)
    if selection is None:
        raise Http404
    context = ancestor_context(selection, request.GET)
    comparison = context.get("comparison")
    if not comparison:
        raise Http404  # a job of one combination has nothing to compare
    return job, selection, context, comparison


def _stem(node: str, selection: Any, what: str) -> str:
    key = selection.combination["key"].replace("/", "_")
    return re.sub(r"[^A-Za-z0-9._+-]", "_", f"{node}.{key}.{what}")


def compared_set(comparison: dict[str, Any]) -> str:
    """Which combinations the comparison holds, in words, for a download's About."""
    top = comparison["top"]
    if top is None:
        return "every combination"
    best = "best model" if top == 1 else f"best {top} models"
    return f"each alignment's {best} by BIC, and the ancestor shown"


@require_GET
def comparison_export(request: HttpRequest, job_id: str, fmt: str) -> HttpResponse:
    """The ancestor viewer's "in the Other Combinations" table as CSV or Excel, for the
    ancestor and reconstruction the viewer's address names.

    Built from the context the page itself renders, so the file and the table can never
    disagree. Identity is rounded to a tenth at its source (`analogs.Identity.percent`),
    so the file carries the two counts behind it as well.
    """
    if fmt not in ("csv", "xlsx"):
        raise Http404
    job, selection, context, comparison = _comparison_for(request, job_id)
    node = str(context["node"])
    rows = export_rows(comparison, node, selection.version)
    stem = _stem(node, selection, "combinations")
    if fmt == "csv":
        out = io.StringIO()
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(EXPORT_COLUMNS)
        writer.writerows(rows)
        response = HttpResponse(out.getvalue(), content_type="text/csv; charset=utf-8")
    else:
        from phylobot import sites_excel  # openpyxl: only needed here

        about = [
            ("Job", f"{job.name or '(unnamed)'} ({job.id})"),
            ("Table", f"{node} in the other combinations"),
            ("Ancestor shown", node),
            ("Combination shown", selection.combination.get("label", selection.combination["key"])),
            ("Reconstruction / gap masking", context["version_label"]),
            ("Matched", comparison["note"]),
            ("Compared", compared_set(comparison)),
            ("Found in", f"{comparison['found']} of {comparison['others']} other combinations"),
            (
                "Identity",
                "residues two ancestors share over the longer one's length; "
                "the matching-residue and length columns are the counts behind it",
            ),
            ("Exported", timezone.now().strftime("%Y-%m-%d %H:%M UTC")),
        ]
        response = HttpResponse(
            sites_excel.results_workbook(EXPORT_COLUMNS, rows, about, name="Combinations"),
            content_type="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
        )
    response["Content-Disposition"] = f'attachment; filename="{stem}.{fmt}"'
    return response


def alignment_names(comparison: dict[str, Any]) -> dict[str, str]:
    """{row anchor: name} for the downloads: each ancestor's node and full combination
    (the viewer's row names are cut to fit), the one shown marked in words."""
    return {
        r.anchor: f"{r.node} · {r.label}" + (" (shown)" if r.this else "")
        for r in comparison["rows"]
    }


def alignment_csv(comparison: dict[str, Any], probabilities: bool) -> str:
    """The comparison's alignment as CSV: a row per sequence, a column per alignment
    column (or residue, on one sequence's residues), after the frame and the row's name.
    The states, or with `probabilities` the posterior probability of each (blank for a
    gap, an extant residue, or a reconstruction without probabilities)."""
    frames = [frame for frame, _ in comparison["frames"]]
    names = alignment_names(comparison)
    units = max((f.units for f in frames), default=0)
    out = io.StringIO()
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(["Frame", "Name", "Ancestor", *range(1, units + 1)])
    for frame in frames:
        for row in frame.rows:
            name = names.get(row.anchor, row.name) if row.anchor else row.name
            cells = (
                ["" if pp < 0 else f"{pp / 100:g}" for pp in row.pp]
                if probabilities
                else list(row.states)
            )
            writer.writerow([frame.title, name, "yes" if row.ancestor else "no", *cells])
    return out.getvalue()


@require_GET
def alignment_export(request: HttpRequest, job_id: str, fmt: str) -> HttpResponse:
    """The alignment drawn in "in the Other Combinations", as the address lays it out:
    CSV of its states (`values=pp`: of their probabilities), or Excel coloured as on the
    page (states, probabilities, and what was exported)."""
    if fmt not in ("csv", "xlsx"):
        raise Http404
    job, selection, context, comparison = _comparison_for(request, job_id)
    if not comparison["frames"]:
        raise Http404
    node = str(context["node"])
    probabilities = request.GET.get("values") == "pp"
    stem = _stem(node, selection, "combinations.alignment" + (".pp" if probabilities else ""))
    if fmt == "csv":
        response = HttpResponse(
            alignment_csv(comparison, probabilities), content_type="text/csv; charset=utf-8"
        )
    else:
        from phylobot import sites_excel  # openpyxl: only needed here

        layout = dict(comparison["layouts"]).get(comparison["layout"], comparison["layout"])
        outline = max(
            library_glyphs.threshold_percent(float(context["altall_threshold"])),
            library_glyphs.FLOOR,
        )
        about = [
            ("Job", f"{job.name or '(unnamed)'} ({job.id})"),
            ("Alignment", f"{node} in the other combinations"),
            ("Ancestor shown", node),
            ("Combination shown", selection.combination.get("label", selection.combination["key"])),
            ("Reconstruction / gap masking", context["version_label"]),
            ("Compared", compared_set(comparison)),
            ("Laid out", layout),
            ("Palette", dict(context["palettes"]).get(context["palette"], context["palette"])),
            ("Outlined", f"an alternative state has probability "
                         f"{context['altall_threshold']} or more"),
            ("Exported", timezone.now().strftime("%Y-%m-%d %H:%M UTC")),
        ]  # fmt: skip
        frames = [frame for frame, _ in comparison["frames"]]
        response = HttpResponse(
            sites_excel.frames_workbook(
                frames, context["palette"], about, alignment_names(comparison), outline,
                "each ancestor's state in each column, coloured by its posterior "
                "probability; outlined where an alternative state is as likely as the "
                "threshold above; extant sequences and gaps uncoloured.",
            ),
            content_type="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
        )  # fmt: skip
    response["Content-Disposition"] = f'attachment; filename="{stem}.{fmt}"'
    return response


def posted_selection(request: HttpRequest, job: Any) -> Any:
    """The reconstruction an "Add" form names (POST combination, gaps), or 404: here a
    value that is not the job's own is an error, never `select_ancestor`'s quiet
    fallback to a default."""
    from phylobot.views import select_ancestor  # views imports this module

    selection = select_ancestor(job, request.POST)
    if selection is None:
        raise Http404
    if selection.combination["key"] != request.POST.get(
        "combination"
    ) or selection.version != request.POST.get("gaps"):
        raise Http404
    return selection


def entries_for(selection: Any, members: list[tuple[str, str]]) -> list[dict[str, Any]]:
    """Library targets for (combination, node) pairs in the selection's reconstruction
    version, leaving out any combination that lacks that version (codeml's, say)."""
    entries = []
    for key, member in members:
        other = selection.other(key, selection.version)
        if other is None or member not in other.ancestors:
            continue
        identity = library_views.node_identity(other, member)
        entries.append(library.target_entry(key, member, selection.version, *identity))
    return entries


@require_POST
def add_to_library(request: HttpRequest, job_id: str) -> HttpResponse:
    """Add an ancestor and every analog of it (POST combination, gaps, node) to a library,
    each in the same reconstruction version where its combination has it, among the
    combinations the comparison shows (POST compare_top, as `comparison`). The analogs
    are found again here, never taken from the page."""
    job = library_views.owned_job(request, job_id)
    selection = posted_selection(request, job)
    node = request.POST.get("node", "")
    if node not in set(selection.node_names) & set(selection.ancestors):
        raise Http404
    shown = selection.combination["key"]
    combos = {c["key"]: c for c in combinations(selection)}
    top = top_of(request.POST.get(TOP_PARAM, DEFAULT_TOP), most_ranked(list(combos.values())))
    found = [
        a
        for a in analogs.find(trees(selection), shown, node, by_clade(selection))
        if a.combination in combos and within_top(combos[a.combination], top)
    ]
    entries = entries_for(selection, [(shown, node)] + [(a.combination, a.node) for a in found])
    named = f"{node} and its {len(entries) - 1} analog{'s' if len(entries) != 2 else ''}"
    return library_views.save_targets(request, job, entries, named)


def best_combinations(combos: list[dict[str, Any]]) -> set[str]:
    """Each alignment's best combination by BIC (`rank_bic` 1, which ranks within each
    alignment and data type). A fixed model that repeats ModelFinder's pick on the same
    tree is the same fit twice and shares its rank; ModelFinder's row stands for both, as
    in the results table, so the library does not get the same ancestor twice."""
    best: dict[tuple[str, str, str], dict[str, Any]] = {}
    for combo in combos:
        if combo.get("rank_bic") != 1:
            continue
        fit = (combo["aligner"], combo["tree"], combo.get("fit", {}).get("model") or combo["key"])
        if fit not in best or catalog.is_modelfinder(combo["model"]):
            best[fit] = combo
    return {c["key"] for c in best.values()}


def best_members(selection: Any, nodes: list[str]) -> dict[str, list[tuple[str, str]]]:
    """{node of the selection's tree: (combination, node) of the same ancestor in each
    alignment's best combination}, where that combination has the selection's
    reconstruction version. The selection's own combination counts only if it is one of
    them: what is asked for is the best of each alignment, whichever tree is shown. Empty
    for a job whose combinations have no fits to rank."""
    from phylobot.views import version_files  # views imports this module

    combos = combinations(selection)
    best = {
        key for key in best_combinations(combos)
        if version_files(key)[selection.version] in selection.keys
    }  # fmt: skip
    shown = selection.combination["key"]
    matched = analogs.index(trees(selection), shown, by_clade(selection))
    out = {}
    for node in nodes:
        members = [(shown, node)] if shown in best else []
        members += [(a.combination, a.node) for a in matched.get(node, []) if a.combination in best]
        out[node] = members
    return out


def best_counts(selection: Any) -> dict[str, int]:
    """{ancestor: how many targets "Add best of each alignment" would add for it}, for
    the tree viewer's selection bar; {} where there is nothing to rank or compare."""
    if len(combinations(selection)) < 2:
        return {}
    nodes = [n for n in selection.node_names if n in selection.ancestors]
    found = best_members(selection, nodes)
    return {node: len(members) for node, members in found.items()} if any(found.values()) else {}


@require_POST
def add_best_to_library(request: HttpRequest, job_id: str) -> HttpResponse:
    """The tree viewer's "Add best of each alignment": each selected ancestor (POST node,
    several) in each alignment's best combination by BIC (`best_members`), all in the
    posted reconstruction version, to a library. The matches are found again here, never
    taken from the page."""
    job = library_views.owned_job(request, job_id)
    selection = posted_selection(request, job)
    nodes = list(dict.fromkeys(request.POST.getlist("node")))
    known = set(selection.node_names) & set(selection.ancestors)
    if not nodes or any(node not in known for node in nodes):
        raise Http404
    found = best_members(selection, nodes)
    entries = entries_for(selection, [m for node in nodes for m in found[node]])
    if not entries:
        messages.info(
            request,
            "None of the selected ancestors is on an alignment's best tree by BIC: nothing added.",
        )
        return redirect(library_views.back_to(request, job))
    selected = nodes[0] if len(nodes) == 1 else f"{len(nodes)} ancestors"
    # "Added 5 of 12 reconstructions of 3 ancestors (...) to Library 1; the rest were in it."
    named = (
        f"{len(entries)} reconstruction{'s' if len(entries) != 1 else ''} of {selected} "
        "(the best model of each alignment)"
    )
    return library_views.save_targets(request, job, entries, named)
