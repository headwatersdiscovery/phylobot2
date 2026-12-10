"""Choosing one of a job's combinations by two menus: the alignment, then its models with
the best fit by BIC first and marked (owner, 2026-11-26: launch a follow-up on the best
model without looking it up on the job page). Used by the ESR and Simulations pages.

`rank_bic` ranks within each alignment *and data type*, so an alignment with protein and
codon combinations is two entries in the alignment menu.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from typing import Any, Protocol

from phylobot import catalog, results


class Choice(Protocol):
    @property
    def key(self) -> str: ...
    @property
    def aligner(self) -> str: ...
    @property
    def aligner_label(self) -> str: ...
    @property
    def rank(self) -> int | None: ...


@dataclass(frozen=True)
class Described:
    """What the menus need of one combination."""

    aligner: str  # the alignment menu's value: the aligner, with the data type if not protein
    aligner_label: str
    model_text: str  # the model menu's words: tree (when several) and model
    rank: int | None  # BIC rank within its alignment and data type, None unfitted


def ordered(summary: dict[str, Any]) -> list[dict[str, Any]]:
    """The summary's combinations in the viewers' order (each alignment together). The
    sort's three keys come from the combination key where a summary lacks them."""
    combos = [
        dict(zip(("aligner", "tree", "model"), str(c.get("key", "")).split("/", 2), strict=False))
        | c
        for c in summary.get("combinations", [])
    ]
    combos.sort(key=results.combination_order(summary.get("primary", "")))
    return combos


def describe(combo: dict[str, Any], combos: list[dict[str, Any]]) -> Described:
    """One combination for the menus; `combos` is every combination of the job (whether
    it has several tree sources, several data types)."""
    aligner = str(combo.get("aligner") or "")
    label = str(combo.get("aligner_label") or aligner)
    data = str(combo.get("data") or "amino")
    if len({str(c.get("data") or "amino") for c in combos}) > 1:
        aligner, label = f"{aligner}/{data}", f"{label} · {'protein' if data == 'amino' else data}"
    fitted = str((combo.get("fit") or {}).get("model") or "")
    model = str(combo.get("model") or "")
    named = (
        f"ModelFinder → {fitted}"
        if catalog.is_modelfinder(model) and fitted
        else str(combo.get("model_label") or fitted or model)
    )
    if len({c.get("tree") for c in combos}) > 1:
        named = f"{combo.get('tree_label') or combo.get('tree')} tree · {named}"
    rank = combo.get("rank_bic")
    return Described(aligner, label, named, rank if isinstance(rank, int) else None)


@dataclass(frozen=True)
class Menus[C: Choice]:
    alignments: list[tuple[str, str]]  # (value, label)
    aligner: str
    models: list[C]
    combination: str  # the chosen model's combination key: what the form posts
    best: str  # the best-fitting model's combination key, "" when none has a fit
    best_overall: bool  # whether that one is also the alignment's best of all (rank 1)


def menus[C: Choice](choices: Sequence[C], combination: str, aligner: str = "") -> Menus[C]:
    """The alignment asked for (else the one `combination` is on, else the first), its
    models by BIC rank (unfitted last), and the model: `combination` when it is on that
    alignment, else the best fit."""
    alignments = list(dict.fromkeys((c.aligner, c.aligner_label) for c in choices))
    # Each alignment where it first comes, its protein models before any codon ones.
    first = {v.split("/")[0]: i for i, (v, _) in reversed(list(enumerate(alignments)))}
    alignments.sort(
        key=lambda a: (first[a[0].split("/")[0]], a[0].split("/", 1)[1:] not in ([], ["amino"]))
    )
    known = {c.key: c for c in choices}
    if aligner not in dict(alignments):
        aligner = known[combination].aligner if combination in known else ""
    if aligner not in dict(alignments):
        aligner = alignments[0][0] if alignments else ""
    on = [c for c in choices if c.aligner == aligner]
    models = sorted(on, key=lambda c: (c.rank is None, c.rank or 0))  # stable: menu order
    best = models[0] if models and models[0].rank is not None else None
    if combination not in {c.key for c in models}:
        combination = best.key if best else (models[0].key if models else "")
    return Menus(
        alignments, aligner, models, combination,
        best.key if best else "", best is not None and best.rank == 1,
    )  # fmt: skip
