"""A fitted protein model with every value: read from IQ-TREE's report, written as an
IQ-TREE/AliSim model string with each value fixed, so a simulation can use exactly the
model a job fitted (the Simulations page's "The Job's Fitted Model Settings").

The pipeline publishes each combination's report section on the model as
`model_parameters.txt` (`section`, from EXPORT); this module reads it (`parse`). Jobs from
before that file have only the model's name (`from_name`): its parts, no values.

A site-profile mixture is written as MIX{...} with each class's weight
(MIX{LG+F{...}:1:w,LG+FC20pi1:1:w,...}+G4{alpha}): IQ-TREE has no shorter way to give
the weights. A class whose weight is 0 is left out (IQ-TREE 3.1.3 refuses a weight of 0
as "negative"); the weights and frequencies are scaled to sum to 1. FreeRate's
proportions are passed as IQ-TREE reports them: with +I they sum to 1 minus its.

Pure Python: imported by the pipeline's EXPORT and by the web tier.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field

AMINO_ACIDS = "ARNDCQEGHILKMFPSTWYV"  # IQ-TREE's order (pi(A) ... pi(V))
PROFILES = ("C10", "C20", "C30", "C40", "C50", "C60")  # IQ-TREE's built-in profile mixtures
MAX_FREE_RATES = 10
SECTION_START = "SUBSTITUTION PROCESS"
SECTION_ENDS = ("MAXIMUM LIKELIHOOD TREE", "USER TREE", "TREE SEARCH", "ASCERTAINMENT")
DIGITS = 6  # significant digits written into a model string


@dataclass(frozen=True)
class FittedModel:
    """A protein model and its values. `frequencies` (20, IQ-TREE's order) are a plain
    model's +F, or a mixture's +F class; empty: the matrix's own. `weights` are a
    mixture's class weights, the +F class first when there is one; empty: the profiles'
    published weights."""

    matrix: str
    profiles: str = ""  # "" or one of PROFILES
    frequencies: tuple[float, ...] = ()
    weights: tuple[float, ...] = ()
    invariant: float | None = None  # +I's proportion
    alpha: float | None = None  # +G4's shape
    free_rates: tuple[tuple[float, float], ...] = ()  # +R: (proportion, rate) per category
    unknown: tuple[str, ...] = field(default=())  # parts named but without values (from_name)

    @property
    def classes(self) -> int:
        """A mixture's classes: its profiles, plus the +F class."""
        if not self.profiles:
            return 0
        return int(self.profiles[1:]) + (1 if self.frequencies else 0)


def section(report: str) -> str:
    """The report's last SUBSTITUTION PROCESS section (in a ModelFinder report, the final
    model's, after the model selection), or "" when there is none."""
    start = report.rfind(SECTION_START)
    if start < 0:
        return ""
    text = report[start:]
    ends = [i for end in SECTION_ENDS if (i := text.find("\n" + end)) > 0]
    return text[: min(ends)].rstrip() + "\n" if ends else text.rstrip() + "\n"


def _float(pattern: str, text: str) -> float | None:
    m = re.search(pattern, text)
    return float(m.group(1)) if m else None


def _frequencies(text: str) -> tuple[float, ...]:
    found = dict(re.findall(r"pi\(([A-Z])\) = ([\d.eE-]+)", text))
    if not found:
        return ()
    if set(found) != set(AMINO_ACIDS):
        raise ValueError("the report's state frequencies are not the 20 amino acids")
    return tuple(float(found[a]) for a in AMINO_ACIDS)


def parse(text: str) -> FittedModel:
    """A report's (or its `section`'s) model with its values. Raises ValueError for what
    a protein simulation cannot take: codon or DNA models, heterotachy (+H), a profile
    mixture other than IQ-TREE's C10-C60, and so on."""
    plain = re.search(r"^Model of substitution: (\S+)", text, re.MULTILINE)
    mixture = re.search(r"^Mixture model of substitution: (\S+)", text, re.MULTILINE)
    if mixture:
        rows = re.findall(r"^\s+\d+\s+(\S+)\s+([\d.]+)\s+([\d.]+)\s+\S+\s*$", text, re.MULTILINE)
        if not rows:
            raise ValueError("the report's mixture has no table of classes")
        names = [name for name, _, _ in rows]
        profiled = [re.fullmatch(r"(\w[\w.]*)\+F(C\d+)pi\d+", n) for n in names]
        kinds = {m.group(2) for m in profiled if m}
        if len(kinds) != 1 or next(iter(kinds)) not in PROFILES:
            raise ValueError("only IQ-TREE's C10-C60 profile mixtures can be simulated here")
        profiles = next(iter(kinds))
        matrices = {m.group(1) for m in profiled if m}
        extra = [n for n, m in zip(names, profiled, strict=True) if m is None]
        if len(matrices) != 1 or len(extra) > 1 or (extra and extra[0] != f"{min(matrices)}+F"):
            raise ValueError("the mixture's classes are not one matrix with C-profiles (+F)")
        if any(float(rate) != 1 for _, rate, _ in rows):
            raise ValueError("the mixture's classes have different rates")
        if len(profiled) - len(extra) != int(profiles[1:]):
            raise ValueError(f"the mixture lists the wrong number of {profiles} classes")
        frequencies = _frequencies(text) if extra else ()
        if extra and not frequencies:
            raise ValueError("the mixture's +F class has no frequencies in the report")
        if extra and names[0] != extra[0]:
            raise ValueError("the mixture's +F class is not its first")
        matrix = matrices.pop()
        weights = tuple(float(w) for _, _, w in rows)
        rest = mixture.group(1).rsplit("}", 1)[1]
    elif plain:
        name = plain.group(1)
        parts = name.split("+")
        matrix, rest = parts[0], "+" + "+".join(parts[1:]) if parts[1:] else ""
        profiles, weights = "", ()
        if any(re.fullmatch(r"C\d+", p) for p in parts[1:]):
            raise ValueError("a mixture's report lists its classes (this one does not)")
        frequencies = _frequencies(text) if re.search(r"\+F(O|Q)?(\+|$)", name) else ()
        if re.search(r"\+F(O|Q)?(\+|$)", name) and not frequencies:
            raise ValueError("the model has +F but the report has no frequencies")
    else:
        raise ValueError("not an IQ-TREE report's model section")
    for part in filter(None, rest.split("+")):
        if not re.fullmatch(r"F|FO|FQ|I|G4?|R\d+", part):
            raise ValueError(f"cannot simulate the model part +{part}")
    gamma = re.search(r"\+G(\d*)(\+|$)", rest)
    if gamma and gamma.group(1) not in ("", "4"):
        raise ValueError("only 4 gamma categories (+G4)")
    alpha = _float(r"Gamma shape alpha: ([\d.eE-]+)", text) if gamma else None
    invariant = (
        _float(r"Proportion of invariable sites: ([\d.eE-]+)", text) if "+I" in rest else None
    )
    free_rates: tuple[tuple[float, float], ...] = ()
    if re.search(r"\+R\d+", rest):
        listed = re.search(r"Site proportion and rates:(.*)", text)
        pairs = re.findall(r"\(([\d.eE-]+),([\d.eE-]+)\)", listed.group(1)) if listed else []
        if not pairs:
            raise ValueError("the model has +R but the report has no rates")
        free_rates = tuple((float(w), float(r)) for w, r in pairs)
    if (gamma and alpha is None) or ("+I" in rest and invariant is None):
        raise ValueError("the report lacks a value of its model")
    return FittedModel(matrix, profiles, frequencies, weights, invariant, alpha, free_rates)


def from_name(name: str) -> FittedModel:
    """A model's parts from its name alone (a job from before `model_parameters.txt`):
    the matrix, profiles and rate parts, no values; `unknown` names what is missing."""
    parts = name.split("+")
    matrix, rest = parts[0], parts[1:]
    profiles = next((p for p in rest if p in PROFILES), "")
    unknown = []
    for part in rest:
        if part in PROFILES:
            unknown.append("the mixture's class weights")
        elif re.fullmatch(r"F|FO|FQ", part):
            unknown.append("the +F frequencies")
        elif part == "I":
            unknown.append("the proportion of invariant sites")
        elif re.fullmatch(r"G4?", part):
            unknown.append("the gamma shape")
        elif m := re.fullmatch(r"R(\d+)", part):
            unknown.append("the FreeRate proportions and rates")
            rates = int(m.group(1))
            if not 2 <= rates <= MAX_FREE_RATES:
                raise ValueError(f"+R{rates}: 2 to {MAX_FREE_RATES} categories only")
        else:
            raise ValueError(f"cannot simulate the model part +{part}")
    free = next((int(p[1:]) for p in rest if re.fullmatch(r"R\d+", p)), 0)
    return FittedModel(
        matrix, profiles,
        invariant=0.0 if "I" in rest else None,
        alpha=1.0 if any(re.fullmatch(r"G4?", p) for p in rest) else None,
        free_rates=tuple((1 / free, 1.0) for _ in range(free)),
        unknown=tuple(dict.fromkeys(unknown)),
    )  # fmt: skip


def _number(value: float) -> str:
    return f"{value:.{DIGITS}g}"


def _scaled(values: tuple[float, ...], what: str) -> list[float]:
    if any(v < 0 for v in values) or sum(values) <= 0:
        raise ValueError(f"{what}: none below 0, and not all 0")
    total = sum(values)
    return [v / total for v in values]


def substitution(model: FittedModel) -> str:
    """The model as an IQ-TREE/AliSim string with every value fixed. Raises ValueError
    for values that make no model."""
    if model.frequencies and len(model.frequencies) != len(AMINO_ACIDS):
        raise ValueError("frequencies: one for each of the 20 amino acids")
    freqs = (
        "F{" + ",".join(_number(f) for f in _scaled(model.frequencies, "frequencies")) + "}"
        if model.frequencies
        else ""
    )
    if model.profiles:
        if model.profiles not in PROFILES:
            raise ValueError(f"site profiles: one of {', '.join(PROFILES)}")
        if model.weights:
            if len(model.weights) != model.classes:
                raise ValueError(f"class weights: {model.classes}, one for each class")
            weights = _scaled(model.weights, "class weights")
            classes = ([f"{model.matrix}+{freqs}"] if freqs else []) + [
                f"{model.matrix}+F{model.profiles}pi{k}"
                for k in range(1, int(model.profiles[1:]) + 1)
            ]
            mix = ",".join(
                f"{c}:1:{_number(w)}" for c, w in zip(classes, weights, strict=True) if w > 0
            )
            out = [f"MIX{{{mix}}}"]
        elif freqs:
            raise ValueError(
                "a +F class beside the profiles needs every class's weight (the published "
                "weights have no +F class)"
            )
        else:
            out = [model.matrix, model.profiles]
    else:
        out = [model.matrix] + ([freqs] if freqs else [])
    if model.invariant is not None:
        if not 0 <= model.invariant < 1:
            raise ValueError("proportion of invariant sites: from 0 to below 1")
        out.append(f"I{{{_number(model.invariant)}}}")
    if model.alpha is not None and model.free_rates:
        raise ValueError("gamma or FreeRate, not both")
    if model.alpha is not None:
        if not 0 < model.alpha <= 1000:
            raise ValueError("gamma shape: above 0, at most 1000")
        out.append(f"G4{{{_number(model.alpha)}}}")
    if model.free_rates:
        if not 2 <= len(model.free_rates) <= MAX_FREE_RATES:
            raise ValueError(f"FreeRate: 2 to {MAX_FREE_RATES} categories")
        if any(w <= 0 or r <= 0 for w, r in model.free_rates):
            raise ValueError("FreeRate: every proportion and rate above 0")
        # As IQ-TREE reports them: with +I they sum to 1 minus its proportion.
        pairs = ",".join(f"{_number(w)},{_number(r)}" for w, r in model.free_rates)
        out.append(f"R{len(model.free_rates)}{{{pairs}}}")
    return "+".join(out)
