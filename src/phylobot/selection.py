"""How to read codeml's site models and tests: the job page's "?" beside each result.

Each site model is described with its own estimates (from codeml.tsv's `estimates`
column, which `codeml.Fit.summary` writes), and each likelihood-ratio test with its
verdict and what it does and does not show. The wording follows Yang's guidance: M0 and
M3 describe, they do not test; M7 vs M8 is the liberal test and M8a vs M8 the strict
one; M1a vs M2a is conservative; Bayes empirical Bayes sites are read only when their
model's test is significant. Also the agreement of one test across alignments.

Pure: text and numbers in, text out.
"""

import re
from dataclasses import dataclass, field

ALPHA = 0.05
SITE_P = 0.95  # the posterior codeml (and most papers) star

NUMBER = r"(-?[\d.]+(?:e-?\d+)?)"
CLASS = re.compile(NUMBER + r" at ω = " + NUMBER)
BETA = re.compile(r"beta\(p = " + NUMBER + r", q = " + NUMBER + r"\)")
SINGLE = re.compile(r"^ω = " + NUMBER + "$")


@dataclass(frozen=True)
class Reading:
    """A "?" popover: a heading and its paragraphs."""

    title: str
    paragraphs: list[str] = field(default_factory=list)


def percent(p: float) -> str:
    return f"{p * 100:.1f}%"


def classes(estimates: str) -> list[tuple[float, float]]:
    """(proportion, dN/dS) of each discrete class in an estimates line (M1a, M2a, M3, and
    the extra class of M8 and M8a)."""
    return [(float(p), float(w)) for p, w in CLASS.findall(estimates)]


def model_reading(model: str, estimates: str, best_aic: bool = False) -> Reading:
    """What one site model's estimates say, in words."""
    found = classes(estimates)
    positive = [(p, w) for p, w in found if w > 1]
    selected = sum(p for p, _w in positive)
    aic = " It has the lowest AIC of the models on this tree." if best_aic else ""
    if model == "M0":
        match = SINGLE.match(estimates)
        omega = float(match.group(1)) if match else None
        pace = ""
        if omega is not None:
            pace = (
                " At this value the protein as a whole changes fast for a protein."
                if omega >= 0.5
                else " At this value most of the protein is held in place by constraint."
                if omega < 0.2
                else ""
            )
        return Reading("M0: One dN/dS for Every Site", [
            f"Every codon and every branch share one dN/dS ({estimates}).{pace}",
            "This is an average, not a test. In most proteins most codons are constrained, "
            "so the average stays below 1 even when a few sites are under strong positive "
            "selection. A value below 1 does not mean there is no positive selection.",
            "It is the baseline the other models improve on: compare AIC.",
        ])  # fmt: skip
    if model == "M1a":
        text = "; ".join(f"{percent(p)} of codons at dN/dS = {w:.3g}" for p, w in found)
        return Reading("M1a: Nearly Neutral", [
            f"Two classes: {text}. The first are held back by constraint, the second "
            "change as fast as silent changes (neutral).",
            "It has no class above 1: it is the null model for M2a.",
        ])  # fmt: skip
    if model == "M2a":
        if positive:
            what = (
                f"It adds a class of {percent(selected)} of codons at dN/dS = "
                f"{positive[0][1]:.3g}: if the model is right, about {percent(selected)} of "
                "sites evolve under positive selection."
            )
        else:
            what = "Its extra class did not settle above 1, so it finds no positive selection."
        return Reading("M2a: Positive Selection", [
            what + aic,
            "Whether that class is needed is the M1a vs M2a test, the most conservative of "
            "the three. Its sites (Bayes empirical Bayes) count only if that test is "
            "significant.",
        ])  # fmt: skip
    if model == "M3":
        listed = "; ".join(f"{percent(p)} at dN/dS = {w:.3g}" for p, w in found)
        if positive:
            what = (
                f"{percent(selected)} of the sites fall in a class with dN/dS above 1 "
                f"({', '.join(f'{w:.3g}' for _p, w in positive)}): this suggests that about "
                f"{percent(selected)} of the sites may be under positive selection."
            )
        else:
            what = "No class is above 1: M3 shows no sign of positive selection."
        return Reading("M3: Three Free Classes", [
            f"Codons fall into three classes whose dN/dS are all estimated: {listed}.",
            what + aic,
            "M3 describes; it does not test positive selection. (M0 against M3 tests only "
            "that dN/dS varies among sites, which nearly always holds.) Agreement with M2a "
            "and M8 on the size and dN/dS of the selected class is reassuring; the tests "
            "decide.",
        ])  # fmt: skip
    if model == "M7":
        beta = BETA.search(estimates)
        shape = f" (beta, p = {beta.group(1)}, q = {beta.group(2)})" if beta else ""
        return Reading("M7: dN/dS Between 0 and 1", [
            f"dN/dS varies among codons along a flexible curve between 0 and 1{shape}, so "
            "no codon may have dN/dS above 1.",
            "It is the null model for M8.",
        ])  # fmt: skip
    if model == "M8":
        extra = found[-1] if found else None
        if extra and extra[1] > 1:
            what = (
                f"M7's curve for {percent(1 - extra[0])} of codons, plus a class of "
                f"{percent(extra[0])} at dN/dS = {extra[1]:.3g}: if the model is right, about "
                f"{percent(extra[0])} of sites evolve under positive selection."
            )
        else:
            what = (
                "M7's curve plus one extra class, which did not settle above 1: M8 finds no "
                "positive selection."
            )
        return Reading("M8: dN/dS Between 0 and 1, Plus a Selected Class", [
            what + aic,
            "Tested against M7 (liberal) and against M8a (strict). Its sites (Bayes "
            "empirical Bayes) count only if those tests are significant.",
        ])  # fmt: skip
    if model == "M8a":
        extra = found[-1] if found else None
        size = f" ({percent(extra[0])} of codons)" if extra else ""
        return Reading("M8a: M8 With Its Extra Class at 1", [
            f"As M8, but the extra class{size} is held at dN/dS = 1: codons that are relaxed "
            "(changing freely) but not selected.",
            "It is the strict null model for M8: if M8 still fits better, its extra class "
            "needs dN/dS above 1, not merely near it.",
        ])  # fmt: skip
    if model == "FR":
        return Reading("Free Ratios: One dN/dS per Branch", [
            "Each branch of the tree has its own dN/dS (all sites alike). The estimates "
            "colour and label the tree viewer and the mutational paths.",
            "With one parameter per branch they are noisy: for looking, not a test. To test "
            "branches you choose, use the branch-site test.",
        ])  # fmt: skip
    return Reading(model, [estimates])


@dataclass(frozen=True)
class TestResult:
    __test__ = False  # not a pytest test class

    name: str  # "M7 vs M8"
    statistic: float
    df: int
    p_value: float
    p_mixture: float | None = None

    @property
    def p(self) -> float:
        """The p-value the verdict uses: the mixture's where the test has one."""
        return self.p_mixture if self.p_mixture is not None else self.p_value

    @property
    def significant(self) -> bool:
        return self.p < ALPHA


def p_text(p: float) -> str:
    return f"{p:.2g}"


def test_line(t: TestResult) -> str:
    """The test in one line, as the page lists it."""
    verdict = "positive selection supported" if t.significant else "not significant"
    mixture = (
        f"; {p_text(t.p_mixture)} under the 50:50 mixture of 0 and χ²₁"
        if t.p_mixture is not None
        else ""
    )
    return (
        f"{t.name}: 2ΔlnL = {t.statistic:.1f}, p = {p_text(t.p_value)} (χ², {t.df} df{mixture}): "
        f"{verdict} at 5%."
    )


def test_reading(t: TestResult, others: dict[str, TestResult]) -> Reading:
    """What one test's verdict says, and what it leaves open (`others`: the job's other
    tests on the same tree, by name)."""
    null, _, alternative = t.name.partition(" vs ")
    question = {
        "M1a vs M2a": "Is a class of codons with dN/dS above 1 needed, beyond constrained and "
        "neutral ones?",
        "M7 vs M8": "Does adding a class of codons free to have dN/dS above 1 improve on dN/dS "
        "between 0 and 1?",
        "M8a vs M8": "Is M8's extra class above 1, rather than at 1 (merely relaxed)?",
    }.get(t.name, f"Does {alternative} fit better than {null}?")
    if t.significant:
        verdict = (
            f"Yes (p = {p_text(t.p)} < 0.05): {alternative} fits significantly better, which "
            "is evidence that some sites evolved under positive selection across the tree."
        )
    else:
        verdict = (
            f"No (p = {p_text(t.p)}): {alternative} does not fit significantly better, so this "
            "test finds no evidence of positive selection at sites."
        )
    paragraphs = [question, verdict]
    if t.name == "M1a vs M2a":
        paragraphs.append("This is the most conservative of the site tests: when it is "
                          "significant, the result is robust.")  # fmt: skip
    if t.name == "M7 vs M8":
        strict = others.get("M8a vs M8")
        if strict is None:
            paragraphs.append("It is the liberal test: it can come out significant when some "
                              "sites are merely relaxed (dN/dS near 1). M8a vs M8 checks "
                              "that; this job did not run M8a (tick it on New Job).")  # fmt: skip
        elif t.significant and not strict.significant:
            paragraphs.append("But M8a vs M8 is not significant: M8's extra class may be "
                              "relaxed sites (dN/dS near 1), not selected ones. Read this "
                              "result with care.")  # fmt: skip
        else:
            paragraphs.append("It is the liberal test; M8a vs M8 is its strict check.")
    if t.name == "M8a vs M8":
        paragraphs.append(
            "The difference is one parameter held on its boundary (dN/dS = 1), so the "
            "p-value from the 50:50 mixture of 0 and χ²₁ is used (Wong et al. 2004); the "
            "plain χ²₁ value, twice as large, is the conservative one."
        )
    paragraphs.append(
        "Site models find selection that recurs across the tree. Selection on a few "
        "lineages is averaged away: a test that is not significant does not rule it out. "
        "For branches you choose, use the branch-site test."
    )
    return Reading(f"{t.name}: How to Read It", paragraphs)


def sites_reading(model: str, count: int, tested: list[TestResult]) -> Reading:
    """The sites a model places under positive selection (BEB > 0.95)."""
    supported = [t for t in tested if t.significant]
    if supported:
        status = (
            f"{', '.join(t.name for t in supported)} "
            f"{'is' if len(supported) == 1 else 'are'} significant, so these sites are the "
            "model's evidence of where selection acts."
        )
    elif tested:
        status = (
            "Its test is not significant, so these sites are not evidence of selection: "
            "they show where the model would put it."
        )
    else:
        status = "Its test did not run (its null model was not ticked): read them with care."
    return Reading(f"{model}'s Sites: How to Read Them", [
        f"For each codon, Bayes empirical Bayes gives the posterior probability that it "
        f"belongs to {model}'s class with dN/dS above 1; {count} "
        f"{'is' if count == 1 else 'are'} above {SITE_P}. They are numbered by alignment "
        "column, with the first sequence's residue.",
        status,
        "A codon can sit in a selected class without the selection being strong at that "
        "one site; mean dN/dS per site is in the alignment viewer's tracks.",
    ])  # fmt: skip


def residue_order(label: str) -> tuple[int, str]:
    digits = re.sub(r"\D", "", label)
    return (int(digits) if digits else 0, label)


@dataclass(frozen=True)
class Agreement:
    """One test's verdict on each alignment, and the sites above 0.95 that the
    alignments share (by the reference sequence's residue numbers)."""

    test: str
    verdicts: list[tuple[str, bool, str]]  # alignment label, significant, p text
    shared: list[str]  # the reference's residues every alignment selects: "H4"
    some: list[str]  # by some alignments only
    identical: list[list[str]]  # groups of alignments whose codon alignments are the same

    @property
    def sentence(self) -> str:
        yes = [label for label, sig, _p in self.verdicts if sig]
        no = [label for label, sig, _p in self.verdicts if not sig]
        if not no:
            head = f"{self.test}: significant on every alignment ({', '.join(yes)})."
        elif not yes:
            head = f"{self.test}: not significant on any alignment ({', '.join(no)})."
        else:
            head = (
                f"{self.test}: significant on {', '.join(yes)}; not on {', '.join(no)}. "
                "The alignments disagree, so the result depends on how the sequences were "
                "aligned."
            )
        return head


def agreement(
    test: str,
    by_alignment: list[tuple[str, TestResult | None, set[str]]],
    identical: list[list[str]],
) -> Agreement | None:
    """`by_alignment`: (label, the test there or None, its sites above 0.95 as the
    reference sequence's residues, "H4"). None with fewer than two alignments that ran
    the test."""
    ran = [(label, t, sites) for label, t, sites in by_alignment if t is not None]
    if len(ran) < 2:
        return None
    every = set.intersection(*(sites for _l, _t, sites in ran))
    anywhere = set.union(*(sites for _l, _t, sites in ran))
    return Agreement(
        test,
        [(label, t.significant, p_text(t.p)) for label, t, _s in ran if t is not None],
        sorted(every, key=residue_order),
        sorted(anywhere - every, key=residue_order),
        identical,
    )
