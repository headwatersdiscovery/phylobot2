"""How the job page reads codeml's site models and tests (phylobot.selection)."""

from phylobot import selection
from phylobot.selection import TestResult


def text(reading: selection.Reading) -> str:
    return " ".join(reading.paragraphs)


def test_models_read_from_their_estimates() -> None:
    # The lysin pilot (MAFFT): M3 puts 23.2% of sites at dN/dS 3.35.
    m3 = selection.model_reading("M3", "0.32 at ω = 0.0663; 0.447 at ω = 0.94; 0.232 at ω = 3.35")
    assert "about 23.2% of the sites may be under positive selection" in text(m3)
    assert "does not test positive selection" in text(m3)
    m3_none = selection.model_reading("M3", "0.5 at ω = 0.01; 0.3 at ω = 0.2; 0.2 at ω = 0.9")
    assert "no sign of positive selection" in text(m3_none)

    m0 = selection.model_reading("M0", "ω = 0.836")
    assert "not a test" in text(m0) and "changes fast" in text(m0)
    assert "held in place" in text(selection.model_reading("M0", "ω = 0.12"))

    m8 = selection.model_reading(
        "M8", "0.763 beta(p = 0.239, q = 0.195); 0.237 at ω = 3.21", best_aic=True
    )
    assert "about 23.7% of sites evolve under positive selection" in text(m8)
    assert "lowest AIC" in text(m8)
    m8_flat = selection.model_reading("M8", "0.9 beta(p = 0.2, q = 0.3); 0.1 at ω = 1")
    assert "M8 finds no positive selection" in text(m8_flat)
    m8a = selection.model_reading("M8a", "0.479 beta(p = 0.5, q = 0.6); 0.521 at ω = 1")
    assert "52.1%" in text(m8a) and "strict null model for M8" in text(m8a)

    m2a = selection.model_reading("M2a", "0.33 at ω = 0.0738; 0.447 at ω = 1; 0.222 at ω = 3.49")
    assert "about 22.2% of sites" in text(m2a) and "most conservative" in text(m2a)
    assert "Two classes: 33.0% of codons" in text(
        selection.model_reading("M1a", "0.33 at ω = 0.07; 0.67 at ω = 1")
    )
    assert "noisy" in text(selection.model_reading("FR", "one dN/dS per branch"))
    assert selection.percent(0.0479) == "4.8%" and selection.percent(0.232) == "23.2%"


def test_tests_read_with_each_other() -> None:
    liberal = TestResult("M7 vs M8", 62.87, 2, 2.2e-14)
    strict = TestResult("M8a vs M8", 56.72, 1, 5e-14, 2.5e-14)
    assert strict.p == 2.5e-14 and liberal.p == 2.2e-14  # the mixture's where there is one
    assert selection.test_line(strict) == (
        "M8a vs M8: 2ΔlnL = 56.7, p = 5e-14 (χ², 1 df; 2.5e-14 under the 50:50 mixture of "
        "0 and χ²₁): positive selection supported at 5%."
    )
    both = {t.name: t for t in (liberal, strict)}
    assert "M8a vs M8 is its strict check" in text(selection.test_reading(liberal, both))
    assert "Yes (p = 2.2e-14" in text(selection.test_reading(liberal, both))
    # Liberal significant, strict not: M8's class may be relaxed sites.
    weak = TestResult("M8a vs M8", 1.2, 1, 0.27, 0.14)
    warning = text(selection.test_reading(liberal, {"M8a vs M8": weak}))
    assert "may be relaxed sites" in warning
    assert "No (p = 0.14)" in text(selection.test_reading(weak, {}))
    assert "Wong et al. 2004" in text(selection.test_reading(weak, {}))
    assert "branch-site test" in text(selection.test_reading(liberal, both))

    sites = selection.sites_reading("M8", 18, [liberal, strict])
    assert "M7 vs M8, M8a vs M8 are significant" in text(sites)
    assert "not evidence of selection" in text(
        selection.sites_reading("M8", 3, [TestResult("M7 vs M8", 1.0, 2, 0.6)])
    )


def test_agreement_across_alignments() -> None:
    yes = TestResult("M7 vs M8", 62.9, 2, 2e-14)
    no = TestResult("M7 vs M8", 1.0, 2, 0.6)
    agreed = selection.agreement(
        "M7 vs M8",
        [("MAFFT", yes, {"H4", "E7", "K9"}), ("MUSCLE", yes, {"H4", "K9", "R36"}),
         ("PRANK", None, set())],
        [["MAFFT", "Clustal Omega"]],
    )  # fmt: skip
    assert agreed is not None
    assert agreed.sentence == "M7 vs M8: significant on every alignment (MAFFT, MUSCLE)."
    assert agreed.shared == ["H4", "K9"] and agreed.some == ["E7", "R36"]
    split = selection.agreement("M7 vs M8", [("MAFFT", yes, set()), ("MUSCLE", no, set())], [])
    assert split is not None and "The alignments disagree" in split.sentence
    assert selection.agreement("M7 vs M8", [("MAFFT", yes, set())], []) is None
