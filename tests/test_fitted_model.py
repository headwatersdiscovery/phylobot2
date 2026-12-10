"""A fitted model read from IQ-TREE's report and written back with every value fixed
(phylobot.fitted_model), for simulating with a job's own model. The fixtures are real
IQ-TREE 3.1.3 report sections (tests/fixtures/iqtree/model_parameters/README.md); each
fixed string gave back its fit's log-likelihood within 0.03."""

from pathlib import Path

import pytest

from phylobot import fitted_model as fm
from phylobot.simulate import parse
from phylobot.simulate.spec import MODEL_PATTERN

FIXTURES = Path(__file__).parent / "fixtures" / "iqtree" / "model_parameters"


def fixture(name: str) -> fm.FittedModel:
    return fm.parse((FIXTURES / f"{name}.txt").read_text())


def test_plain_models() -> None:
    wag = fixture("WAG")
    assert (wag.matrix, wag.frequencies, wag.alpha, wag.free_rates) == ("WAG", (), None, ())
    assert fm.substitution(wag) == "WAG"
    lg = fixture("LG+F+I+G4")
    assert lg.matrix == "LG" and len(lg.frequencies) == 20 and lg.frequencies[0] == 0.0575
    assert (lg.invariant, lg.alpha) == (0.0484, 1.1826)
    text = fm.substitution(lg)
    assert text.startswith("LG+F{0.0574828,") and text.endswith("+I{0.0484}+G4{1.1826}")
    # +I with FreeRate: the proportions as reported (summing to 1 minus the invariant's).
    jtt = fixture("JTT+I+R3")
    assert jtt.free_rates == ((0.2564, 0.1819), (0.5335, 0.8171), (0.1631, 3.1733))
    assert fm.substitution(jtt) == ("JTT+I{0.047}+R3{0.2564,0.1819,0.5335,0.8171,0.1631,3.1733}")
    assert len(fixture("LG+F+R4").free_rates) == 4
    # ModelFinder's report: the final model's section.
    picked = fixture("modelfinder")
    assert picked.matrix == "LG" and picked.alpha == 0.9229 and len(picked.frequencies) == 20


def test_profile_mixtures() -> None:
    c20 = fixture("LG+C20+G4")
    assert (c20.profiles, len(c20.weights), c20.frequencies, c20.alpha) == ("C20", 20, (), 0.4764)
    text = fm.substitution(c20)
    assert text.startswith("MIX{LG+FC20pi1:1:") and text.endswith("}+G4{0.4764}")
    # With +F: one more class, first, with the alignment's frequencies; class 19's weight
    # is 0, so it is left out (IQ-TREE refuses a weight of 0).
    c20f = fixture("LG+C20+F+G4")
    assert c20f.classes == 21 and c20f.weights[0] == 0.6372 and c20f.weights[19] == 0
    text = fm.substitution(c20f)
    assert text.startswith("MIX{LG+F{0.0574828,") and "LG+FC20pi19:" not in text
    assert text.count(":1:") == 20 and MODEL_PATTERN.fullmatch(text)
    # Published weights: the short name.
    assert fm.substitution(fm.FittedModel("LG", "C20", alpha=0.5)) == "LG+C20+G4{0.5}"
    # The longest the page can ask for still fits a spec.
    widest = fm.FittedModel("Q.pfam", "C60", (0.05,) * 20, (1 / 61,) * 61, 0.02, 0.7)
    assert MODEL_PATTERN.fullmatch(fm.substitution(widest))


def test_a_spec_takes_the_fixed_mixture() -> None:
    model = fm.substitution(fixture("LG+C20+F+G4"))
    spec = {"tree": {"random": "yh", "taxa": 5, "lengths": [0.05, 0.1, 0.2]},
            "root": {"length": 50}, "model": {"substitution": model},
            "simulation": {"seeds": [1]}}  # fmt: skip
    assert parse(spec).model.substitution == model
    # Still only names, numbers and separators: nothing a shell would read.
    for bad in ("LG;rm", "LG+G4{1} x", "LG$(id)", "LG`id`"):
        assert not MODEL_PATTERN.fullmatch(bad)


def test_section_keeps_only_the_model() -> None:
    report = (
        "Input data: 7 sequences\n s0001 0.1\nSUBSTITUTION PROCESS\n--------------------\n\n"
        "Model of substitution: LG+G4\n\nModel of rate heterogeneity: Gamma with 4 "
        "categories\nGamma shape alpha: 0.75\n\nMAXIMUM LIKELIHOOD TREE\n(s0001:0.1);\n"
    )
    section = fm.section(report)
    assert section.startswith("SUBSTITUTION PROCESS") and "s0001" not in section
    assert fm.parse(section).alpha == 0.75
    assert fm.section("no model here") == ""


def test_from_the_name_alone() -> None:
    """A job from before model_parameters.txt: the parts, and what is missing."""
    old = fm.from_name("LG+C20+F+G4")
    assert (old.matrix, old.profiles, old.weights, old.alpha) == ("LG", "C20", (), 1.0)
    assert old.unknown == ("the mixture's class weights", "the +F frequencies", "the gamma shape")
    assert fm.from_name("WAG").unknown == ()
    assert len(fm.from_name("JTT+I+R5").free_rates) == 5


@pytest.mark.parametrize(
    "model, message",
    [
        (fm.FittedModel("LG", frequencies=(0.1,) * 19), "20 amino acids"),
        (fm.FittedModel("LG", frequencies=(0,) * 20), "not all 0"),
        (fm.FittedModel("LG", "C20", weights=(0.05,) * 19), "one for each class"),
        (fm.FittedModel("LG", "C20", frequencies=(0.05,) * 20), "needs every class's weight"),
        (fm.FittedModel("LG", "C7"), "site profiles"),
        (fm.FittedModel("LG", alpha=0.5, free_rates=((0.5, 0.5), (0.5, 1.5))), "not both"),
        (fm.FittedModel("LG", free_rates=((1.0, 1.0),)), "2 to 10"),
        (fm.FittedModel("LG", free_rates=((0.5, 0), (0.5, 2))), "above 0"),
        (fm.FittedModel("LG", invariant=1.0), "below 1"),
    ],
)
def test_values_that_make_no_model(model: fm.FittedModel, message: str) -> None:
    with pytest.raises(ValueError, match=message):
        fm.substitution(model)


@pytest.mark.parametrize(
    "text",
    [
        "Model of substitution: GY+F3X4+G4\n",  # codon: its parts are refused
        "Model of substitution: LG+H4\n",
        "Mixture model of substitution: MIX{LG,WAG}\n  No  Component  Rate  Weight  Parameters\n"
        "   1  LG   1.0000   0.5000   LG\n   2  WAG  1.0000   0.5000   WAG\n",
        "nothing",
    ],
)
def test_what_cannot_be_simulated(text: str) -> None:
    with pytest.raises(ValueError):
        fm.parse(text)
