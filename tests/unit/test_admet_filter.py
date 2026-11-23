"""
test_admet_filter.py

Unit tests for `apply_admet_filter` (DD-056/DD-056A/DD-056B/DD-056C) --
the whole-library, one-batched-call ADMET filtering pass. Mocks ONLY
`admet_backend.predict_admet_batch` (the actual model invocation),
never RDKit or the surrounding candidate-handling/index-alignment
logic, matching this project's optional-heavy-dependency testing
convention (see test_property_filter.py's own real-RDKit-throughout
discipline for the analogous descriptor-based filter).

`endpoint_thresholds` is `dict[str, tuple[Optional[float], Optional[float]]]`
as of DD-056C (generalized from DD-056B's min-only `dict[str, float]`) --
every threshold below is written as an explicit `(min, max)` pair.
"""

from __future__ import annotations

import pytest

import dock2md.admet_backend as admet_backend
from dock2md.exceptions import ADMETPredictionError
from dock2md.ligand_preparer import LigandCandidate, apply_admet_filter

ASPIRIN_SMILES = "CC(=O)OC1=CC=CC=C1C(=O)O"


def _candidate(identifier: str, smiles: str) -> LigandCandidate:
    return LigandCandidate(
        identifier=identifier, id_source="user_supplied",
        original_format="smiles", smiles=smiles,
    )


def test_empty_thresholds_all_pass_never_calls_backend(monkeypatch):
    def fail_if_called(smiles_list):
        raise AssertionError(
            "predict_admet_batch must not be called when endpoint_thresholds is empty"
        )

    monkeypatch.setattr(admet_backend, "predict_admet_batch", fail_if_called)

    candidates = [_candidate("A", ASPIRIN_SMILES), _candidate("B", "C")]
    passed, rejections = apply_admet_filter(candidates, {})
    assert passed == [0, 1]
    assert rejections == []


# ---------- probability_min (BBB/HIA-style) ----------


def test_bbb_below_minimum_rejected(monkeypatch):
    monkeypatch.setattr(
        admet_backend, "predict_admet_batch",
        lambda smiles_list: [{"BBB_Martins": 0.42}],
    )
    candidates = [_candidate("LOW_BBB", ASPIRIN_SMILES)]
    passed, rejections = apply_admet_filter(candidates, {"bbb": (0.70, None)})

    assert passed == []
    assert len(rejections) == 1
    index, message = rejections[0]
    assert index == 0
    assert "bbb probability=0.42" in message
    assert "below the configured minimum (0.7)" in message


def test_bbb_at_or_above_minimum_passes(monkeypatch):
    monkeypatch.setattr(
        admet_backend, "predict_admet_batch",
        lambda smiles_list: [{"BBB_Martins": 0.70}],
    )
    candidates = [_candidate("PASS", ASPIRIN_SMILES)]
    passed, rejections = apply_admet_filter(candidates, {"bbb": (0.70, None)})

    assert passed == [0]
    assert rejections == []


def test_hia_below_minimum_rejected(monkeypatch):
    monkeypatch.setattr(
        admet_backend, "predict_admet_batch",
        lambda smiles_list: [{"HIA_Hou": 0.20}],
    )
    candidates = [_candidate("LOW_HIA", ASPIRIN_SMILES)]
    passed, rejections = apply_admet_filter(candidates, {"hia": (0.70, None)})

    assert passed == []
    index, message = rejections[0]
    assert "hia probability=0.2" in message
    assert "below the configured minimum (0.7)" in message


# ---------- probability_max (hERG-style -- the new, opposite direction) ----------


def test_herg_above_maximum_rejected(monkeypatch):
    monkeypatch.setattr(
        admet_backend, "predict_admet_batch",
        lambda smiles_list: [{"hERG": 0.85}],
    )
    candidates = [_candidate("HIGH_HERG", ASPIRIN_SMILES)]
    passed, rejections = apply_admet_filter(candidates, {"herg": (None, 0.30)})

    assert passed == []
    index, message = rejections[0]
    assert index == 0
    assert "herg probability=0.85" in message
    assert "exceeds the configured maximum (0.3)" in message


def test_herg_at_or_below_maximum_passes(monkeypatch):
    monkeypatch.setattr(
        admet_backend, "predict_admet_batch",
        lambda smiles_list: [{"hERG": 0.30}],
    )
    candidates = [_candidate("PASS", ASPIRIN_SMILES)]
    passed, rejections = apply_admet_filter(candidates, {"herg": (None, 0.30)})

    assert passed == [0]
    assert rejections == []


# ---------- both thresholds on one endpoint ----------


def test_both_thresholds_value_within_range_passes(monkeypatch):
    monkeypatch.setattr(
        admet_backend, "predict_admet_batch",
        lambda smiles_list: [{"BBB_Martins": 0.50}],
    )
    candidates = [_candidate("MID", ASPIRIN_SMILES)]
    passed, rejections = apply_admet_filter(candidates, {"bbb": (0.30, 0.70)})

    assert passed == [0]
    assert rejections == []


def test_both_thresholds_value_below_range_rejected_on_min_first(monkeypatch):
    monkeypatch.setattr(
        admet_backend, "predict_admet_batch",
        lambda smiles_list: [{"BBB_Martins": 0.10}],
    )
    candidates = [_candidate("TOO_LOW", ASPIRIN_SMILES)]
    passed, rejections = apply_admet_filter(candidates, {"bbb": (0.30, 0.70)})

    assert passed == []
    assert "below the configured minimum (0.3)" in rejections[0][1]


def test_both_thresholds_value_above_range_rejected_on_max(monkeypatch):
    monkeypatch.setattr(
        admet_backend, "predict_admet_batch",
        lambda smiles_list: [{"BBB_Martins": 0.90}],
    )
    candidates = [_candidate("TOO_HIGH", ASPIRIN_SMILES)]
    passed, rejections = apply_admet_filter(candidates, {"bbb": (0.30, 0.70)})

    assert passed == []
    assert "exceeds the configured maximum (0.7)" in rejections[0][1]


# ---------- multiple endpoints AND-combine ----------


def test_multiple_endpoints_and_combine_rejects_on_first_violated(monkeypatch):
    monkeypatch.setattr(
        admet_backend, "predict_admet_batch",
        lambda smiles_list: [{"BBB_Martins": 0.90, "hERG": 0.85}],
    )
    candidates = [_candidate("PASSES_BBB_FAILS_HERG", ASPIRIN_SMILES)]
    passed, rejections = apply_admet_filter(
        candidates, {"bbb": (0.70, None), "herg": (None, 0.30)},
    )

    assert passed == []
    assert "herg probability=0.85" in rejections[0][1]


def test_multiple_endpoints_and_combine_passes_only_when_both_pass(monkeypatch):
    monkeypatch.setattr(
        admet_backend, "predict_admet_batch",
        lambda smiles_list: [{"BBB_Martins": 0.90, "hERG": 0.10}],
    )
    candidates = [_candidate("PASSES_BOTH", ASPIRIN_SMILES)]
    passed, rejections = apply_admet_filter(
        candidates, {"bbb": (0.70, None), "herg": (None, 0.30)},
    )

    assert passed == [0]
    assert rejections == []


# ---------- shared correctness-risk coverage (unparseable, alignment, sdf) ----------


def test_unparseable_candidate_passes_through_and_is_excluded_from_batch(monkeypatch):
    """
    Real correctness risk: an unparseable candidate must (a) pass
    through unfiltered -- same precedent as apply_property_filter --
    and (b) never occupy a slot in the one batched admet-ai call.
    """
    captured = {}

    def fake_predict(smiles_list):
        captured["smiles_list"] = list(smiles_list)
        return [{"BBB_Martins": 0.99}]  # exactly one parseable candidate

    monkeypatch.setattr(admet_backend, "predict_admet_batch", fake_predict)

    candidates = [
        _candidate("GARBAGE", "not_a_real_smiles_zzz!!!"),
        _candidate("ASPIRIN", ASPIRIN_SMILES),
    ]
    passed, rejections = apply_admet_filter(candidates, {"bbb": (0.70, None)})

    assert passed == [0, 1]
    assert rejections == []
    assert len(captured["smiles_list"]) == 1


def test_index_alignment_preserved_across_mixed_pass_reject(monkeypatch):
    monkeypatch.setattr(
        admet_backend, "predict_admet_batch",
        lambda smiles_list: [
            {"BBB_Martins": 0.9}, {"BBB_Martins": 0.1}, {"BBB_Martins": 0.9},
        ],
    )
    candidates = [
        _candidate("PASS_1", ASPIRIN_SMILES),
        _candidate("REJECT", ASPIRIN_SMILES),
        _candidate("PASS_2", ASPIRIN_SMILES),
    ]
    passed, rejections = apply_admet_filter(candidates, {"bbb": (0.70, None)})

    assert passed == [0, 2]
    assert [i for i, _ in rejections] == [1]


def test_sdf_block_candidate_is_also_supported(monkeypatch):
    """ADMET filtering works on sdf_block candidates too, not just SMILES."""
    from rdkit import Chem

    monkeypatch.setattr(
        admet_backend, "predict_admet_batch",
        lambda smiles_list: [{"BBB_Martins": 0.9}],
    )

    mol = Chem.MolFromSmiles(ASPIRIN_SMILES)
    molblock = Chem.MolToMolBlock(mol)
    candidate = LigandCandidate(
        identifier="ASPIRIN_SDF", id_source="user_supplied",
        original_format="sdf", sdf_block=molblock,
    )
    passed, rejections = apply_admet_filter([candidate], {"bbb": (0.70, None)})

    assert passed == [0]
    assert rejections == []


# ---------- boundary audit: comparisons are INCLUSIVE, no float surprises ----------
#
# Mirrors apply_property_filter's own inclusive convention exactly
# (`if value < lo: reject` / `if value > hi: reject` -- value == lo or
# value == hi always passes). 0.70 chosen deliberately: it is exactly
# representable enough in IEEE-754 double precision that a naive
# implementation bug (e.g. `<=`/`>=` swapped, or an off-by-epsilon
# comparison) would be caught by an exact equality check here.


def test_boundary_prediction_equals_probability_min_passes(monkeypatch):
    monkeypatch.setattr(
        admet_backend, "predict_admet_batch",
        lambda smiles_list: [{"BBB_Martins": 0.70}],
    )
    candidates = [_candidate("EXACT_MIN", ASPIRIN_SMILES)]
    passed, rejections = apply_admet_filter(candidates, {"bbb": (0.70, None)})

    assert passed == [0]
    assert rejections == []


def test_boundary_prediction_equals_probability_max_passes(monkeypatch):
    monkeypatch.setattr(
        admet_backend, "predict_admet_batch",
        lambda smiles_list: [{"hERG": 0.70}],
    )
    candidates = [_candidate("EXACT_MAX", ASPIRIN_SMILES)]
    passed, rejections = apply_admet_filter(candidates, {"herg": (None, 0.70)})

    assert passed == [0]
    assert rejections == []


def test_boundary_prediction_equals_both_min_and_max_passes(monkeypatch):
    """prediction == min == max == 0.70 -- the single-point-range edge case."""
    monkeypatch.setattr(
        admet_backend, "predict_admet_batch",
        lambda smiles_list: [{"BBB_Martins": 0.70}],
    )
    candidates = [_candidate("EXACT_POINT", ASPIRIN_SMILES)]
    passed, rejections = apply_admet_filter(candidates, {"bbb": (0.70, 0.70)})

    assert passed == [0]
    assert rejections == []


def test_boundary_prediction_one_ulp_below_min_rejected(monkeypatch):
    """Confirms the inclusive boundary is real, not a tolerant/fuzzy comparison."""
    just_below = 0.70 - 1e-9
    monkeypatch.setattr(
        admet_backend, "predict_admet_batch",
        lambda smiles_list: [{"BBB_Martins": just_below}],
    )
    candidates = [_candidate("JUST_BELOW", ASPIRIN_SMILES)]
    passed, rejections = apply_admet_filter(candidates, {"bbb": (0.70, None)})

    assert passed == []
    assert len(rejections) == 1


# ---------- missing prediction column (upstream rename) ----------


def test_missing_prediction_column_raises_clear_admet_prediction_error(monkeypatch):
    """
    A future admet-ai release could rename a column (e.g. HIA_Hou -> HIA).
    Must fail with a clear, actionable Dock2MD error naming the endpoint
    and the expected column -- never a raw KeyError from inside the
    per-candidate loop.
    """
    monkeypatch.setattr(
        admet_backend, "predict_admet_batch",
        lambda smiles_list: [{"BBB_Martins": 0.90}],  # no "HIA_Hou" key at all
    )
    candidates = [_candidate("A", ASPIRIN_SMILES)]

    with pytest.raises(ADMETPredictionError, match="does not expose endpoint 'hia'"):
        apply_admet_filter(candidates, {"hia": (0.70, None)})


def test_missing_prediction_column_error_names_expected_column(monkeypatch):
    monkeypatch.setattr(
        admet_backend, "predict_admet_batch",
        lambda smiles_list: [{"BBB_Martins": 0.90}],
    )
    candidates = [_candidate("A", ASPIRIN_SMILES)]

    with pytest.raises(ADMETPredictionError, match=r"expected column 'HIA_Hou'"):
        apply_admet_filter(candidates, {"hia": (0.70, None)})


def test_missing_prediction_column_error_includes_actionable_fix_suggestion(monkeypatch):
    """
    DD-056F audit finding: this error previously had no fix_suggestion,
    unlike DependencyMissingError's own established pattern -- a user
    who actually hits this (a real admet-ai version incompatibility)
    would see a bare description with no next step. Now points at the
    concrete diagnostic command and the expected version range.
    """
    monkeypatch.setattr(
        admet_backend, "predict_admet_batch",
        lambda smiles_list: [{"BBB_Martins": 0.90}],
    )
    candidates = [_candidate("A", ASPIRIN_SMILES)]

    with pytest.raises(ADMETPredictionError) as exc_info:
        apply_admet_filter(candidates, {"hia": (0.70, None)})

    message = str(exc_info.value)
    assert "pip show admet-ai" in message
    assert ">=2.0.1,<2.1" in message


def test_missing_prediction_column_checked_even_when_other_endpoints_present(monkeypatch):
    """The configured-but-absent endpoint is caught even if other configured columns ARE present."""
    monkeypatch.setattr(
        admet_backend, "predict_admet_batch",
        lambda smiles_list: [{"BBB_Martins": 0.90}],  # bbb present, herg absent
    )
    candidates = [_candidate("A", ASPIRIN_SMILES)]

    with pytest.raises(ADMETPredictionError, match="does not expose endpoint 'herg'"):
        apply_admet_filter(candidates, {"bbb": (0.70, None), "herg": (None, 0.30)})


# ---------- deterministic multi-endpoint evaluation order ----------


def test_evaluation_order_is_dict_insertion_order_not_alphabetical(monkeypatch):
    """
    apply_admet_filter itself just iterates `endpoint_thresholds` in
    whatever order the caller built it -- this test proves THAT
    iteration is faithfully insertion-order (a real Python language
    guarantee, not incidental), by building the dict in a deliberately
    non-alphabetical order (herg before bbb) and confirming herg's
    violation is reported, not bbb's alphabetically-first name.
    Workflow-YAML-level determinism (bbb always evaluated before herg
    regardless of YAML key order) is verified separately in
    test_workflow_config.py / the pipeline tests, where
    `_ADMET_ENDPOINT_NAMES`'s fixed tuple order -- not this function --
    is what actually fixes the order.
    """
    monkeypatch.setattr(
        admet_backend, "predict_admet_batch",
        lambda smiles_list: [{"BBB_Martins": 0.10, "hERG": 0.85}],  # both violate
    )
    candidates = [_candidate("FAILS_BOTH", ASPIRIN_SMILES)]

    # herg inserted FIRST -- if apply_admet_filter were somehow
    # alphabetizing or otherwise reordering, this would still report
    # "bbb" first; it must report "herg" first, proving it iterates
    # in the exact order the caller provided.
    ordered_thresholds = {"herg": (None, 0.30), "bbb": (0.70, None)}
    passed, rejections = apply_admet_filter(candidates, ordered_thresholds)

    assert passed == []
    assert "herg probability=0.85" in rejections[0][1]


# ---------- DD-056D: pharmacokinetic/drug-drug-interaction endpoints ----------


def test_pgp_inhibition_above_maximum_rejected(monkeypatch):
    monkeypatch.setattr(
        admet_backend, "predict_admet_batch",
        lambda smiles_list: [{"Pgp_Broccatelli": 0.80}],
    )
    candidates = [_candidate("HIGH_PGP_INHIBITION", ASPIRIN_SMILES)]
    passed, rejections = apply_admet_filter(candidates, {"pgp_inhibition": (None, 0.30)})

    assert passed == []
    index, message = rejections[0]
    assert index == 0
    assert "pgp_inhibition probability=0.8" in message
    assert "exceeds the configured maximum (0.3)" in message


def test_pgp_inhibition_at_or_below_maximum_passes(monkeypatch):
    monkeypatch.setattr(
        admet_backend, "predict_admet_batch",
        lambda smiles_list: [{"Pgp_Broccatelli": 0.30}],
    )
    candidates = [_candidate("PASS", ASPIRIN_SMILES)]
    passed, rejections = apply_admet_filter(candidates, {"pgp_inhibition": (None, 0.30)})

    assert passed == [0]
    assert rejections == []


@pytest.mark.parametrize("cyp_key,column", [
    ("cyp1a2", "CYP1A2_Veith"),
    ("cyp2c19", "CYP2C19_Veith"),
    ("cyp2c9", "CYP2C9_Veith"),
    ("cyp2d6", "CYP2D6_Veith"),
    ("cyp3a4", "CYP3A4_Veith"),
])
def test_each_cyp_isoform_above_maximum_rejected(monkeypatch, cyp_key, column):
    """
    Proves each of the five isoforms maps to its OWN correct column and
    filters correctly -- one parametrized test, since the filtering
    logic itself is fully generic (DD-056C) and does not vary per
    isoform; what genuinely differs is the column mapping, which this
    test exercises for all five.
    """
    monkeypatch.setattr(
        admet_backend, "predict_admet_batch",
        lambda smiles_list: [{column: 0.75}],
    )
    candidates = [_candidate("HIGH_INHIBITION", ASPIRIN_SMILES)]
    passed, rejections = apply_admet_filter(candidates, {cyp_key: (None, 0.30)})

    assert passed == []
    index, message = rejections[0]
    assert f"{cyp_key} probability=0.75" in message
    assert "exceeds the configured maximum (0.3)" in message


@pytest.mark.parametrize("cyp_key,column", [
    ("cyp1a2", "CYP1A2_Veith"),
    ("cyp2c19", "CYP2C19_Veith"),
    ("cyp2c9", "CYP2C9_Veith"),
    ("cyp2d6", "CYP2D6_Veith"),
    ("cyp3a4", "CYP3A4_Veith"),
])
def test_each_cyp_isoform_at_or_below_maximum_passes(monkeypatch, cyp_key, column):
    monkeypatch.setattr(
        admet_backend, "predict_admet_batch",
        lambda smiles_list: [{column: 0.30}],
    )
    candidates = [_candidate("PASS", ASPIRIN_SMILES)]
    passed, rejections = apply_admet_filter(candidates, {cyp_key: (None, 0.30)})

    assert passed == [0]
    assert rejections == []


def test_missing_prediction_column_covers_newly_exposed_pk_endpoints(monkeypatch):
    """
    The DD-056C missing-column guard is fully generic (iterates
    `endpoint_thresholds`, not a hardcoded list) -- this proves it
    still fires correctly for a DD-056D endpoint, not just bbb/hia/herg.
    """
    monkeypatch.setattr(
        admet_backend, "predict_admet_batch",
        lambda smiles_list: [{"BBB_Martins": 0.90}],  # no CYP3A4_Veith key at all
    )
    candidates = [_candidate("A", ASPIRIN_SMILES)]

    with pytest.raises(ADMETPredictionError, match="does not expose endpoint 'cyp3a4'"):
        apply_admet_filter(candidates, {"cyp3a4": (None, 0.30)})


def test_missing_prediction_column_covers_pgp_inhibition_separately(monkeypatch):
    """
    Same guard, exercised for pgp_inhibition specifically -- Pgp_Broccatelli
    comes from an entirely different TDC dataset/family than the CYP_Veith
    tasks, so this gives coverage across both dataset families, not just
    the Veith one cyp3a4 already covers.
    """
    monkeypatch.setattr(
        admet_backend, "predict_admet_batch",
        lambda smiles_list: [{"BBB_Martins": 0.90}],  # no Pgp_Broccatelli key at all
    )
    candidates = [_candidate("A", ASPIRIN_SMILES)]

    with pytest.raises(ADMETPredictionError, match="does not expose endpoint 'pgp_inhibition'"):
        apply_admet_filter(candidates, {"pgp_inhibition": (None, 0.30)})


def test_all_nine_endpoints_and_combine(monkeypatch):
    """All nine DD-056B/C/D endpoints configured together, AND-combine, reject on first violated."""
    monkeypatch.setattr(
        admet_backend, "predict_admet_batch",
        lambda smiles_list: [{
            "BBB_Martins": 0.90, "HIA_Hou": 0.90, "hERG": 0.10,
            "Pgp_Broccatelli": 0.10, "CYP1A2_Veith": 0.10, "CYP2C19_Veith": 0.10,
            "CYP2C9_Veith": 0.10, "CYP2D6_Veith": 0.10, "CYP3A4_Veith": 0.85,
        }],
    )
    candidates = [_candidate("FAILS_CYP3A4_ONLY", ASPIRIN_SMILES)]
    thresholds = {
        "bbb": (0.70, None), "hia": (0.70, None), "herg": (None, 0.30),
        "pgp_inhibition": (None, 0.30), "cyp1a2": (None, 0.30), "cyp2c19": (None, 0.30),
        "cyp2c9": (None, 0.30), "cyp2d6": (None, 0.30), "cyp3a4": (None, 0.30),
    }
    passed, rejections = apply_admet_filter(candidates, thresholds)

    assert passed == []
    assert "cyp3a4 probability=0.85" in rejections[0][1]


# ---------- DD-056E: toxicity endpoints (final two of the ADMET v1 set) ----------


def test_ames_above_maximum_rejected(monkeypatch):
    monkeypatch.setattr(
        admet_backend, "predict_admet_batch",
        lambda smiles_list: [{"AMES": 0.80}],
    )
    candidates = [_candidate("LIKELY_MUTAGENIC", ASPIRIN_SMILES)]
    passed, rejections = apply_admet_filter(candidates, {"ames": (None, 0.30)})

    assert passed == []
    index, message = rejections[0]
    assert index == 0
    assert "ames probability=0.8" in message
    assert "exceeds the configured maximum (0.3)" in message


def test_ames_at_or_below_maximum_passes(monkeypatch):
    monkeypatch.setattr(
        admet_backend, "predict_admet_batch",
        lambda smiles_list: [{"AMES": 0.30}],
    )
    candidates = [_candidate("PASS", ASPIRIN_SMILES)]
    passed, rejections = apply_admet_filter(candidates, {"ames": (None, 0.30)})

    assert passed == [0]
    assert rejections == []


def test_dili_above_maximum_rejected(monkeypatch):
    monkeypatch.setattr(
        admet_backend, "predict_admet_batch",
        lambda smiles_list: [{"DILI": 0.75}],
    )
    candidates = [_candidate("LIKELY_DILI", ASPIRIN_SMILES)]
    passed, rejections = apply_admet_filter(candidates, {"dili": (None, 0.30)})

    assert passed == []
    index, message = rejections[0]
    assert index == 0
    assert "dili probability=0.75" in message
    assert "exceeds the configured maximum (0.3)" in message


def test_dili_at_or_below_maximum_passes(monkeypatch):
    monkeypatch.setattr(
        admet_backend, "predict_admet_batch",
        lambda smiles_list: [{"DILI": 0.30}],
    )
    candidates = [_candidate("PASS", ASPIRIN_SMILES)]
    passed, rejections = apply_admet_filter(candidates, {"dili": (None, 0.30)})

    assert passed == [0]
    assert rejections == []


def test_missing_prediction_column_covers_ames(monkeypatch):
    monkeypatch.setattr(
        admet_backend, "predict_admet_batch",
        lambda smiles_list: [{"BBB_Martins": 0.90}],  # no AMES key at all
    )
    candidates = [_candidate("A", ASPIRIN_SMILES)]

    with pytest.raises(ADMETPredictionError, match="does not expose endpoint 'ames'"):
        apply_admet_filter(candidates, {"ames": (None, 0.30)})


def test_missing_prediction_column_covers_dili(monkeypatch):
    monkeypatch.setattr(
        admet_backend, "predict_admet_batch",
        lambda smiles_list: [{"BBB_Martins": 0.90}],  # no DILI key at all
    )
    candidates = [_candidate("A", ASPIRIN_SMILES)]

    with pytest.raises(ADMETPredictionError, match="does not expose endpoint 'dili'"):
        apply_admet_filter(candidates, {"dili": (None, 0.30)})


def test_all_eleven_endpoints_and_combine(monkeypatch):
    """The complete ADMET v1 endpoint set, AND-combine, reject on first violated (fixed declaration order)."""
    monkeypatch.setattr(
        admet_backend, "predict_admet_batch",
        lambda smiles_list: [{
            "BBB_Martins": 0.90, "HIA_Hou": 0.90, "hERG": 0.10,
            "Pgp_Broccatelli": 0.10, "CYP1A2_Veith": 0.10, "CYP2C19_Veith": 0.10,
            "CYP2C9_Veith": 0.10, "CYP2D6_Veith": 0.10, "CYP3A4_Veith": 0.10,
            "AMES": 0.10, "DILI": 0.85,
        }],
    )
    candidates = [_candidate("FAILS_DILI_ONLY", ASPIRIN_SMILES)]
    thresholds = {
        "bbb": (0.70, None), "hia": (0.70, None), "herg": (None, 0.30),
        "pgp_inhibition": (None, 0.30), "cyp1a2": (None, 0.30), "cyp2c19": (None, 0.30),
        "cyp2c9": (None, 0.30), "cyp2d6": (None, 0.30), "cyp3a4": (None, 0.30),
        "ames": (None, 0.30), "dili": (None, 0.30),
    }
    passed, rejections = apply_admet_filter(candidates, thresholds)

    assert passed == []
    assert "dili probability=0.85" in rejections[0][1]
