"""
test_structural_alert_filter.py

Unit tests for `apply_structural_alert_filter` (DD-163) -- the
whole-library, embedding-free RDKit FilterCatalog pass (PAINS/BRENK/
NIH/ZINC). Uses real RDKit catalogs throughout, no mocking.
"""

from __future__ import annotations

from dock2md.ligand_preparer import LigandCandidate, apply_structural_alert_filter

ASPIRIN_SMILES = "CC(=O)OC1=CC=CC=C1C(=O)O"
# Rhodanine -- a textbook, empirically-confirmed PAINS hit
# (rhod_sat_A(33)) used throughout the PAINS literature as a canonical
# example of a pan-assay interference scaffold.
RHODANINE_SMILES = "O=C1CSC(=S)N1"


def _candidate(identifier: str, smiles: str) -> LigandCandidate:
    return LigandCandidate(
        identifier=identifier, id_source="user_supplied",
        original_format="smiles", smiles=smiles,
    )


def test_empty_catalogs_all_pass():
    candidates = [_candidate("A", ASPIRIN_SMILES), _candidate("B", RHODANINE_SMILES)]
    passed, rejections = apply_structural_alert_filter(candidates, ())
    assert passed == [0, 1]
    assert rejections == []


def test_pains_rejects_known_pains_hit():
    candidates = [_candidate("RHODANINE", RHODANINE_SMILES)]
    passed, rejections = apply_structural_alert_filter(candidates, ("pains",))
    assert passed == []
    assert "matches pains structural alert" in rejections[0][1]


def test_pains_passes_clean_compound():
    """Aspirin has no known PAINS hit -- confirmed empirically."""

    candidates = [_candidate("ASPIRIN", ASPIRIN_SMILES)]
    passed, rejections = apply_structural_alert_filter(candidates, ("pains",))
    assert passed == [0]
    assert rejections == []


def test_brenk_rejects_aspirin_phenol_ester():
    """
    Empirically confirmed: aspirin's phenol-ester group is a real BRENK
    alert ("phenol_ester") -- distinct from PAINS, which does not flag
    aspirin at all. Confirms catalogs are independent, not merged.
    """

    candidates = [_candidate("ASPIRIN", ASPIRIN_SMILES)]
    passed, rejections = apply_structural_alert_filter(candidates, ("brenk",))
    assert passed == []
    assert "matches brenk structural alert" in rejections[0][1]
    assert "phenol_ester" in rejections[0][1]


def test_or_combination_rejects_on_first_matching_catalog():
    """
    Catalogs OR-combine (any enabled catalog matching is a rejection),
    unlike physicochemical descriptors, which AND-combine.
    """

    candidates = [_candidate("ASPIRIN", ASPIRIN_SMILES)]
    passed, rejections = apply_structural_alert_filter(candidates, ("pains", "brenk"))
    assert passed == []
    assert "matches brenk structural alert" in rejections[0][1]


def test_index_alignment_preserved_across_mixed_pass_reject():
    candidates = [
        _candidate("CLEAN", ASPIRIN_SMILES),
        _candidate("PAINS_HIT", RHODANINE_SMILES),
        _candidate("CLEAN_2", "C"),
    ]
    passed, rejections = apply_structural_alert_filter(candidates, ("pains",))
    assert passed == [0, 2]
    assert [i for i, _ in rejections] == [1]


def test_unparseable_candidate_passes_through_unfiltered():
    candidates = [_candidate("GARBAGE", "not_a_real_smiles_zzz!!!")]
    passed, rejections = apply_structural_alert_filter(candidates, ("pains", "brenk", "nih", "zinc"))
    assert passed == [0]
    assert rejections == []


def test_all_four_catalogs_are_independently_loadable():
    """
    Every STRUCTURAL_ALERT_CATALOG_NAMES entry must actually build a
    real RDKit FilterCatalog without error -- this would fail loudly
    if ZINC/NIH were ever unavailable in an installed RDKit version.
    """

    from dock2md.ligand_preparer import STRUCTURAL_ALERT_CATALOG_NAMES

    candidates = [_candidate("ASPIRIN", ASPIRIN_SMILES)]
    for name in STRUCTURAL_ALERT_CATALOG_NAMES:
        passed, _ = apply_structural_alert_filter(candidates, (name,))
        assert passed in ([0], [])  # must not raise
