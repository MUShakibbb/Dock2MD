"""Toy-molecule checks for the Validation G oracle re-score variants (DD-446).

They pin what each variant is meant to answer, so a later edit cannot change a variant's
meaning once its definition has been frozen.
"""
from __future__ import annotations

import pytest
from rdkit import Chem

from validation.rescore_val_g_oracle_variants import (
    V2B_TARGET_CORRECTIONS,
    evaluate_v1,
    mcnemar_exact,
    net_charge,
)
from validation.stage3_execution_harness import evaluate_tier2_fidelity


def _mol(smiles: str) -> Chem.Mol:
    return Chem.AddHs(Chem.MolFromSmiles(smiles))


def test_executed_oracle_rejects_ionised_acid_against_neutral_reference():
    ok, _, metrics = evaluate_tier2_fidelity(_mol("CC(=O)[O-]"), _mol("CC(=O)O"))
    assert not ok and not metrics["charges_match"]


def test_default_oracle_call_is_unchanged_by_the_new_keyword():
    ok, _, _ = evaluate_tier2_fidelity(_mol("CC(=O)O"), _mol("CC(=O)O"))
    assert ok


def test_v1_accepts_ionised_acid_and_amine_against_neutral_reference():
    assert evaluate_v1(_mol("CC(=O)[O-]"), _mol("CC(=O)O"))[0]
    assert evaluate_v1(_mol("CC[NH3+]"), _mol("CCN"))[0]


def test_v1_still_rejects_a_wrong_bond_order():
    assert not evaluate_v1(_mol("CC(=O)O"), _mol("CC(O)O"))[0]
    assert not evaluate_v1(_mol("CC=O"), _mol("CCO"))[0]


def test_v1_still_rejects_a_changed_heavy_atom_set():
    assert not evaluate_v1(_mol("CC(=O)O"), _mol("CC(=O)N"))[0]


def test_net_charge_is_the_sum_of_atom_formal_charges():
    assert net_charge(_mol("CC(=O)[O-]")) == -1
    assert net_charge(_mol("C[N+](=O)[O-]")) == 0
    assert net_charge(_mol("C[N+](C)(C)CC(=O)O")) == 1


def test_v2b_corrects_only_the_four_named_systems():
    assert set(V2B_TARGET_CORRECTIONS) == {"9JVI_A1EDG", "9JR6_A1L38", "9JW4_A1EDH", "8K5J_AVJ"}
    assert set(V2B_TARGET_CORRECTIONS.values()) == {0}


def test_mcnemar_exact_matches_the_recorded_template_comparator_contrast():
    # EV-BENCH-231, Arm 2 vs Arm 4: discordant 4 : 5, p = 1.00.
    a = [True] * 4 + [False] * 5 + [True] * 88 + [False] * 11
    b = [False] * 4 + [True] * 5 + [True] * 88 + [False] * 11
    r = mcnemar_exact(a, b)
    assert (r["a_only"], r["b_only"], r["both"], r["neither"]) == (4, 5, 88, 11)
    assert r["exact_p_two_sided"] == pytest.approx(1.0)
