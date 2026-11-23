"""
test_property_filter.py

Unit tests for `apply_property_filter` (DD-055/DD-055A) -- the
whole-library, embedding-free descriptor-filtering pass. Uses real
RDKit descriptor values throughout (no mocking of RDKit itself), only
synthetic `LigandCandidate` objects.
"""

from __future__ import annotations

from dock2md.ligand_preparer import LigandCandidate, apply_property_filter

# Real, empirically-confirmed RDKit values for aspirin
# (CC(=O)OC1=CC=CC=C1C(=O)O), on the implicit-hydrogen Mol
# `apply_property_filter` uses: MW=180.159, LogP=1.3101, TPSA=63.6,
# rotatable_bonds=2, hbd=1, hba=3, heavy_atom_count=13, formal_charge=0.
ASPIRIN_SMILES = "CC(=O)OC1=CC=CC=C1C(=O)O"


def _candidate(identifier: str, smiles: str) -> LigandCandidate:
    return LigandCandidate(
        identifier=identifier, id_source="user_supplied",
        original_format="smiles", smiles=smiles,
    )


def test_empty_thresholds_all_pass():
    candidates = [_candidate("A", ASPIRIN_SMILES), _candidate("B", "C")]
    passed, rejections = apply_property_filter(candidates, {})
    assert passed == [0, 1]
    assert rejections == []


def test_molecular_weight_max_rejects_correctly():
    candidates = [_candidate("ASPIRIN", ASPIRIN_SMILES)]
    passed, rejections = apply_property_filter(
        candidates, {"molecular_weight": (None, 100.0)},
    )
    assert passed == []
    assert len(rejections) == 1
    index, message = rejections[0]
    assert index == 0
    assert "molecular_weight=180.2" in message
    assert "exceeds the configured maximum (100)" in message


def test_molecular_weight_max_passes_when_under_threshold():
    candidates = [_candidate("ASPIRIN", ASPIRIN_SMILES)]
    passed, rejections = apply_property_filter(
        candidates, {"molecular_weight": (None, 500.0)},
    )
    assert passed == [0]
    assert rejections == []


def test_heavy_atom_count_min_rejects_small_fragment():
    candidates = [_candidate("METHANE", "C")]  # heavy_atom_count = 1
    passed, rejections = apply_property_filter(
        candidates, {"heavy_atom_count": (5.0, None)},
    )
    assert passed == []
    index, message = rejections[0]
    assert "heavy_atom_count=1" in message
    assert "below the configured minimum (5)" in message


def test_min_and_max_both_checked_within_range_passes():
    candidates = [_candidate("ASPIRIN", ASPIRIN_SMILES)]  # heavy_atom_count = 13
    passed, rejections = apply_property_filter(
        candidates, {"heavy_atom_count": (5.0, 50.0)},
    )
    assert passed == [0]
    assert rejections == []


def test_formal_charge_real_value():
    candidates = [_candidate("ASPIRIN", ASPIRIN_SMILES)]  # formal_charge = 0
    passed, rejections = apply_property_filter(
        candidates, {"formal_charge": (-1.0, 1.0)},
    )
    assert passed == [0]


def test_logp_and_tpsa_real_values():
    candidates = [_candidate("ASPIRIN", ASPIRIN_SMILES)]  # LogP=1.3101, TPSA=63.6
    passed, rejections = apply_property_filter(
        candidates, {"logp": (None, 5.0), "tpsa": (None, 140.0)},
    )
    assert passed == [0]


def test_rotatable_bonds_and_hbd_hba_real_values():
    # aspirin: rotatable_bonds=2, hbd=1, hba=3 (implicit-H convention -- see
    # _parse_candidate_mol's docstring for why explicit-H values differ)
    candidates = [_candidate("ASPIRIN", ASPIRIN_SMILES)]
    passed, _ = apply_property_filter(
        candidates, {"rotatable_bonds": (None, 10.0), "hbd": (None, 5.0), "hba": (None, 10.0)},
    )
    assert passed == [0]

    passed, rejections = apply_property_filter(
        candidates, {"rotatable_bonds": (None, 1.0)},
    )
    assert passed == []
    assert "rotatable_bonds=2" in rejections[0][1]


def test_and_combination_rejects_on_first_violated_descriptor():
    """
    All enabled descriptors AND-combine: aspirin passes molecular_weight
    but fails a strict logp cap -- must be rejected overall.
    """
    candidates = [_candidate("ASPIRIN", ASPIRIN_SMILES)]
    passed, rejections = apply_property_filter(
        candidates, {"molecular_weight": (None, 500.0), "logp": (None, 0.5)},
    )
    assert passed == []
    assert "logp=1.31" in rejections[0][1]


def test_and_combination_passes_only_when_every_descriptor_passes():
    candidates = [_candidate("ASPIRIN", ASPIRIN_SMILES)]
    passed, rejections = apply_property_filter(
        candidates, {"molecular_weight": (None, 500.0), "logp": (None, 5.0), "hba": (None, 10.0)},
    )
    assert passed == [0]
    assert rejections == []


def test_unparseable_candidate_passes_through_unfiltered():
    """
    A candidate that can't even be parsed is NOT a property-filter
    rejection -- LigandPreparer.prepare() reports that failure properly
    later (identical precedent to validate_duplicate_integrity).
    """
    candidates = [_candidate("GARBAGE", "not_a_real_smiles_zzz!!!")]
    passed, rejections = apply_property_filter(
        candidates, {"molecular_weight": (None, 1.0)},  # would reject any real molecule
    )
    assert passed == [0]
    assert rejections == []


def test_index_alignment_preserved_across_mixed_pass_reject():
    candidates = [
        _candidate("PASS_1", ASPIRIN_SMILES),
        _candidate("REJECT", "C"),  # heavy_atom_count too small
        _candidate("PASS_2", ASPIRIN_SMILES),
    ]
    passed, rejections = apply_property_filter(
        candidates, {"heavy_atom_count": (5.0, None)},
    )
    assert passed == [0, 2]
    assert [i for i, _ in rejections] == [1]


def test_sdf_block_candidate_is_also_supported():
    """Descriptor filtering works on sdf_block candidates too, not just SMILES."""
    from rdkit import Chem

    mol = Chem.MolFromSmiles(ASPIRIN_SMILES)
    molblock = Chem.MolToMolBlock(mol)
    candidate = LigandCandidate(
        identifier="ASPIRIN_SDF", id_source="user_supplied",
        original_format="sdf", sdf_block=molblock,
    )
    passed, rejections = apply_property_filter(
        [candidate], {"molecular_weight": (None, 500.0)},
    )
    assert passed == [0]
    assert rejections == []


# ==========================================================
# DD-163: new descriptors (fraction_csp3, ring_count,
# aromatic_ring_count, stereocenter_count, qed)
# ==========================================================
# Real, empirically-confirmed RDKit values for aspirin on the same
# implicit-hydrogen Mol: fraction_csp3=0.1111, ring_count=1,
# aromatic_ring_count=1, stereocenter_count=0, qed=0.5501.


def test_fraction_csp3_real_value():
    candidates = [_candidate("ASPIRIN", ASPIRIN_SMILES)]
    passed, _ = apply_property_filter(candidates, {"fraction_csp3": (None, 0.2)})
    assert passed == [0]
    passed, rejections = apply_property_filter(candidates, {"fraction_csp3": (0.5, None)})
    assert passed == []
    assert "fraction_csp3=0.1111" in rejections[0][1]


def test_ring_count_and_aromatic_ring_count_real_values():
    candidates = [_candidate("ASPIRIN", ASPIRIN_SMILES)]
    passed, _ = apply_property_filter(
        candidates, {"ring_count": (None, 5.0), "aromatic_ring_count": (None, 5.0)},
    )
    assert passed == [0]
    passed, rejections = apply_property_filter(candidates, {"ring_count": (2.0, None)})
    assert passed == []
    assert "ring_count=1" in rejections[0][1]


def test_stereocenter_count_real_values():
    achiral = [_candidate("ASPIRIN", ASPIRIN_SMILES)]
    passed, _ = apply_property_filter(achiral, {"stereocenter_count": (None, 0.0)})
    assert passed == [0]

    chiral = [_candidate("CHIRAL", "FC(Cl)(Br)C")]
    passed, rejections = apply_property_filter(chiral, {"stereocenter_count": (None, 0.0)})
    assert passed == []
    assert "stereocenter_count=1" in rejections[0][1]


def test_qed_real_value():
    candidates = [_candidate("ASPIRIN", ASPIRIN_SMILES)]  # QED=0.5501
    passed, _ = apply_property_filter(candidates, {"qed": (0.5, None)})
    assert passed == [0]
    passed, rejections = apply_property_filter(candidates, {"qed": (0.9, None)})
    assert passed == []
    assert "qed=0.55" in rejections[0][1]
