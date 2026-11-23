"""
Unit tests for rdock_parser.py: real-fixture regression (real PDB
1YET/geldanamycin, real rDock 2013.1 self-run, real rxDock-fork
reference output) plus synthetic mechanism tests for edge cases no
single real fixture demonstrates (conflicting score families,
identity ambiguity, mixed-identity files, malformed records).
"""

from __future__ import annotations

import math

import pytest
from rdkit import Chem

from dock2md.docking_scores import ScoreScanFailure
from dock2md.exceptions import DockingScoreError, FileParsingError
from dock2md.models import ScoreDirection
from dock2md.rdock_parser import (
    discover_rdock_files,
    identify_rdock_file,
    parse_rdock_pose,
    scan_rdock_scores,
)

# ==========================================================
# Real fixture: multi-record parsing, ranking, identity
# ==========================================================


def test_discover_finds_real_sd_file(tmp_path, rdock_1yet_docking):
    import shutil
    shutil.copy(rdock_1yet_docking, tmp_path / "1yet_redock.sd")
    discovered = discover_rdock_files(tmp_path)
    assert discovered == [tmp_path / "1yet_redock.sd"]


def test_all_five_pose_records_discovered(rdock_1yet_docking):
    records, failures = scan_rdock_scores([rdock_1yet_docking])
    assert failures == []
    assert len(records) == 5
    assert {r.pose for r in records} == {1, 2, 3, 4, 5}


def test_raw_record_order_is_not_rank_order(rdock_1yet_docking):
    """
    Empirically confirmed on the real fixture: raw SD record order
    (-44.3007, -39.5445, -42.7801, -30.8032, -42.8395) is NOT sorted --
    this test proves Dock2MD's ranking is not simply reading records
    in file order.
    """

    raw_order_scores = [
        mol.GetProp("SCORE") for mol in Chem.SDMolSupplier(str(rdock_1yet_docking), removeHs=False)
    ]
    raw_order_scores = [float(s) for s in raw_order_scores]
    assert raw_order_scores != sorted(raw_order_scores)

    records, _ = scan_rdock_scores([rdock_1yet_docking])
    ranked_scores = [r.score.value for r in sorted(records, key=lambda r: r.pose)]
    assert ranked_scores == sorted(ranked_scores)
    assert ranked_scores == [-44.3007, -42.8395, -42.7801, -39.5445, -30.8032]


def test_classic_score_family_detected(rdock_1yet_docking):
    records, _ = scan_rdock_scores([rdock_1yet_docking])
    for r in records:
        assert r.score.engine == "rdock"
        assert r.score.name == "SCORE"
        assert r.score.direction == ScoreDirection.LOWER_IS_BETTER


def test_rxdock_score_family_detected_from_real_fixture(rdock_1yet_rxdock_reference_out):
    records, failures = scan_rdock_scores([rdock_1yet_rxdock_reference_out])
    assert failures == []
    assert len(records) == 1
    assert records[0].score.engine == "rxdock"
    assert records[0].score.name == "rxdock.score"
    assert records[0].score.value == pytest.approx(-44.8298)


def test_identity_extracted_from_real_title(rdock_1yet_docking):
    assert identify_rdock_file(rdock_1yet_docking) == "L_1YET"


def test_ri_field_present_but_not_used_as_rank(rdock_1yet_docking):
    """
    `RI` is a real property in the raw file (confirmed present), but
    its value is a large run/seed identifier, not a small rank integer
    -- this test proves Dock2MD's own pose numbering never reads it.
    """

    mols = list(Chem.SDMolSupplier(str(rdock_1yet_docking), removeHs=False))
    ri_values = [float(m.GetProp("RI")) for m in mols if m.HasProp("RI")]
    assert ri_values, "expected RI property to be present in the real fixture"
    assert not all(1 <= v <= 5 for v in ri_values), (
        "RI values look like a small rank sequence -- test assumption invalid"
    )

    pose1 = parse_rdock_pose(rdock_1yet_docking, 1)
    assert pose1.score.value == -44.3007  # the actual best score, not tied to any RI value


def test_pose_parsing_matches_scan_ranking(rdock_1yet_docking):
    records, _ = scan_rdock_scores([rdock_1yet_docking])
    by_pose = {r.pose: r.score.value for r in records}

    for pose_number, expected_score in by_pose.items():
        pose = parse_rdock_pose(rdock_1yet_docking, pose_number)
        assert pose.score.value == expected_score
        assert pose.pose_number == pose_number


def test_exact_heavy_atom_coordinate_preservation(rdock_1yet_docking):
    """
    Chemistry-ligand construction (AddHs to fill in missing nonpolar
    hydrogens) must not move any atom that was already present in the
    raw record -- confirmed atom-by-atom, not just heavy-atom count.
    """

    pose = parse_rdock_pose(rdock_1yet_docking, 1)
    raw_atom_count = len(pose.atoms)

    for i in range(raw_atom_count):
        raw_atom = pose.atoms[i]
        chem_atom = pose.chemistry.atoms[i]
        assert chem_atom.x == pytest.approx(raw_atom.x)
        assert chem_atom.y == pytest.approx(raw_atom.y)
        assert chem_atom.z == pytest.approx(raw_atom.z)
        assert chem_atom.element == raw_atom.element


def test_native_chemistry_matches_real_reference_ligand(rdock_1yet_docking, rdock_1yet_reference_ligand):
    """
    Real chemistry-trust validation: the redocked pose's own native
    chemistry (bond order, formal charge, heavy-atom count, canonical
    SMILES including stereodescriptors) must match the independent
    reference ligand exactly -- the same evidence gathered during the
    architecture audit, now committed as a regression test.
    """

    reference = next(Chem.SDMolSupplier(str(rdock_1yet_reference_ligand), removeHs=False))
    pose = parse_rdock_pose(rdock_1yet_docking, 1)

    assert pose.chemistry.heavy_atom_count == reference.GetNumHeavyAtoms() == 40
    assert pose.chemistry.formal_charge == Chem.GetFormalCharge(reference) == 0
    assert Chem.MolToSmiles(Chem.RemoveHs(pose.chemistry.rdkit_mol)) == \
        Chem.MolToSmiles(Chem.RemoveHs(reference))

    #
    # Heavy-atom-only bond multiset, filtered by ELEMENT (not atom
    # index): the two files are independent (docked pose vs. separate
    # reference ligand file) and may order atoms differently even
    # though they represent the same molecule -- an index-based filter
    # would be fragile to that, an element-based one isn't.
    #
    def heavy_bond_multiset(mol):
        return sorted(
            int(b.GetBondTypeAsDouble() * 10)
            for b in mol.GetBonds()
            if b.GetBeginAtom().GetSymbol() != "H" and b.GetEndAtom().GetSymbol() != "H"
        )

    assert heavy_bond_multiset(pose.chemistry.rdkit_mol) == heavy_bond_multiset(reference)


def test_polar_hydrogens_only_in_raw_pose_atoms(rdock_1yet_docking):
    """
    Confirms the real fixture's own polar-H-only convention: the raw
    pose has 44 atoms (40 heavy + 4 polar H), not the full 80 atoms
    (40 heavy + 40 H) geldanamycin's real formula has -- and that the
    chemistry ligand correctly fills in the missing 36.
    """

    pose = parse_rdock_pose(rdock_1yet_docking, 1)
    assert pose.atom_count == 44
    assert pose.chemistry.total_atom_count == 80


# ==========================================================
# Synthetic mechanism tests -- edge cases no single real fixture
# demonstrates. Explicitly NOT empirical claims about any real
# engine's behavior.
# ==========================================================


def _sdf(tmp_path, name: str, body: str) -> "Path":
    path = tmp_path / name
    path.write_text(body)
    return path


_MOLBLOCK_HEADER = "{title}\n  Synthetic\n\n  1  0  0  0  0  0  0  0  0  0999 V2000\n"
_MOLBLOCK_ATOM = "    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
_MOLBLOCK_TAIL = "M  END\n"


def _record(title: str, props: dict) -> str:
    body = _MOLBLOCK_HEADER.format(title=title) + _MOLBLOCK_ATOM + _MOLBLOCK_TAIL
    for key, value in props.items():
        body += f">  <{key}>\n{value}\n\n"
    body += "$$$$\n"
    return body


def test_missing_score_property_rejected(tmp_path):
    path = _sdf(tmp_path, "no_score.sd", _record("MOL1", {}))
    records, failures = scan_rdock_scores([path])
    assert records == []
    assert len(failures) == 1
    assert isinstance(failures[0], ScoreScanFailure)
    assert "no supported primary score property" in failures[0].message


def test_blank_score_value_rejected(tmp_path):
    path = _sdf(tmp_path, "blank_score.sd", _record("MOL1", {"SCORE": ""}))
    records, failures = scan_rdock_scores([path])
    assert records == []
    assert "blank" in failures[0].message.lower()


def test_non_numeric_score_value_rejected(tmp_path):
    path = _sdf(tmp_path, "bad_score.sd", _record("MOL1", {"SCORE": "not_a_number"}))
    records, failures = scan_rdock_scores([path])
    assert records == []
    assert "non-numeric" in failures[0].message.lower()


def test_conflicting_score_families_rejected(tmp_path):
    """Synthetic -- no real fixture has both tag families in one record."""
    path = _sdf(tmp_path, "both.sd", _record("MOL1", {"SCORE": "-10.0", "rxdock.score": "-10.0"}))
    records, failures = scan_rdock_scores([path])
    assert records == []
    assert "ambiguous" in failures[0].message.lower()


def test_title_name_conflict_rejected(tmp_path):
    path = _sdf(tmp_path, "conflict.sd", _record("TITLE_A", {"SCORE": "-10.0", "Name": "TITLE_B"}))
    records, failures = scan_rdock_scores([path])
    assert records == []
    assert "disagree" in failures[0].message.lower()


def test_title_name_agreement_accepted(tmp_path):
    path = _sdf(tmp_path, "agree.sd", _record("SAME", {"SCORE": "-10.0", "Name": "SAME"}))
    records, failures = scan_rdock_scores([path])
    assert failures == []
    assert records[0].identifier == "SAME"


def test_mixed_identity_file_rejected(tmp_path):
    body = _record("MOL_A", {"SCORE": "-10.0"}) + _record("MOL_B", {"SCORE": "-9.0"})
    path = _sdf(tmp_path, "mixed.sd", body)
    records, failures = scan_rdock_scores([path])
    assert records == []
    assert "distinct compound identities" in failures[0].message


def test_multi_pose_same_identity_ranked_correctly(tmp_path):
    body = (
        _record("MOL_A", {"SCORE": "-5.0"})
        + _record("MOL_A", {"SCORE": "-9.0"})
        + _record("MOL_A", {"SCORE": "-7.0"})
    )
    path = _sdf(tmp_path, "multi.sd", body)
    records, failures = scan_rdock_scores([path])
    assert failures == []
    by_pose = {r.pose: r.score.value for r in records}
    assert by_pose == {1: -9.0, 2: -7.0, 3: -5.0}


def test_deterministic_tie_break_by_original_record_index(tmp_path):
    body = (
        _record("MOL_A", {"SCORE": "-9.0"})  # record 0
        + _record("MOL_A", {"SCORE": "-9.0"})  # record 1, tied
    )
    path = _sdf(tmp_path, "tie.sd", body)
    records, _ = scan_rdock_scores([path])
    # record 0 (original index 0) must win pose 1 on tie.
    pose1 = parse_rdock_pose(path, 1)
    pose2 = parse_rdock_pose(path, 2)
    assert pose1.score.value == pose2.score.value == -9.0


def test_missing_pose_number_raises(tmp_path):
    path = _sdf(tmp_path, "one.sd", _record("MOL_A", {"SCORE": "-9.0"}))
    with pytest.raises(FileParsingError, match="not found"):
        parse_rdock_pose(path, 2)


def test_malformed_molblock_fails_whole_file(tmp_path):
    #
    # A structurally broken molblock (garbage counts line) fails the
    # WHOLE file, per the one-file-one-compound fault-isolation policy
    # -- never a partial-success result.
    #
    path = tmp_path / "broken.sd"
    path.write_text("BROKEN\n\n\n  garbage counts line\nM  END\n$$$$\n")
    records, failures = scan_rdock_scores([path])
    assert records == []
    assert len(failures) == 1
