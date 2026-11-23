"""
DD-204: scoring interaction occupancy against an external, experimentally
defined expected set.

The cases that matter most here are the two the residue-level path could
not express: telling two hydrogen bonds from the SAME residue apart, and
telling ABSENT apart from NOT MEASURABLE.

No PLIP, no MD, no network -- observations are constructed directly, so
these test the aggregation rules rather than the detector.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import pytest

from dock2md.exceptions import FingerprintDatasetError
from dock2md.fingerprint import canonical_atom_feature_key, canonical_feature_key
from dock2md.interaction_reference import (
    ANY_ATOM,
    ExpectedInteraction,
    ExpectedInteractionSet,
    ExpectedOutcome,
    score_against_reference,
    write_reference_occupancy_csv,
)
from dock2md.trajectory_interactions import (
    AtomResolvedObservation,
    TrajectoryInteractionResult,
)


def _obs(resnum, protein_atom, ligand_atom, resname="ARG", chain="A",
         itype="hydrogen_bond"):
    return AtomResolvedObservation(
        protein_chain=chain, protein_resname=resname, protein_resnum=resnum,
        protein_atoms=frozenset({protein_atom}),
        ligand_atoms=frozenset({ligand_atom}),
        interaction_type=itype,
    )


def _result(frames: dict, system_atoms=frozenset()):
    return TrajectoryInteractionResult(
        identifier="test", reference_frame=0,
        frame_indices=tuple(sorted(frames)), times_ps=tuple(
            float(i) for i in sorted(frames)
        ),
        fingerprints={}, retention_by_frame={},
        atom_observations={k: tuple(v) for k, v in frames.items()},
        system_atoms=system_atoms,
    )


def _expected(*interactions, source="UOX_EXPECTED_INTERACTION_SET.md"):
    return ExpectedInteractionSet(source=source, interactions=tuple(interactions))


H1 = ExpectedInteraction(
    label="H1", protein_chain="A", protein_resname="ARG", protein_resnum=176,
    protein_atom="NH2", ligand_atom="O2", interaction_type="hydrogen_bond",
)
H5 = ExpectedInteraction(
    label="H5", protein_chain="A", protein_resname="ARG", protein_resnum=176,
    protein_atom="NH1", ligand_atom="N3", interaction_type="hydrogen_bond",
)


# ----------------------------------------------------------------------
# The defect DD-204 exists for: same residue, different atoms
# ----------------------------------------------------------------------

def test_two_bonds_from_one_residue_are_scored_separately(tmp_path):
    """
    H1 present in every frame, H5 in none. The residue-level key cannot
    express this: both are 'A:ARG176:hydrogen_bond', so the anchor could
    be lost while the residue reported full occupancy.
    """

    frames = {i: [_obs(176, "NH2", "O2")] for i in range(4)}
    report = score_against_reference(_result(frames), _expected(H1, H5))

    by_label = {e.label: e for e in report.expected}
    assert by_label["H1"].outcome is ExpectedOutcome.OBSERVED
    assert by_label["H1"].occupancy_fraction == pytest.approx(1.0)
    assert by_label["H5"].outcome is ExpectedOutcome.ABSENT
    assert by_label["H5"].occupancy_fraction == pytest.approx(0.0)

    # the residue-level key really is the same for both
    assert canonical_feature_key("A", "ARG", 176, "hydrogen_bond") == (
        canonical_feature_key("A", "ARG", 176, "hydrogen_bond")
    )
    assert by_label["H1"].feature_key != by_label["H5"].feature_key


def test_partial_occupancy_is_the_fraction_of_scored_frames():
    frames = {
        0: [_obs(176, "NH1", "N3")],
        1: [],
        2: [_obs(176, "NH1", "N3")],
        3: [],
    }
    report = score_against_reference(_result(frames), _expected(H5))
    assert report.expected[0].frame_count == 2
    assert report.expected[0].occupancy_fraction == pytest.approx(0.5)
    assert report.total_frames == 4


# ----------------------------------------------------------------------
# ABSENT vs NOT MEASURABLE -- the mandatory distinction
# ----------------------------------------------------------------------

def test_absent_and_not_measurable_are_never_collapsed():
    """
    Thr57 is simply not in the system -- the DD-203 monomer case. Its
    interaction must NOT be reported as 0% occupancy, which would read as
    a finding about Thr57 rather than an artefact of the model.
    """

    h6 = ExpectedInteraction(
        label="H6", protein_chain="B", protein_resname="THR", protein_resnum=57,
        protein_atom="N", ligand_atom="N7", interaction_type="hydrogen_bond",
    )
    system = frozenset({"A:ARG176:NH1", "A:ARG176:NH2"})
    frames = {0: [_obs(176, "NH1", "N3")]}

    report = score_against_reference(_result(frames, system), _expected(H5, h6))
    by_label = {e.label: e for e in report.expected}

    assert by_label["H6"].outcome is ExpectedOutcome.NOT_MEASURABLE
    assert by_label["H6"].occupancy_fraction is None, (
        "a not-measurable interaction must report NO occupancy, not 0.0"
    )
    assert "not present in the analysed system" in by_label["H6"].note
    assert by_label["H5"].outcome is ExpectedOutcome.OBSERVED

    assert len(report.not_measurable) == 1
    assert len(report.absent) == 0


def test_absent_is_used_when_the_residue_IS_present():
    """Same shape as above, but the partner exists -- so 0% is a result."""

    system = frozenset({"A:ARG176:NH1", "A:ARG176:NH2"})
    frames = {0: [_obs(176, "NH2", "O2")]}
    report = score_against_reference(_result(frames, system), _expected(H5))

    entry = report.expected[0]
    assert entry.outcome is ExpectedOutcome.ABSENT
    assert entry.occupancy_fraction == pytest.approx(0.0)
    assert "never observed" in entry.note


def test_an_unrecorded_system_inventory_does_not_invent_not_measurable():
    """Empty inventory means nothing was recorded, not that nothing exists."""

    frames = {0: [_obs(176, "NH2", "O2")]}
    report = score_against_reference(_result(frames, frozenset()), _expected(H5))
    assert report.expected[0].outcome is ExpectedOutcome.ABSENT


def test_any_atom_measurability_uses_the_residue(tmp_path):
    stack = ExpectedInteraction(
        label="S1", protein_chain="A", protein_resname="PHE", protein_resnum=159,
        protein_atom=ANY_ATOM, ligand_atom=ANY_ATOM,
        interaction_type="pi_stacking",
    )
    absent_system = frozenset({"A:ARG176:NH1"})
    report = score_against_reference(
        _result({0: []}, absent_system), _expected(stack),
    )
    assert report.expected[0].outcome is ExpectedOutcome.NOT_MEASURABLE

    present_system = frozenset({"A:PHE159:CG", "A:PHE159:CZ"})
    report = score_against_reference(
        _result({0: []}, present_system), _expected(stack),
    )
    assert report.expected[0].outcome is ExpectedOutcome.ABSENT


def test_wildcard_atoms_match_a_multi_atom_interaction():
    stack = ExpectedInteraction(
        label="S1", protein_chain="A", protein_resname="PHE", protein_resnum=159,
        protein_atom=ANY_ATOM, ligand_atom=ANY_ATOM,
        interaction_type="pi_stacking",
    )
    ring = AtomResolvedObservation(
        protein_chain="A", protein_resname="PHE", protein_resnum=159,
        protein_atoms=frozenset({"CG", "CD1", "CD2", "CE1", "CE2", "CZ"}),
        ligand_atoms=frozenset({"N1", "C2", "N3"}),
        interaction_type="pi_stacking",
    )
    report = score_against_reference(_result({0: [ring]}), _expected(stack))
    assert report.expected[0].outcome is ExpectedOutcome.OBSERVED


# ----------------------------------------------------------------------
# Observed but unexpected
# ----------------------------------------------------------------------

def test_unexpected_interactions_are_reported_not_discarded():
    frames = {
        0: [_obs(176, "NH2", "O2"), _obs(228, "NE2", "O6", resname="GLN")],
        1: [_obs(176, "NH2", "O2")],
    }
    report = score_against_reference(_result(frames), _expected(H1))

    assert len(report.unexpected) == 1
    item = report.unexpected[0]
    assert "GLN228" in item.feature_key
    assert item.frame_count == 1
    assert item.occupancy_fraction == pytest.approx(0.5)


def test_a_matched_interaction_is_not_also_reported_as_unexpected():
    frames = {0: [_obs(176, "NH2", "O2")]}
    report = score_against_reference(_result(frames), _expected(H1))
    assert report.unexpected == ()


# ----------------------------------------------------------------------
# Frame windowing
# ----------------------------------------------------------------------

def test_scoring_can_be_restricted_to_a_window():
    """Discarding equilibration is a property of the analysis, not the detector."""

    frames = {
        0: [],
        1: [],
        2: [_obs(176, "NH1", "N3")],
        3: [_obs(176, "NH1", "N3")],
    }
    full = score_against_reference(_result(frames), _expected(H5))
    assert full.total_frames == 4
    assert full.expected[0].occupancy_fraction == pytest.approx(0.5)

    windowed = score_against_reference(
        _result(frames), _expected(H5), frame_indices=[2, 3],
    )
    assert windowed.total_frames == 2
    assert windowed.expected[0].occupancy_fraction == pytest.approx(1.0)


def test_scoring_an_unanalysed_frame_is_refused():
    frames = {0: [_obs(176, "NH1", "N3")]}
    with pytest.raises(FingerprintDatasetError):
        score_against_reference(
            _result(frames), _expected(H5), frame_indices=[0, 99],
        )


def test_a_result_without_atom_observations_is_refused():
    stale = TrajectoryInteractionResult(
        identifier="old", reference_frame=0, frame_indices=(0,), times_ps=(0.0,),
        fingerprints={}, retention_by_frame={},
    )
    with pytest.raises(FingerprintDatasetError) as excinfo:
        score_against_reference(stale, _expected(H5))
    assert "atom-resolved" in str(excinfo.value)


# ----------------------------------------------------------------------
# Loading a declared set
# ----------------------------------------------------------------------

def test_expected_set_loads_from_yaml(tmp_path):
    import yaml

    path = tmp_path / "expected.yaml"
    path.write_text(yaml.safe_dump({
        "source": "docs/UOX_EXPECTED_INTERACTION_SET.md",
        "interactions": [
            {"label": "H5", "protein_chain": "A", "protein_resname": "ARG",
             "protein_resnum": 176, "protein_atom": "NH1", "ligand_atom": "N3",
             "interaction_type": "hydrogen_bond"},
        ],
    }), encoding="utf-8")

    loaded = ExpectedInteractionSet.from_yaml(path)
    assert loaded.source.endswith("UOX_EXPECTED_INTERACTION_SET.md")
    assert loaded.interactions[0].feature_key == canonical_atom_feature_key(
        "A", "ARG", 176, "NH1", "N3", "hydrogen_bond",
    )


def test_atoms_default_to_the_wildcard_when_omitted():
    loaded = ExpectedInteractionSet.from_mapping({
        "source": "x",
        "interactions": [
            {"label": "S1", "protein_chain": "A", "protein_resname": "PHE",
             "protein_resnum": 159, "interaction_type": "pi_stacking"},
        ],
    })
    assert loaded.interactions[0].protein_atom == ANY_ATOM
    assert loaded.interactions[0].ligand_atom == ANY_ATOM


def test_a_set_without_a_source_is_refused():
    with pytest.raises(FingerprintDatasetError):
        ExpectedInteractionSet.from_mapping({
            "source": "  ",
            "interactions": [
                {"label": "H5", "protein_chain": "A", "protein_resname": "ARG",
                 "protein_resnum": 176, "interaction_type": "hydrogen_bond"},
            ],
        })


def test_duplicate_labels_are_refused():
    with pytest.raises(FingerprintDatasetError):
        _expected(H5, H5)


def test_unknown_interaction_type_is_refused():
    with pytest.raises(FingerprintDatasetError):
        ExpectedInteraction(
            label="X", protein_chain="A", protein_resname="ARG",
            protein_resnum=176, protein_atom="NH1", ligand_atom="N3",
            interaction_type="hydrogen_bonding",
        )


def test_unknown_keys_are_refused():
    with pytest.raises(FingerprintDatasetError):
        ExpectedInteractionSet.from_mapping({
            "source": "x", "interactions": [], "threshold": 0.5,
        })


def test_missing_required_field_is_named():
    with pytest.raises(FingerprintDatasetError) as excinfo:
        ExpectedInteractionSet.from_mapping({
            "source": "x",
            "interactions": [{"label": "H5", "protein_chain": "A"}],
        })
    assert "protein_resname" in str(excinfo.value)


# ----------------------------------------------------------------------
# CSV
# ----------------------------------------------------------------------

def test_csv_leaves_occupancy_blank_for_not_measurable(tmp_path):
    h6 = ExpectedInteraction(
        label="H6", protein_chain="B", protein_resname="THR", protein_resnum=57,
        protein_atom="N", ligand_atom="N7", interaction_type="hydrogen_bond",
    )
    system = frozenset({"A:ARG176:NH1"})
    report = score_against_reference(
        _result({0: [_obs(176, "NH1", "N3")]}, system), _expected(H5, h6),
    )
    out = tmp_path / "reference_occupancy.csv"
    write_reference_occupancy_csv(report, out)

    rows = out.read_text(encoding="utf-8").splitlines()
    header = rows[0].split(",")
    assert "occupancy_fraction" in header
    h6_row = next(r for r in rows if r.startswith("H6,"))
    fields = h6_row.split(",")
    assert fields[2] == "not_measurable"
    assert fields[5] == "", (
        "a not-measurable row must leave occupancy EMPTY -- a 0 there would "
        "be read as a measurement"
    )
