"""
test_report.py

DD-084B/DD-084D: pure-Python validation of `build_report()` and
`Report`'s own JSON serialization -- constructed `RunManifest`/
`AnalysisResult` in memory, no GROMACS/MDAnalysis/PLIP needed (mirrors
`test_analysis_report.py`'s own real-analyzer-output construction
pattern, including its `InteractionFingerprint`/`compute_retention`
fixtures, for a `TrajectoryInteractionResult` that actually satisfies
`InteractionFingerprint.__post_init__`'s real hash-consistency check).
"""

from __future__ import annotations

import copy
import dataclasses

import pytest

from dock2md.analysis_engine import AnalysisResult
from dock2md.exceptions import ReportError
from dock2md.fingerprint import FeaturePolicy, InteractionFingerprint
from dock2md.report import AnalysisRecord, Report, build_report
from dock2md.retention import compute_retention
from dock2md.run_manifest import MDStageDetail, RunManifest, RunProvenanceDetail
from dock2md.structural_analysis import RadiusOfGyrationSeries, RMSDSeries, RMSFProfile, SASASeries
from dock2md.trajectory_interactions import TrajectoryInteractionResult
from dock2md.trajectory_preparation import PreparedTrajectory


def _manifest(*, with_provenance: bool = True) -> RunManifest:
    md_stage = MDStageDetail(
        force_field_family="GAFF2",
        gromacs_version="2026.3",
        ligand_parameterization={"backend_identity": "acpype_gaff2", "backend_tool_version": "2023.10.27"},
        solvation={"box_type": "cubic", "water_model": "tip3p"},
        stage_status={"em": "completed", "nvt": "completed", "npt": "completed", "production": "completed"},
        derived_parameters={"nvt": {"user_declared": {"temperature_k": 300.0}, "dock2md_derived": {}}},
        declared_net_charge=6.0,
        actual_net_charge=0.0,
    )
    provenance = (
        RunProvenanceDetail(dependency_versions={"mdanalysis": "2.10.0", "plip": "2.4.0"})
        if with_provenance else None
    )
    return RunManifest(command="md_run", md_stage=md_stage, provenance=provenance)


def _prepared_trajectory(tmp_path):
    return PreparedTrajectory(
        structure_path=tmp_path / "whole.gro", trajectory_path=tmp_path / "whole.xtc",
        ligand_residue_name="MOL", protein_selection="protein", ligand_selection="resname MOL",
        n_atoms=8212,
    )


def _full_analysis_result(tmp_path) -> AnalysisResult:
    rmsd = RMSDSeries(
        selection="protein and backbone", reference_frame=0,
        times_ps=(0.0, 1.0, 2.0), values_nm=(0.0, 0.05, 0.06),
    )
    rmsf = RMSFProfile(
        selection="protein and name CA", alignment_reference_frame=0,
        residue_ids=(1, 2, 3), values_nm=(0.01, 0.05, 0.02),
    )
    rg = RadiusOfGyrationSeries(
        selection="resname MOL", times_ps=(0.0, 1.0, 2.0), values_nm=(0.55, 0.56, 0.57),
    )
    sasa = SASASeries(
        surface_selection="group 0 (complex)", output_selection="group 13 (MOL)",
        times_ps=(0.0, 1.0, 2.0), surface_values_nm2=(195.0, 198.0, 200.0),
        output_values_nm2=(0.6, 0.8, 1.0),
    )

    policy = FeaturePolicy.default()
    ref_fp = InteractionFingerprint(
        identifier="cid3152", pose=0, score_value=None,
        features=frozenset({"A:PHE295:hydrogen_bond", "A:TRP86:hydrophobic"}),
        chemistry_basis="reference_chemistry", ligand_source="docked",
        feature_policy_id=policy.policy_id, feature_policy=policy.policy_string,
    )
    query_fp = InteractionFingerprint(
        identifier="cid3152", pose=1, score_value=None,
        features=frozenset({"A:PHE295:hydrogen_bond"}),
        chemistry_basis="reference_chemistry", ligand_source="docked",
        feature_policy_id=policy.policy_id, feature_policy=policy.policy_string,
    )
    interactions = TrajectoryInteractionResult(
        identifier="cid3152", reference_frame=0, frame_indices=(0, 1), times_ps=(0.0, 1.0),
        fingerprints={0: ref_fp, 1: query_fp},
        retention_by_frame={0: compute_retention(ref_fp, ref_fp), 1: compute_retention(query_fp, ref_fp)},
    )

    return AnalysisResult(
        identifier="cid3152", prepared_trajectory=_prepared_trajectory(tmp_path),
        rmsd=rmsd, rmsf=rmsf, radius_of_gyration=rg, sasa=sasa, interactions=interactions,
    )


# ==========================================================
# build_report()
# ==========================================================


def test_build_report_raises_when_md_stage_missing():
    manifest = RunManifest(command="md_run", md_stage=None)
    with pytest.raises(ReportError, match="md_stage"):
        build_report("cid3152", manifest, None, "/tmp/run_manifest.json")


def test_build_report_with_no_analysis_result_has_all_analysis_fields_none():
    report = build_report("cid3152", _manifest(), None, "/tmp/run_manifest.json")

    assert report.rmsd is None
    assert report.rmsf is None
    assert report.radius_of_gyration is None
    assert report.sasa is None
    assert report.interaction_persistence is None
    assert report.warnings == []


def test_build_report_core_metadata_extracted_from_manifest():
    report = build_report("cid3152", _manifest(), None, "/tmp/run_manifest.json")

    assert report.run_identifier == "cid3152"
    assert report.run_manifest_path == "/tmp/run_manifest.json"
    assert report.force_field_family == "GAFF2"
    assert report.gromacs_version == "2026.3"
    assert report.declared_net_charge == 6.0
    assert report.actual_net_charge == 0.0
    assert report.stage_status == {"em": "completed", "nvt": "completed", "npt": "completed", "production": "completed"}
    assert report.protocol == {"nvt": {"user_declared": {"temperature_k": 300.0}, "dock2md_derived": {}}}


def test_build_report_populates_analysis_records_with_cross_referenced_provenance(tmp_path):
    report = build_report(
        "cid3152", _manifest(), _full_analysis_result(tmp_path), "/tmp/run_manifest.json",
    )

    assert isinstance(report.rmsd, AnalysisRecord)
    assert report.rmsd.provenance.produced_by == "RMSDAnalyzer"
    assert report.rmsd.provenance.tool == "MDAnalysis"
    assert report.rmsd.provenance.tool_version == "2.10.0"  # from manifest.provenance, never re-captured

    assert report.sasa.provenance.produced_by == "SASAAnalyzer"
    assert report.sasa.provenance.tool_version == "2026.3"  # from md_stage.gromacs_version

    assert report.interaction_persistence.provenance.tool == "PLIP"
    assert report.interaction_persistence.provenance.tool_version == "2.4.0"
    assert isinstance(report.interaction_persistence.result, TrajectoryInteractionResult)


def test_build_report_tool_version_absent_without_provenance(tmp_path):
    report = build_report(
        "cid3152", _manifest(with_provenance=False), _full_analysis_result(tmp_path), "/tmp/run_manifest.json",
    )

    assert report.rmsd.provenance.tool_version is None


# ==========================================================
# Builder purity -- composition must never mutate its own inputs
# ==========================================================


def test_build_report_does_not_mutate_the_manifest_it_was_given(tmp_path):
    manifest = _manifest()
    before = copy.deepcopy(manifest)

    build_report("cid3152", manifest, _full_analysis_result(tmp_path), "/tmp/run_manifest.json")

    assert manifest == before


def test_build_report_does_not_mutate_the_analysis_result_it_was_given(tmp_path):
    analysis_result = _full_analysis_result(tmp_path)
    before = copy.deepcopy(analysis_result)

    build_report("cid3152", _manifest(), analysis_result, "/tmp/run_manifest.json")

    # AnalysisResult is itself frozen (structurally cannot be mutated by
    # setattr), but its own dict-valued nested fields (fingerprints/
    # retention_by_frame) are not -- this confirms build_report() only
    # ever reads through them.
    assert analysis_result == before


# ==========================================================
# Serialization
# ==========================================================


def test_report_json_round_trip_with_no_analysis():
    report = build_report("cid3152", _manifest(), None, "/tmp/run_manifest.json")

    restored = Report.from_dict(report.to_dict())

    assert restored == report


def test_report_json_round_trip_with_full_analysis_including_interaction_persistence(tmp_path):
    """
    The deep case: TrajectoryInteractionResult -> dict[int, InteractionFingerprint]
    (a frozenset field, a __post_init__ hash-consistency check) and
    dict[int, RetentionComparison] (six frozenset fields, a nested
    dict[str, CategoryRetention]). If this round-trips exactly, every
    simpler analysis type is covered by construction.
    """

    report = build_report(
        "cid3152", _manifest(), _full_analysis_result(tmp_path), "/tmp/run_manifest.json",
    )

    restored = Report.from_dict(report.to_dict())

    assert restored == report
    # Equality alone could hide a silently-empty reconstruction --
    # confirm the deep structure is genuinely present, not vacuously equal.
    assert restored.interaction_persistence.result.fingerprints[0].features == frozenset(
        {"A:PHE295:hydrogen_bond", "A:TRP86:hydrophobic"},
    )
    assert isinstance(list(restored.interaction_persistence.result.fingerprints.keys())[0], int)


def test_report_dict_round_trip_is_stable(tmp_path):
    """Report -> dict -> Report -> dict must produce identical dicts -- no serialization asymmetry."""

    report = build_report(
        "cid3152", _manifest(), _full_analysis_result(tmp_path), "/tmp/run_manifest.json",
    )

    first = report.to_dict()
    second = Report.from_dict(first).to_dict()

    assert first == second


def test_report_write_reads_back_identical(tmp_path):
    report = build_report(
        "cid3152", _manifest(), _full_analysis_result(tmp_path), "/tmp/run_manifest.json",
    )

    out_path = tmp_path / "report.json"
    report.write(out_path)

    import json
    restored = Report.from_dict(json.loads(out_path.read_text()))
    assert restored == report


def test_report_from_dict_rejects_malformed_ambiguous_union_payload():
    """
    `AnalysisRecord.result` is a real, closed five-member `Union` --
    with no matching `__dataclass__` marker, `_decode` cannot know
    which of the five concrete types to reconstruct and must refuse
    rather than guess.
    """

    payload = {
        "report_schema_version": 1, "dock2md_version": "x", "generated_at": "x",
        "run_identifier": "x", "run_manifest_path": "x", "force_field_family": "GAFF2",
        "gromacs_version": None, "ligand_parameterization": None, "solvation": None,
        "protocol": None, "stage_status": None, "declared_net_charge": None, "actual_net_charge": None,
        "rmsd": {
            "__dataclass__": "AnalysisRecord",
            "result": {"__dataclass__": "NotARealResultType"},
            "provenance": {"__dataclass__": "Provenance", "produced_by": "x", "tool": "x", "tool_version": None},
        },
        "rmsf": None, "radius_of_gyration": None, "sasa": None, "interaction_persistence": None,
        "warnings": [],
    }
    with pytest.raises(ReportError, match="ambiguous"):
        Report.from_dict(payload)
