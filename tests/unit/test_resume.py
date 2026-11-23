"""
test_resume.py

Unit coverage for resume.py's building blocks -- no real docking
engine needed. See tests/integration/test_run_engine_resume.py for
the real, end-to-end, real-Vina proof that resume reproduces an
uninterrupted run's output exactly.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from dock2md.exceptions import WriterError
from dock2md.fingerprint import InteractionFingerprint
from dock2md.models import DockingScore, ScoreDirection
from dock2md.ranking import CompoundRankingRow
from dock2md.resume import (
    RankingStateWriter,
    RunProvenance,
    compute_resumed_funnel_deltas,
    read_completed_candidates,
    read_ranking_state,
)
from dock2md.utils import RunConfig


def _write_summary_csv(path: Path, rows: list[dict]) -> None:
    import csv

    from dock2md.interaction_dataset import ProcessingSummaryRecord

    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=ProcessingSummaryRecord.FIELDNAMES)
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def _summary_row(identifier, status, candidate_index, failure_stage=""):
    from dock2md.interaction_dataset import ProcessingSummaryRecord

    return ProcessingSummaryRecord(
        identifier=identifier, pose=1 if status in ("ok", "zero_interactions") else None,
        cid=None, ligand_source="explicit_ligand", status=status, interaction_count=0,
        chemistry_basis="reference_chemistry", failure_stage=failure_stage,
        candidate_index=candidate_index,
    ).to_row()


# ---------- read_completed_candidates ----------


def test_read_completed_candidates_includes_every_terminal_status(tmp_path):
    path = tmp_path / "summary.csv"
    _write_summary_csv(path, [
        _summary_row("A", "ok", 0),
        _summary_row("B", "zero_interactions", 1),
        _summary_row("C", "gated", 2),
        _summary_row("D", "filtered", 3),
        _summary_row("E", "docked", 4),
    ])
    completed = read_completed_candidates(path)
    assert set(completed) == {0, 1, 2, 3, 4}


def test_read_completed_candidates_excludes_failed(tmp_path):
    path = tmp_path / "summary.csv"
    _write_summary_csv(path, [
        _summary_row("A", "ok", 0),
        _summary_row("B", "failed", 1, failure_stage="docking_execution"),
    ])
    completed = read_completed_candidates(path)
    assert set(completed) == {0}


def test_read_completed_candidates_refuses_malformed_trailing_row(tmp_path):
    """DD-492 (supersedes DD-058E decision 4): a malformed trailing row is refused, not discarded.

    Discarding it left the fragment in the file, so the next append glued a new
    row onto it and the compound was lost on the following read.
    """

    path = tmp_path / "summary.csv"
    _write_summary_csv(path, [_summary_row("A", "ok", 0)])
    # Simulate a crash mid-write: append a short, but newline-terminated, final row.
    with path.open("a", encoding="utf-8") as handle:
        handle.write("B,1,,explicit_ligand,ok,0\n")  # short row -- missing trailing columns
    before = path.read_bytes()

    with pytest.raises(WriterError, match="truncated or malformed trailing row"):
        read_completed_candidates(path)
    assert path.read_bytes() == before  # refused, never repaired in place


def test_read_completed_candidates_raises_on_non_trailing_malformed_row(tmp_path):
    path = tmp_path / "summary.csv"
    _write_summary_csv(path, [_summary_row("A", "ok", 0), _summary_row("B", "ok", 1)])
    lines = path.read_text().splitlines()
    # Corrupt the MIDDLE row (not the last) -- must refuse, not silently skip.
    lines[1] = "A,1,,explicit_ligand,ok,0"
    path.write_text("\n".join(lines) + "\n")

    with pytest.raises(WriterError, match="malformed row that is not the last row"):
        read_completed_candidates(path)


def test_read_completed_candidates_ignores_rows_with_no_candidate_index(tmp_path):
    """Legacy data / InteractionsEngine-written rows have no candidate_index -- silently skipped, not an error."""

    path = tmp_path / "summary.csv"
    import csv

    from dock2md.interaction_dataset import ProcessingSummaryRecord

    row = ProcessingSummaryRecord(
        identifier="A", pose=1, cid=None, ligand_source="explicit_ligand", status="ok",
        interaction_count=0, chemistry_basis="reference_chemistry",
    ).to_row()
    assert row["candidate_index"] is None
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=ProcessingSummaryRecord.FIELDNAMES)
        writer.writeheader()
        writer.writerow(row)

    assert read_completed_candidates(path) == {}


# ---------- compute_resumed_funnel_deltas ----------


def test_compute_resumed_funnel_deltas_gated():
    completed = {0: _summary_row("A", "gated", 0)}
    assert compute_resumed_funnel_deltas(completed, {}) == {"rejected_compound_count": 1}


def test_compute_resumed_funnel_deltas_docked():
    """DD-269: the dock-only stop point counts what a fresh run counted -- selected only."""
    completed = {0: _summary_row("A", "docked", 0)}
    assert compute_resumed_funnel_deltas(completed, {}) == {"selected_compound_count": 1}


def test_compute_resumed_funnel_deltas_ok():
    completed = {0: _summary_row("A", "ok", 0)}
    deltas = compute_resumed_funnel_deltas(completed, {})
    assert deltas == {
        "selected_compound_count": 1, "reconstruction_success_count": 1, "plip_success_count": 1,
    }


def test_compute_resumed_funnel_deltas_failed_reconstruction():
    completed = {0: _summary_row("A", "failed", 0, failure_stage="reconstruction")}
    deltas = compute_resumed_funnel_deltas(completed, {})
    assert deltas == {"selected_compound_count": 1, "reconstruction_failure_count": 1}


def test_compute_resumed_funnel_deltas_failed_early_stage_contributes_nothing():
    completed = {0: _summary_row("A", "failed", 0, failure_stage="ligand_preparation")}
    assert compute_resumed_funnel_deltas(completed, {}) == {}


def test_compute_resumed_funnel_deltas_filtered_contributes_nothing():
    """Already covered by the fresh property_filter/admet rerun -- see resume.py's own docstring."""

    completed = {0: _summary_row("A", "filtered", 0, failure_stage="property_filter")}
    assert compute_resumed_funnel_deltas(completed, {}) == {}


def test_compute_resumed_funnel_deltas_includes_eligibility_from_ranking_state():
    completed = {0: _summary_row("A", "ok", 0)}
    score = DockingScore(engine="vina", name="docking_score", value=-7.0, direction=ScoreDirection.LOWER_IS_BETTER)
    ranking_row = CompoundRankingRow(
        compound_id="A", representative_pose=1, representative_pose_primary_metric="docking_score",
        docking_engine="vina", docking_score=score, heavy_atom_count=10, raw_scores=None,
        query_fingerprint=None, interaction_eligibility_pass=False,
        interaction_eligibility_failure_reason="no key contact",
    )
    deltas = compute_resumed_funnel_deltas(completed, {0: ranking_row})
    assert deltas["ineligible_compound_count"] == 1
    assert "eligible_compound_count" not in deltas


# ---------- RunProvenance ----------


def _config(**overrides):
    kwargs = dict(
        receptor=Path("receptor.pdb"), ligands="unused", csv_output=Path("out.csv"),
        score_threshold=-7.0, engine="vina", runner_kwargs={"exhaustiveness": 8},
    )
    kwargs.update(overrides)
    # DD-464: a run needs exactly one box mode; default to an explicit center
    # unless the test supplies an autobox of its own.
    if not any(kwargs.get(k) for k in ("box_center", "autobox_ligand", "autobox_residues", "autobox_receptor")):
        kwargs["box_center"] = (0.0, 0.0, 0.0)
    return RunConfig(**kwargs)


def test_run_provenance_round_trip(tmp_path):
    config = _config()
    provenance = RunProvenance.capture(config, "1.2.3")
    path = tmp_path / "prov.json"
    provenance.write(path)

    read_back = RunProvenance.read(path)
    assert read_back.dock2md_version == "1.2.3"
    read_back.check_compatible(config, "1.2.3")  # must not raise


def test_run_provenance_write_is_atomic_no_leftover_tmp_file(tmp_path):
    path = tmp_path / "prov.json"
    RunProvenance.capture(_config(), "1.2.3").write(path)
    assert path.exists()
    assert not (tmp_path / "prov.json.tmp").exists()


def test_run_provenance_rejects_version_mismatch(tmp_path):
    provenance = RunProvenance.capture(_config(), "1.2.3")
    with pytest.raises(WriterError, match="version"):
        provenance.check_compatible(_config(), "9.9.9")


def test_run_provenance_rejects_config_mismatch(tmp_path):
    provenance = RunProvenance.capture(_config(), "1.2.3")
    with pytest.raises(WriterError, match="mismatched field"):
        provenance.check_compatible(_config(score_threshold=-99.0), "1.2.3")


def test_run_provenance_ignores_execution_mode_fields():
    """workers/resume/overwrite/keep_* legitimately differ across a resume -- never part of the comparison."""

    provenance = RunProvenance.capture(_config(workers=1), "1.2.3")
    provenance.check_compatible(_config(workers=8), "1.2.3")  # must not raise


# ---------- ranking_state.jsonl ----------


def _ranking_row(compound_id="A"):
    from dock2md.fingerprint import FeaturePolicy

    score = DockingScore(engine="vina", name="docking_score", value=-7.0, direction=ScoreDirection.LOWER_IS_BETTER)
    policy = FeaturePolicy.default()
    fp = InteractionFingerprint(
        identifier=compound_id, pose=1, score_value=-7.0, features=frozenset({"A:ASP123:hbond"}),
        chemistry_basis="reference_chemistry",
        feature_policy_id=policy.policy_id, feature_policy=policy.policy_string,
    )
    return CompoundRankingRow(
        compound_id=compound_id, representative_pose=1, representative_pose_primary_metric="docking_score",
        docking_engine="vina", docking_score=score, heavy_atom_count=12, raw_scores={"cnn": 0.9},
        query_fingerprint=fp, interaction_eligibility_pass=True,
    )


def test_ranking_state_round_trip(tmp_path):
    path = tmp_path / "state.jsonl"
    with RankingStateWriter(path) as writer:
        writer.append(0, _ranking_row("A"))
        writer.append(1, _ranking_row("B"))

    state = read_ranking_state(path)
    assert set(state) == {0, 1}
    assert state[0].compound_id == "A"
    assert state[0].docking_score.value == -7.0
    assert state[0].query_fingerprint.features == frozenset({"A:ASP123:hbond"})
    assert state[0].raw_scores == {"cnn": 0.9}


def test_ranking_state_is_append_only_across_two_writer_sessions(tmp_path):
    path = tmp_path / "state.jsonl"
    with RankingStateWriter(path) as writer:
        writer.append(0, _ranking_row("A"))
    with RankingStateWriter(path, resume=True) as writer:
        writer.append(1, _ranking_row("B"))

    state = read_ranking_state(path)
    assert set(state) == {0, 1}


def test_ranking_state_refuses_malformed_trailing_line(tmp_path):
    """DD-492 (supersedes DD-058E decision 4): a malformed trailing line is refused, not discarded."""

    path = tmp_path / "state.jsonl"
    with RankingStateWriter(path) as writer:
        writer.append(0, _ranking_row("A"))
    with path.open("a", encoding="utf-8") as handle:
        handle.write('{"candidate_index": 1, "compound_id": "B"\n')  # truncated JSON
    before = path.read_bytes()

    with pytest.raises(WriterError, match="truncated or malformed trailing line"):
        read_ranking_state(path)
    assert path.read_bytes() == before


def test_ranking_state_rejects_schema_mismatch(tmp_path):
    path = tmp_path / "state.jsonl"
    path.write_text(json.dumps({"candidate_index": 0, "unexpected_field": 1}) + "\n")

    with pytest.raises(WriterError, match="schema"):
        read_ranking_state(path)


# ---------- InteractionDatasetWriter resume mode ----------


def test_interaction_dataset_writer_resume_appends_without_duplicate_header(tmp_path):
    from dock2md.interaction_dataset import InteractionDatasetWriter, ProcessingSummaryRecord

    csv_path = tmp_path / "out.csv"
    with InteractionDatasetWriter(csv_path) as writer:
        writer.write_summary(_summary_record("A", "ok", 0))

    with InteractionDatasetWriter(csv_path, resume=True) as writer:
        writer.write_summary(_summary_record("B", "ok", 1))

    summary_text = (tmp_path / "out.summary.csv").read_text()
    lines = [line for line in summary_text.splitlines() if line.strip()]
    assert lines[0].startswith("identifier,")  # exactly one header
    assert sum(1 for line in lines if line.startswith("identifier,")) == 1
    assert "A" in summary_text and "B" in summary_text


def test_interaction_dataset_writer_resume_raises_if_files_missing(tmp_path):
    """
    DD-133: unreachable through the pipeline (the policy owner classifies
    a missing output as `absent`/`unusable` first), so this is now a
    caller-contract guard rather than a second copy of the resume rule --
    it detects that the owner was bypassed, and cannot decide anything
    the owner would have decided differently.
    """
    from dock2md.interaction_dataset import InteractionDatasetWriter

    with pytest.raises(WriterError, match="do not exist"):
        InteractionDatasetWriter(tmp_path / "missing.csv", resume=True)


def test_interaction_dataset_writer_resume_rejects_header_mismatch(tmp_path):
    from dock2md.interaction_dataset import InteractionDatasetWriter

    csv_path = tmp_path / "out.csv"
    with InteractionDatasetWriter(csv_path) as writer:
        writer.write_summary(_summary_record("A", "ok", 0))

    # Simulate an older-schema file: rewrite the summary header without candidate_index.
    summary_path = tmp_path / "out.summary.csv"
    lines = summary_path.read_text().splitlines()
    lines[0] = lines[0].rsplit(",candidate_index", 1)[0]
    summary_path.write_text("\n".join(lines) + "\n")

    with pytest.raises(WriterError, match="does not match this Dock2MD version"):
        InteractionDatasetWriter(csv_path, resume=True)


def _summary_record(identifier, status, candidate_index):
    from dock2md.interaction_dataset import ProcessingSummaryRecord

    return ProcessingSummaryRecord(
        identifier=identifier, pose=1, cid=None, ligand_source="explicit_ligand",
        status=status, interaction_count=0, chemistry_basis="reference_chemistry",
        candidate_index=candidate_index,
    )


# ---------- RunConfig resume mode (DD-133) ----------


def test_run_config_defaults_to_auto():
    assert _config().resume == "auto"


def test_run_config_rejects_the_old_boolean_naming_its_replacement():
    """
    DD-133: `resume: true` is not silently mapped. It used to mean what
    `auto` now means, but a user writing it today most likely means
    `always`; guessing between the two on their behalf is the silent
    reinterpretation the policy owner exists to prevent.
    """
    with pytest.raises(ValueError, match=r"no longer a true/false switch"):
        _config(resume=True)
    with pytest.raises(ValueError, match=r"no longer a true/false switch"):
        _config(resume=False)


def test_run_config_no_longer_refuses_resume_with_overwrite():
    """
    DD-133: the old blanket XOR is gone -- it could not survive `auto`
    becoming the default, since every plain `--overwrite` run would have
    failed. Reconciling the two is `resolve_resume_decision`'s job, and
    only `always` genuinely conflicts.
    """
    assert _config(resume="always", overwrite=True).resume == "always"
    assert _config(resume="auto", overwrite=True).resume == "auto"


def test_every_box_input_participates_in_resume_compatibility():
    """
    DD-128 addendum: `autobox_residues` was the only box INPUT absent
    from the scientific-config fingerprint, so a resume across a changed
    binding-site residue list passed the compatibility check silently.

    Asserted as a completeness property over `RunConfig`'s box fields
    rather than as one more hand-written key check -- the omission was
    possible precisely because nothing tied the two lists together, and
    a per-key test would have to be remembered again for the fifth box
    mode.

    Kept alongside the whole-config property below, which subsumes it:
    this one names the box subsystem specifically, so a failure points
    straight at the box modes rather than at a list of field names.
    """
    from dock2md.resume import _snapshot_effective_config

    snapshot = _snapshot_effective_config(_config())
    box_inputs = {
        "box_center", "box_size", "box_padding",
        "autobox_ligand", "autobox_receptor", "autobox_receptor_ligand",
        "autobox_residues",
    }
    assert box_inputs <= set(snapshot), (
        f"box input(s) missing from the resume fingerprint: "
        f"{sorted(box_inputs - set(snapshot))}"
    )


# Fields deliberately NOT compared on resume. Each is either execution
# context (how the run is scheduled, where its output goes, how loud it
# is) or input binding (which file, and which of its columns, supplies
# the library) -- never a statement about what is computed. DD-058E
# established the principle with `workers`; DD-058C had already proved
# worker count cannot affect scientific results.
#
# Editing this set is the whole point of the test below. A newly added
# RunConfig field is treated as compared BY DEFAULT and fails until
# someone either wires it into the fingerprint or records here why it
# does not belong. All three real omissions -- autobox_residues (DD-128
# addendum), ligand_reference and validate (DD-133 addendum) -- reached
# main because nothing ever forced that choice to be made.
_NOT_COMPARED_ON_RESUME = frozenset({
    # Execution context.
    "workers", "resume", "overwrite", "quiet", "dock_only",
    "prepare_batch_size",
    # #179: like `overwrite`, it decides what this invocation may replace
    # (another run's manifest), never what the run computes.
    "overwrite_manifest",
    # Review of 2026-11-12 (F4): `--strict` changes only the exit status of this
    # invocation (and a resumed run is not judged by it), never what the run computes.
    "strict",
    # Output destinations. DD-058E: retention locations may legitimately
    # differ between the original run and its resume.
    #
    # DD-135 added `run_manifest`, and the guard below caught it
    # unclassified on the first run of the suite -- which is the whole
    # point of writing it as a property. It lands here rather than in the
    # fingerprint: it names where provenance is written, not what the run
    # computes, and DD-135 specifically severed resume correctness from
    # whether a manifest is produced at all.
    #
    "csv_output", "keep_complexes", "keep_prepared_inputs",
    "keep_raw_docking_output", "keep_ligand_structures", "run_manifest",
    # DD-270: execution shape; a resume adopts the layout already on disk
    # (`_resolve_retention_layout`) instead of comparing it.
    "retention_layout",
    # Input binding. The library's CONTENTS are pinned by candidate_index
    # ordering, not by these.
    "ligands", "id_column", "smiles_column", "sheet",
})


def test_every_run_config_field_is_classified_for_resume():
    """
    The completeness property stated over ALL of `RunConfig`, rather than
    over one subsystem's fields.

    The test above checks only the box inputs, because a box input was
    the omission that had just been found when it was written -- and it
    passed for a full day while `ligand_reference` and `validate` were
    still missing. A test scoped to the last bug cannot find the next
    one. Here every field is either compared on resume or explicitly
    listed as deliberately not compared: there is no third category, and
    no way to add a field without landing in one of them.
    """
    from dataclasses import fields
    from dock2md.resume import _snapshot_effective_config

    compared = set(_snapshot_effective_config(_config()))
    unclassified = {
        f.name for f in fields(RunConfig)
        if f.name not in compared and f.name not in _NOT_COMPARED_ON_RESUME
    }
    assert not unclassified, (
        "RunConfig field(s) neither compared on resume nor listed as "
        f"deliberately excluded: {sorted(unclassified)}. Either add the "
        "field to _snapshot_effective_config, or add it to "
        "_NOT_COMPARED_ON_RESUME with a recorded reason."
    )


def test_manifest_declared_output_changing_fields_are_all_compared():
    """
    The run manifest's `effective_configuration` block names the fields
    that change scientific output. Every one of them must participate in
    resume compatibility -- that is exactly the claim the DD-133 addendum
    restores, pinned here so it cannot silently lapse again.
    """
    from dock2md.resume import _snapshot_effective_config

    compared = set(_snapshot_effective_config(_config()))
    output_changing = {
        "allow_salts", "optimize_existing_3d", "include_hetatm",
        "ligand_reference", "validate",
    }
    assert output_changing <= compared, (
        "output-changing field(s) not compared on resume: "
        f"{sorted(output_changing - compared)}"
    )


def test_changed_autobox_residues_refuses_resume():
    """The defect the addendum fixes, reproduced at the behavioural level."""

    original = _config(autobox_residues=("A:41", "A:145"))
    provenance = RunProvenance.capture(original, "1.0.0")

    # Same residues -> resumes.
    provenance.check_compatible(_config(autobox_residues=("A:41", "A:145")), "1.0.0")

    # A different binding site is a different experiment, not a resume.
    with pytest.raises(WriterError, match="autobox_residues"):
        provenance.check_compatible(_config(autobox_residues=("A:41", "A:166")), "1.0.0")


def test_changed_ligand_reference_refuses_resume():
    """
    DD-133 addendum. `ligand_reference` supplies bond order, aromaticity
    and stereochemistry for an unannotated ligand PDBQT, and chemistry
    drives interaction typing -- so two runs differing here report
    different interactions from identical poses. Appending one to the
    other silently would produce an interactions.csv whose rows were
    typed against two different chemistries.
    """
    original = _config(ligand_reference=Path("reference_a.sdf"))
    provenance = RunProvenance.capture(original, "1.0.0")

    provenance.check_compatible(_config(ligand_reference=Path("reference_a.sdf")), "1.0.0")

    with pytest.raises(WriterError, match="ligand_reference"):
        provenance.check_compatible(_config(ligand_reference=Path("reference_b.sdf")), "1.0.0")


def test_dropping_ligand_reference_refuses_resume():
    """Removing it entirely is the same class of change as swapping it."""
    provenance = RunProvenance.capture(_config(ligand_reference=Path("ref.sdf")), "1.0.0")

    with pytest.raises(WriterError, match="ligand_reference"):
        provenance.check_compatible(_config(), "1.0.0")


def test_changed_validate_refuses_resume():
    """
    DD-133 addendum. Complex validation is a real gate: turning it off
    lets complexes through that the original run would have rejected, so
    the resumed half of the output would be admitted under weaker rules
    than the first half -- a difference no column records.
    """
    provenance = RunProvenance.capture(_config(validate=True), "1.0.0")

    provenance.check_compatible(_config(validate=True), "1.0.0")

    with pytest.raises(WriterError, match="validate"):
        provenance.check_compatible(_config(validate=False), "1.0.0")
