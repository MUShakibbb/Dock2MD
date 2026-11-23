"""
test_property_filter_pipeline.py

Unit tests for DD-055A's pipeline integration: property filtering runs
exactly once, immediately after duplicate-integrity validation and
before receptor preparation/ligand preparation/docking (DD-055 PART 3).
No real docking binaries required -- `VinaRunner.prepare_receptor` and
`LigandPreparer.prepare` are monkeypatched to isolate RunEngine's own
orchestration logic.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.exceptions import DockingRunnerError

import dock2md.run_engine as run_engine_module
from dock2md.docking_runner import PreparedReceptor
from dock2md.exceptions import LigandPreparationError
from dock2md.ligand_preparer import LigandCandidate, LigandPreparer
from dock2md.run_engine import RunEngine
from dock2md.utils import RunConfig
from dock2md.vina_runner import VinaRunner


@pytest.fixture(autouse=True)
def _skip_box_receptor_overlap_check(monkeypatch):
    """F-20 / DD-256: these tests use a placeholder receptor path that is
    never read (receptor preparation is faked); the box/receptor overlap
    refusal is covered by tests/unit/test_box_receptor_overlap.py."""
    monkeypatch.setattr(
        "dock2md.run_engine.coordinator.require_box_encloses_receptor",
        lambda *a, **k: 0,
    )


ASPIRIN_SMILES = "CC(=O)OC1=CC=CC=C1C(=O)O"


def _candidate(identifier: str, smiles: str) -> LigandCandidate:
    return LigandCandidate(
        identifier=identifier, id_source="user_supplied",
        original_format="smiles", smiles=smiles,
    )


def _patch_receptor_prep(monkeypatch):
    def fake_prepare_receptor(self, receptor_path, workspace, box, flexible_residues=()):
        return PreparedReceptor(path=workspace / "receptor.pdbqt")

    monkeypatch.setattr(VinaRunner, "prepare_receptor", fake_prepare_receptor)


def _patch_ligand_preparation_sentinel(monkeypatch):
    """
    Every candidate that reaches LigandPreparer.prepare() raises a
    recognizable sentinel error, recorded as a normal 'ligand_preparation'
    failure (RunEngine's existing per-compound isolation) -- this proves
    the candidate SURVIVED property filtering and was actually attempted,
    without needing a real Meeko/vina binary.
    """

    calls: list[str] = []

    def fake_prepare(self, candidate):
        calls.append(candidate.identifier)
        raise LigandPreparationError("sentinel-reached-ligand-preparation")

    monkeypatch.setattr(LigandPreparer, "prepare", fake_prepare)
    return calls


def _base_config(tmp_path: Path, **overrides) -> RunConfig:
    kwargs = dict(
        receptor=tmp_path / "receptor.pdb",
        ligands="unused.sdf",
        csv_output=tmp_path / "out.csv",
        score_threshold=-7.0,
        box_center=(0.0, 0.0, 0.0),
        engine="vina",
        overwrite=True,
    )
    kwargs.update(overrides)
    return RunConfig(**kwargs)


def test_no_property_filter_no_regression_all_candidates_reach_preparation(monkeypatch, tmp_path):
    candidates = [_candidate("A", ASPIRIN_SMILES), _candidate("B", ASPIRIN_SMILES)]
    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", lambda *a, **k: candidates)
    _patch_receptor_prep(monkeypatch)
    calls = _patch_ligand_preparation_sentinel(monkeypatch)

    config = _base_config(tmp_path)  # property_filter defaults to {}
    # Every compound fails in this fake run by design; DD-372 makes that an error.
    with pytest.raises(DockingRunnerError, match="No compound was processed successfully"):
        RunEngine(config).run()

    assert calls == ["A", "B"]


def test_property_filter_removes_candidate_before_ligand_preparation(monkeypatch, tmp_path):
    candidates = [
        _candidate("TINY", "C"),          # heavy_atom_count = 1 -- rejected
        _candidate("ASPIRIN", ASPIRIN_SMILES),  # heavy_atom_count = 13 -- passes
    ]
    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", lambda *a, **k: candidates)
    _patch_receptor_prep(monkeypatch)
    calls = _patch_ligand_preparation_sentinel(monkeypatch)

    config = _base_config(tmp_path, property_filter={"heavy_atom_count": (5.0, None)})
    engine = RunEngine(config)
    engine.run()

    #
    # TINY never reached ligand preparation -- proves filtering happens
    # strictly before it, not just before docking execution.
    #
    assert calls == ["ASPIRIN"]
    assert engine._funnel.property_filter_rejected_compound_count == 1


def test_property_filter_reports_via_existing_summary_mechanism(monkeypatch, tmp_path):
    candidates = [_candidate("TINY", "C")]
    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", lambda *a, **k: candidates)
    _patch_receptor_prep(monkeypatch)
    _patch_ligand_preparation_sentinel(monkeypatch)

    config = _base_config(tmp_path, property_filter={"heavy_atom_count": (5.0, None)})
    RunEngine(config).run()

    summary_path = tmp_path / "out.summary.csv"
    text = summary_path.read_text()
    assert "TINY" in text
    assert "filtered" in text
    assert "property_filter" in text
    assert "heavy_atom_count=1" in text


def test_property_filter_funnel_count_zero_when_nothing_rejected(monkeypatch, tmp_path):
    candidates = [_candidate("ASPIRIN", ASPIRIN_SMILES)]
    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", lambda *a, **k: candidates)
    _patch_receptor_prep(monkeypatch)
    _patch_ligand_preparation_sentinel(monkeypatch)

    config = _base_config(tmp_path, property_filter={"heavy_atom_count": (5.0, None)})
    engine = RunEngine(config)
    # Every compound fails in this fake run by design; DD-372 makes that an error.
    with pytest.raises(DockingRunnerError, match="No compound was processed successfully"):
        engine.run()

    assert engine._funnel.property_filter_rejected_compound_count == 0


def test_property_filter_preserves_duplicate_flag_alignment_after_removal(monkeypatch, tmp_path):
    """
    Real correctness risk: filtering must not desync
    validate_duplicate_integrity's original-index-keyed flags when a
    MIDDLE candidate is removed. Spies on _process_one_candidate to
    observe exactly which (candidate, dup_id_flag) pairs RunEngine
    dispatches, in original order.
    """
    candidates = [
        _candidate("X", ASPIRIN_SMILES),   # index 0 -- duplicate id "X", same chemistry
        _candidate("TINY", "C"),           # index 1 -- filtered out
        _candidate("X", ASPIRIN_SMILES),   # index 2 -- duplicate id "X", same chemistry
    ]
    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", lambda *a, **k: candidates)
    _patch_receptor_prep(monkeypatch)

    captured: list[tuple[str, object, bool]] = []

    def fake_process_one_candidate(
        self, writer, candidate, receptor, *, candidate_index=-1, dup_id_flag,
        dup_structure_flag, **_kwargs,
    ):
        captured.append((candidate.identifier, dup_id_flag, dup_structure_flag))

    monkeypatch.setattr(RunEngine, "_process_one_candidate", fake_process_one_candidate)

    config = _base_config(tmp_path, property_filter={"heavy_atom_count": (5.0, None)})
    RunEngine(config).run()

    # TINY (index 1) never reached _process_one_candidate; both "X"
    # entries (indices 0 and 2) did, each with its correct, original
    # duplicate-id flag -- proving index alignment survived filtering.
    assert captured == [
        ("X", "duplicate_id_same_chemistry", False),
        ("X", "duplicate_id_same_chemistry", False),
    ]


# ---------- Follow-up: property_filter removes EVERY candidate ----------


def test_empty_ligand_library_still_prepares_receptor_unaffected_by_property_filter(monkeypatch, tmp_path):
    """
    Real regression this test guards: an EMPTY ligand library (zero
    candidates from discovery, nothing to do with property_filter) must
    still prepare the receptor exactly as before DD-055A -- only
    "candidates existed but property_filter rejected all of them" skips
    receptor preparation, never "there were no candidates to begin with".
    """
    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", lambda *a, **k: [])

    captured = {}

    def fake_prepare_receptor(self, receptor_path, workspace, box, flexible_residues=()):
        captured["called"] = True
        return PreparedReceptor(path=workspace / "receptor.pdbqt")

    monkeypatch.setattr(VinaRunner, "prepare_receptor", fake_prepare_receptor)

    config = _base_config(tmp_path, property_filter={"heavy_atom_count": (5.0, None)})
    RunEngine(config).run()

    assert captured.get("called") is True


def test_property_filter_removes_every_candidate_skips_receptor_preparation(monkeypatch, tmp_path):
    """
    Real gap this test guards: receptor preparation (a real Meeko
    subprocess) must never run when there is nothing left to dock --
    prepare_receptor is monkeypatched to RAISE, proving it is never
    even attempted, not just that its result is unused.
    """
    candidates = [_candidate("TINY_1", "C"), _candidate("TINY_2", "N")]
    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", lambda *a, **k: candidates)

    def fail_if_called(self, receptor_path, workspace, box, flexible_residues=()):
        raise AssertionError("prepare_receptor must not be called when property_filter rejects everyone")

    monkeypatch.setattr(VinaRunner, "prepare_receptor", fail_if_called)

    config = _base_config(tmp_path, property_filter={"heavy_atom_count": (5.0, None)})
    engine = RunEngine(config)
    engine.run()  # must not raise

    assert engine._funnel.discovered_compound_count == 2
    assert engine._funnel.property_filter_rejected_compound_count == 2
    assert engine._funnel.selected_compound_count == 0

    summary_text = (tmp_path / "out.summary.csv").read_text()
    assert summary_text.count(",filtered,") == 2
    assert "TINY_1" in summary_text and "TINY_2" in summary_text


def test_property_filter_removes_every_candidate_interactions_csv_still_created(monkeypatch, tmp_path):
    candidates = [_candidate("TINY", "C")]
    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", lambda *a, **k: candidates)
    monkeypatch.setattr(
        VinaRunner, "prepare_receptor",
        lambda self, *a, **k: (_ for _ in ()).throw(AssertionError("must not be called")),
    )

    config = _base_config(tmp_path, property_filter={"heavy_atom_count": (5.0, None)})
    RunEngine(config).run()

    interactions_csv = tmp_path / "out.csv"
    assert interactions_csv.exists()
    # header-only: zero real interaction rows were ever produced
    assert len(interactions_csv.read_text().splitlines()) == 1


def test_property_filter_removes_every_candidate_manifest_and_ranking_stay_consistent(monkeypatch, tmp_path):
    """
    End-to-end (real WorkflowConfig/YAML, real ranking configured): when
    property_filter rejects every discovered compound, run_manifest.json
    must still be written, receptor_site_mapper is null (no receptor was
    ever prepared), the funnel's discovered/property_filter counts
    reconcile exactly, and ranking finalizes cleanly with zero rows
    (final_ranking.csv written, not a crash).
    """
    import json

    import yaml

    from dock2md.workflow_config import load_workflow_config

    receptor = tmp_path / "receptor.pdb"
    receptor.write_text("END\n")
    out_dir = tmp_path / "out"

    doc = {
        "meta": {"schema_version": 1},
        "receptor": str(receptor),
        "ligands": str(tmp_path / "unused.sdf"),
        "output": {
            "interactions_csv": str(out_dir / "interactions.csv"),
            "final_ranking_csv": str(out_dir / "final_ranking.csv"),
            "run_manifest": str(out_dir / "run_manifest.json"),
        },
        "docking": {"engine": "vina", "box": {"center": [0.0, 0.0, 0.0], "size": [20.0, 20.0, 20.0]}},
        "score_gate": {"threshold": -7.0},
        "property_filter": {
            "enabled": True,
            "descriptors": {"heavy_atom_count": {"min": 1000}},  # impossible -- rejects everyone
        },
        "ranking": {
            "strategy": "single", "primary_metric": "docking_score", "metrics": ["docking_score"],
        },
    }
    config_path = tmp_path / "wf.yaml"
    config_path.write_text(yaml.safe_dump(doc))
    workflow = load_workflow_config(config_path)

    candidates = [_candidate("A", ASPIRIN_SMILES), _candidate("B", ASPIRIN_SMILES)]
    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", lambda *a, **k: candidates)
    monkeypatch.setattr(
        VinaRunner, "prepare_receptor",
        lambda self, *a, **k: (_ for _ in ()).throw(AssertionError("must not be called")),
    )

    engine = RunEngine(workflow.run_config, workflow=workflow)
    engine.run()  # must not raise -- receptor prep never attempted, ranking sees zero rows

    manifest_path = out_dir / "run_manifest.json"
    assert manifest_path.exists()
    manifest = json.loads(manifest_path.read_text())

    funnel = manifest["funnel"]
    assert funnel["discovered_compound_count"] == 2
    assert funnel["property_filter_rejected_compound_count"] == 2
    # everything downstream of property_filter genuinely never ran
    assert funnel.get("selected_compound_count", 0) == 0
    assert funnel.get("reconstruction_success_count", 0) == 0
    assert funnel.get("reconstruction_failure_count", 0) == 0
    # no receptor was ever prepared -- identical to any receptor with no
    # site mapper (RunManifest.write's _drop_none strips a None value
    # entirely, so absence IS the "no site mapper" signal, never a null)
    assert manifest["run_stage"].get("receptor_site_mapper") is None

    final_ranking_csv = out_dir / "final_ranking.csv"
    assert final_ranking_csv.exists()  # ranking finalized cleanly with zero rows, not a crash

    # DD-058F1: dock2md_version was a real RunManifest field that stayed
    # None at every construction site (including RunEngine's own,
    # exercised here) until this checkpoint -- required for DD-058E's
    # resume compatibility check to have anything real to compare against.
    from dock2md import __version__

    assert manifest["dock2md_version"] == __version__
