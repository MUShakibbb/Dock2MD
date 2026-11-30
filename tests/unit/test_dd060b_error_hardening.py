"""
test_dd060b_error_hardening.py

DD-060B: DD-060A's whole-product usability audit found a real,
reproduced bug -- a missing/typo'd receptor with the default (no
explicit box) box mode crashed with a bare, unhandled
`FileNotFoundError` traceback, not a clean Dock2MD error. Investigating
the exact failure path found the SAME bug class in every box-resolution
mode (receptor-centroid default, reference-ligand autobox,
receptor-embedded autobox) and in config-load-time receptor-residue
resolution (flexible_docking/eligibility/ranking.key_contacts) -- plus
a second, more foundational issue: even Dock2MD's OWN already-typed
exceptions (`FileMissingError` et al.) were being logged with a full
traceback at the CLI's top level, identical to a genuinely unexpected
internal bug.

Covers each fixed call site directly (not via a real docking run --
these are pure input-validation failures, reached before any engine
binary is ever touched) plus the CLI-level traceback-suppression fix
via a real subprocess invocation (the only way to observe actual
process stdout/stderr/exit-code behavior, matching `main()`'s own
`logging.basicConfig` process-level setup).
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import pytest

from dock2md.exceptions import DockingRunnerError, FileMissingError, LigandPreparationError
from dock2md.ligand_preparer import discover_ligand_candidates
from dock2md.receptor_ligand_extraction import identify_receptor_bound_ligand
from dock2md.reference_box import read_reference_coordinates
from dock2md.run_engine import RunEngine, _compute_receptor_centroid
from dock2md.utils import RunConfig
from dock2md.workflow_config import WorkflowConfigError, load_workflow_config


# ---------- _compute_receptor_centroid (default box mode) ----------


def test_compute_receptor_centroid_missing_file_raises_clean_error(tmp_path):
    with pytest.raises(FileMissingError, match="Receptor not found"):
        _compute_receptor_centroid(tmp_path / "does_not_exist.pdb")


def test_compute_receptor_centroid_directory_raises_clean_error(tmp_path):
    with pytest.raises(FileMissingError, match="not a file"):
        _compute_receptor_centroid(tmp_path)


@pytest.mark.skipif(sys.platform == "win32", reason="POSIX chmod(0o000) does not deny file reads on Windows")
def test_compute_receptor_centroid_permission_denied_raises_clean_error(tmp_path):
    receptor = tmp_path / "receptor.pdb"
    receptor.write_text("END\n")
    receptor.chmod(0o000)
    try:
        with pytest.raises(FileMissingError, match="not readable"):
            _compute_receptor_centroid(receptor)
    finally:
        receptor.chmod(0o644)


# ---------- RunEngine construction: box_center given, receptor never read ----------


def test_run_engine_construction_with_explicit_box_center_does_not_require_real_receptor(tmp_path):
    """
    The exact scenario this project's own existing unit tests rely on:
    an explicit box_center means _resolve_box never reads the receptor
    file at all -- construction must succeed even for a receptor path
    that was never created on disk. A regression guard for DD-060B's
    own fix: an earlier version of it validated the receptor
    unconditionally at __init__ and broke this pattern across ~40
    existing tests.
    """

    config = RunConfig(
        receptor=tmp_path / "never_created.pdb", ligands="unused.sdf",
        csv_output=tmp_path / "out.csv", score_threshold=-7.0,
        box_center=(0.0, 0.0, 0.0), engine="vina", overwrite=True,
    )

    class _FakeWorkflow:
        ranking_spec = None
        eligibility_expression = None
        eligibility_expression_text = None
        key_contacts = None
        key_contacts_text = None
        essential_residues = None
        essential_residues_text = None
        binding_site = None
        binding_site_text = None
        reference_fingerprint = None
        reference_fingerprint_source = None
        final_ranking_csv = None
        run_manifest_path = tmp_path / "manifest.json"
        effective_configuration = {}

    RunEngine(config, workflow=_FakeWorkflow())  # must not raise


# ---------- identify_receptor_bound_ligand (receptor-embedded autobox) ----------


def test_identify_receptor_bound_ligand_missing_receptor_raises_clean_error(tmp_path):
    with pytest.raises(DockingRunnerError, match="Receptor not found"):
        identify_receptor_bound_ligand(tmp_path / "does_not_exist.pdb")


@pytest.mark.skipif(sys.platform == "win32", reason="POSIX chmod(0o000) does not deny file reads on Windows")
def test_identify_receptor_bound_ligand_permission_denied_raises_clean_error(tmp_path):
    receptor = tmp_path / "receptor.pdb"
    receptor.write_text("END\n")
    receptor.chmod(0o000)
    try:
        with pytest.raises(DockingRunnerError, match="not readable"):
            identify_receptor_bound_ligand(receptor)
    finally:
        receptor.chmod(0o644)


# ---------- read_reference_coordinates (reference-ligand autobox) ----------


def test_read_reference_coordinates_missing_file_raises_clean_error(tmp_path):
    with pytest.raises(DockingRunnerError, match="Reference ligand .autobox. not found"):
        read_reference_coordinates(tmp_path / "does_not_exist.sdf")


def test_read_reference_coordinates_directory_raises_clean_error(tmp_path):
    with pytest.raises(DockingRunnerError, match="not a file"):
        read_reference_coordinates(tmp_path)


# ---------- workflow_config.py: receptor residue index (config-load time) ----------


def test_flexible_docking_missing_receptor_raises_workflow_config_error(tmp_path):
    """
    Reached only when eligibility/ranking.key_contacts/flexible_docking
    need chain resolution -- config-LOAD-time file access, distinct
    from RunEngine's own (run-time) receptor reads above. Must surface
    as WorkflowConfigError (already given clean `parser.error()`
    handling in cli.py), never a raw OSError.
    """

    import yaml

    workflow = {
        "receptor": str(tmp_path / "does_not_exist.pdb"),
        "ligands": str(tmp_path / "ligs.sdf"),
        "output": {"interactions_csv": str(tmp_path / "out.csv")},
        "docking": {"engine": "vina", "box": {"center": [0.0, 0.0, 0.0]}},  # DD-464
        "flexible_docking": {"enabled": True, "residues": ["A:ARG13"]},
    }
    path = tmp_path / "workflow.yaml"
    path.write_text(yaml.safe_dump(workflow))

    with pytest.raises(WorkflowConfigError, match="Unable to read receptor"):
        load_workflow_config(path)


# ---------- ligand_preparer.py: ligand-library readability ----------


def test_discover_ligand_candidates_empty_directory_raises_clean_error(tmp_path):
    #
    # DD-060B guaranteed a directory never reaches a raw loader's
    # `open()` (no unhandled IsADirectoryError). DD-090 then made a
    # directory a first-class input (a folder of ligand files); an
    # EMPTY / ligand-free directory still raises a clean, actionable
    # error rather than a silent empty library.
    #
    with pytest.raises(LigandPreparationError, match="no ligand files"):
        discover_ligand_candidates(tmp_path)


@pytest.mark.skipif(sys.platform == "win32", reason="POSIX chmod(0o000) does not deny file reads on Windows")
def test_discover_ligand_candidates_permission_denied_raises_clean_error(tmp_path):
    lib = tmp_path / "lib.csv"
    lib.write_text("id,smiles\na,CCO\n")
    lib.chmod(0o000)
    try:
        with pytest.raises(LigandPreparationError, match="not readable"):
            discover_ligand_candidates(str(lib))
    finally:
        lib.chmod(0o644)


def test_discover_ligand_candidates_missing_path_still_falls_back_to_smiles(tmp_path):
    """
    Deliberately UNCHANGED behavior (DD-060A confirmed this is correct,
    documented design, not a bug): a path that does not exist at all is
    treated as a literal SMILES string, not a missing-file error --
    this project's own established CLI convenience.
    """

    candidates = discover_ligand_candidates("CCO")
    assert candidates[0].smiles == "CCO"


# ---------- CLI-level: no raw traceback for typed Dock2MD errors ----------


def _run_cli(*args: str, cwd: Path) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, "-m", "dock2md", *args],
        cwd=cwd, capture_output=True, text=True, timeout=30,
    )


def test_build_missing_receptor_no_traceback(tmp_path):
    result = _run_cli(
        "build", "-r", "missing_receptor.pdb", "-d", "missing_dock.pdbqt",
        "-l", "missing_ref.sdf", "--pose", "1", "-o", "out.pdb",
        cwd=tmp_path,
    )
    assert result.returncode == 1
    assert "Traceback" not in result.stdout
    assert "Traceback" not in result.stderr
    assert "File not found" in (result.stdout + result.stderr)


def test_run_missing_receptor_no_traceback(tmp_path):
    import yaml

    workflow = {
        "receptor": "missing_receptor.pdb",
        "ligands": "missing.sdf",
        "output": {"interactions_csv": "out.csv"},
        "docking": {"engine": "vina", "box": {"center": [0.0, 0.0, 0.0]}},  # DD-464
    }
    (tmp_path / "workflow.yaml").write_text(yaml.safe_dump(workflow))

    result = _run_cli("run", "--config", "workflow.yaml", cwd=tmp_path)
    assert result.returncode == 1
    assert "Traceback" not in result.stdout
    assert "Traceback" not in result.stderr
    # DD-464: the explicit-box path names the missing receptor (the centroid
    # path, which said "Receptor not found", no longer exists).
    assert "does not exist or is not a file" in (result.stdout + result.stderr)


def test_main_logs_dock2md_error_without_traceback(caplog, monkeypatch):
    """
    Exercises the REAL `main()` (not a re-implementation of its logic):
    a `Dock2MDError` raised from `run()` must be logged without
    `exc_info` attached.
    """

    import logging

    import dock2md.cli as cli_module

    def _boom():
        raise FileMissingError("boom", fix_suggestion="fix it")

    monkeypatch.setattr(cli_module, "run", _boom)

    with caplog.at_level(logging.ERROR, logger="dock2md.cli"):
        exit_code = cli_module.main()

    assert exit_code == 1
    assert len(caplog.records) == 1
    assert caplog.records[0].exc_info is None


def test_main_logs_unexpected_error_with_traceback(caplog, monkeypatch):
    """
    The other half of `main()`'s own distinction: a genuinely
    unanticipated exception (never a `Dock2MDError`) must still attach
    a full traceback -- only already-typed, already-actionable errors
    skip it, so a real internal bug is never silently hidden.
    """

    import logging

    import dock2md.cli as cli_module

    def _boom():
        raise RuntimeError("genuinely unexpected internal bug")

    monkeypatch.setattr(cli_module, "run", _boom)

    with caplog.at_level(logging.ERROR, logger="dock2md.cli"):
        exit_code = cli_module.main()

    assert exit_code == 1
    assert len(caplog.records) == 1
    assert caplog.records[0].exc_info is not None
