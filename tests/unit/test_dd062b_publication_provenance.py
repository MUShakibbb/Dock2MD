"""
test_dd062b_publication_provenance.py

DD-062B: the publication-provenance package -- best-effort engine-
version probing (`docking_runner.probe_binary_version`), environment/
reproducibility capture (`run_manifest.capture_run_provenance`), and
the two new human-readable artifacts (`publication_provenance.
write_citation_file`/`write_provenance_markdown`).

Covers each piece directly (unit level); see
tests/integration/test_workflow_pipeline.py for the real end-to-end
proof (a real `~/E7/vina` run producing all three artifacts with no
`output.run_manifest` set in the YAML at all).
"""

from __future__ import annotations

import json
import shlex
import sys
from pathlib import Path
from unittest.mock import patch

import pytest

from dock2md.dependency_tracking import record_use, reset_dependency_tracking
from dock2md.docking_runner import probe_binary_version
from dock2md.publication_provenance import write_citation_file, write_provenance_markdown
from dock2md.run_manifest import (
    FunnelCounts,
    RunManifest,
    RunProvenanceDetail,
    RunStageDetail,
    capture_run_provenance,
)


@pytest.fixture(autouse=True)
def _clean_dependency_tracking():
    """
    DD-172: `dependency_tracking` is a per-process module-level
    accumulator, by design (see its own docstring) -- but that means
    tests in the SAME process must not leak recorded usage into each
    other. Reset before AND after every test in this file.
    """

    reset_dependency_tracking()
    yield
    reset_dependency_tracking()


# ---------- probe_binary_version ----------


def test_probe_binary_version_real_python_interpreter():
    # `python3 --version` is a real, always-available binary -- a
    # stable, portable stand-in for "a real engine binary that
    # supports --version cleanly", without depending on any specific
    # docking engine being installed in the test environment.
    result = probe_binary_version(sys.executable)
    assert result is not None
    assert "Python" in result or "python" in result.lower()


def test_probe_binary_version_nonexistent_binary_returns_none():
    assert probe_binary_version("/tmp/definitely_not_a_real_binary_xyz_123") is None


def test_probe_binary_version_never_raises_on_garbage_path():
    # A path that exists but definitely isn't executable/runnable.
    assert probe_binary_version(__file__) is None


def test_probe_binary_version_truncates_long_output():
    result = probe_binary_version(sys.executable, timeout=5.0)
    if result is not None:
        assert len(result) <= 400


# ---------- capture_run_provenance ----------


def test_capture_run_provenance_populates_platform_facts():
    prov = capture_run_provenance()
    assert isinstance(prov, RunProvenanceDetail)
    # These come from the stdlib `platform`/`os` modules directly --
    # never expected to fail on any real system.
    assert prov.python_version
    assert prov.platform
    assert prov.machine
    assert prov.cpu_count and prov.cpu_count > 0


def test_capture_run_provenance_reports_rdkit_only_when_actually_used():
    """
    DD-172: RDKit installed alone must NOT appear -- only a recorded
    real invocation makes it show up. Supersedes the old
    "RDKit is a hard dependency, must always be detected" test, which
    was testing the installed-package-scan bug this checkpoint fixes.
    """

    prov = capture_run_provenance()
    assert not (prov.dependency_versions or {}).get("rdkit")

    record_use("rdkit")
    prov = capture_run_provenance()
    assert prov.dependency_versions is not None
    assert "rdkit" in prov.dependency_versions


def test_capture_run_provenance_detects_mdanalysis_when_used():
    """
    MDAnalysis backs the entire MD `AnalysisEngine` (RMSD/RMSF/Rg/SASA)
    and this project's own history found a real MDAnalysis-2.10-vs-
    GROMACS-2026.3 TPX incompatibility -- a version fact a reviewer
    needs. DD-172: only recorded when `structural_analysis._load_universe`
    actually ran, never merely because the package is importable.
    """

    pytest.importorskip("MDAnalysis")
    record_use("mdanalysis")
    prov = capture_run_provenance()
    assert prov.dependency_versions is not None
    assert "mdanalysis" in prov.dependency_versions


def test_capture_run_provenance_omits_unused_dependency_even_if_installed():
    """
    DD-172's central invariant: PLIP/Meeko/Open Babel/ADMET-AI
    installed in the test environment but never recorded as used must
    not appear -- this is the installed-vs-used distinction the whole
    checkpoint exists to enforce.
    """

    prov = capture_run_provenance()
    versions = prov.dependency_versions or {}
    assert "plip" not in versions
    assert "meeko" not in versions
    assert "openbabel" not in versions
    assert "admet-ai" not in versions


def test_capture_run_provenance_command_line_matches_actual_invocation():
    prov = capture_run_provenance()
    assert prov.command_line == shlex.join(sys.argv)


def test_capture_run_provenance_working_directory_matches_cwd():
    prov = capture_run_provenance()
    assert prov.working_directory == str(Path.cwd())


# ---------- RunManifest round-trip with the new fields ----------


def test_run_manifest_round_trips_provenance_and_engine_version(tmp_path):
    manifest = RunManifest(
        command="run",
        dock2md_version="9.9.9",
        funnel=FunnelCounts(discovered_compound_count=5),
        run_stage=RunStageDetail(engine="vina", engine_version="AutoDock Vina v1.2.7"),
        provenance=RunProvenanceDetail(
            python_version="3.12.0", platform="TestOS", machine="x86_64",
            cpu_count=8, dependency_versions={"rdkit": "2025.9.5"},
            command_line="dock2md run --config workflow.yaml",
            working_directory="/home/user/project",
        ),
    )

    path = tmp_path / "run_manifest.json"
    manifest.write(path)

    payload = json.loads(path.read_text())
    assert payload["run_stage"]["engine_version"] == "AutoDock Vina v1.2.7"
    assert payload["provenance"]["dependency_versions"]["rdkit"] == "2025.9.5"

    restored = RunManifest.from_dict(payload)
    assert restored.run_stage.engine_version == "AutoDock Vina v1.2.7"
    assert restored.provenance.python_version == "3.12.0"
    assert restored.provenance.command_line == "dock2md run --config workflow.yaml"


def test_run_manifest_drops_none_provenance_and_engine_version(tmp_path):
    # A manifest with no provenance/engine_version set (e.g. any
    # pre-DD-062B caller) must not write null placeholders.
    manifest = RunManifest(command="run", dock2md_version="9.9.9")
    path = tmp_path / "run_manifest.json"
    manifest.write(path)

    payload = json.loads(path.read_text())
    assert "provenance" not in payload
    assert "engine_version" not in payload.get("run_stage", {})


# ---------- write_citation_file ----------


def _sample_manifest() -> RunManifest:
    return RunManifest(
        command="run",
        dock2md_version="0.1.0",
        run_stage=RunStageDetail(engine="vina", engine_version="AutoDock Vina v1.2.7"),
        provenance=RunProvenanceDetail(
            dependency_versions={"rdkit": "2025.9.5", "plip": "3.0.0"},
        ),
    )


def test_write_citation_file_lists_dock2md_engine_and_dependencies(tmp_path):
    path = tmp_path / "CITATION.txt"
    write_citation_file(path, _sample_manifest())
    text = path.read_text()

    assert "Dock2MD 0.1.0" in text
    assert "github.com/MUShakibbb/Dock2MD" in text
    assert "AutoDock Vina" in text
    assert "AutoDock Vina v1.2.7" in text
    assert "vina.scripps.edu" in text
    assert "RDKit 2025.9.5" in text
    assert "PLIP 3.0.0" in text


def test_write_citation_file_contains_no_bibliographic_text(tmp_path):
    # Explicitly verifies the "tool + version + link only" design
    # decision: no formatted citation string, no author/year pattern.
    path = tmp_path / "CITATION.txt"
    write_citation_file(path, _sample_manifest())
    text = path.read_text()

    assert "et al." not in text
    assert "@article" not in text and "@misc" not in text  # no BibTeX


def test_write_citation_file_handles_missing_provenance(tmp_path):
    manifest = RunManifest(command="run", dock2md_version="0.1.0")
    path = tmp_path / "CITATION.txt"
    write_citation_file(path, manifest)  # must not raise
    assert "Dock2MD 0.1.0" in path.read_text()


# ---------- write_provenance_markdown ----------


def test_write_provenance_markdown_no_duplicate_run_manifest_entry(tmp_path):
    manifest = _sample_manifest()
    manifest.run_stage.output_paths = {
        "interactions_csv": str(tmp_path / "interactions.csv"),
        "run_manifest": str(tmp_path / "run_manifest.json"),
    }
    path = tmp_path / "PROVENANCE.md"
    write_provenance_markdown(
        path, manifest,
        receptor=tmp_path / "receptor.pdb", ligands="ligands.csv",
        citation_path=tmp_path / "CITATION.txt",
        run_manifest_path=tmp_path / "run_manifest.json",
    )
    text = path.read_text()

    # "run_manifest" must appear exactly once in the Files generated
    # section, not once from output_paths and once hardcoded.
    files_section = text.split("## Files generated")[1].split("## Methods summary")[0]
    assert files_section.count("run_manifest.json") == 1


def test_write_provenance_markdown_contains_methods_summary(tmp_path):
    manifest = _sample_manifest()
    path = tmp_path / "PROVENANCE.md"
    write_provenance_markdown(
        path, manifest,
        receptor=tmp_path / "receptor.pdb", ligands="ligands.csv",
        citation_path=tmp_path / "CITATION.txt",
        run_manifest_path=tmp_path / "run_manifest.json",
    )
    text = path.read_text()

    assert "# Dock2MD Run Summary" in text
    assert "## Methods summary" in text
    assert "AutoDock Vina" in text
    assert "PLIP" in text


def test_write_provenance_markdown_handles_missing_run_stage_and_provenance(tmp_path):
    # Defensive: a manifest with neither run_stage nor provenance set
    # must still produce a valid, non-crashing file.
    manifest = RunManifest(command="run", dock2md_version="0.1.0")
    path = tmp_path / "PROVENANCE.md"
    write_provenance_markdown(
        path, manifest,
        receptor=tmp_path / "receptor.pdb", ligands="ligands.csv",
        citation_path=tmp_path / "CITATION.txt",
        run_manifest_path=tmp_path / "run_manifest.json",
    )
    assert path.exists()
    assert "Dock2MD Run Summary" in path.read_text()


# ==========================================================
# Review item 1: engine-version probing / provenance capture must
# NEVER be fatal, even on a non-zero exit code or an unanticipated
# internal detection failure.
# ==========================================================


def test_probe_binary_version_nonzero_exit_still_captures_output(tmp_path):
    # A real script that prints a version banner THEN exits non-zero --
    # `probe_binary_version` must not discard the output just because
    # the exit code wasn't 0 (real engines are not guaranteed to return
    # 0 for `--version`; the text itself is what matters here).
    if sys.platform == "win32":
        script = tmp_path / "fake_engine.cmd"
        script.write_text("@echo off\r\necho FakeEngine version 9.9.9\r\nexit /b 1\r\n", encoding="utf-8")
    else:
        script = tmp_path / "fake_engine.sh"
        script.write_text("#!/bin/sh\necho 'FakeEngine version 9.9.9'\nexit 1\n", encoding="utf-8")
        script.chmod(0o755)

    result = probe_binary_version(str(script))
    assert result is not None
    assert "9.9.9" in result


def test_capture_run_provenance_never_raises_even_if_dependency_detection_breaks():
    # Simulates an unanticipated internal failure (not merely a missing
    # package) inside dependency-version detection -- capture_run_
    # provenance's own contract is "never raises", matching
    # DockingRunner.get_version_info's contract, independent of
    # whatever safety net a caller might also have.
    import dock2md.run_manifest as run_manifest_module

    with patch.object(
        run_manifest_module, "_detect_dependency_versions",
        side_effect=RuntimeError("simulated unexpected failure"),
    ):
        prov = capture_run_provenance()

    assert isinstance(prov, RunProvenanceDetail)


def test_detect_dependency_versions_reports_used_but_unprobeable_as_unknown():
    """
    DD-172 section 5: a dependency genuinely USED but whose version
    probe fails/raises anything (not just `PackageNotFoundError`) must
    still be VISIBLE in the report as "unknown", never silently
    dropped -- and must never suppress every OTHER recorded dependency
    either.
    """

    import dock2md.dependency_tracking as tracking_module
    import dock2md.run_manifest as run_manifest_module

    def fake_version(key):
        if key == "plip":
            raise RuntimeError("simulated corrupted metadata")
        return "1.2.3"

    with patch.object(tracking_module, "_detect_installed_version", side_effect=fake_version):
        record_use("plip")
        record_use("rdkit")
        versions = run_manifest_module._detect_dependency_versions()

    assert versions.get("plip") == "unknown"
    assert versions.get("rdkit") == "1.2.3"


# ==========================================================
# Review item 4/5: PROVENANCE.md wording
# ==========================================================


def test_provenance_markdown_dependency_wording_reports_actual_use(tmp_path):
    """
    DD-172: the old wording ("detected during this run... absence
    doesn't mean it wasn't used") was itself an admission that this
    section was an installed-package scan, not a usage report. The
    corrected wording asserts the opposite: presence/absence now
    reflects real invocation.
    """

    path = tmp_path / "PROVENANCE.md"
    write_provenance_markdown(
        path, _sample_manifest(),
        receptor=tmp_path / "receptor.pdb", ligands="ligands.csv",
        citation_path=tmp_path / "CITATION.txt",
        run_manifest_path=tmp_path / "run_manifest.json",
    )
    text = path.read_text()
    assert "Dock2MD actually invoked during this run" in text
    assert "Detected dependencies" not in text


def test_provenance_markdown_git_commit_absent_uses_explanatory_fallback(tmp_path):
    manifest = _sample_manifest()
    manifest.provenance.dock2md_git_commit = None
    path = tmp_path / "PROVENANCE.md"
    write_provenance_markdown(
        path, manifest,
        receptor=tmp_path / "receptor.pdb", ligands="ligands.csv",
        citation_path=tmp_path / "CITATION.txt",
        run_manifest_path=tmp_path / "run_manifest.json",
    )
    text = path.read_text()
    assert "Not available (installed package or non-Git source)" in text
    assert "Unavailable" not in text


# ==========================================================
# Review item 6: logical (not alphabetical) dependency ordering
# ==========================================================


def test_citation_file_dependency_order_is_logical_not_alphabetical(tmp_path):
    manifest = RunManifest(
        command="run",
        dock2md_version="0.1.0",
        run_stage=RunStageDetail(engine="vina", engine_version="AutoDock Vina v1.2.7"),
        provenance=RunProvenanceDetail(
            dependency_versions={
                "admet-ai": "1.0", "openbabel": "3.1.1", "rdkit": "2025.9.5",
                "plip": "3.0.0", "meeko": "0.7.1", "mdanalysis": "2.10.0",
            },
        ),
    )
    path = tmp_path / "CITATION.txt"
    write_citation_file(path, manifest)
    text = path.read_text()

    # RDKit -> PLIP -> Open Babel -> Meeko -> ADMET-AI -> MDAnalysis,
    # never alphabetical (which would put ADMET-AI first and RDKit last).
    positions = {
        name: text.index(name)
        for name in ("RDKit", "PLIP", "Open Babel", "Meeko", "ADMET-AI", "MDAnalysis")
    }
    assert (
        positions["RDKit"] < positions["PLIP"] < positions["Open Babel"]
        < positions["Meeko"] < positions["ADMET-AI"] < positions["MDAnalysis"]
    )


def test_provenance_markdown_dependency_order_is_logical_not_alphabetical(tmp_path):
    manifest = RunManifest(
        command="run",
        dock2md_version="0.1.0",
        provenance=RunProvenanceDetail(
            dependency_versions={
                "admet-ai": "1.0", "openbabel": "3.1.1", "rdkit": "2025.9.5",
                "plip": "3.0.0", "meeko": "0.7.1", "mdanalysis": "2.10.0",
            },
        ),
    )
    path = tmp_path / "PROVENANCE.md"
    write_provenance_markdown(
        path, manifest,
        receptor=tmp_path / "receptor.pdb", ligands="ligands.csv",
        citation_path=tmp_path / "CITATION.txt",
        run_manifest_path=tmp_path / "run_manifest.json",
    )
    text = path.read_text()
    positions = {
        name: text.index(name)
        for name in ("RDKit", "PLIP", "Open Babel", "Meeko", "ADMET-AI", "MDAnalysis")
    }
    assert (
        positions["RDKit"] < positions["PLIP"] < positions["Open Babel"]
        < positions["Meeko"] < positions["ADMET-AI"] < positions["MDAnalysis"]
    )


def test_citation_file_unrecognized_dependency_still_shown(tmp_path):
    # An unrecognized future dependency key must never be silently
    # dropped -- just appended after the known, ordered set.
    manifest = RunManifest(
        command="run", dock2md_version="0.1.0",
        provenance=RunProvenanceDetail(
            dependency_versions={"rdkit": "2025.9.5", "some-future-tool": "1.0"},
        ),
    )
    path = tmp_path / "CITATION.txt"
    write_citation_file(path, manifest)
    text = path.read_text()
    assert "some-future-tool 1.0" in text
