"""
test_dd172_dependency_tracking.py

DD-172: `dependency_tracking.py`'s own recorder contract, plus the
regression tests that pin "installed != used" at the two consumer
boundaries (`run_manifest._detect_dependency_versions`,
`publication_provenance.write_citation_file`).

The real per-feature instrumentation (`LigandPreparer.prepare()`,
`PLIPRunner.analyze()`, the Meeko/Open Babel subprocess launchers,
`predict_admet_batch`, `structural_analysis._load_universe`) is
exercised indirectly by each of those modules' own existing test
suites, which continue to pass unmodified -- this file covers the
recorder itself and the two rendering boundaries, matching the level
`test_dd062b_publication_provenance.py` already tests
`capture_run_provenance`/`write_citation_file` at.
"""

from __future__ import annotations

import tempfile
from pathlib import Path
from unittest.mock import patch

import pytest

from dock2md.dependency_tracking import (
    DEPENDENCY_REGISTRY,
    get_used_dependencies,
    record_external_use,
    record_use,
    reset_dependency_tracking,
)
from dock2md.publication_provenance import write_citation_file
from dock2md.run_manifest import (
    MDStageDetail,
    RunManifest,
    RunStageDetail,
    _detect_dependency_versions,
    capture_run_provenance,
)


@pytest.fixture(autouse=True)
def _clean_dependency_tracking():
    reset_dependency_tracking()
    yield
    reset_dependency_tracking()


# ==========================================================
# Recorder contract
# ==========================================================


def test_installed_but_never_recorded_is_absent():
    # RDKit is genuinely installed in this test environment, but this
    # test never calls record_use("rdkit") -- the installed-package-
    # scan bug this checkpoint fixes would have reported it anyway.
    assert "rdkit" not in get_used_dependencies()
    assert _detect_dependency_versions() == {}


def test_recording_use_makes_it_visible_with_a_version():
    record_use("rdkit")
    used = get_used_dependencies()
    assert "rdkit" in used
    assert used["rdkit"].version  # RDKit is really installed here
    assert used["rdkit"].status == "executed"


def test_conditional_branch_only_the_taken_branch_is_recorded():
    # Simulates "PLIP disabled" vs "PLIP enabled and executed" (ticket
    # test 3): only the branch that actually ran leaves a record.
    record_use("rdkit")  # ligand prep always runs
    used = get_used_dependencies()
    assert "plip" not in used

    record_use("plip")
    used = get_used_dependencies()
    assert "plip" in used


def test_failed_execution_stays_recorded_as_used():
    # Ticket test 5: a dependency invoked but failing was still USED.
    record_use("meeko", status="failed", detail="ligand PDBQT preparation")
    used = get_used_dependencies()
    assert used["meeko"].status == "failed"
    assert "meeko" in used  # never disappears just because it failed


def test_a_later_failure_is_not_hidden_by_an_earlier_success():
    record_use("openbabel")
    record_use("openbabel", status="failed")
    used = get_used_dependencies()
    assert used["openbabel"].status == "failed"


def test_batch_use_deduplicates_not_one_entry_per_call():
    # Ticket section 16: 20 ligands prepared via Meeko must not produce
    # 20 CITATION.txt entries.
    for _ in range(20):
        record_use("meeko")
    used = get_used_dependencies()
    assert len(used) == 1
    assert used["meeko"].count == 20


def test_missing_citation_metadata_is_still_reported_as_used():
    # Ticket test 9: a dependency with no registry entry must still be
    # visible, not silently omitted, with the gap made visible.
    record_use("some_future_tool_not_in_registry")
    used = get_used_dependencies()
    assert "some_future_tool_not_in_registry" in used
    assert "some_future_tool_not_in_registry" not in DEPENDENCY_REGISTRY


def test_record_external_use_never_reprobes_importlib():
    # ACPYPE/CGenFF have no importable Python distribution -- their
    # version comes from the backend that ran them, never from
    # importlib.metadata.
    with patch("dock2md.dependency_tracking._detect_installed_version") as probe:
        record_external_use("acpype", version="2024.1.1")
        probe.assert_not_called()
    used = get_used_dependencies()
    assert used["acpype"].version == "2024.1.1"


def test_reset_clears_prior_run_state():
    record_use("rdkit")
    assert get_used_dependencies()
    reset_dependency_tracking()
    assert get_used_dependencies() == {}


# ==========================================================
# End-to-end: recorder -> manifest -> CITATION.txt
# ==========================================================


def test_citation_txt_omits_installed_but_unused_dependency(tmp_path):
    # PLIP is genuinely importable in this environment (see
    # plip_runner tests) but this run never records it.
    record_use("rdkit")
    manifest = RunManifest(
        dock2md_version="9.9.9", command="run",
        run_stage=RunStageDetail(engine="vina", engine_version="1.2.5"),
        provenance=capture_run_provenance(),
    )
    citation_path = tmp_path / "CITATION.txt"
    write_citation_file(citation_path, manifest)
    text = citation_path.read_text()
    assert "RDKit" in text
    assert "PLIP" not in text


def test_citation_txt_reports_acpype_actually_executed(tmp_path):
    # Ticket example: "ACPYPE may actually be executed for ligand
    # parameterization but currently be absent from the generated
    # citation list." Fixed via md_stage.ligand_parameterization,
    # already real per-run execution evidence (DD-067/DD-140) that
    # simply never reached CITATION.txt before this checkpoint.
    manifest = RunManifest(
        dock2md_version="9.9.9", command="md_run",
        md_stage=MDStageDetail(
            gromacs_version="2026.3",
            ligand_parameterization={
                "backend_identity": "acpype_gaff2",
                "backend_tool_version": "2024.1.1",
            },
        ),
        provenance=capture_run_provenance(),
    )
    citation_path = tmp_path / "CITATION.txt"
    write_citation_file(citation_path, manifest)
    text = citation_path.read_text()
    assert "ACPYPE" in text
    assert "2024.1.1" in text


def test_citation_txt_never_cites_meeko_for_a_pure_gromacs_md_run(tmp_path):
    # Ticket example: "Meeko may be installed but not used in a pure
    # MD workflow." No record_use("meeko") anywhere in this test.
    manifest = RunManifest(
        dock2md_version="9.9.9", command="md_run",
        md_stage=MDStageDetail(gromacs_version="2026.3"),
        provenance=capture_run_provenance(),
    )
    citation_path = tmp_path / "CITATION.txt"
    write_citation_file(citation_path, manifest)
    text = citation_path.read_text()
    assert "Meeko" not in text


# ==========================================================
# Real instrumentation at the actual invocation boundary
# ==========================================================


def test_ligand_preparer_prepare_actually_records_rdkit_use():
    """
    Not a mock -- runs `LigandPreparer.prepare()` for real (RDKit
    parses/embeds a real molecule) and checks the recorder saw it,
    proving the instrumentation added inside `ligand_preparer.py`
    fires on the real code path every docking/reconstruction command
    goes through.
    """

    from dock2md.ligand_preparer import LigandCandidate, LigandPreparer

    assert "rdkit" not in get_used_dependencies()

    candidate = LigandCandidate(
        identifier="CMPD1", id_source="user_supplied",
        original_format="smiles", smiles="c1ccccc1",
    )
    LigandPreparer(n_conformers=2).prepare(candidate)

    assert "rdkit" in get_used_dependencies()


def test_citation_txt_used_dependency_with_unprobeable_version_is_visible(tmp_path):
    with patch(
        "dock2md.dependency_tracking._detect_installed_version", return_value=None,
    ):
        record_use("meeko")
    manifest = RunManifest(
        dock2md_version="9.9.9", command="run",
        run_stage=RunStageDetail(engine="vina"),
        provenance=capture_run_provenance(),
    )
    citation_path = tmp_path / "CITATION.txt"
    write_citation_file(citation_path, manifest)
    text = citation_path.read_text()
    assert "Meeko" in text
    assert "(version unknown)" in text
