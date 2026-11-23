"""
test_pdbqt_docking_passthrough.py

Unit tests for DD-092: an already-docking-ready ligand PDBQT is docked
AS-IS by the docking-only capability (no chemistry reconstruction, no
re-embedding), instead of being rejected by DD-043's bare-PDBQT rule --
which continues to apply to the reconstruction/interaction path.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.exceptions import LigandPreparationError
from dock2md.ligand_preparer import (
    LigandCandidate,
    LigandPreparer,
    discover_ligand_candidates,
    load_pdbqt_ligand_source,
)

FIXTURES_DIR = Path(__file__).parent.parent / "fixtures"
UNANNOTATED_PDBQT = FIXTURES_DIR / "cid3152" / "cid3152_ligand_unannotated.pdbqt"


# ==========================================================
# Candidate exclusivity
# ==========================================================


def test_candidate_accepts_docking_ready_pdbqt_alone():
    candidate = LigandCandidate(
        identifier="lig", id_source="synthetic_row_index",
        original_format="pdbqt_docking_ready",
        docking_ready_pdbqt=Path("/x/lig.pdbqt"),
    )
    assert candidate.docking_ready_pdbqt == Path("/x/lig.pdbqt")


def test_candidate_rejects_two_sources_at_once():
    with pytest.raises(LigandPreparationError, match="exactly one"):
        LigandCandidate(
            identifier="lig", id_source="synthetic_row_index",
            original_format="pdbqt_docking_ready",
            smiles="CCO", docking_ready_pdbqt=Path("/x/lig.pdbqt"),
        )


def test_candidate_rejects_no_source():
    with pytest.raises(LigandPreparationError, match="exactly one"):
        LigandCandidate(
            identifier="lig", id_source="synthetic_row_index",
            original_format="pdbqt_docking_ready",
        )


# ==========================================================
# load_pdbqt_ligand_source passthrough
# ==========================================================


def test_bare_pdbqt_rejected_without_passthrough():
    """DD-043 unchanged: no passthrough flag -> hard rejection."""
    with pytest.raises(LigandPreparationError):
        load_pdbqt_ligand_source(UNANNOTATED_PDBQT)


def test_bare_pdbqt_passthrough_returns_docking_ready_candidate():
    """DD-092: passthrough flag -> dock as-is, no reconstruction."""
    candidate = load_pdbqt_ligand_source(UNANNOTATED_PDBQT, allow_bare_passthrough=True)
    assert candidate.original_format == "pdbqt_docking_ready"
    assert candidate.docking_ready_pdbqt == UNANNOTATED_PDBQT
    assert candidate.smiles is None and candidate.sdf_block is None
    assert candidate.identifier == UNANNOTATED_PDBQT.stem


def test_companion_still_wins_over_passthrough(tmp_path):
    """A companion chemistry file means the caller explicitly wants
    reconstruction, so it takes precedence over passthrough. Here we
    only assert passthrough is NOT taken when a companion is given (it
    attempts reconciliation and fails on a mismatched companion) --
    never silently returned as docking-ready."""
    bogus_companion = tmp_path / "companion.sdf"
    bogus_companion.write_text("not a real sdf\n")
    with pytest.raises(Exception):  # reconciliation attempted, not passthrough
        load_pdbqt_ligand_source(
            UNANNOTATED_PDBQT, companion_chemistry=bogus_companion,
            allow_bare_passthrough=True,
        )


# ==========================================================
# discover_ligand_candidates threading
# ==========================================================


def test_discover_single_pdbqt_passthrough():
    candidates = discover_ligand_candidates(
        UNANNOTATED_PDBQT, allow_bare_pdbqt_passthrough=True,
    )
    assert len(candidates) == 1
    assert candidates[0].original_format == "pdbqt_docking_ready"


def test_discover_pdbqt_still_rejected_by_default():
    with pytest.raises(LigandPreparationError):
        discover_ligand_candidates(UNANNOTATED_PDBQT)


def test_directory_collects_pdbqt_only_with_passthrough(tmp_path):
    """A folder of PDBQTs is picked up only in passthrough mode; without
    it, the folder has 'no ligand files' (PDBQT excluded from DD-091)."""
    (tmp_path / "a.pdbqt").write_text(UNANNOTATED_PDBQT.read_text())
    (tmp_path / "b.pdbqt").write_text(UNANNOTATED_PDBQT.read_text())

    with pytest.raises(LigandPreparationError, match="no ligand files"):
        discover_ligand_candidates(tmp_path)

    candidates = discover_ligand_candidates(tmp_path, allow_bare_pdbqt_passthrough=True)
    assert len(candidates) == 2
    assert all(c.original_format == "pdbqt_docking_ready" for c in candidates)
    assert [c.identifier for c in candidates] == ["a", "b"]


# ==========================================================
# prepare() guard
# ==========================================================


def test_prepare_rejects_docking_ready_candidate():
    """Reconstruction has no chemistry to work with -- a clear error,
    not an obscure crash."""
    candidate = LigandCandidate(
        identifier="lig", id_source="synthetic_row_index",
        original_format="pdbqt_docking_ready",
        docking_ready_pdbqt=UNANNOTATED_PDBQT,
    )
    with pytest.raises(LigandPreparationError, match="docking-ready PDBQT"):
        LigandPreparer().prepare(candidate)
