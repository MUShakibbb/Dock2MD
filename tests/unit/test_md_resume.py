"""
test_md_resume.py

DD-069: pure-Python validation of `md_resume.py` -- real file I/O
(a real, hand-written `MDLedgerWriter` ledger and a real JSON
provenance round-trip), no GROMACS/RDKit execution needed.
"""

from __future__ import annotations

from types import SimpleNamespace

import pytest

from dock2md.exceptions import MDResumeError
from dock2md.md_ledger import MDLedgerWriter
from dock2md.md_resume import MDRunProvenance, build_resume_point, md_run_provenance_path


def _config(**overrides):
    base = dict(
        mode="complex", receptor_path="receptor.pdb", identifier="JZ4",
        docked_complex_path="complex.pdb", reference_ligand_path="ref.sdf",
        force_field_family="GAFF2", protocol={"temperature_k": 300.0},
        # DD-325: the fields a real MDWorkflowConfig always carries
        engine="gromacs", solvation={}, openmm_friction_per_ps=None,
        openmm_small_molecule_forcefield_overrides={}, openmm_protein_forcefield_files=None,
        # DD-329
        chemistry_basis=None, ligand_source=None, ligand_resname_override=None, openff_offxml=None,
        cgenff_str_path=None, cgenff_mol2_path=None, cgenff_resname=None, cgenff_ff_dir=None,
        cgenff_err_path=None, charmm_gui_project=None, charmm_gui_ligand_resname=None,
        metal_site_policy="refuse",
        # DD-475
        heteroatom_policy="strip",
    )
    base.update(overrides)
    return SimpleNamespace(**base)


def test_md_run_provenance_path_naming(tmp_path):
    ledger = tmp_path / "md.ledger.csv"
    assert md_run_provenance_path(ledger) == tmp_path / "md.ledger.run_provenance.json"


def test_provenance_round_trip(tmp_path):
    path = tmp_path / "prov.json"
    MDRunProvenance.capture(_config()).write(path)
    reloaded = MDRunProvenance.read(path)
    reloaded.check_compatible(_config())  # must not raise


def test_provenance_rejects_changed_protocol(tmp_path):
    path = tmp_path / "prov.json"
    MDRunProvenance.capture(_config()).write(path)
    reloaded = MDRunProvenance.read(path)
    with pytest.raises(MDResumeError, match="does not match"):
        reloaded.check_compatible(_config(protocol={"temperature_k": 310.0}))


def test_provenance_rejects_changed_mode(tmp_path):
    """DD-070: a resume attempt across a changed apo/complex mode is refused, same as any other scientific-field mismatch."""

    path = tmp_path / "prov.json"
    MDRunProvenance.capture(_config()).write(path)
    reloaded = MDRunProvenance.read(path)
    with pytest.raises(MDResumeError, match="does not match"):
        reloaded.check_compatible(_config(mode="apo"))


def test_provenance_rejects_changed_force_field(tmp_path):
    path = tmp_path / "prov.json"
    MDRunProvenance.capture(_config()).write(path)
    reloaded = MDRunProvenance.read(path)
    with pytest.raises(MDResumeError, match="does not match"):
        reloaded.check_compatible(_config(force_field_family="CGenFF"))


def test_provenance_rejects_changed_version(tmp_path, monkeypatch):
    path = tmp_path / "prov.json"
    MDRunProvenance.capture(_config()).write(path)
    reloaded = MDRunProvenance.read(path)
    monkeypatch.setattr("dock2md.md_resume.__version__", "999.0.0")
    with pytest.raises(MDResumeError, match="different dock2md version"):
        reloaded.check_compatible(_config())


def test_build_resume_point_no_ledger_returns_none(tmp_path):
    assert build_resume_point(tmp_path / "nonexistent.csv", "JZ4") is None


def test_build_resume_point_no_stages_for_compound_returns_none(tmp_path):
    ledger_path = tmp_path / "md.ledger.csv"
    with MDLedgerWriter(ledger_path) as ledger:
        ledger.write_row(
            compound_id="OTHER", stage="em", status="completed",
            coordinate_path=tmp_path / "em.gro", checkpoint_path=None,
            wall_seconds=1.0, exit_code=0, timestamp_utc="2026-01-01T00:00:00Z",
        )
    assert build_resume_point(ledger_path, "JZ4") is None


def test_build_resume_point_reconstructs_real_state(tmp_path):
    ledger_path = tmp_path / "md.ledger.csv"
    with MDLedgerWriter(ledger_path) as ledger:
        ledger.write_row(
            compound_id="JZ4", stage="em", status="completed",
            coordinate_path=tmp_path / "em.gro", checkpoint_path=None,
            wall_seconds=1.0, exit_code=0, timestamp_utc="2026-01-01T00:00:00Z",
        )
        ledger.write_row(
            compound_id="JZ4", stage="nvt", status="completed",
            coordinate_path=tmp_path / "nvt.gro", checkpoint_path=tmp_path / "nvt.cpt",
            wall_seconds=2.0, exit_code=0, timestamp_utc="2026-01-01T00:01:00Z",
        )

    resume_point = build_resume_point(ledger_path, "JZ4")
    assert resume_point.completed_stages == frozenset({"em", "nvt"})
    assert resume_point.authoritative_state.coordinate_path == tmp_path / "nvt.gro"
    assert resume_point.authoritative_state.checkpoint_path == tmp_path / "nvt.cpt"


def test_build_resume_point_excludes_failed_stages(tmp_path):
    ledger_path = tmp_path / "md.ledger.csv"
    with MDLedgerWriter(ledger_path) as ledger:
        ledger.write_row(
            compound_id="JZ4", stage="em", status="completed",
            coordinate_path=tmp_path / "em.gro", checkpoint_path=None,
            wall_seconds=1.0, exit_code=0, timestamp_utc="2026-01-01T00:00:00Z",
        )
        ledger.write_row(
            compound_id="JZ4", stage="nvt", status="failed",
            coordinate_path=None, checkpoint_path=None,
            wall_seconds=0.5, exit_code=1, timestamp_utc="2026-01-01T00:01:00Z",
        )

    resume_point = build_resume_point(ledger_path, "JZ4")
    assert resume_point.completed_stages == frozenset({"em"})
    assert resume_point.authoritative_state.coordinate_path == tmp_path / "em.gro"


# ==========================================================
# DD-076: `ResumePoint.interrupted_stage` -- populated from a stage
# whose LAST row is "running" (started, never resolved), the real
# signal an external kill left behind.
# ==========================================================


def test_build_resume_point_populates_interrupted_stage(tmp_path):
    ledger_path = tmp_path / "md.ledger.csv"
    with MDLedgerWriter(ledger_path) as ledger:
        ledger.write_row(
            compound_id="JZ4", stage="em", status="completed",
            coordinate_path=tmp_path / "em.gro", checkpoint_path=None,
            wall_seconds=1.0, exit_code=0, timestamp_utc="t1",
        )
        ledger.write_row(
            compound_id="JZ4", stage="nvt", status="completed",
            coordinate_path=tmp_path / "nvt.gro", checkpoint_path=tmp_path / "nvt.cpt",
            wall_seconds=1.0, exit_code=0, timestamp_utc="t2",
        )
        ledger.write_row(
            compound_id="JZ4", stage="npt", status="completed",
            coordinate_path=tmp_path / "npt.gro", checkpoint_path=tmp_path / "npt.cpt",
            wall_seconds=1.0, exit_code=0, timestamp_utc="t3",
        )
        ledger.write_row(
            compound_id="JZ4", stage="production", status="running",
            coordinate_path=None, checkpoint_path=None,
            wall_seconds=0.0, exit_code=-1, timestamp_utc="t4",
        )

    resume_point = build_resume_point(ledger_path, "JZ4")
    assert resume_point.completed_stages == frozenset({"em", "nvt", "npt"})
    assert resume_point.interrupted_stage == "production"
    # Resume state is still the last COMPLETED stage's own output -- a
    # `.gro`/`.cpt` guaranteed to exist and be readable by `gmx grompp`,
    # used as the fallback-restart source if continuation itself fails.
    assert resume_point.authoritative_state.coordinate_path == tmp_path / "npt.gro"


def test_build_resume_point_interrupted_stage_none_when_last_run_completed_cleanly(tmp_path):
    ledger_path = tmp_path / "md.ledger.csv"
    with MDLedgerWriter(ledger_path) as ledger:
        ledger.write_row(
            compound_id="JZ4", stage="em", status="completed",
            coordinate_path=tmp_path / "em.gro", checkpoint_path=None,
            wall_seconds=1.0, exit_code=0, timestamp_utc="t1",
        )
        ledger.write_row(
            compound_id="JZ4", stage="nvt", status="completed",
            coordinate_path=tmp_path / "nvt.gro", checkpoint_path=tmp_path / "nvt.cpt",
            wall_seconds=1.0, exit_code=0, timestamp_utc="t2",
        )

    resume_point = build_resume_point(ledger_path, "JZ4")
    assert resume_point.interrupted_stage is None
