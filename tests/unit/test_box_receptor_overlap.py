"""
F-20 / DD-256: a resolved docking box must enclose receptor heavy atoms.

Real example files: examples/protein-ligand-basic/reference_ligand.sdf is
JZ4's RCSB "ideal" SDF (centred near the origin, NOT a pose), while
receptor.pdb (T4 lysozyme, 3HTB) spans x 2.7-42.1 A. The autobox from the
SDF graze-touches exactly ONE receptor heavy atom -- the case F-20 found.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.docking_runner import DockingBox
from dock2md.exceptions import DockingRunnerError, ValidationError
from dock2md.reference_box import (
    MIN_RECEPTOR_HEAVY_ATOMS_IN_BOX,
    _box_from_coordinates,
    compute_reference_autobox,
    require_box_encloses_receptor,
)

REPO_ROOT = Path(__file__).resolve().parents[2]
EXAMPLE_DIR = REPO_ROOT / "examples" / "protein-ligand-basic"
FIXTURES_DIR = REPO_ROOT / "tests" / "fixtures"

CID3152_POCKET = (-13.856281746031746, -43.586503968253965, 27.946428571428573)


def _crystal_jz4_box(padding: float = 4.0) -> DockingBox:
    coords = [
        (float(line[30:38]), float(line[38:46]), float(line[46:54]))
        for line in (EXAMPLE_DIR / "docked_complex.pdb").read_text().splitlines()
        if line.startswith("HETATM")
    ]
    center, size = _box_from_coordinates(coords, padding=padding)
    return DockingBox(center=center, size=size)


def _shifted_reference_sdf(tmp_path: Path, dx: float) -> Path:
    from rdkit import Chem
    from rdkit.Geometry import Point3D

    mol = Chem.MolFromMolFile(str(EXAMPLE_DIR / "reference_ligand.sdf"), removeHs=False)
    conf = mol.GetConformer()
    for i in range(mol.GetNumAtoms()):
        p = conf.GetAtomPosition(i)
        conf.SetAtomPosition(i, Point3D(p.x + dx, p.y, p.z))
    out = tmp_path / "jz4_shifted.sdf"
    writer = Chem.SDWriter(str(out))
    writer.write(mol)
    writer.close()
    return out


# ---------- the helper itself ----------


def test_origin_centred_reference_box_is_refused_with_box_extent_and_source():
    box = compute_reference_autobox(EXAMPLE_DIR / "reference_ligand.sdf", padding=4.0)
    with pytest.raises(DockingRunnerError) as exc_info:
        require_box_encloses_receptor(
            box, EXAMPLE_DIR / "receptor.pdb", source="reference ligand 'X' (--autobox-ligand)",
        )
    msg = str(exc_info.value)
    # One surface atom at the box corner -- 'zero atoms' would NOT catch F-20.
    assert "encloses 1 receptor heavy atom" in msg
    assert f"minimum {MIN_RECEPTOR_HEAVY_ATOMS_IN_BOX}" in msg
    assert "box centre (0.27, -0.18, -0.04)" in msg
    assert "x 2.7..42.1" in msg
    assert "reference ligand 'X' (--autobox-ligand)" in msg


def test_crystal_pocket_box_encloses_many_receptor_heavy_atoms():
    assert require_box_encloses_receptor(
        _crystal_jz4_box(), EXAMPLE_DIR / "receptor.pdb", source="test",
    ) == 77


def test_minimum_size_box_in_a_real_pocket_still_passes():
    center = _crystal_jz4_box().center
    box = DockingBox(center=center, size=(8.0, 8.0, 8.0))
    assert require_box_encloses_receptor(box, EXAMPLE_DIR / "receptor.pdb", source="test") == 14
    box = DockingBox(center=CID3152_POCKET, size=(8.0, 8.0, 8.0))
    assert require_box_encloses_receptor(
        box, FIXTURES_DIR / "cid3152" / "receptor.pdb", source="test",
    ) == 12


def test_pdbqt_receptor_hydrogens_are_not_counted():
    # receptor.pdbqt carries 864 'HD' records; the heavy-atom count in the
    # same box must equal the PDB's.
    box = DockingBox(center=CID3152_POCKET, size=(20.0, 20.0, 20.0))
    n_pdbqt = require_box_encloses_receptor(box, FIXTURES_DIR / "cid3152" / "receptor.pdbqt", source="t")
    n_pdb = require_box_encloses_receptor(box, FIXTURES_DIR / "cid3152" / "receptor.pdb", source="t")
    assert n_pdbqt == n_pdb == 363


def test_missing_receptor_is_refused(tmp_path):
    box = DockingBox(center=(0.0, 0.0, 0.0), size=(20.0, 20.0, 20.0))
    with pytest.raises(DockingRunnerError, match="does not exist"):
        require_box_encloses_receptor(box, tmp_path / "nope.pdb", source="t")


# ---------- wired into `dock` (RunEngine) ----------


def _fail_if_receptor_prepared(monkeypatch):
    from dock2md.vina_runner import VinaRunner

    def fail(self, receptor_path, workspace, box, flexible_residues=()):
        raise AssertionError("receptor preparation must not run for a box outside the receptor")

    monkeypatch.setattr(VinaRunner, "prepare_receptor", fail)


def test_run_engine_refuses_autobox_ligand_box_outside_receptor(monkeypatch, tmp_path):
    import dock2md.run_engine as run_engine_module
    from dock2md.run_engine import RunEngine
    from dock2md.utils import RunConfig

    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", lambda *a, **k: [])
    _fail_if_receptor_prepared(monkeypatch)

    config = RunConfig(
        receptor=EXAMPLE_DIR / "receptor.pdb", ligands="unused.sdf",
        csv_output=tmp_path / "out.csv", score_threshold=-7.0,
        autobox_ligand=EXAMPLE_DIR / "reference_ligand.sdf",
        engine="vina", overwrite=True,
    )
    with pytest.raises(DockingRunnerError) as exc_info:
        RunEngine(config).run()
    msg = str(exc_info.value)
    assert "encloses 1 receptor heavy atom" in msg
    assert "reference_ligand.sdf' (--autobox-ligand)" in msg


def test_run_engine_refuses_explicit_box_outside_receptor(monkeypatch, tmp_path):
    import dock2md.run_engine as run_engine_module
    from dock2md.run_engine import RunEngine
    from dock2md.utils import RunConfig

    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", lambda *a, **k: [])
    _fail_if_receptor_prepared(monkeypatch)

    config = RunConfig(
        receptor=EXAMPLE_DIR / "receptor.pdb", ligands="unused.sdf",
        csv_output=tmp_path / "out.csv", score_threshold=-7.0,
        box_center=(-40.0, 0.0, 0.0), box_size=(20.0, 20.0, 20.0),
        engine="vina", overwrite=True,
    )
    with pytest.raises(DockingRunnerError, match=r"explicit box center/size"):
        RunEngine(config).run()


def test_run_engine_accepts_box_on_the_pocket(monkeypatch, tmp_path):
    import dock2md.run_engine as run_engine_module
    from dock2md.docking_runner import PreparedReceptor
    from dock2md.run_engine import RunEngine
    from dock2md.utils import RunConfig
    from dock2md.vina_runner import VinaRunner

    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", lambda *a, **k: [])
    prepared = []

    def fake_prepare_receptor(self, receptor_path, workspace, box, flexible_residues=()):
        prepared.append(box)
        return PreparedReceptor(path=workspace / "receptor.pdbqt")

    monkeypatch.setattr(VinaRunner, "prepare_receptor", fake_prepare_receptor)

    crystal = _crystal_jz4_box()
    config = RunConfig(
        receptor=EXAMPLE_DIR / "receptor.pdb", ligands="unused.sdf",
        csv_output=tmp_path / "out.csv", score_threshold=-7.0,
        box_center=crystal.center, box_size=crystal.size,
        engine="vina", overwrite=True,
    )
    RunEngine(config).run()
    assert len(prepared) == 1


# ---------- wired into validate-docking ----------


def test_validate_docking_refuses_crystal_ligand_off_the_receptor(monkeypatch, tmp_path):
    """
    Shifted -10 A in x the ideal JZ4 SDF is no longer origin-centred and
    its nearest receptor atom is ~17 A away, so WR-G02 (origin < 2 A,
    nearest atom > 25 A) passes it -- the new overlap check must not.
    """
    from dock2md.redocking_validation import RedockingValidator, ValidationConfig

    monkeypatch.setattr(
        "dock2md.redocking_validation.get_docking_runner",
        lambda *a, **k: (_ for _ in ()).throw(AssertionError("docking must not start")),
    )
    ref = _shifted_reference_sdf(tmp_path, dx=-10.0)
    config = ValidationConfig(
        receptor=EXAMPLE_DIR / "receptor.pdb", crystal_ligand=ref, dock_ligand=ref,
        output=tmp_path / "out", check_spatial_alignment=True, figure=False,
    )
    with pytest.raises(ValidationError) as exc_info:
        RedockingValidator(config).run()
    msg = str(exc_info.value)
    assert "encloses 0 receptor heavy atom" in msg
    assert "--allow-unaligned-reference" in msg
