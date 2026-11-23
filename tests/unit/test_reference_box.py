"""
test_reference_box.py

Unit tests for reference-ligand autobox mode (DD-048): box-geometry
formulas, rejection policy, and per-format coordinate reading.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.docking_runner import MAX_BOX_DIMENSION, MIN_BOX_DIMENSION
from dock2md.exceptions import DockingRunnerError
from dock2md.reference_box import compute_reference_autobox, read_reference_coordinates

FIXTURES_DIR = Path(__file__).parent.parent / "fixtures"


@pytest.fixture
def cid3152_sdf() -> Path:
    return FIXTURES_DIR / "cid3152" / "cid3152_ligand.sdf"


# ==========================================================
# Box-geometry formulas (real CID 3152 fixture)
# ==========================================================


def test_autobox_center_is_extrema_midpoint_not_centroid(cid3152_sdf):
    from rdkit import Chem

    mol = next(Chem.SDMolSupplier(str(cid3152_sdf), removeHs=False))
    conf = mol.GetConformer()
    coords = [conf.GetAtomPosition(i) for i in range(mol.GetNumAtoms())]
    xs = [c.x for c in coords]

    extrema_midpoint_x = (min(xs) + max(xs)) / 2.0
    centroid_x = sum(xs) / len(xs)
    #
    # The real molecule is asymmetric enough that these two really
    # differ -- confirming the test itself is meaningful, not
    # vacuously true.
    #
    assert abs(extrema_midpoint_x - centroid_x) > 0.01

    box = compute_reference_autobox(cid3152_sdf)
    assert box.center[0] == pytest.approx(extrema_midpoint_x, abs=1e-6)
    assert box.center[0] != pytest.approx(centroid_x, abs=1e-6)


def test_autobox_size_is_extent_plus_2x_padding(cid3152_sdf):
    from rdkit import Chem

    mol = next(Chem.SDMolSupplier(str(cid3152_sdf), removeHs=False))
    conf = mol.GetConformer()
    xs = [conf.GetAtomPosition(i).x for i in range(mol.GetNumAtoms())]
    extent_x = max(xs) - min(xs)

    box = compute_reference_autobox(cid3152_sdf, padding=4.0)
    assert box.size[0] == pytest.approx(extent_x + 8.0, abs=1e-6)


def test_autobox_uses_all_atoms_including_hydrogens(cid3152_sdf):
    from rdkit import Chem

    heavy_only = next(Chem.SDMolSupplier(str(cid3152_sdf), removeHs=True))
    conf = heavy_only.GetConformer()
    xs = [conf.GetAtomPosition(i).x for i in range(heavy_only.GetNumAtoms())]
    heavy_only_extent_x = max(xs) - min(xs)

    #
    # padding=4.0 (default, well within the min/max box-size bounds)
    # -- subtract it back out to isolate the raw coordinate extent
    # before comparing against the heavy-atom-only envelope.
    #
    box = compute_reference_autobox(cid3152_sdf, padding=4.0)
    all_atom_extent_x = box.size[0] - 8.0
    #
    # Real molecule: at least one hydrogen extends further than the
    # heavy-atom-only envelope -- confirms hydrogens are genuinely
    # included, not silently dropped.
    #
    assert all_atom_extent_x > heavy_only_extent_x


def test_autobox_default_padding_is_4_angstrom(cid3152_sdf):
    box_default = compute_reference_autobox(cid3152_sdf)
    box_explicit = compute_reference_autobox(cid3152_sdf, padding=4.0)
    assert box_default.size == box_explicit.size


# ==========================================================
# Provenance
# ==========================================================


def test_autobox_provenance_populated(cid3152_sdf):
    box = compute_reference_autobox(cid3152_sdf, padding=3.5)
    assert box.provenance is not None
    assert box.provenance.mode == "reference_ligand"
    assert box.provenance.reference_path == cid3152_sdf
    assert box.provenance.reference_format == ".sdf"
    assert box.provenance.padding == 3.5
    assert box.provenance.computed_center == box.center
    assert box.provenance.computed_size == box.size


def test_explicit_box_has_no_provenance_by_default():
    from dock2md.docking_runner import DockingBox

    box = DockingBox(center=(0.0, 0.0, 0.0))
    assert box.provenance is None


# ==========================================================
# Per-format coordinate reading
# ==========================================================


def test_read_sdf_coordinates(cid3152_sdf):
    coords = read_reference_coordinates(cid3152_sdf)
    assert len(coords) == 57  # 28 heavy + 29 H, real CID 3152 fixture


def test_read_mol2_coordinates():
    coords = read_reference_coordinates(FIXTURES_DIR / "ligand_library" / "single_record.mol2")
    assert len(coords) > 0


def test_read_sd_extension_coordinates():
    """`.sd` (rDock's own reference-ligand convention) reads identically to `.sdf`."""
    coords = read_reference_coordinates(FIXTURES_DIR / "rdock" / "1YET_reference_ligand.sd")
    assert len(coords) > 0


def test_ligand_parser_accepts_sd_extension():
    """
    DD-097 regression: `LigandParser` (used for `--ligand`/`--crystal-
    ligand`/`--dock-ligand`) previously rejected `.sd` outright even
    though `read_reference_coordinates`/`discover_ligand_candidates`
    already accepted it -- a real gap found by `validate-docking`'s own
    real-binary smoke test against this exact fixture.
    """
    from dock2md.parser import LigandParser

    ligand = LigandParser().parse(FIXTURES_DIR / "rdock" / "1YET_reference_ligand.sd")
    assert ligand.atom_count > 0
    assert ligand.heavy_atom_count > 0


def test_read_pdb_coordinates():
    coords = read_reference_coordinates(FIXTURES_DIR / "box_reference" / "cid3152_ligand.pdb")
    assert len(coords) > 0


def test_read_unannotated_pdbqt_coordinates():
    """The key real finding: a coordinate-only read works on an UNANNOTATED PDBQT (no Meeko needed)."""

    coords = read_reference_coordinates(
        FIXTURES_DIR / "cid3152" / "cid3152_ligand_unannotated.pdbqt",
    )
    assert len(coords) == 28  # heavy atoms only, real united-atom PDBQT convention


# ==========================================================
# Rejection policy
# ==========================================================


def test_rejects_multi_record_mol2():
    with pytest.raises(DockingRunnerError, match="MOL2 records"):
        read_reference_coordinates(FIXTURES_DIR / "ligand_library" / "multi_record.mol2")


def test_rejects_multi_model_pdbqt():
    with pytest.raises(DockingRunnerError, match="MODEL records"):
        read_reference_coordinates(FIXTURES_DIR / "cid3152" / "cid3152_docking.pdbqt")


def test_rejects_salt_sdf():
    with pytest.raises(DockingRunnerError, match="disconnected fragments"):
        read_reference_coordinates(FIXTURES_DIR / "box_reference" / "salt.sdf")


def test_rejects_2d_only_sdf():
    with pytest.raises(DockingRunnerError, match="3D conformer"):
        read_reference_coordinates(FIXTURES_DIR / "box_reference" / "flat2d.sdf")


def test_rejects_smiles_reference():
    with pytest.raises(DockingRunnerError, match="SMILES/2D-only"):
        read_reference_coordinates(FIXTURES_DIR / "ligand_library" / "smiles_library.smi")


def test_rejects_unsupported_format(tmp_path):
    bogus = tmp_path / "reference.xyz"
    bogus.write_text("not a real format")
    with pytest.raises(DockingRunnerError, match="Unsupported"):
        read_reference_coordinates(bogus)


def test_rejects_box_too_small():
    with pytest.raises(DockingRunnerError, match=f"{MIN_BOX_DIMENSION}"):
        compute_reference_autobox(FIXTURES_DIR / "box_reference" / "methane.sdf", padding=1.0)


def test_rejects_box_too_large(cid3152_sdf):
    with pytest.raises(DockingRunnerError, match=f"{MAX_BOX_DIMENSION}"):
        compute_reference_autobox(cid3152_sdf, padding=50.0)


def test_box_bounds_never_silently_clamped(cid3152_sdf):
    """A rejected box must raise, never be silently resized to fit the bounds."""

    with pytest.raises(DockingRunnerError):
        box = compute_reference_autobox(cid3152_sdf, padding=50.0)
        # if we got here, it was silently clamped instead of rejected
        assert not any(s > MAX_BOX_DIMENSION for s in box.size)


# ==========================================================
# Explicit DockingBox: zero regression + universal bounds check
# ==========================================================


def test_explicit_box_default_size_unaffected():
    from dock2md.docking_runner import DockingBox

    box = DockingBox(center=(1.0, 2.0, 3.0))
    assert box.size == (20.0, 20.0, 20.0)


def test_explicit_box_also_rejects_out_of_range_size():
    from dock2md.docking_runner import DockingBox

    with pytest.raises(DockingRunnerError):
        DockingBox(center=(0.0, 0.0, 0.0), size=(100.0, 100.0, 100.0))
    with pytest.raises(DockingRunnerError):
        DockingBox(center=(0.0, 0.0, 0.0), size=(2.0, 2.0, 2.0))
