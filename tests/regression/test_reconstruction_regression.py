"""
Reconstruction regression tests for the established CID 3152 fixture.
Real RDKit chemistry throughout -- reconstruction is never mocked.

Established baseline (verified against the real fixture, not
assumed): protein 4997 atoms, ligand 57 atoms / 28 heavy atoms,
standalone `build` output MD5 c5c76dc946c6dc3d15c40253d351e698. A
mismatch here means investigate the regression, not update the
checksum.

DD-061B note: checksum intentionally changed because DD-061B adds
ligand CONECT records and corrects receptor element columns; chemistry
and coordinates are unchanged.

DD-180 note: the checksum changed a SECOND time, again deliberately and
again only after the same line-by-line investigation this docstring
demands. DD-180 moves the receptor element symbol into PDB columns 77-78,
where a column-addressed reader looks for it; DD-061B had corrected the
element's value but left it at the end of the line, which left 77-78 blank
and made the written complex unreadable by OpenBabel and therefore PLIP.

Evidence for that update, measured by building the same fixture with the
old and new writer and diffing the two outputs line by line:
c5c76dc946c6dc3d15c40253d351e698 -> 62a7fce3e6d7ba30e2b651bf6bf2ae22;
line count identical (5113 -> 5113); 1636 lines changed, which is exactly
the number of AutoDock-typed atoms in the fixture; ALL 1636 differ only in
columns 77-80, and ZERO differ anywhere else -- no coordinate, serial,
residue, chain or CONECT difference.

DD-375 note: the checksum changed a THIRD time (62a7fce3e6d7ba30e2b651bf6bf2ae22
-> c6cacf263970df4ac2aad2541b7429b7), again deliberately and again only after
a line-by-line diff of the old and new writer's output on this fixture: line
count identical; 10 lines differ, all of them ligand hydrogens (H30, H31, H39
to H44, H53, H54); ZERO differ outside the coordinate columns; the set of
coordinates among the 10 is identical (each hydrogen position still exists,
none is new). The exchange is within one parent atom: four ring CH2 pairs
(C6: H30/H31; C11, C12 and C16: H39 to H44) and one methoxy methyl pair
(H53/H54). For each CH2 the new assignment matches the signed volume
(neighbour 1, neighbour 2, H) of the reference SDF and the old one did not,
so the old output had the prochiral hydrogens exchanged (checked directly for
C6). The methyl hydrogens are equivalent by rotation. DD-375 rebuilds the hydrogens from the pose
instead of from the reference conformer's frame.

The checksum was deliberately updated from
06d664fda4e5bff6f460f9278430237e to c5c76dc946c6dc3d15c40253d351e698, for
one confirmed, evidence-backed reason -- not a silent drift. Verified via a
full line-by-line diff against the pre-DD-061B fixture
(`tests/fixtures/cid3152/expected_complex.pdb`) before updating: every
changed ATOM/HETATM line differs ONLY in its trailing element-column
field (e.g. receptor `OA`/`HD` -> real ` O`/` H`, DD-061A's confirmed
PDBQT-receptor element-column gap), and the file gains exactly 57 new
CONECT lines (one per ligand atom, DD-061A's confirmed missing-CONECT
gap) -- zero coordinate, serial, residue, or chain differences anywhere.
Chemistry reconstruction itself is unchanged; see DD-061A/DD-061B.
"""

from __future__ import annotations

import hashlib
import math

import pytest

from dock2md.chemistry import LigandComparator
from dock2md.engine import BuildEngine
from dock2md.models import Complex
from dock2md.parser import ComplexLigandParser, DockingPoseParser
from dock2md.utils import BuildConfig, BuildMode

EXPECTED_MD5 = "c6cacf263970df4ac2aad2541b7429b7"
EXPECTED_PROTEIN_ATOM_COUNT = 4997
EXPECTED_LIGAND_ATOM_COUNT = 57
EXPECTED_LIGAND_HEAVY_ATOM_COUNT = 28


def _build_config(cid3152_receptor, cid3152_docking, cid3152_ligand, tmp_path) -> BuildConfig:
    return BuildConfig(
        receptor=cid3152_receptor,
        docking=cid3152_docking,
        ligand=cid3152_ligand,
        output_directory=tmp_path,
        mode=BuildMode.MD,
    )


# ==========================================================
# A. Reconstruction regression
# ==========================================================


def test_reconstruct_returns_complex(cid3152_receptor, cid3152_docking, cid3152_ligand, tmp_path):
    config = _build_config(cid3152_receptor, cid3152_docking, cid3152_ligand, tmp_path)
    complex_obj = BuildEngine(config).reconstruct(1)
    assert isinstance(complex_obj, Complex)


def test_reconstruct_writes_zero_permanent_files(
    cid3152_receptor, cid3152_docking, cid3152_ligand, tmp_path,
):
    config = _build_config(cid3152_receptor, cid3152_docking, cid3152_ligand, tmp_path)
    BuildEngine(config).reconstruct(1)
    assert list(tmp_path.iterdir()) == []


def test_established_protein_and_ligand_atom_counts(
    cid3152_receptor, cid3152_docking, cid3152_ligand, tmp_path,
):
    config = _build_config(cid3152_receptor, cid3152_docking, cid3152_ligand, tmp_path)
    complex_obj = BuildEngine(config).reconstruct(1)

    assert complex_obj.protein.atom_count == EXPECTED_PROTEIN_ATOM_COUNT
    assert complex_obj.ligand.atom_count == EXPECTED_LIGAND_ATOM_COUNT
    assert complex_obj.ligand.heavy_atom_count == EXPECTED_LIGAND_HEAVY_ATOM_COUNT


def test_ligand_rdkit_molecule_exists(cid3152_receptor, cid3152_docking, cid3152_ligand, tmp_path):
    config = _build_config(cid3152_receptor, cid3152_docking, cid3152_ligand, tmp_path)
    complex_obj = BuildEngine(config).reconstruct(1)
    assert complex_obj.ligand.rdkit_mol is not None


def test_standalone_build_output_md5(cid3152_receptor, cid3152_docking, cid3152_ligand, tmp_path):
    config = BuildConfig(
        receptor=cid3152_receptor, docking=cid3152_docking, ligand=cid3152_ligand,
        output_directory=tmp_path, poses="1", mode=BuildMode.MD,
    )
    BuildEngine(config).run()

    output_file = tmp_path / "3152_pose1_complex.pdb"
    assert output_file.exists()

    digest = hashlib.md5(output_file.read_bytes()).hexdigest()
    assert digest == EXPECTED_MD5, (
        f"Reconstruction MD5 changed ({digest} != {EXPECTED_MD5}) -- "
        "investigate as a regression, do not update this checksum."
    )


# ==========================================================
# B. Atom mapping / coordinate transfer
# ==========================================================


def test_all_28_heavy_atoms_mapped_no_missing_atom_error(
    cid3152_receptor, cid3152_docking, cid3152_ligand, tmp_path,
):
    #
    # BuildEngine.reconstruct raises MissingHeavyAtomError if any
    # reference heavy atom can't be mapped to the docking pose -- a
    # successful, non-raising reconstruction with the established
    # 28-heavy-atom ligand IS the "all mapped" verification.
    #
    config = _build_config(cid3152_receptor, cid3152_docking, cid3152_ligand, tmp_path)
    complex_obj = BuildEngine(config).reconstruct(1)
    assert complex_obj.ligand.heavy_atom_count == EXPECTED_LIGAND_HEAVY_ATOM_COUNT


def test_reconstructed_ligand_rmsd_within_tolerance(
    cid3152_receptor, cid3152_docking, cid3152_ligand, cid3152_expected_complex, tmp_path,
):
    #
    # RMSD (via the same LigandComparator the `compare` CLI command
    # uses) between a freshly-reconstructed complex and the
    # established, MD5-verified expected complex -- exercising the
    # compare/RMSD code path specifically, distinct from the exact-
    # byte MD5 check above.
    #
    config = BuildConfig(
        receptor=cid3152_receptor, docking=cid3152_docking, ligand=cid3152_ligand,
        output_directory=tmp_path, poses="1", mode=BuildMode.MD,
    )
    BuildEngine(config).run()

    fresh_complex = tmp_path / "3152_pose1_complex.pdb"
    fresh_atoms = ComplexLigandParser().parse(fresh_complex)
    expected_atoms = ComplexLigandParser().parse(cid3152_expected_complex)

    result = LigandComparator.compare(expected_atoms, fresh_atoms)

    # Previously verified tolerance for "essentially exact pose
    # preservation" (see cli.py's own _rmsd_verdict threshold).
    assert result.rmsd < 0.1


# ==========================================================
# C. Visualization-mode reconstruction
# ==========================================================


def test_visualization_mode_succeeds_with_validation_enabled(
    cid3152_receptor, cid3152_docking, tmp_path,
):
    #
    # cid3152_docking.pdbqt's own raw ligand HETATM lines carry
    # residue_index=0 (this docking file's own PDBQT-writing
    # convention) -- ComplexValidator rejects residue_index < 1, and
    # visualization mode previously copied the docking pose's ligand
    # residue metadata verbatim, with no normalization. Without the
    # fix, this specific fixture fails validation entirely in
    # visualization mode, even though nothing about the pose itself is
    # actually invalid.
    #
    config = BuildConfig(
        receptor=cid3152_receptor, docking=cid3152_docking, ligand=None,
        output_directory=tmp_path, mode=BuildMode.VISUALIZATION,
    )
    complex_obj = BuildEngine(config).reconstruct(1)
    assert complex_obj.ligand.heavy_atom_count == EXPECTED_LIGAND_HEAVY_ATOM_COUNT


def test_visualization_mode_populates_atom_counts(
    cid3152_receptor, cid3152_docking, tmp_path,
):
    #
    # Visualization mode previously left Ligand.heavy_atom_count/
    # total_atom_count at their dataclass default (0), unlike
    # LigandParser (MD mode's reference-ligand path), which always
    # sets both. This docking pose has no hydrogens at all, so heavy
    # and total count are equal here.
    #
    config = BuildConfig(
        receptor=cid3152_receptor, docking=cid3152_docking, ligand=None,
        output_directory=tmp_path, mode=BuildMode.VISUALIZATION,
    )
    complex_obj = BuildEngine(config).reconstruct(1)

    assert complex_obj.ligand.heavy_atom_count == EXPECTED_LIGAND_HEAVY_ATOM_COUNT
    assert complex_obj.ligand.total_atom_count == len(complex_obj.ligand.atoms)


def test_visualization_mode_normalizes_ligand_residue_metadata(
    cid3152_receptor, cid3152_docking, tmp_path,
):
    #
    # Normalized to the same fixed placeholder values MD mode already
    # uses (LigandParser's own LIG/1/L), rather than whatever the
    # docking PDBQT's own ligand residue fields happened to contain.
    #
    config = BuildConfig(
        receptor=cid3152_receptor, docking=cid3152_docking, ligand=None,
        output_directory=tmp_path, mode=BuildMode.VISUALIZATION,
    )
    complex_obj = BuildEngine(config).reconstruct(1)

    for atom in complex_obj.ligand.atoms:
        assert atom.residue_name == "LIG"
        assert atom.residue_index == 1
        assert atom.chain_id == "L"


def test_visualization_mode_preserves_geometry_and_stays_heavy_atom_only(
    cid3152_receptor, cid3152_docking, tmp_path,
):
    #
    # The residue-metadata normalization must be metadata-only: no
    # coordinate change, no hydrogens added, no bonds/rdkit_mol
    # introduced. Visualization mode stays exactly what it is --
    # heavy-atom, docking-pose-derived reconstruction for structural
    # inspection -- never silently upgraded toward MD-mode chemistry.
    #
    raw_atoms = DockingPoseParser().parse(cid3152_docking, pose=1).atoms

    config = BuildConfig(
        receptor=cid3152_receptor, docking=cid3152_docking, ligand=None,
        output_directory=tmp_path, mode=BuildMode.VISUALIZATION,
    )
    complex_obj = BuildEngine(config).reconstruct(1)
    atoms = complex_obj.ligand.atoms

    assert len(atoms) == len(raw_atoms) == EXPECTED_LIGAND_HEAVY_ATOM_COUNT
    assert all(atom.element.upper() != "H" for atom in atoms)  # no hydrogens added
    assert complex_obj.ligand.bonds == []
    assert complex_obj.ligand.rdkit_mol is None

    sq = sum(
        (a.x - b.x) ** 2 + (a.y - b.y) ** 2 + (a.z - b.z) ** 2
        for a, b in zip(raw_atoms, atoms)
    )
    rmsd = math.sqrt(sq / len(atoms))
    assert rmsd == pytest.approx(0.0, abs=1e-9)
