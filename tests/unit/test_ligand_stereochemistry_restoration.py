"""
tests/unit/test_ligand_stereochemistry_restoration.py

DD-217 regression suite: verifies template-anchored stereochemical transfer,
geometric chiral volume gating, and automorphism tie-breaking in
`dock2md reconstruct-ligand` and `dock2md prepare-complex`
(`ligand_chemistry_restoration.py`).

Covers:
1. Mathematical invariants of the normalized chiral volume gate (WR-02).
2. Clean typed exceptions (StereochemicalAmbiguityError, ChiralInversionError).
3. The 6 discovered Population A failure cases:
   - 1S3V_TQD: deposit enantiomer inversion -> raises ChiralInversionError (LER)
   - 7MGT_ZD4: phosphorus stereocentre -> 100% SMILES match, 0.0 A RMSD (CFS)
   - 7ROR_69X: phosphorus stereocentre -> 100% SMILES match, 0.0 A RMSD (CFS)
   - 7UAW_MF6: phosphorus stereocentre -> 100% SMILES match, 0.0 A RMSD (CFS)
   - 7UXS_OJC: macrocyclic phosphorus -> 100% SMILES match, 0.0 A RMSD (CFS)
   - 8FV9_80J: triphosphate phosphorus -> 100% SMILES match, 0.0 A RMSD (CFS)
4. Synthetic edge cases (near-planar geometry, inverted geometry, automorphism tie-breaking).
"""

from __future__ import annotations

import math
from pathlib import Path
import tempfile
import pytest
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

from dock2md.complex_preparation import _complete_ligand_hydrogens
from dock2md.exceptions import (
    CoordinateTransferError,
    Dock2MDError,
    StereochemicalAmbiguityError,
    ChiralInversionError,
)
from dock2md.ligand_chemistry_restoration import (
    compute_chiral_volume,
    restore_ligand_chemistry_from_complex,
)

CCD_CACHE = Path("/mnt/d/Research_works/Dock2MD/benchmark_data/validation_f/ccd/cache")
STAGE2_DIR = Path("/mnt/d/Research_works/Dock2MD/validation_f/stage2_production")


@pytest.mark.parametrize("hydrogen_position", [None, 0, 1, 3])
def test_restoration_preserves_heavy_atom_metadata(tmp_path, hydrogen_position):
    template = Chem.MolFromSmiles("CCO")
    coords = [(0.0, 0.0, 0.0), (1.5, 0.0, 0.0), (2.0, 1.3, 0.4)]  # not flat: a 2D reference is refused (DD-368)
    conf = Chem.Conformer(3)
    for index, xyz in enumerate(coords):
        conf.SetAtomPosition(index, xyz)
    template.AddConformer(conf)
    reference_path = tmp_path / "reference.sdf"
    Chem.MolToMolFile(template, str(reference_path))
    records = [("C1", "C", coords[0]), ("C2", "C", coords[1]), ("O1", "O", coords[2])]
    if hydrogen_position is not None:
        records.insert(hydrogen_position, ("H1", "H", (-0.7, 0.7, 0.0)))
    lines = [
        f"HETATM{serial:5d} {name:<4} LIG A 101    "
        f"{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}"
        f"{0.50 + serial / 100:6.2f}{serial * 2.0:6.2f}          {element:>2}\n"
        for serial, (name, element, xyz) in enumerate(records, 1)
    ]
    complex_path = tmp_path / "complex.pdb"
    complex_path.write_text("".join(lines) + "END\n", encoding="utf-8")
    result = restore_ligand_chemistry_from_complex(complex_path, reference_path, "LIG")
    expected = [(i, name, element, xyz) for i, (name, element, xyz) in enumerate(records, 1) if element != "H"]
    assert Chem.MolToSmiles(result) == Chem.MolToSmiles(template)
    assert result.GetNumAtoms() == 3
    for atom, (serial, name, element, xyz) in zip(result.GetAtoms(), expected):
        info = atom.GetPDBResidueInfo()
        assert atom.GetSymbol() == element
        assert info.GetName().strip() == name
        assert info.GetSerialNumber() == serial
        assert info.GetOccupancy() == pytest.approx(0.50 + serial / 100)
        assert info.GetTempFactor() == pytest.approx(serial * 2.0)
        assert info.GetResidueName() == "LIG"
        assert info.GetResidueNumber() == 101
        assert info.GetChainId() == "A"
        assert info.GetIsHeteroAtom()
        assert tuple(result.GetConformer().GetAtomPosition(atom.GetIdx())) == xyz


class TestChiralVolumeMath:
    """Mathematical and geometric invariants of the chiral volume gate (WR-02)."""

    def test_regular_tetrahedron_4_neighbors(self):
        """Ideal regular tetrahedron with 4 neighbors yields v_norm = 1/sqrt(2) ≈ 0.7071."""
        mol = Chem.MolFromSmiles("C(F)(Cl)(Br)I")
        conf = Chem.Conformer(5)
        coords = [
            (0.0, 0.0, 0.0),      # Center C
            (1.0, 1.0, 1.0),      # F
            (1.0, -1.0, -1.0),    # Cl
            (-1.0, 1.0, -1.0),    # Br
            (-1.0, -1.0, 1.0),    # I
        ]
        for i, (x, y, z) in enumerate(coords):
            conf.SetAtomPosition(i, (x, y, z))
        mol.AddConformer(conf)

        vol, v_norm = compute_chiral_volume(conf, 0, [1, 2, 3, 4])
        assert math.isclose(v_norm, 1.0 / math.sqrt(2.0), rel_tol=1e-4)
        assert vol > 0.0

    def test_regular_pyramid_3_neighbors(self):
        """Ideal regular pyramid with 3 neighbors yields v_norm = 4*sqrt(3)/9 ≈ 0.7698."""
        mol = Chem.MolFromSmiles("C(F)(Cl)Br")
        conf = Chem.Conformer(4)
        coords = [
            (0.0, 0.0, 0.0),      # Center C
            (1.0, 1.0, 1.0),      # F
            (1.0, -1.0, -1.0),    # Cl
            (-1.0, 1.0, -1.0),    # Br
        ]
        for i, (x, y, z) in enumerate(coords):
            conf.SetAtomPosition(i, (x, y, z))
        mol.AddConformer(conf)

        vol, v_norm = compute_chiral_volume(conf, 0, [1, 2, 3])
        assert math.isclose(v_norm, 4.0 * math.sqrt(3.0) / 9.0, rel_tol=1e-4)
        assert vol > 0.0

    def test_planar_geometry_yields_zero_volume(self):
        """Perfectly planar substituents yield v_norm = 0.0, below the 0.10 threshold."""
        mol = Chem.MolFromSmiles("C(F)(Cl)Br")
        conf = Chem.Conformer(4)
        coords = [
            (0.0, 0.0, 0.0),
            (1.0, 0.0, 0.0),
            (-0.5, math.sqrt(3) / 2.0, 0.0),
            (-0.5, -math.sqrt(3) / 2.0, 0.0),
        ]
        for i, (x, y, z) in enumerate(coords):
            conf.SetAtomPosition(i, (x, y, z))
        mol.AddConformer(conf)

        vol, v_norm = compute_chiral_volume(conf, 0, [1, 2, 3])
        assert math.isclose(vol, 0.0, abs_tol=1e-6)
        assert math.isclose(v_norm, 0.0, abs_tol=1e-6)
        assert abs(v_norm) < 0.10

    def test_z_reflection_inverts_sign(self):
        """Reflecting substituents across the z-plane exactly inverts v_norm sign."""
        mol = Chem.MolFromSmiles("C(F)(Cl)Br")
        conf1 = Chem.Conformer(4)
        conf2 = Chem.Conformer(4)
        coords1 = [
            (0.0, 0.0, 0.0),
            (1.0, 0.0, 0.5),
            (-0.5, math.sqrt(3) / 2.0, 0.5),
            (-0.5, -math.sqrt(3) / 2.0, 0.5),
        ]
        coords2 = [(x, y, -z) for (x, y, z) in coords1]
        for i, (x, y, z) in enumerate(coords1):
            conf1.SetAtomPosition(i, (x, y, z))
        for i, (x, y, z) in enumerate(coords2):
            conf2.SetAtomPosition(i, (x, y, z))
        mol.AddConformer(conf1)
        mol.AddConformer(conf2)

        _, v_norm1 = compute_chiral_volume(conf1, 0, [1, 2, 3])
        _, v_norm2 = compute_chiral_volume(conf2, 0, [1, 2, 3])
        assert math.isclose(v_norm1, -v_norm2, rel_tol=1e-4)

    def test_gaussian_coordinate_noise_stability(self):
        """Coordinate jitter (sigma=0.05 and 0.10 A) maintains |v_norm| >= 0.10 and stable sign."""
        mol = Chem.AddHs(Chem.MolFromSmiles("C[C@@H](O)C(=O)O"))
        AllChem.EmbedMolecule(mol, randomSeed=42)
        conf = mol.GetConformer()
        orig_coords = np.array([conf.GetAtomPosition(i) for i in range(mol.GetNumAtoms())])
        _, v_orig = compute_chiral_volume(conf, 1, [0, 2, 3])
        orig_sign = np.sign(v_orig)

        for sigma in [0.05, 0.10]:
            for seed in range(25):
                rng = np.random.RandomState(seed + int(sigma * 100))
                noise = rng.normal(0, sigma, orig_coords.shape)
                noisy_conf = Chem.Conformer(conf)
                for i, (x, y, z) in enumerate(orig_coords + noise):
                    noisy_conf.SetAtomPosition(i, (x, y, z))
                _, vn = compute_chiral_volume(noisy_conf, 1, [0, 2, 3])
                assert abs(vn) >= 0.10, f"sigma={sigma}, seed={seed} produced |v_norm|={abs(vn):.4f} < 0.10"
                assert np.sign(vn) == orig_sign, f"sigma={sigma}, seed={seed} inverted sign"


class TestGeometricAmbiguityGateSynthetic:
    """Synthetic tests verifying typed exception raising under DD-217."""

    def _build_test_files(self, tmp_path: Path, z_scale: float = 1.0, invert: bool = False):
        ref_mol = Chem.AddHs(Chem.MolFromSmiles("C[C@@H](O)C(=O)O"))  # (S)-lactic acid
        AllChem.EmbedMolecule(ref_mol, randomSeed=42)
        ref_path = tmp_path / "reference.sdf"
        Chem.MolToMolFile(ref_mol, str(ref_path))

        ref_conf = ref_mol.GetConformer()
        lines = []
        heavy_idx = 0
        for i, atom in enumerate(ref_mol.GetAtoms()):
            if atom.GetAtomicNum() == 1:
                continue
            pos = ref_conf.GetAtomPosition(i)
            z_coord = pos.z * z_scale
            if invert:
                z_coord = -z_coord
            atom_name = f"{atom.GetSymbol()}{heavy_idx + 1}"
            lines.append(
                f"HETATM{heavy_idx + 1:>5} {atom_name:<4} LIG A 101    "
                f"{pos.x:8.3f}{pos.y:8.3f}{z_coord:8.3f}"
                f"  1.00  0.00          {atom.GetSymbol():>2}\n"
            )
            heavy_idx += 1

        complex_path = tmp_path / "complex.pdb"
        complex_path.write_text("".join(lines) + "END\n")
        return complex_path, ref_path

    def test_faithful_coordinates_succeed(self, tmp_path: Path):
        """Faithful 3D coordinates reconstruct with 100% fidelity."""
        c_path, r_path = self._build_test_files(tmp_path, z_scale=1.0, invert=False)
        mol = restore_ligand_chemistry_from_complex(c_path, r_path, "LIG")
        mol_h = _complete_ligand_hydrogens(mol)

        ref_mol = Chem.SDMolSupplier(str(r_path), removeHs=False)[0]
        assert Chem.MolToSmiles(ref_mol, isomericSmiles=True) == Chem.MolToSmiles(mol_h, isomericSmiles=True)

    def test_flattened_coordinates_raise_stereochemical_ambiguity(self, tmp_path: Path):
        """Flattening z-coordinates to 0 (|v_norm| < 0.10) raises StereochemicalAmbiguityError."""
        c_path, r_path = self._build_test_files(tmp_path, z_scale=0.01, invert=False)
        with pytest.raises(StereochemicalAmbiguityError) as exc_info:
            restore_ligand_chemistry_from_complex(c_path, r_path, "LIG")
        assert issubclass(StereochemicalAmbiguityError, CoordinateTransferError)
        assert issubclass(CoordinateTransferError, Dock2MDError)
        assert "|v_norm| < 0.10" in str(exc_info.value)

    def test_inverted_coordinates_raise_chiral_inversion_error(self, tmp_path: Path):
        """Inverting coordinates raises ChiralInversionError without silent laundering."""
        c_path, r_path = self._build_test_files(tmp_path, z_scale=1.0, invert=True)
        with pytest.raises(ChiralInversionError) as exc_info:
            restore_ligand_chemistry_from_complex(c_path, r_path, "LIG")
        assert issubclass(ChiralInversionError, CoordinateTransferError)
        assert "invert" in str(exc_info.value).lower()

    def _build_from_smiles(
        self,
        tmp_path: Path,
        smiles: str,
        resname: str = "LIG",
        seed: int = 42,
    ):
        mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
        AllChem.EmbedMolecule(mol, randomSeed=seed)
        ref_path = tmp_path / f"{resname}_ref.sdf"
        Chem.MolToMolFile(mol, str(ref_path))

        lines = []
        heavy_idx = 0
        conf = mol.GetConformer()
        for i, atom in enumerate(mol.GetAtoms()):
            if atom.GetAtomicNum() == 1:
                continue
            pos = conf.GetAtomPosition(i)
            atom_name = f"{atom.GetSymbol()}{heavy_idx + 1}"
            lines.append(
                f"HETATM{heavy_idx + 1:>5} {atom_name:<4} {resname:<3} A 101    "
                f"{pos.x:8.3f}{pos.y:8.3f}{pos.z:8.3f}"
                f"  1.00  0.00          {atom.GetSymbol():>2}\n"
            )
            heavy_idx += 1

        complex_path = tmp_path / f"{resname}_complex.pdb"
        complex_path.write_text("".join(lines) + "END\n")
        return complex_path, ref_path, mol

    def test_quaternary_carbon_restoration(self, tmp_path: Path):
        """Quaternary carbon with 4 heavy neighbors reconstructs with exact coordinates."""
        c_path, r_path, ref_mol = self._build_from_smiles(tmp_path, "C[C@@](F)(Cl)Br")
        mol = restore_ligand_chemistry_from_complex(c_path, r_path, "LIG")
        mol_h = _complete_ligand_hydrogens(mol)

        assert Chem.MolToSmiles(Chem.RemoveHs(ref_mol), isomericSmiles=True) == Chem.MolToSmiles(
            Chem.RemoveHs(mol_h), isomericSmiles=True
        )
        # Verify exact coordinate preservation relative to PDB input coordinates
        from dock2md.ligand_chemistry_restoration import select_ligand_lines
        het_lines = select_ligand_lines(c_path.read_text(), "LIG")
        raw_lig = Chem.MolFromPDBBlock("".join(het_lines), sanitize=False, removeHs=False)
        raw_conf = raw_lig.GetConformer()
        res_conf = mol.GetConformer()
        for i in range(mol.GetNumAtoms()):
            p_res = np.array(res_conf.GetAtomPosition(i))
            p_raw = np.array(raw_conf.GetAtomPosition(i))
            assert np.linalg.norm(p_res - p_raw) < 1e-4

    def test_tertiary_carbon_implicit_h_restoration(self, tmp_path: Path):
        """Tertiary carbon with 3 heavy neighbors and 1 implicit H reconstructs faithfully."""
        c_path, r_path, ref_mol = self._build_from_smiles(tmp_path, "C[C@@H](F)Cl")
        mol = restore_ligand_chemistry_from_complex(c_path, r_path, "LIG")
        mol_h = _complete_ligand_hydrogens(mol)

        assert Chem.MolToSmiles(Chem.RemoveHs(ref_mol), isomericSmiles=True) == Chem.MolToSmiles(
            Chem.RemoveHs(mol_h), isomericSmiles=True
        )

    def test_stereogenic_phosphorus_chiral_phosphine_oxide(self, tmp_path: Path):
        """Chiral phosphine oxide (tetrahedral P) transfers coordinates and retains stereocentre."""
        c_path, r_path, ref_mol = self._build_from_smiles(tmp_path, "C[P@@](=O)(OC)SC")
        mol = restore_ligand_chemistry_from_complex(c_path, r_path, "LIG")
        mol_h = _complete_ligand_hydrogens(mol)

        assert Chem.MolToSmiles(Chem.RemoveHs(ref_mol), isomericSmiles=True) == Chem.MolToSmiles(
            Chem.RemoveHs(mol_h), isomericSmiles=True
        )

    def test_stereogenic_sulfur_chiral_sulfoxide(self, tmp_path: Path):
        """Chiral sulfoxide (pyramidal S with lone pair) transfers coordinates and retains stereocentre."""
        c_path, r_path, ref_mol = self._build_from_smiles(tmp_path, "C[S@@](=O)c1ccccc1")
        mol = restore_ligand_chemistry_from_complex(c_path, r_path, "LIG")
        mol_h = _complete_ligand_hydrogens(mol)

        assert Chem.MolToSmiles(Chem.RemoveHs(ref_mol), isomericSmiles=True) == Chem.MolToSmiles(
            Chem.RemoveHs(mol_h), isomericSmiles=True
        )

    def test_symmetric_ligand_automorphism_tie_breaking(self, tmp_path: Path):
        """Symmetric L-tartaric acid (C2 symmetry) selects the physical automorphism without inversion."""
        c_path, r_path, ref_mol = self._build_from_smiles(tmp_path, "O=C(O)[C@@H](O)[C@@H](O)C(=O)O")
        mol = restore_ligand_chemistry_from_complex(c_path, r_path, "LIG")
        mol_h = _complete_ligand_hydrogens(mol)

        assert Chem.MolToSmiles(Chem.RemoveHs(ref_mol), isomericSmiles=True) == Chem.MolToSmiles(
            Chem.RemoveHs(mol_h), isomericSmiles=True
        )

    def test_borderline_valid_stereocentre_success(self, tmp_path: Path):
        """Borderline stereocentre with |v_norm| ~ 0.150 (> 0.10) successfully passes without error."""
        c_path, r_path = self._build_test_files(tmp_path, z_scale=0.205, invert=False)
        mol = restore_ligand_chemistry_from_complex(c_path, r_path, "LIG")
        mol_h = _complete_ligand_hydrogens(mol)

        ref_mol = Chem.SDMolSupplier(str(r_path), removeHs=False)[0]
        assert Chem.MolToSmiles(ref_mol, isomericSmiles=True) == Chem.MolToSmiles(mol_h, isomericSmiles=True)

    def test_gaussian_coordinate_noise_perturbation(self, tmp_path: Path):
        """Crystallographic coordinate jitter (sigma=0.03 A) preserves unambiguous reconstruction."""
        ref_mol = Chem.AddHs(Chem.MolFromSmiles("C[C@@H](O)C(=O)O"))
        AllChem.EmbedMolecule(ref_mol, randomSeed=42)
        ref_path = tmp_path / "ref_lactic.sdf"
        Chem.MolToMolFile(ref_mol, str(ref_path))

        ref_conf = ref_mol.GetConformer()
        orig_coords = np.array([ref_conf.GetAtomPosition(i) for i in range(ref_mol.GetNumAtoms())])

        for sigma in [0.02, 0.03]:
            for seed in range(5):
                rng = np.random.RandomState(seed + int(sigma * 100))
                noise = rng.normal(0, sigma, orig_coords.shape)
                lines = []
                heavy_idx = 0
                for i, atom in enumerate(ref_mol.GetAtoms()):
                    if atom.GetAtomicNum() == 1:
                        continue
                    pos = orig_coords[i] + noise[i]
                    atom_name = f"{atom.GetSymbol()}{heavy_idx + 1}"
                    lines.append(
                        f"HETATM{heavy_idx + 1:>5} {atom_name:<4} LIG A 101    "
                        f"{pos[0]:8.3f}{pos[1]:8.3f}{pos[2]:8.3f}"
                        f"  1.00  0.00          {atom.GetSymbol():>2}\n"
                    )
                    heavy_idx += 1
                c_path = tmp_path / f"complex_{sigma}_{seed}.pdb"
                c_path.write_text("".join(lines) + "END\n")

                mol = restore_ligand_chemistry_from_complex(c_path, ref_path, "LIG")
                mol_h = _complete_ligand_hydrogens(mol)
                assert Chem.MolToSmiles(ref_mol, isomericSmiles=True) == Chem.MolToSmiles(
                    mol_h, isomericSmiles=True
                )


@pytest.mark.skipif(not CCD_CACHE.exists(), reason="wwPDB CCD cache not available on this system")
class TestDiscoveredPopulationACases:
    """Direct regression tests for all 6 discovered Population A complexes."""

    def test_1s3v_tqd_deposit_inversion_raises_chiral_inversion_error(self):
        """1S3V_TQD crystal deposit has (S, R) coordinates vs CCD ideal (R, S).

        Must loudly raise ChiralInversionError (LER), never silently launder.
        """
        sys_id = "1S3V_TQD"
        pdb_id, ccd_id = sys_id.split("_")
        c_pdb = STAGE2_DIR / sys_id / f"{sys_id}_complex_input.pdb"
        ccd_sdf = CCD_CACHE / f"{ccd_id}_ideal.sdf"

        with pytest.raises(ChiralInversionError) as exc_info:
            restore_ligand_chemistry_from_complex(c_pdb, ccd_sdf, f"Z:{ccd_id}:1")
        assert "invert" in str(exc_info.value).lower()

    @pytest.mark.parametrize(
        "sys_id,expected_atoms",
        [
            ("7MGT_ZD4", 42),
            ("7ROR_69X", 58),
            ("7UAW_MF6", 56),
            ("7UXS_OJC", 56),
            ("8FV9_80J", 44),
        ],
    )
    def test_phosphate_cases_pass_with_exact_smiles_and_zero_coordinate_deviation(
        self, sys_id: str, expected_atoms: int
    ):
        """The 5 phosphorus failure cases resolve via automorphism tie-breaking and pass CFS."""
        pdb_id, ccd_id = sys_id.split("_")
        c_pdb = STAGE2_DIR / sys_id / f"{sys_id}_complex_input.pdb"
        ccd_sdf = CCD_CACHE / f"{ccd_id}_ideal.sdf"

        mol = restore_ligand_chemistry_from_complex(c_pdb, ccd_sdf, f"Z:{ccd_id}:1")
        mol_h = _complete_ligand_hydrogens(mol)

        ref_mol = Chem.SDMolSupplier(str(ccd_sdf), removeHs=False)[0]
        assert Chem.MolToSmiles(ref_mol, isomericSmiles=True) == Chem.MolToSmiles(mol_h, isomericSmiles=True)
        assert mol_h.GetNumAtoms() == expected_atoms

        # Verify exact coordinate transfer against complex PDB
        from dock2md.ligand_chemistry_restoration import select_ligand_lines
        het_lines = select_ligand_lines(c_pdb.read_text(), f"Z:{ccd_id}:1")
        raw_lig = Chem.MolFromPDBBlock("".join(het_lines), sanitize=False, removeHs=False)
        raw_conf = raw_lig.GetConformer()
        res_conf = mol.GetConformer()

        max_dev = 0.0
        for i in range(mol.GetNumAtoms()):
            p_res = np.array(res_conf.GetAtomPosition(i))
            p_raw = np.array(raw_conf.GetAtomPosition(i))
            dev = float(np.linalg.norm(p_res - p_raw))
            max_dev = max(max_dev, dev)

        assert max_dev < 1e-4, f"Coordinate deviation {max_dev:.6f} exceeds tolerance on {sys_id}"


# ------------------------------------------------------------------------------
# DD-242 on the DD-217 path: pseudo-asymmetric ring centres (9DP5_IHP)
# ------------------------------------------------------------------------------

def _write_ref_and_complex(tmp_path: Path, ref_smiles: str, pose_smiles: str):
    ref = Chem.AddHs(Chem.MolFromSmiles(ref_smiles))
    AllChem.EmbedMolecule(ref, randomSeed=42)
    ref_path = tmp_path / "ref.sdf"
    writer = Chem.SDWriter(str(ref_path))
    writer.write(ref)
    writer.close()
    pose = Chem.AddHs(Chem.MolFromSmiles(pose_smiles))
    AllChem.EmbedMolecule(pose, randomSeed=7)
    complex_path = tmp_path / "complex.pdb"
    Chem.MolToPDBFile(pose, str(complex_path))
    return complex_path, ref_path


_INOSITOL_A = "O[C@H]1[C@H](O)[C@H](O)[C@H](O)[C@H](O)[C@H]1O"


@pytest.mark.parametrize("other", [
    "O[C@H]1[C@H](O)[C@H](O)[C@H](O)[C@H](O)[C@@H]1O",
    "O[C@H]1[C@H](O)[C@H](O)[C@H](O)[C@@H](O)[C@@H]1O",
])
def test_a_different_inositol_diastereomer_is_refused(tmp_path: Path, other: str):
    """Inositol ring centres are pseudo-asymmetric. The per-centre DD-217
    count never judged them, so every one of the 72 ordered pairs of distinct
    inositol stereoisomers exited 0 (Validation F P-tmpl: 9DP5_IHP)."""
    complex_path, ref_path = _write_ref_and_complex(tmp_path, _INOSITOL_A, other)
    with pytest.raises(ChiralInversionError):
        restore_ligand_chemistry_from_complex(complex_path, ref_path, ligand_resname="UNL")


def test_the_same_inositol_stereoisomer_is_accepted(tmp_path: Path):
    complex_path, ref_path = _write_ref_and_complex(tmp_path, _INOSITOL_A, _INOSITOL_A)
    restore_ligand_chemistry_from_complex(complex_path, ref_path, ligand_resname="UNL")
