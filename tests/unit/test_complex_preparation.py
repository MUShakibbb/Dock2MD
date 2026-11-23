"""
Unit tests for `dock2md prepare-complex` (`complex_preparation.py`).

Real, RDKit-embedded chemistry throughout -- no synthetic/hand-built
bond tables -- covering:

* the happy path: a real complex's heavy-atom-only ligand coordinates,
  paired with a chemically complete reference SDF, produces a single
  output PDB with the protein preserved verbatim and the ligand
  restored with explicit hydrogens under the SAME residue identity as
  the heavy atoms (the real defect found and fixed during
  implementation -- `Chem.AddHs` alone leaves new hydrogens with no
  PDB residue info at all).
* the CHARMM-GUI-style `--ligand-resname` selection path (ligand
  written as plain ATOM records, not HETATM).
* missing-file errors for both `--complex` and `--reference-ligand`.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from dock2md.complex_preparation import ComplexPreparationError, prepare_complex
from dock2md.ligand_chemistry_restoration import LigandDetectionError, detect_ligand_residue

_MOL_WITH_H = Chem.AddHs(Chem.MolFromSmiles("CCO"))
AllChem.EmbedMolecule(_MOL_WITH_H, randomSeed=1)
_MOL_HEAVY = Chem.RemoveHs(_MOL_WITH_H)


def _write_reference_sdf(path: Path) -> None:
    path.write_text(Chem.MolToMolBlock(_MOL_WITH_H) + "$$$$\n", encoding="utf-8")


def _heavy_atom_pdb_lines() -> list[str]:
    """
    Real, fixed-width PDB column positions (record 1-6, serial 7-11,
    atom name 13-16, resName 18-20, chainID 22, resSeq 23-26,
    coordinates 31-54, element 77-78) -- required for RDKit's
    `Chem.MolFromPDBBlock` to correctly perceive bonds from distance;
    loosely-formatted hand-built lines silently produce a bondless
    mol and a downstream "No matching found" from
    `AssignBondOrdersFromTemplate`.
    """

    conformer = _MOL_HEAVY.GetConformer()
    lines = []
    for i, atom in enumerate(_MOL_HEAVY.GetAtoms()):
        pos = conformer.GetAtomPosition(i)
        atom_name = f"{atom.GetSymbol()}{i + 1}"
        lines.append(
            f"HETATM{i + 1:>5} {atom_name:<4} LIG A 201    "
            f"{pos.x:8.3f}{pos.y:8.3f}{pos.z:8.3f}"
            f"  1.00  0.00          {atom.GetSymbol():>2}\n"
        )
    return lines


def _write_complex_pdb(path: Path, ligand_record_type: str = "HETATM", ligand_resname: str = "LIG") -> None:
    protein_lines = [
        "ATOM      1  N   ALA A   1      11.104  13.207   2.100  1.00 20.00           N\n",
        "ATOM      2  CA  ALA A   1      12.560  13.207   2.100  1.00 20.00           C\n",
    ]
    ligand_lines = [
        line.replace("HETATM", ligand_record_type.ljust(6)).replace("LIG", ligand_resname.ljust(3)[:3])
        for line in _heavy_atom_pdb_lines()
    ]
    path.write_text("".join(protein_lines) + "".join(ligand_lines) + "END\n", encoding="utf-8")


class TestPrepareComplexHappyPath:
    def test_restores_chemistry_and_preserves_protein(self, tmp_path: Path):
        complex_path = tmp_path / "complex.pdb"
        reference_path = tmp_path / "reference.sdf"
        output_path = tmp_path / "prepared.pdb"

        _write_complex_pdb(complex_path)
        _write_reference_sdf(reference_path)

        result = prepare_complex(complex_path, reference_path, output_path)

        assert result == output_path
        text = output_path.read_text()

        # Protein records preserved verbatim.
        assert "ATOM      1  N   ALA A   1" in text
        assert "ATOM      2  CA  ALA A   1" in text

        lines = text.splitlines()
        ligand_lines = [l for l in lines if l.startswith("HETATM")]
        heavy_count = _MOL_HEAVY.GetNumAtoms()
        hydrogen_count = _MOL_WITH_H.GetNumAtoms() - heavy_count

        # Explicit hydrogens were added (DD-083-style requirement for
        # an "MD-standard" complex).
        assert sum(1 for l in ligand_lines if l[76:78].strip() == "H") == hydrogen_count

        # The real defect found during implementation: every added
        # hydrogen must carry the SAME residue identity as the heavy
        # atoms, not RDKit's default blank "UNL" residue.
        for line in ligand_lines:
            assert line[17:20].strip() == "LIG"
            assert line[21] == "A"

    def test_ligand_resname_selection_for_atom_typed_ligand(self, tmp_path: Path):
        complex_path = tmp_path / "complex.pdb"
        reference_path = tmp_path / "reference.sdf"
        output_path = tmp_path / "prepared.pdb"

        _write_complex_pdb(complex_path, ligand_record_type="ATOM", ligand_resname="LIG")
        _write_reference_sdf(reference_path)

        result = prepare_complex(complex_path, reference_path, output_path, ligand_resname="LIG")

        text = result.read_text()
        lines = text.splitlines()
        assert "ATOM      1  N   ALA A   1" in text
        # Only one terminal END record, not one mid-file plus one at
        # the end (a real defect found while implementing this test).
        assert sum(1 for l in lines if l.startswith("END")) == 1
        assert lines[-1].startswith("END")
        ligand_lines = [l for l in lines if l[17:20].strip() == "LIG"]
        assert len(ligand_lines) == _MOL_WITH_H.GetNumAtoms()


class TestLigandAutoDetection:
    def test_single_candidate_detected_automatically(self, tmp_path: Path):
        complex_path = tmp_path / "complex.pdb"
        reference_path = tmp_path / "reference.sdf"
        output_path = tmp_path / "prepared.pdb"

        _write_complex_pdb(complex_path)
        _write_reference_sdf(reference_path)

        # No --ligand-resname given at all -- must still succeed via
        # auto-detection (the fixture's one HETATM residue, "LIG",
        # isn't a standard amino acid/metal/cofactor/water).
        result = prepare_complex(complex_path, reference_path, output_path)
        assert result.exists()

    def test_detect_ligand_residue_returns_resname_chain_residue(self, tmp_path: Path):
        complex_path = tmp_path / "complex.pdb"
        _write_complex_pdb(complex_path)

        resname, chain, resid = detect_ligand_residue(complex_path)

        assert (resname, chain, resid) == ("LIG", "A", 201)

    def test_multiple_candidates_raises_actionable_error(self, tmp_path: Path):
        # DD-107: detection now delegates to `identify_receptor_bound_
        # ligand` (DD-054D) -- its own 24-test suite
        # (test_receptor_ligand_extraction.py) already covers the
        # exclusion/covalent-link/multi-MODEL rigor in depth; this just
        # confirms the delegation and error-wrapping.
        # ZZZ (not a real PDB ligand code, not in PLIP's biolip_list)
        # deliberately used as the confounder rather than a common
        # crystallization additive like SO4/GOL/EDO -- those are all
        # correctly excluded by the DD-107 detector, which would make
        # this fixture non-ambiguous and defeat the test's own purpose.
        complex_path = tmp_path / "complex.pdb"
        complex_path.write_text(
            "ATOM      1  N   ALA A   1      11.104  13.207   2.100  1.00 20.00           N\n"
            "HETATM    2  C1  JZ4 A 167       1.000   1.000   1.000  1.00  0.00           C\n"
            "HETATM    3  C1  ZZZ A 301       2.000   2.000   2.000  1.00  0.00           C\n"
        )

        with pytest.raises(LigandDetectionError, match="Multiple possible ligand candidates found"):
            detect_ligand_residue(complex_path)

    def test_no_candidate_raises_actionable_error(self, tmp_path: Path):
        complex_path = tmp_path / "complex.pdb"
        complex_path.write_text("ATOM      1  N   ALA A   1      11.104  13.207   2.100  1.00 20.00           N\n")

        with pytest.raises(LigandDetectionError, match="No automatic ligand candidate found"):
            detect_ligand_residue(complex_path)

    def test_water_and_standard_residues_excluded_from_candidates(self, tmp_path: Path):
        complex_path = tmp_path / "complex.pdb"
        complex_path.write_text(
            "ATOM      1  N   ALA A   1      11.104  13.207   2.100  1.00 20.00           N\n"
            "HETATM    2  O   HOH A 301       2.000   2.000   2.000  1.00  0.00           O\n"
            "HETATM    3 ZN   ZN  A 302       3.000   3.000   3.000  1.00  0.00          ZN\n"
            "HETATM    4  C1  JZ4 A 167       1.000   1.000   1.000  1.00  0.00           C\n"
        )

        resname, chain, resid = detect_ligand_residue(complex_path)
        assert (resname, chain, resid) == ("JZ4", "A", 167)

    def test_explicit_ligand_resname_skips_detection(self, tmp_path: Path):
        # Multiple real candidates in the file, but an explicit
        # --ligand-resname must bypass detection entirely rather than
        # raising the "multiple candidates" error.
        complex_path = tmp_path / "complex.pdb"
        reference_path = tmp_path / "reference.sdf"
        output_path = tmp_path / "prepared.pdb"

        _write_complex_pdb(complex_path)
        extra_hetatm = "HETATM  100  S   SO4 A 301       9.000   9.000   9.000  1.00  0.00           S\n"
        complex_path.write_text(
            complex_path.read_text().replace("END\n", extra_hetatm + "END\n"), encoding="utf-8",
        )
        _write_reference_sdf(reference_path)

        result = prepare_complex(complex_path, reference_path, output_path, ligand_resname="LIG")
        assert result.exists()


class TestPrepareComplexErrors:
    def test_missing_complex_file_raises(self, tmp_path: Path):
        reference_path = tmp_path / "reference.sdf"
        _write_reference_sdf(reference_path)

        with pytest.raises(ComplexPreparationError, match="Complex not found"):
            prepare_complex(tmp_path / "nope.pdb", reference_path, tmp_path / "out.pdb")

    def test_missing_reference_ligand_raises(self, tmp_path: Path):
        complex_path = tmp_path / "complex.pdb"
        _write_complex_pdb(complex_path)

        with pytest.raises(ComplexPreparationError, match="Reference ligand not found"):
            prepare_complex(complex_path, tmp_path / "nope.sdf", tmp_path / "out.pdb")

    def test_mismatched_reference_chemistry_raises_actionable_error(self, tmp_path: Path):
        complex_path = tmp_path / "complex.pdb"
        reference_path = tmp_path / "reference.sdf"

        _write_complex_pdb(complex_path)
        # A reference ligand with a different heavy-atom count than the
        # complex's own ligand -- AssignBondOrdersFromTemplate cannot
        # match it, and this must surface as a clear, actionable error,
        # not a raw RDKit exception.
        unrelated = Chem.AddHs(Chem.MolFromSmiles("c1ccccc1"))
        AllChem.EmbedMolecule(unrelated, randomSeed=1)
        reference_path.write_text(Chem.MolToMolBlock(unrelated) + "$$$$\n", encoding="utf-8")

        with pytest.raises(ComplexPreparationError, match="Could not restore ligand chemistry"):
            prepare_complex(complex_path, reference_path, tmp_path / "out.pdb")
