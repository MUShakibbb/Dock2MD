"""Unit tests for AtomValidator and DD-215 (PDB signed residue sequence numbers)."""

import pytest
from dock2md.models import Atom
from dock2md.validator import AtomValidator


def _make_atom(
    index: int = 1,
    residue_index: int = 1,
    name: str = "CA",
    element: str = "C",
    residue_name: str = "ALA",
    chain_id: str = "A",
    x: float = 0.0,
    y: float = 0.0,
    z: float = 0.0,
) -> Atom:
    return Atom(
        index=index,
        name=name,
        element=element,
        residue_name=residue_name,
        residue_index=residue_index,
        chain_id=chain_id,
        x=x,
        y=y,
        z=z,
    )


def test_positive_residue_numbers_valid():
    validator = AtomValidator()
    for resnum in [1, 2, 42, 100, 9999]:
        atom = _make_atom(residue_index=resnum)
        result = validator.validate(atom)
        assert result.passed, f"Expected residue {resnum} to be valid, got errors: {result.errors}"


def test_residue_zero_valid():
    """DD-215: Crystallographic cloning/expression tags commonly use residue 0."""
    validator = AtomValidator()
    atom = _make_atom(residue_index=0)
    result = validator.validate(atom)
    assert result.passed, f"Expected residue 0 to be valid, got errors: {result.errors}"


def test_negative_residue_numbers_valid():
    """DD-215: PDB specification columns 23-26 support signed integers down to -999."""
    validator = AtomValidator()
    for resnum in [-1, -2, -10, -999]:
        atom = _make_atom(residue_index=resnum)
        result = validator.validate(atom)
        assert result.passed, f"Expected residue {resnum} to be valid, got errors: {result.errors}"


def test_out_of_bounds_residue_numbers_invalid():
    """Numbers outside PDB columns 23-26 (-999 to 9999) must be rejected."""
    validator = AtomValidator()
    for resnum in [-1000, -5000, 10000, 99999]:
        atom = _make_atom(residue_index=resnum)
        result = validator.validate(atom)
        assert not result.passed
        assert any("Invalid residue number" in err for err in result.errors)


@pytest.mark.parametrize("invalid_resnum", [1.5, -0.5, True, False, "1", None])
def test_non_integer_residue_numbers_invalid(invalid_resnum):
    validator = AtomValidator()
    atom = _make_atom(residue_index=invalid_resnum)
    result = validator.validate(atom)
    assert not result.passed
    assert any("Invalid residue number" in err for err in result.errors)


def test_atom_serial_remains_strictly_positive():
    """DD-215 scope boundary: Atom serial index check (index >= 1) must not be weakened."""
    validator = AtomValidator()
    for bad_index in [0, -1, -42]:
        atom = _make_atom(index=bad_index, residue_index=1)
        result = validator.validate(atom)
        assert not result.passed
        assert any("Atom serial must be positive" in err for err in result.errors)


def test_complex_validator_with_non_positive_residues():
    """ComplexValidator must accept complexes with residue 0 or negative residue numbering."""
    from dock2md.models import Complex, Protein, Ligand
    from dock2md.validator import ComplexValidator

    atoms_prot = [
        _make_atom(index=1, residue_index=-1, name="N", residue_name="GLY"),
        _make_atom(index=2, residue_index=0, name="CA", residue_name="SER"),
        _make_atom(index=3, residue_index=1, name="C", residue_name="ALA"),
    ]
    atoms_lig = [
        _make_atom(index=4, residue_index=1, name="C1", residue_name="LIG", chain_id="L", x=5.0),
    ]

    protein = Protein(
        filename="test.pdb",
        atoms=atoms_prot,
        pdb_lines=[],
        chain_ids=["A"],
        segment_count=1,
    )
    ligand = Ligand(
        filename="test_lig.sdf",
        name="test_lig",
        rdkit_mol=None,
        atoms=atoms_lig,
        bonds=[],
    )
    complex_obj = Complex(protein=protein, ligand=ligand)

    validator = ComplexValidator()
    result = validator.validate(complex_obj)
    assert result.passed, f"Expected complex with residue -1 and 0 to be valid, got: {result.errors}"


def test_6zk5_residue_zero_regression(tmp_path):
    """Regression test: 6ZK5 contains ASN A 0 (expression/cloning tag residue), previously rejected."""
    from pathlib import Path
    from dock2md.parser import ProteinParser
    from dock2md.validator import AtomValidator

    p_pdb = tmp_path / "6zk5_snippet.pdb"
    p_pdb.write_text(
        "ATOM      1  N   ASN A   0     -28.067  11.647  13.161  1.00 60.84      A    N  \n"
        "ATOM      2  CA  ASN A   0     -28.513  10.646  12.205  1.00 58.81      A    C  \n"
        "ATOM      3  C   ASN A   0     -27.832  10.839  10.852  1.00 60.25      A    C  \n"
        "ATOM      4  O   ASN A   0     -27.715  11.972  10.373  1.00 61.52      A    O  \n"
        "ATOM      5  CB  ASN A   0     -30.036  10.658  12.066  1.00 59.34      A    C  \n"
        "ATOM      6  CG  ASN A   0     -30.567   9.505  11.249  1.00 83.97      A    C  \n"
        "ATOM      7  OD1 ASN A   0     -30.384   8.326  11.587  1.00 78.63      A    O  \n"
        "ATOM      8  ND2 ASN A   0     -31.231   9.818  10.148  1.00 76.21      A    N  \n"
    )
    protein = ProteinParser().parse(p_pdb)
    validator = AtomValidator()
    for atom in protein.atoms:
        res = validator.validate(atom)
        assert res.passed, f"6ZK5 atom {atom.name} in residue 0 failed validation: {res.errors}"

    # Also test real full protein if present in benchmark data
    real_path = Path("/mnt/d/Research_works/Dock2MD/validation_f/stage1_pilot/6ZK5_IMH/6ZK5_IMH_protein.pdb")
    if real_path.exists():
        prot = ProteinParser().parse(real_path)
        for atom in prot.atoms:
            res = validator.validate(atom)
            assert res.passed, f"Real 6ZK5 atom {atom.name} res {atom.residue_index} failed: {res.errors}"


def test_7aa0_residue_zero_regression(tmp_path):
    """Regression test: 7AA0 contains MET A 0 (cloning tag residue), previously rejected."""
    from pathlib import Path
    from dock2md.parser import ProteinParser
    from dock2md.validator import AtomValidator

    p_pdb = tmp_path / "7aa0_snippet.pdb"
    p_pdb.write_text(
        "ATOM   2192  N   MET A   0      20.656 -34.756  26.456  1.00 57.28      B    N  \n"
        "ATOM   2193  CA  MET A   0      20.059 -34.192  25.201  1.00 58.14      B    C  \n"
        "ATOM   2194  C   MET A   0      19.888 -32.680  25.363  1.00 58.32      B    C  \n"
        "ATOM   2195  O   MET A   0      18.926 -32.258  26.009  1.00 67.17      B    O  \n"
        "ATOM   2196  CB  MET A   0      18.693 -34.833  24.911  1.00 54.39      B    C  \n"
    )
    protein = ProteinParser().parse(p_pdb)
    validator = AtomValidator()
    for atom in protein.atoms:
        res = validator.validate(atom)
        assert res.passed, f"7AA0 atom {atom.name} in residue 0 failed validation: {res.errors}"

    # Also test real full protein if present in benchmark data
    real_path = Path("/mnt/d/Research_works/Dock2MD/validation_f/stage1_pilot/7AA0_R6B/7AA0_R6B_protein.pdb")
    if real_path.exists():
        prot = ProteinParser().parse(real_path)
        for atom in prot.atoms:
            res = validator.validate(atom)
            assert res.passed, f"Real 7AA0 atom {atom.name} res {atom.residue_index} failed: {res.errors}"

