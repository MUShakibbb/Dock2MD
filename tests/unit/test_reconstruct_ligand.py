"""
Standalone ligand reconstruction -- `dock2md reconstruct-ligand` and
`prepare-complex --write-ligand`.

The capability already existed: `prepare_complex` built exactly this
molecule internally and then merged it into a complex, and nothing ever
wrote it out. `ligand_chemistry_restoration.py`'s own docstring
anticipated the use ("stands on its own for inspection and for external
submission, e.g. CGenFF web-service upload") years before there was a way
to do it.

What these tests pin is the property that makes the exposure worth having:
the ligand written for external parameterization is THE SAME MOLECULE
that goes into the complex, and its formal charge is whatever the
reference says -- never re-perceived from geometry, because a benchmark
whose variable IS the protonation state cannot survive a pipeline that
quietly re-decides it.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.complex_preparation import (
    ComplexPreparationError,
    prepare_complex,
    reconstruct_ligand,
    write_reconstructed_ligand,
)


# A small real molecule with a site that can be neutral or anionic:
# 4-nitrophenol, whose phenol proton is the whole point.
NEUTRAL_SMILES = "Oc1ccc(cc1)[N+](=O)[O-]"
ANION_SMILES = "[O-]c1ccc(cc1)[N+](=O)[O-]"


def _reference_sdf(tmp_path: Path, smiles: str, name: str) -> Path:
    from rdkit import Chem
    from rdkit.Chem import AllChem

    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMolecule(mol, randomSeed=0xF00D)
    path = tmp_path / f"{name}.sdf"
    Chem.MolToMolFile(mol, str(path))
    return path


def _complex_pdb(tmp_path: Path, reference: Path, resname: str = "LIG") -> Path:
    """A minimal protein + the reference's heavy atoms as HETATM."""
    from rdkit import Chem

    mol = Chem.RemoveHs(Chem.MolFromMolFile(str(reference), removeHs=False))
    conf = mol.GetConformer()
    lines = [
        "ATOM      1  N   ALA A   1      30.000  30.000  30.000  1.00  0.00           N",
        "ATOM      2  CA  ALA A   1      31.000  30.000  30.000  1.00  0.00           C",
        "ATOM      3  C   ALA A   1      32.000  30.000  30.000  1.00  0.00           C",
        "ATOM      4  O   ALA A   1      33.000  30.000  30.000  1.00  0.00           O",
    ]
    counts: dict[str, int] = {}
    for i, atom in enumerate(mol.GetAtoms()):
        el = atom.GetSymbol()
        counts[el] = counts.get(el, 0) + 1
        pos = conf.GetAtomPosition(i)
        lines.append(
            f"HETATM{900 + i:>5} {el}{counts[el]:<3}{resname:>4} A 401    "
            f"{pos.x:8.3f}{pos.y:8.3f}{pos.z:8.3f}  1.00  0.00          {el:>2}"
        )
    path = tmp_path / "complex.pdb"
    path.write_text("\n".join(lines) + "\nEND\n", encoding="utf-8")
    return path


# ----------------------------------------------------------------------
# The property the exposure exists for
# ----------------------------------------------------------------------

def test_the_reference_decides_the_charge_not_the_geometry(tmp_path):
    """
    Same coordinates, two references, two charges. If geometry were
    consulted the two would collapse to one answer -- and a benchmark
    whose variable is protonation would measure nothing.
    """
    from rdkit import Chem

    neutral_ref = _reference_sdf(tmp_path, NEUTRAL_SMILES, "neutral")
    anion_ref = _reference_sdf(tmp_path, ANION_SMILES, "anion")
    complex_pdb = _complex_pdb(tmp_path, neutral_ref)

    neutral = reconstruct_ligand(complex_pdb, neutral_ref)
    anion = reconstruct_ligand(complex_pdb, anion_ref)

    assert Chem.GetFormalCharge(neutral) == 0
    assert Chem.GetFormalCharge(anion) == -1, (
        "the reference's formal charge must survive into the reconstructed "
        "ligand -- this is the entire chemistry-fidelity lever"
    )


def test_heavy_atoms_come_from_the_complex_not_the_reference(tmp_path):
    """The reference supplies chemistry; the POSE is the complex's own."""
    import numpy as np
    from rdkit import Chem

    reference = _reference_sdf(tmp_path, NEUTRAL_SMILES, "ref")
    complex_pdb = _complex_pdb(tmp_path, reference)

    mol = reconstruct_ligand(complex_pdb, reference)
    heavy = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() != 1]
    conf = mol.GetConformer()

    from_complex = []
    for line in complex_pdb.read_text().splitlines():
        if line.startswith("HETATM"):
            from_complex.append(
                np.array([float(line[30:38]), float(line[38:46]),
                          float(line[46:54])])
            )
    assert len(heavy) == len(from_complex)
    for idx, expected in zip(heavy, from_complex):
        pos = conf.GetAtomPosition(idx)
        assert np.linalg.norm(np.array([pos.x, pos.y, pos.z]) - expected) < 1e-3


def test_the_written_ligand_is_the_one_that_goes_into_the_complex(tmp_path):
    """
    The reason `--write-ligand` shares `prepare_complex`'s code path: what
    you parameterize externally and what you simulate must be the same
    molecule.
    """
    from rdkit import Chem

    reference = _reference_sdf(tmp_path, ANION_SMILES, "ref")
    complex_pdb = _complex_pdb(tmp_path, reference)

    standalone = reconstruct_ligand(complex_pdb, reference)
    prepared = prepare_complex(
        complex_path=complex_pdb, reference_ligand_path=reference,
        output_path=tmp_path / "prepared.pdb",
    )

    in_complex = [
        line for line in Path(prepared).read_text().splitlines()
        if line.startswith("HETATM")
    ]
    assert len(in_complex) == standalone.GetNumAtoms(), (
        "the complex's ligand and the standalone ligand must have the same "
        "atom count -- they are meant to be the same molecule"
    )
    assert Chem.GetFormalCharge(standalone) == -1


# ----------------------------------------------------------------------
# Writing
# ----------------------------------------------------------------------

def test_sdf_round_trips_the_formal_charge(tmp_path):
    from rdkit import Chem

    reference = _reference_sdf(tmp_path, ANION_SMILES, "ref")
    complex_pdb = _complex_pdb(tmp_path, reference)
    out = write_reconstructed_ligand(
        reconstruct_ligand(complex_pdb, reference), tmp_path / "out.sdf",
    )
    assert Chem.GetFormalCharge(
        Chem.MolFromMolFile(str(out), removeHs=False)
    ) == -1, "an SDF that loses the charge is useless for parameterization"


def test_pdb_output_is_allowed_but_is_the_lossy_one(tmp_path):
    reference = _reference_sdf(tmp_path, ANION_SMILES, "ref")
    complex_pdb = _complex_pdb(tmp_path, reference)
    out = write_reconstructed_ligand(
        reconstruct_ligand(complex_pdb, reference), tmp_path / "out.pdb",
    )
    assert out.is_file()
    assert "HETATM" in out.read_text() or "ATOM" in out.read_text()


def test_an_unknown_extension_is_refused_rather_than_guessed(tmp_path):
    reference = _reference_sdf(tmp_path, NEUTRAL_SMILES, "ref")
    complex_pdb = _complex_pdb(tmp_path, reference)
    with pytest.raises(ComplexPreparationError) as excinfo:
        write_reconstructed_ligand(
            reconstruct_ligand(complex_pdb, reference), tmp_path / "out.mol2",
        )
    assert ".sdf" in str(excinfo.value)


# ----------------------------------------------------------------------
# Refusals: typed, readable, and naming what was actually used
# ----------------------------------------------------------------------

def test_a_missing_reference_file_is_a_typed_refusal_not_an_oserror(tmp_path):
    """#480: RDKit raises a bare OSError for a missing .sdf; that must not escape."""
    from dock2md.ligand_chemistry_restoration import LigandDetectionError

    reference = _reference_sdf(tmp_path, NEUTRAL_SMILES, "ref")
    complex_pdb = _complex_pdb(tmp_path, reference)
    missing = tmp_path / "nonexistent.sdf"

    with pytest.raises(LigandDetectionError) as excinfo:
        reconstruct_ligand(complex_pdb, missing)
    assert "nonexistent.sdf" in str(excinfo.value)
    assert "does not exist" in str(excinfo.value)


def test_a_directory_given_as_reference_is_a_typed_refusal(tmp_path):
    from dock2md.ligand_chemistry_restoration import LigandDetectionError

    reference = _reference_sdf(tmp_path, NEUTRAL_SMILES, "ref")
    complex_pdb = _complex_pdb(tmp_path, reference)
    folder = tmp_path / "folder.sdf"
    folder.mkdir()

    with pytest.raises(LigandDetectionError):
        reconstruct_ligand(complex_pdb, folder)


def test_cli_missing_reference_prints_no_traceback_and_fails(
    tmp_path, capsys, caplog, monkeypatch,
):
    """The CLI exit is non-zero and the output has no Python traceback."""
    import sys

    from dock2md.cli import main

    reference = _reference_sdf(tmp_path, NEUTRAL_SMILES, "ref")
    complex_pdb = _complex_pdb(tmp_path, reference)
    monkeypatch.setattr(sys, "argv", [
        "dock2md", "reconstruct-ligand", "-c", str(complex_pdb),
        "-l", str(tmp_path / "nonexistent.sdf"), "-o", str(tmp_path / "out.sdf"),
    ])
    code = main()
    captured = capsys.readouterr()
    shown = captured.out + captured.err + caplog.text
    assert code != 0
    assert "Traceback" not in shown
    assert "nonexistent.sdf" in shown


def test_refusal_without_ligand_resname_names_the_detected_residue(tmp_path):
    """#481: with no --ligand-resname the message must not say 'None'."""
    from dock2md.ligand_chemistry_restoration import CoordinateTransferError

    reference = _reference_sdf(tmp_path, NEUTRAL_SMILES, "ref")
    complex_pdb = _complex_pdb(tmp_path, reference, resname="LIG")
    other = _reference_sdf(tmp_path, "CCCCCCCC", "other")

    with pytest.raises(CoordinateTransferError) as excinfo:
        reconstruct_ligand(complex_pdb, other)
    message = str(excinfo.value)
    assert "'None'" not in message
    assert "'LIG'" in message


def test_refusal_with_ligand_resname_still_echoes_the_selector(tmp_path):
    from dock2md.ligand_chemistry_restoration import CoordinateTransferError

    reference = _reference_sdf(tmp_path, NEUTRAL_SMILES, "ref")
    complex_pdb = _complex_pdb(tmp_path, reference, resname="LIG")
    other = _reference_sdf(tmp_path, "CCCCCCCC", "other")

    with pytest.raises(CoordinateTransferError) as excinfo:
        reconstruct_ligand(complex_pdb, other, "A:LIG:401")
    # An explicit selector is echoed as given, not rewritten to the residue name.
    assert "'A:LIG:401'" in str(excinfo.value)


def test_geometry_path_refusal_names_the_detected_residue(tmp_path):
    """#481, template-free path: no ligand_resname must not print 'None'."""
    from dock2md.ligand_chemistry_restoration import (
        LigandDetectionError,
        restore_ligand_chemistry_from_complex_via_geometry,
    )

    reference = _reference_sdf(tmp_path, NEUTRAL_SMILES, "ref")
    complex_pdb = _complex_pdb(tmp_path, reference, resname="LIG")
    text = complex_pdb.read_text(encoding="utf-8")
    # Strip every HETATM so the "no records" refusal fires without a selector.
    complex_pdb.write_text(
        "".join(l for l in text.splitlines(keepends=True) if not l.startswith("HETATM")),
        encoding="utf-8",
    )
    with pytest.raises(LigandDetectionError) as excinfo:
        restore_ligand_chemistry_from_complex_via_geometry(complex_pdb, None)
    assert "'None'" not in str(excinfo.value)


# ----------------------------------------------------------------------
# CLI wiring
# ----------------------------------------------------------------------

def test_cli_exposes_both_surfaces():
    import inspect

    from dock2md.cli import reconstruction

    source = inspect.getsource(reconstruction)
    assert "reconstruct-ligand" in source
    assert "--write-ligand" in source


def test_prepare_complex_and_reconstruct_share_the_hydrogen_step():
    """
    Pinned so the two paths cannot drift: if one ever completed hydrogens
    differently, the parameterized ligand would stop being the simulated
    one, silently.
    """
    import inspect

    from dock2md import complex_preparation

    # Assert the behaviour, not a text count: neither entry point may
    # complete hydrogens itself, and both must go through the shared
    # helper. Counting occurrences across the module would also match
    # docstrings, which is how the first version of this test failed.
    for func in (complex_preparation.prepare_complex,
                 complex_preparation.reconstruct_ligand):
        body = inspect.getsource(func)
        assert "Chem.AddHs(" not in body, (
            f"{func.__name__} completes hydrogens itself instead of "
            "delegating -- the two paths can now drift"
        )
        assert "_complete_ligand_hydrogens" in body, (
            f"{func.__name__} must complete hydrogens via the shared helper"
        )
    assert "Chem.AddHs(" in inspect.getsource(
        complex_preparation._complete_ligand_hydrogens
    )
