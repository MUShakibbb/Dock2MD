"""
Regression coverage for `topology_merge.inject_ligand_coordinates`'s
element-per-position safety check (DD-063B Invariant 5).

Hotfix context: the check was originally implemented as
`observed_element.startswith(expected_element)`, which silently PASSES
on any element-symbol prefix collision (C/Cl, C/Br, C/Ca, N/Na, N/Ni,
S/Se, H/He, F/Fe, ...) instead of rejecting it. Halogens are common in
drug-like ligands and carbon is the majority element in any organic
molecule, so a C-vs-Cl collision is not an edge case -- it is the most
likely real mismatch this check would ever need to catch. Fixed to
exact equality (`==`) while keeping the trailing-digit stripping that
lets GROMACS/PDB atom names like "CL1"/"C12" still match a bare
element symbol.

These tests build minimal synthetic `.gro`/`.pdb` coordinate files and
a small real RDKit mol directly (no external GROMACS/ACPYPE/CGenFF
binaries involved), so they run everywhere, unlike the real-pipeline
integration coverage in `tests/integration/test_preparation_engine.py`.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from dock2md.exceptions import PreparationError
from dock2md.topology_merge import inject_ligand_coordinates
from dock2md.parameterization_backend import (
    GromacsLigandTopology,
    NativeLigandParameters,
    ParameterSource,
)


def _chloromethane_mol() -> Chem.Mol:
    """Two heavy atoms, C then Cl -- element sequence order matters here."""
    mol = Chem.MolFromSmiles("CCl")
    mol = Chem.AddHs(mol)
    AllChem.EmbedMolecule(mol, randomSeed=7)
    return mol


def _topology_for(coordinate_path: Path) -> GromacsLigandTopology:
    native = NativeLigandParameters(
        backend_identity="gaff2",
        backend_tool_version="24.8",
        force_field_family="GAFF2",
        force_field_version="2.2.20 (March 2021)",
        charge_method="AM1-BCC",
        atom_typing_method="GAFF2",
        source=ParameterSource.GENERATED,
        topology_path=Path("ligand.prmtop"),
        coordinate_path=coordinate_path,
        parameter_quality_notes=(),
        backend_run_diagnostics="Errors=0; Warnings=0; Notes=0",
        net_charge=0.0,
    )
    return GromacsLigandTopology(
        itp_path=Path("ligand.itp"),
        coordinate_path=coordinate_path,
        exporter_identity="amber_to_gromacs",
        exporter_tool_identity="ParmEd",
        exporter_tool_version="4.3.1",
        native_parameters=native,
    )


def _write_gro(path: Path, atom_names: list[str]) -> None:
    lines = ["chloromethane, synthetic fixture", f"{len(atom_names)}"]
    for i, name in enumerate(atom_names):
        lines.append(
            f"    1MOL{name:>7}{i + 1:5d}{0.100:8.3f}{0.100:8.3f}{0.100:8.3f}"
        )
    lines.append("   2.00000   2.00000   2.00000")
    path.write_text("\n".join(lines) + "\n")


def test_inject_ligand_coordinates_accepts_correctly_ordered_elements(tmp_path):
    mol = _chloromethane_mol()
    heavy_elements = [
        atom.GetSymbol() for atom in mol.GetAtoms() if atom.GetSymbol() != "H"
    ]
    assert heavy_elements == ["C", "Cl"]

    # Only exercising the heavy-atom positional check here: build a
    # coordinate file with exactly as many rows as mol.GetAtoms() (H's
    # included), correctly labeled at every position.
    atom_names = []
    for atom in mol.GetAtoms():
        symbol = atom.GetSymbol().upper()
        atom_names.append(f"{symbol}{atom.GetIdx() + 1}")

    gro_path = tmp_path / "ligand.gro"
    _write_gro(gro_path, atom_names)
    topology = _topology_for(gro_path)

    out_path = inject_ligand_coordinates(topology, mol, tmp_path)
    assert out_path.exists()


def test_inject_ligand_coordinates_rejects_carbon_chlorine_prefix_collision(tmp_path):
    """
    The exact bug this hotfix closes: under the old `startswith` check,
    an atom row real-named "CL1" (chlorine) lined up against a
    docked-pose position whose RDKit element is "C" (carbon) would
    silently PASS ("CL".startswith("C") is True) and get carbon's
    coordinates written onto what the topology calls a chlorine atom.
    The fixed check must reject this loudly instead.
    """
    mol = _chloromethane_mol()

    # Correctly-sized coordinate file, but position 0 (expected "C") is
    # mislabeled as chlorine -- the prefix-collision case.
    atom_names = [f"{atom.GetSymbol().upper()}{atom.GetIdx() + 1}" for atom in mol.GetAtoms()]
    atom_names[0] = "CL1"

    gro_path = tmp_path / "ligand.gro"
    _write_gro(gro_path, atom_names)
    topology = _topology_for(gro_path)

    with pytest.raises(PreparationError, match="does not match"):
        inject_ligand_coordinates(topology, mol, tmp_path)


def test_inject_ligand_coordinates_rejects_nitrogen_sodium_prefix_collision_pdb(tmp_path):
    """Same collision class via the .pdb branch, using N/Na this time."""
    mol = Chem.MolFromSmiles("N")
    mol = Chem.AddHs(mol)
    AllChem.EmbedMolecule(mol, randomSeed=3)
    conf = mol.GetConformer()

    lines = []
    for atom in mol.GetAtoms():
        i = atom.GetIdx()
        pos = conf.GetAtomPosition(i)
        element = atom.GetSymbol().upper()
        if i == 0:
            element = "NA"  # mislabel the nitrogen as sodium
        lines.append(
            f"ATOM  {i + 1:5d}  {element:<3} MOL A   1    "
            f"{pos.x:8.3f}{pos.y:8.3f}{pos.z:8.3f}  1.00  0.00          {element:>2}\n"
        )
    lines.append("END\n")

    pdb_path = tmp_path / "ligand.pdb"
    pdb_path.write_text("".join(lines))
    topology = _topology_for(pdb_path)

    with pytest.raises(PreparationError, match="does not match"):
        inject_ligand_coordinates(topology, mol, tmp_path)
