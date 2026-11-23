"""
rdkit_utils.py

RDKit utility functions for Dock2MD.

Element-symbol normalisation for RDKit, a topology extractor, and a
filesystem-safe identifier sanitiser.

Author : Md Misbah Uddin Shakib
Project: Dock2MD
"""

from __future__ import annotations

import logging
from typing import TYPE_CHECKING
from .exceptions import DependencyMissingError, FileParsingError
from .models import (
    Atom,
    Ligand,
)

if TYPE_CHECKING:
    from rdkit import Chem

logger = logging.getLogger(__name__)


def rdkit_element_symbol(element: str) -> str:
    """Return ``element`` spelled the way RDKit's ``Chem.Atom`` accepts it.

    RDKit takes ``"Cl"``, not ``"CL"``; an upper-case two-letter symbol
    aborts with ``Element 'CL' not found`` (``Failed Expression: anum > -1``).
    The PDB element column and several internal comparisons are upper-case,
    so a symbol that has been through ``.upper()`` must be re-cased before it
    is handed to RDKit (DD-454).
    """
    symbol = element.strip()
    return symbol[:1].upper() + symbol[1:].lower()


# ==========================================================
# RDKit Utilities
# ==========================================================

class RDKitTopologyExtractor:
    """
    Converts between Dock2MD models and RDKit molecules.
    """

    @staticmethod
    def validate_environment() -> None:
        """Ensure RDKit is installed."""
        try:
            from rdkit import Chem  # noqa: F401
        except ImportError as exc:
            raise DependencyMissingError(
                "RDKit is not installed.",
                fix_suggestion="Install RDKit using 'conda install -c conda-forge rdkit'.",
            ) from exc

    @staticmethod
    def to_rdkit(ligand: Ligand) -> "Chem.Mol":
        """
        Convert a Dock2MD Ligand into an RDKit molecule.
        """
        RDKitTopologyExtractor.validate_environment()
        from rdkit import Chem
        from rdkit.Geometry import Point3D

        rwmol = Chem.RWMol()
        atom_index_map: dict[int, int] = {}

        # --------------------------------------------------
        # Create RDKit atoms and bonds
        # --------------------------------------------------
        bond_types = {
            1: Chem.BondType.SINGLE,
            2: Chem.BondType.DOUBLE,
            3: Chem.BondType.TRIPLE,
            4: Chem.BondType.AROMATIC,
        }
        try:
            for atom in ligand.atoms:
                rd_atom = Chem.Atom(rdkit_element_symbol(atom.element))
                charge = int(round(atom.charge))
                rd_atom.SetFormalCharge(charge)
                if not atom.name_is_synthetic:  # DD-460: keep a generated name recognisable as one
                    rd_atom.SetProp("name", atom.name)
                rd_index = rwmol.AddAtom(rd_atom)
                atom_index_map[atom.index] = rd_index

            for begin, end, order in ligand.bonds:
                if begin not in atom_index_map or end not in atom_index_map:
                    logger.warning("Skipping bond (%d, %d): atom not found.", begin, end)
                    continue

                bond_type = bond_types.get(order, Chem.BondType.SINGLE)
                rwmol.AddBond(atom_index_map[begin], atom_index_map[end], bond_type)
        except Exception as exc:
            raise FileParsingError("RDKit failed to construct ligand topology.") from exc

        # --------------------------------------------------
        # Create conformer
        # --------------------------------------------------
        conformer = Chem.Conformer(rwmol.GetNumAtoms())
        for atom in ligand.atoms:
            conformer.SetAtomPosition(atom_index_map[atom.index], Point3D(atom.x, atom.y, atom.z))

        rwmol.AddConformer(conformer, assignId=True)

        # --------------------------------------------------
        # Finalize molecule
        # --------------------------------------------------
        molecule = rwmol.GetMol()
        try:
            Chem.SanitizeMol(molecule)
        except Exception as exc:
            raise FileParsingError("RDKit failed to sanitize ligand topology.") from exc

        return Chem.Mol(molecule)

    @staticmethod
    def extract_atoms(molecule: "Chem.Mol") -> list[Atom]:
        """Convert an RDKit molecule into Dock2MD atoms."""
        if molecule.GetNumConformers() == 0:
            raise FileParsingError("RDKit molecule contains no conformer.")
            
        conformer = molecule.GetConformer()
        atoms: list[Atom] = []

        for index, rd_atom in enumerate(molecule.GetAtoms(), start=1):
            position = conformer.GetAtomPosition(index - 1)
            atom_name = rd_atom.GetProp("name") if rd_atom.HasProp("name") else f"{rd_atom.GetSymbol()}{index}"

            atoms.append(
                Atom(
                    index=index,
                    name=atom_name,
                    element=rd_atom.GetSymbol(),
                    residue_name="LIG",
                    residue_index=1,
                    chain_id="L",
                    x=position.x,
                    y=position.y,
                    z=position.z,
                    occupancy=1.00,
                    bfactor=0.00,
                    charge=float(rd_atom.GetFormalCharge()),
                    record_type="HETATM",
                    name_is_synthetic=not rd_atom.HasProp("name"),
                )
            )
        return atoms

    @staticmethod
    def extract_bonds(molecule: "Chem.Mol") -> list[tuple[int, int, int]]:
        """Convert RDKit bond topology into Dock2MD bond tuples."""
        bond_order_map = {1.0: 1, 1.5: 4, 2.0: 2, 3.0: 3}
        bonds: list[tuple[int, int, int]] = []

        for bond in molecule.GetBonds():
            begin = bond.GetBeginAtomIdx() + 1
            end = bond.GetEndAtomIdx() + 1
            
            if begin == end:
                logger.warning("Ignoring self-bond on atom %d.", begin)
                continue
            
            order = bond_order_map.get(bond.GetBondTypeAsDouble(), 1)
            bonds.append((begin, end, order))
            
        return bonds