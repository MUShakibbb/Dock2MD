"""
validator.py

Validation framework for Dock2MD.

Revised to ensure strict type compatibility with models.py and 
optimized execution.

Author : Md Misbah Uddin Shakib
Project: Dock2MD
"""

from __future__ import annotations

import math
from typing import Any, Iterable

from .models import (
    Atom,
    Protein,
    Ligand,
    Complex,
    ValidationResult,
)


# ==========================================================
# Base Validator
# ==========================================================


class BaseValidator:
    def validate(self, obj: Any) -> ValidationResult:
        raise NotImplementedError


# ==========================================================
# Atom Validator
# ==========================================================


class AtomValidator(BaseValidator):
    """Validate a single atom."""

    def validate(self, atom: Atom) -> ValidationResult:
        result = ValidationResult()
        if atom.index < 1:
            result.add_error("Atom serial must be positive.")
        if not atom.name.strip():
            result.add_error("Atom name missing.")
        if not atom.element.strip():
            result.add_error(f"Missing element ({atom.name})")
        # DD-215: PDB residue sequence numbers (`resSeq`, cols 23-26) are signed
        # integers (-999 to 9999). Residue 0 and negative residue numbers are standard
        # in macromolecular crystallography for cloning tags and N-terminal leader sequences.
        # Atom serial numbers (`atom.index >= 1`) remain strictly positive.
        if (
            not isinstance(atom.residue_index, int)
            or isinstance(atom.residue_index, bool)
            or not (-999 <= atom.residue_index <= 9999)
        ):
            result.add_error("Invalid residue number.")
        if not math.isfinite(atom.x):
            result.add_error("Invalid X coordinate.")
        if not math.isfinite(atom.y):
            result.add_error("Invalid Y coordinate.")
        if not math.isfinite(atom.z):
            result.add_error("Invalid Z coordinate.")
        return result


# ==========================================================
# Coordinate Validator
# ==========================================================


class CoordinateValidator(BaseValidator):
    """Validate atomic coordinates."""

    MAX_ABS_COORDINATE = 100000.0

    def validate(self, atoms: Iterable[Atom]) -> ValidationResult:
        result = ValidationResult()
        seen = set()
        for atom in atoms:
            point = (round(atom.x, 4), round(atom.y, 4), round(atom.z, 4))
            if point in seen:
                result.add_warning(f"Duplicate coordinates ({atom.name})")
            else:
                seen.add(point)
            if abs(atom.x) > self.MAX_ABS_COORDINATE or \
               abs(atom.y) > self.MAX_ABS_COORDINATE or \
               abs(atom.z) > self.MAX_ABS_COORDINATE:
                result.add_error("Coordinate exceeds allowed range.")
        result.statistics["coordinate_count"] = len(seen)
        return result


# ==========================================================
# Protein & Ligand Validators
# ==========================================================


class ProteinValidator(BaseValidator):
    """Validate receptor."""

    def validate(self, protein: Protein) -> ValidationResult:
        result = ValidationResult()
        if not protein.atoms:
            result.add_error("Protein contains no atoms.")
            return result

        atom_validator = AtomValidator()
        serials = set()
        for atom in protein.atoms:
            result.merge(atom_validator.validate(atom))
            if atom.index in serials:
                result.add_error(f"Duplicate atom serial {atom.index}")
            serials.add(atom.index)
        
        result.statistics["protein_atoms"] = len(protein.atoms)
        return result


class LigandValidator(BaseValidator):
    """Validate ligand."""

    def validate(self, ligand: Ligand) -> ValidationResult:
        result = ValidationResult()
        if not ligand.atoms:
            result.add_error("Ligand contains no atoms.")
            return result

        atom_validator = AtomValidator()
        atom_names = set()
        for atom in ligand.atoms:
            result.merge(atom_validator.validate(atom))
            if atom.name in atom_names:
                result.add_warning(f"Duplicate atom name {atom.name}")
            atom_names.add(atom.name)
        
        result.statistics["ligand_atoms"] = len(ligand.atoms)
        return result


# ==========================================================
# Complex Validator
# ==========================================================


class ComplexValidator(BaseValidator):
    """Validate complete protein-ligand complex."""

    def validate(self, complex_obj: Complex) -> ValidationResult:
        result = ValidationResult()
        result.merge(ProteinValidator().validate(complex_obj.protein))
        result.merge(LigandValidator().validate(complex_obj.ligand))
        
        atoms = complex_obj.atoms
        result.merge(CoordinateValidator().validate(atoms))
        
        expected = len(complex_obj.protein.atoms) + len(complex_obj.ligand.atoms)
        if expected != len(atoms):
            result.add_error(f"Atom count mismatch (expected {expected}, got {len(atoms)})")
            
        result.statistics["complex_atoms"] = len(atoms)
        return result