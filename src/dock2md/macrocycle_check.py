"""
macrocycle_check.py

DD-470: a warning, at ligand preparation, for macrocyclic ligands.

Meeko's default is to model a macrocycle as flexible: it breaks one ring
bond and writes two extra atom types into the PDBQT (`CG<n>`, the retained
closure carbon, and `G<n>`, a virtual glue atom). Docking then samples the
broken ring freely, and a docked pose can come back with the ring open
(issue #523: for rapamycin the two closure carbons were 1.51 A apart in the
prepared ligand and 24.81 A in the docked pose, EV-BENCH-290). `dock` and
`run` raised nothing; `validate-docking` refused the pose later, at
reconstruction, which is the right place for a refusal but not where a user
of `dock`/`run` is looking.

This module only warns. It changes no preparation, no pose and no outcome.
It never raises: a failure inside the check is logged at debug level and the
run continues.
"""

from __future__ import annotations

import logging
import re
from pathlib import Path
from typing import Optional

logger = logging.getLogger(__name__)

# A ring this large is treated as a macrocycle. 12 is the conventional lower
# bound for the term in medicinal chemistry; Meeko's own default minimum ring
# size for breaking a ring is a separate setting and is not read here.
MACROCYCLE_MIN_RING_SIZE = 12

# Meeko's flexible-macrocycle atom types: DD-184 recorded the vocabulary as
# exactly {CG0, CG1, G0, G1}.
_MACROCYCLE_ATOM_TYPE_RE = re.compile(r"^C?G\d+$")


def pdbqt_macrocycle_atom_types(pdbqt_path: Path) -> list[str]:
    """
    The distinct Meeko macrocycle atom types (`CG0`, `G0`, ...) found in a
    prepared ligand PDBQT, in file order. Empty when the file has none.
    """

    found: dict[str, None] = {}
    for line in Path(pdbqt_path).read_text(encoding="utf-8", errors="ignore").splitlines():
        if not line.startswith(("ATOM", "HETATM")):
            continue
        tokens = line.split()
        if tokens and _MACROCYCLE_ATOM_TYPE_RE.match(tokens[-1].upper()):
            found[tokens[-1].upper()] = None
    return list(found)


def largest_ring_size(sdf_path: Path) -> int:
    """
    Atom count of the largest ring in the first molecule of an SDF, from
    RDKit's smallest-set-of-smallest-rings. 0 for an acyclic molecule or an
    SDF RDKit cannot read.
    """

    from rdkit import Chem

    supplier = Chem.SDMolSupplier(str(sdf_path), removeHs=False, sanitize=True)
    mol = next(iter(supplier), None)
    if mol is None:
        return 0
    return max((len(ring) for ring in mol.GetRingInfo().AtomRings()), default=0)


def macrocycle_reference_hint(reference_mol) -> str:
    """
    DD-476: one sentence for the pose-reconstruction refusal ("the bonds perceived from
    the pose are not the bonds of the reference") when the reference ligand is a
    macrocycle, and `""` otherwise.

    A docking engine that treats the ring as flexible (Meeko's default, DD-470) can return
    a pose with the ring open; the bonds perceived from that pose then differ from the
    reference, and the pose is refused. Without this sentence the message says only that
    the bonds differ. `reference_mol` is the reference ligand's RDKit molecule; `None`, a
    molecule without rings, one with rings smaller than `MACROCYCLE_MIN_RING_SIZE`, or
    anything RDKit cannot read gives `""`. Never raises: a hint must not replace the
    refusal it explains.
    """

    try:
        if reference_mol is None:
            return ""
        try:
            rings = reference_mol.GetRingInfo().AtomRings()
        except RuntimeError:  # ring information not computed for an unsanitised molecule
            rings = ()
        if not rings:
            # An unsanitised molecule reports no rings rather than raising, so a molecule with
            # none is checked once more from a copy (cheap, and the copy is never returned).
            from rdkit import Chem

            rings = Chem.GetSymmSSSR(Chem.Mol(reference_mol))
        size = max((len(ring) for ring in rings), default=0)
    except Exception:  # noqa: BLE001
        return ""
    if size < MACROCYCLE_MIN_RING_SIZE:
        return ""
    return (
        f" The reference ligand has a ring of {size} atoms (a macrocycle). A docking engine that "
        "treats such a ring as flexible, as Meeko does by default (DD-470), can return a pose with "
        "the ring open, and the bonds perceived from that pose then differ from the reference: this "
        "is a likely reason for this refusal. No complex is written for the pose. See docs/USAGE.md, "
        "'Macrocycle ligands'."
    )


def warn_if_macrocycle(
    identifier: str, pdbqt_path: Path, sdf_path: Optional[Path] = None,
) -> bool:
    """
    Log one WARNING when the ligand is a macrocycle (a ring of
    `MACROCYCLE_MIN_RING_SIZE` or more atoms in `sdf_path`) or when Meeko
    wrote macrocycle atom types into `pdbqt_path`. Returns whether it
    warned. Never raises.
    """

    try:
        atom_types = pdbqt_macrocycle_atom_types(pdbqt_path)
        ring_size = largest_ring_size(sdf_path) if sdf_path is not None else 0
        if not atom_types and ring_size < MACROCYCLE_MIN_RING_SIZE:
            return False

        facts = []
        if ring_size >= MACROCYCLE_MIN_RING_SIZE:
            facts.append(f"it has a ring of {ring_size} atoms")
        if atom_types:
            facts.append(
                "Meeko broke a ring bond and wrote macrocycle atom types "
                f"({', '.join(atom_types)}) into the prepared PDBQT"
            )
        logger.warning(
            "Ligand '%s' is a macrocycle: %s. Docked poses of a ligand prepared this "
            "way can come back with the ring open (the two closure atoms far apart), "
            "and `dock` and `run` check the reported pose afterwards (flag `broken_bond_pose`, DD-478). Dock2MD does not pass "
            "Meeko's macrocycle options (for example --rigid_macrocycles). Inspect "
            "the poses, and use `dock2md validate-docking` with a reference ligand to "
            "check the protocol; see docs/USAGE.md, 'Macrocycle ligands' (DD-470).",
            identifier, "; ".join(facts),
        )
        return True
    except Exception as exc:  # noqa: BLE001 -- a warning must never fail a run
        logger.debug("Macrocycle check skipped for '%s': %s", identifier, exc)
        return False
