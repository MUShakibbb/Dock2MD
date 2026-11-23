"""
normalize.py

DD-146 / framework §10: the normalization boundary for provenance
multiplication.

Every entry point produces its result in a different file format --
Dock2MD's own docked pose, an extracted co-crystal ligand, an external
engine's PDBQT, a pre-made complex PDB, a CHARMM-GUI export directory.
Comparing those formats against each other would mean writing a
comparison for every pair of formats, and would make the oracles
sensitive to serialization details that carry no scientific meaning.

So normalization happens once, at the branch boundary. Everything
downstream -- the three oracles, the taxonomy mapping, the report --
operates only on the records defined here. **No comparison step below
this module may open an SDF, a PDB, or a PDBQT.** File format is a
property of an entry point, not of the science.

The three record types correspond one-to-one with DD-146's three
oracles, deliberately:

* `NormalizedLigand`  -> O1, the chemistry oracle
* `NormalizedTopology` -> O3, the receptor topology oracle
* `NormalizedPose`     -> O2, the coordinate oracle

Keeping them separate is what lets a report say "O2 failed" rather
than "the oracle failed", and it is what lets the apo entry point
(EP-6, no ligand at all) participate in O3 while being absent from O1
and O2 by construction rather than by special-casing.

Nothing here compares anything. These are pure descriptions; the
comparators are separate modules, one per domain.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Optional


def _require_rdkit():
    """
    Deferred RDKit import, matching the convention used throughout
    `dock2md` -- keeps import of this module cheap and keeps the
    dependency failure message at the point of use.
    """

    try:
        from rdkit import Chem
        from rdkit.Chem import AllChem
    except ImportError as exc:  # pragma: no cover - environment-dependent
        raise RuntimeError(
            "RDKit is required for provenance-multiplication normalization. "
            "Activate the environment that provides it (see docs/INSTALL.md)."
        ) from exc
    return Chem, AllChem


# ==========================================================
# O1 -- chemistry
# ==========================================================


@dataclass(frozen=True)
class NormalizedLigand:
    """
    The chemistry oracle's record for one branch's ligand.

    Every field is a property that **cannot legitimately differ**
    between entry points, because every branch carries the same
    molecule by construction (DD-146 P-1). That is the whole basis of
    provenance multiplication: no curated reference is needed, because
    a difference here is a defect rather than a judgement call.

    Deliberately absent: coordinates (they belong to `NormalizedPose`,
    and are legitimately different for pose-generating branches),
    conformer count, file provenance, and anything else that varies
    without implying a chemistry defect.
    """

    canonical_smiles: str  # isomeric, hydrogen-stripped
    formal_charge: int
    heavy_atom_count: int
    explicit_hydrogen_count: int
    element_counts: dict[str, int]
    bond_order_counts: dict[str, int]
    stereocentres: tuple[str, ...]
    stereo_bonds: tuple[str, ...]

    def divergence_fields(self, other: "NormalizedLigand") -> tuple[str, ...]:
        """
        Names of the fields that differ from `other`. Purely
        descriptive -- classification of what a divergence *means*
        belongs to the taxonomy module, never here.
        """

        return tuple(
            name for name in (
                "canonical_smiles", "formal_charge", "heavy_atom_count",
                "explicit_hydrogen_count", "element_counts",
                "bond_order_counts", "stereocentres", "stereo_bonds",
            )
            if getattr(self, name) != getattr(other, name)
        )


def normalize_ligand(mol: Any) -> NormalizedLigand:
    """
    Build the O1 record from an RDKit molecule.

    The molecule is copied before any modification -- a normalizer that
    mutated a branch's molecule could make a later branch agree with an
    earlier one for the wrong reason, which is precisely the class of
    silent error this whole exercise exists to detect.
    """

    Chem, _ = _require_rdkit()

    working = Chem.Mol(mol)
    heavy_only = Chem.RemoveHs(working)

    element_counts: dict[str, int] = {}
    for atom in working.GetAtoms():
        symbol = atom.GetSymbol()
        element_counts[symbol] = element_counts.get(symbol, 0) + 1

    bond_order_counts: dict[str, int] = {}
    for bond in heavy_only.GetBonds():
        key = str(bond.GetBondType())
        bond_order_counts[key] = bond_order_counts.get(key, 0) + 1

    #
    # `includeUnassigned=True` matters: an entry point that LOSES
    # stereochemistry produces an unassigned centre rather than no
    # centre, and that distinction is exactly the defect worth
    # catching (DD-103's territory).
    #
    # Centres are recorded as a SORTED MULTISET OF LABELS, carrying no
    # atom identity at all (DD-145, found by VAL-004 and confirmed by
    # VAL-006).
    #
    # The field used to be `(atom_index, label)` pairs. An atom's index
    # is a property of the file that happened to describe the molecule,
    # not of the molecule: a CCD template and a PDB-extracted copy of
    # the same compound number their atoms differently as a matter of
    # course. That made O1 report `CHEM.STEREO_CENTER` for folate and
    # for ritonavir whose isomeric SMILES, heavy-atom count, formal
    # charge and element counts all matched exactly -- a false defect
    # in the evidence record, produced by an oracle asking about file
    # layout while believing it was asking about chemistry.
    #
    # `Chem.CanonicalRankAtoms` was tried first and is NOT sufficient:
    # with `breakTies=True` it falls back on input order for
    # symmetry-equivalent atoms, and with `breakTies=False` it still
    # differed between two objects whose canonical SMILES were
    # identical. Neither spelling delivers a stable positional key.
    #
    # Nothing detectable is lost. `canonical_smiles` is isomeric and
    # compared with zero tolerance in the same record, so an inversion
    # at a specific centre already fails O1 there -- positional stereo
    # has an owner, and this field is not it. What this field uniquely
    # contributes is the count and the ASSIGNED/UNASSIGNED status:
    # `includeUnassigned=True` reports a lost assignment as a `?`
    # rather than as a missing centre, which is DD-103's territory and
    # is exactly what a bare count would hide.
    #
    stereocentres = tuple(sorted(
        str(label)
        for _index, label in Chem.FindMolChiralCenters(
            heavy_only, includeUnassigned=True, useLegacyImplementation=False,
        )
    ))

    #
    # DD-152. `stereocentres` above covers TETRAHEDRAL stereo only, and
    # double-bond geometry has no other field here -- so a branch that
    # lost every C=C configuration diverged in `canonical_smiles` alone.
    # That field is the last-resort row of the taxonomy's mapping, so O1
    # reported the catch-all `CHEM.ATOM_IDENTITY`: it DETECTED the defect
    # (the SMILES is isomeric) but could not NAME it. VAL-012's
    # `open_defects` block records exactly that gap as
    # observed `CHEM.ATOM_IDENTITY` vs. true `CHEM.STEREO_BOND`.
    #
    # `FindPotentialStereo` rather than iterating bond stereo directly,
    # for the same reason `includeUnassigned=True` is used above: it
    # enumerates every site that COULD carry a configuration, so a lost
    # assignment reports as `Unspecified` at a site that is still there,
    # not as a site that vanished. A bare count of specified bonds would
    # hide the difference between "this molecule has no stereo bonds"
    # and "this molecule's stereo bonds were dropped".
    #
    # Atom indices are deliberately excluded, exactly as for
    # `stereocentres`: RDKit returns the same bond as `(23, 24)` from
    # the CCD template and `(24, 23)` from the PDB-extracted copy, so
    # any index-bearing key would report a false defect between two
    # descriptions of one molecule.
    #
    stereo_bonds = tuple(sorted(
        f"{element.specified}:{element.descriptor}"
        for element in Chem.FindPotentialStereo(Chem.Mol(heavy_only))
        if str(element.type).startswith("Bond_")
    ))

    return NormalizedLigand(
        canonical_smiles=Chem.MolToSmiles(heavy_only, isomericSmiles=True),
        formal_charge=Chem.GetFormalCharge(working),
        heavy_atom_count=heavy_only.GetNumAtoms(),
        explicit_hydrogen_count=sum(
            1 for atom in working.GetAtoms() if atom.GetAtomicNum() == 1
        ),
        element_counts=element_counts,
        bond_order_counts=bond_order_counts,
        stereocentres=stereocentres,
        stereo_bonds=stereo_bonds,
    )


# ==========================================================
# O2 -- coordinates
# ==========================================================


@dataclass(frozen=True)
class NormalizedPose:
    """
    The coordinate oracle's record: heavy-atom positions only, in the
    molecule's own atom order.

    Hydrogens are excluded deliberately. Entry points legitimately
    differ in whether and how they add hydrogens (a protonation choice,
    not a coordinate defect), so including them would make O2 fail for
    reasons O1 already covers properly.

    This record exists ONLY for pose-preserving branches (EP-2, EP-4,
    EP-5). Pose-generating branches (EP-1, EP-3) produce a pose that is
    *supposed* to differ from the crystal, and are outside O2 entirely
    -- see DD-146's scope-boundary note. `None` here means "this branch
    does not participate in O2", never "this branch failed O2".
    """

    heavy_atom_coordinates: tuple[tuple[float, float, float], ...]

    @property
    def atom_count(self) -> int:
        return len(self.heavy_atom_coordinates)


def normalize_pose(mol: Any) -> NormalizedPose:
    """
    Build the O2 record from an RDKit molecule that carries exactly one
    conformer. A molecule with none cannot participate in the
    coordinate oracle, and one with several is ambiguous about which
    pose is being asserted -- both are refused rather than resolved by
    picking, since guessing here would silently compare the wrong pose.
    """

    Chem, _ = _require_rdkit()

    conformer_count = mol.GetNumConformers()
    if conformer_count != 1:
        raise ValueError(
            f"Coordinate normalization needs exactly one conformer, found "
            f"{conformer_count}. A branch with none cannot participate in the "
            "coordinate oracle; a branch with several is ambiguous about which "
            "pose it asserts."
        )

    heavy_only = Chem.RemoveHs(Chem.Mol(mol))
    conformer = heavy_only.GetConformer()

    return NormalizedPose(
        heavy_atom_coordinates=tuple(
            (float(position.x), float(position.y), float(position.z))
            for position in (
                conformer.GetAtomPosition(index)
                for index in range(heavy_only.GetNumAtoms())
            )
        ),
    )


# ==========================================================
# O3 -- receptor topology
# ==========================================================


@dataclass(frozen=True)
class NormalizedTopology:
    """
    The receptor topology oracle's record.

    Every ligand-bearing branch has one of these, and so does the apo
    branch (EP-6) -- which is the only oracle EP-6 participates in.
    That is a structural feature of provenance multiplication, not an
    exception: an apo entry point carries no ligand, so it can only
    assert that the *receptor* survived transformation unchanged.

    Sequence is stored per chain rather than concatenated so that a
    chain-ordering difference is distinguishable from a residue
    difference; conflating them would report a cosmetic reordering as
    a sequence defect.
    """

    chain_ids: tuple[str, ...]
    residue_count: int
    heavy_atom_count: int
    sequence_by_chain: dict[str, str] = field(default_factory=dict)

    def divergence_fields(self, other: "NormalizedTopology") -> tuple[str, ...]:
        return tuple(
            name for name in (
                "chain_ids", "residue_count", "heavy_atom_count", "sequence_by_chain",
            )
            if getattr(self, name) != getattr(other, name)
        )


# ==========================================================
# The uniform per-branch result
# ==========================================================


@dataclass(frozen=True)
class BranchResult:
    """
    What every entry point returns -- the SAME structure regardless of
    which entry point produced it, so the comparison engine never
    branches on entry-point identity.

    `ligand` and `pose` are `None` for branches that legitimately have
    them absent (EP-6 carries no ligand; pose-generating branches carry
    no O2 obligation). Absence is a declared property of the branch,
    checked against DD-146's scope table -- never inferred from a
    missing file, and never silently treated as a failure.

    `transformations` is DD-146 P-7: enough per-branch detail to
    explain a divergence, recorded in a shape the framework's
    Transformation Ledger (§6) can absorb once it exists. It is NOT a
    ledger today -- the ledger is unbuilt Phase 0 infrastructure -- so
    stage attribution of a divergence remains manual for now. Recording
    this alongside the oracles rather than reconstructing it afterwards
    is what makes the later automation a wiring change instead of a
    redesign.
    """

    entry_point: str
    system_id: str
    ligand: Optional[NormalizedLigand]
    topology: Optional[NormalizedTopology]
    pose: Optional[NormalizedPose]
    transformations: tuple[dict[str, Any], ...] = ()
    notes: tuple[str, ...] = ()

    @property
    def participates_in_chemistry_oracle(self) -> bool:
        return self.ligand is not None

    @property
    def participates_in_coordinate_oracle(self) -> bool:
        return self.pose is not None

    @property
    def participates_in_topology_oracle(self) -> bool:
        return self.topology is not None
