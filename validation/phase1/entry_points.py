"""
entry_points.py

DD-145: the per-entry-point builders, and the canonical reference they
are all measured against.

Framework §10 drives one molecule through every entry point the
software supports and asks whether the chemistry is the same in every
branch. This module is where an entry point stops being a diagram box
and becomes a `BranchResult`: it calls Dock2MD's real code, exactly as
a user's invocation would, and hands the result to `normalize.py`.

Two rules shape everything here.

**A branch calls the software. The reference does not.** The canonical
reference is built from the declared assets alone -- the deposited PDB
read column-by-column, the CCD template read as an SDF -- with no
`dock2md` import anywhere in its construction. If the reference were
built by the same extraction code a branch exercises, a defect in that
code would move both sides together and the comparison would agree for
the wrong reason. That is not a hypothetical: DD-104 through DD-110 are
an entire cluster of defects in ligand detection, which is precisely
the step the reference declines to use (its ligand identity comes from
`assets.yaml`, stated from the deposit).

**A builder whose assets are absent skips; it does not fail.** An
out-of-repo CHARMM-GUI package is legitimately missing on a machine
that has not fetched it, and a run that crashed there would make the
corpus unusable to everyone without the full archive. Skips carry
their reason into the report, where `skip` and `pass` are different
statuses -- an absent check must never read as evidence.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any, Callable, Optional

from normalize import (
    BranchResult,
    NormalizedLigand,
    NormalizedPose,
    NormalizedTopology,
    normalize_ligand,
    normalize_pose,
)

#
# Three-letter residue names that are part of the receptor's own
# sequence for O3's purposes. Waters, ions and cofactors are excluded:
# what O3 asserts is that the PROTEIN survived a transformation
# unchanged, and a branch that legitimately strips waters (most of them
# do) would otherwise report a receptor-topology defect for doing its
# job.
#
_STANDARD_RESIDUES = frozenset({
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
    # Protonation and force-field variants, so the same protein does not
    # read as a different one after preparation.
    "HID", "HIE", "HIP", "HSD", "HSE", "HSP", "CYX", "CYM", "ASH", "GLH", "LYN",
    "MSE",
})

#
# Monatomic metal ions, counted by O3 alongside the protein.
#
# Without this the topology record cannot SEE a metal at all -- every
# metal is a HETATM, and a normalizer that keeps only standard residues
# would report a receptor that silently lost its catalytic zinc as
# perfectly preserved. That is exactly the claim VAL-005 exists to
# make, so the oracle has to be able to fail it. Including them costs
# nothing on a metal-free system: 3HTB has none, and its records are
# unchanged.
#
# Deliberately defined here rather than imported from
# `dock2md.md_receptor_extraction.METALS`, despite that being the set
# the software's own filter uses. The canonical reference must not
# depend on the software under test: if Dock2MD's list were missing an
# element, a shared definition would drop the same ion on both sides
# and O3 would pass by construction. An independent list is the whole
# point of a reference, and a disagreement between the two is a finding
# rather than a bug in this file.
#
_METAL_IONS = frozenset({
    "ZN", "MG", "MN", "FE", "FE2", "CU", "CU1", "CA", "NA", "K", "CO", "NI",
    "CD", "HG", "MO", "W", "V", "SR", "BA", "AL", "PT", "AU", "AG", "LI", "CS", "RB",
})

_TOPOLOGY_RESIDUES = _STANDARD_RESIDUES | _METAL_IONS

_THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V", "MSE": "M",
    "HID": "H", "HIE": "H", "HIP": "H", "HSD": "H", "HSE": "H", "HSP": "H",
    "CYX": "C", "CYM": "C", "ASH": "D", "GLH": "E", "LYN": "K",
}


def _resname_from_selector(selector: Optional[str]) -> Optional[str]:
    """
    The bare residue name inside a `CHAIN:RESNAME:RESNUM` selector.

    Two Dock2MD functions want the same disambiguation in different
    grammars, and a branch has to satisfy both.
    `identify_receptor_bound_ligand` takes the fully-qualified form and
    matches it against every HETATM residue;
    `resolve_ligand_resname`/`select_ligand_lines` want a bare residue
    name and select by it. That asymmetry is DD-109's, and it is real
    rather than incidental: the qualified form exists precisely so a
    BioLiP-excluded ligand can be named at all, since a bare name is
    only matched against candidates that already survived exclusion.

    Converting here rather than declaring both spellings in the
    manifest keeps one selector per system -- two fields that must
    agree would eventually disagree.
    """

    if selector and ":" in selector:
        return selector.split(":")[1]
    return selector


class BranchUnavailable(Exception):
    """
    A branch cannot run on this machine, for a recorded reason.

    Distinct from a failure, and the distinction is load-bearing: a
    missing out-of-repo asset produces a `skip` with this message,
    while a branch that ran and disagreed produces a `fail`. Collapsing
    them would let an unfetched archive masquerade as a clean run.
    """


# ==========================================================
# PDB reading, for the reference only
# ==========================================================


def _pdb_records(text: str) -> list[str]:
    return [
        line for line in text.splitlines()
        if line.startswith("ATOM  ") or line.startswith("HETATM")
    ]


def _topology_from_pdb_text(text: str) -> NormalizedTopology:
    """
    Receptor topology by fixed-column PDB parsing.

    Deliberately not RDKit or MDAnalysis: O3 asserts what the FILE
    says about chains, residues and sequence, and a parser that
    silently repairs, renumbers or drops records would make the oracle
    measure the parser's opinion instead of the file's contents.

    The first alternate location wins, matching what every downstream
    tool does with an unresolved altloc, so a 50/50 altloc pair is one
    residue rather than two.
    """

    chain_order: list[str] = []
    sequences: dict[str, list[str]] = {}
    seen_residues: set[tuple[str, int, str]] = set()
    heavy_atoms = 0

    for line in _pdb_records(text):
        resname = line[17:20].strip()
        if resname not in _TOPOLOGY_RESIDUES:
            continue

        element = line[76:78].strip().upper()
        atom_name = line[12:16].strip()
        is_hydrogen = element == "H" or (not element and atom_name[:1] == "H")
        altloc = line[16].strip()

        chain = line[21].strip() or " "
        try:
            resnum = int(line[22:26])
        except ValueError:
            continue
        icode = line[26].strip()

        if not is_hydrogen and altloc in ("", "A"):
            heavy_atoms += 1

        key = (chain, resnum, icode)
        if key in seen_residues:
            continue
        seen_residues.add(key)

        if chain not in sequences:
            sequences[chain] = []
            chain_order.append(chain)
        sequences[chain].append(_THREE_TO_ONE.get(resname, "X"))

    return NormalizedTopology(
        chain_ids=tuple(chain_order),
        residue_count=len(seen_residues),
        heavy_atom_count=heavy_atoms,
        sequence_by_chain={chain: "".join(seq) for chain, seq in sequences.items()},
    )


def _reference_pose_from_pdb(text: str, ligand: dict[str, Any]) -> NormalizedPose:
    """
    The deposited pose of the reference ligand, selected by its FULLY
    QUALIFIED identity from `assets.yaml` -- chain, residue name and
    number together.

    Selecting on residue name alone would silently merge two copies of
    the same ligand in different chains into one 20-atom "pose", and
    the resulting atom-count mismatch would be reported against the
    branch rather than against this selection.
    """

    chain = ligand["chain"]
    resname = ligand["resname"]
    resnum = int(ligand["resnum"])
    icode = str(ligand.get("icode", "")).strip()

    coordinates: list[tuple[float, float, float]] = []
    for line in _pdb_records(text):
        if line[17:20].strip() != resname or line[21].strip() != chain:
            continue
        try:
            if int(line[22:26]) != resnum:
                continue
        except ValueError:
            continue
        if line[26].strip() != icode:
            continue
        if line[16].strip() not in ("", "A"):
            continue
        element = line[76:78].strip().upper()
        if element == "H":
            continue
        coordinates.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))

    if not coordinates:
        raise BranchUnavailable(
            f"the structure asset contains no atoms for the declared reference ligand "
            f"{chain}:{resname}:{resnum}"
        )
    return NormalizedPose(heavy_atom_coordinates=tuple(coordinates))


# ==========================================================
# The canonical reference
# ==========================================================


def build_canonical_reference(manifest) -> BranchResult:
    """
    Ground truth for all three oracles, assembled from declared assets
    and nothing else.

    The chemistry comes from the wwPDB CCD entry (framework Part VII:
    the authoritative bond orders and formal charges), the pose and the
    receptor topology from the deposit. The two sources are separate on
    purpose -- the CCD's coordinates are idealized rather than bound, so
    it is authoritative about the GRAPH and says nothing about where the
    molecule sits.

    Hydrogens are stripped from the CCD template before normalization.
    That is not a convenience: `restore_ligand_chemistry_from_complex`
    strips them from both template and target for its own bond-order
    match (DD-083, DD-087), so a reference that kept them would compare
    a hydrogen-bearing graph against a heavy-atom one and report
    `HYDROGEN.MISSING` for every branch, on every run, forever.
    """

    from rdkit import Chem

    reference = manifest.canonical_reference
    if reference is None:
        raise BranchUnavailable(
            f"{manifest.system} declares no canonical_reference; differential "
            "validation has no ground truth to compare against"
        )

    chemistry_asset = manifest.by_id(reference.chemistry_asset)
    structure_asset = manifest.by_id(reference.structure_asset)
    for asset in (chemistry_asset, structure_asset):
        if not asset.available:
            raise BranchUnavailable(
                f"reference asset '{asset.id}' is unavailable: {asset.unavailable_reason}"
            )

    template = next(iter(Chem.SDMolSupplier(str(chemistry_asset.path), removeHs=False)))
    if template is None:
        raise BranchUnavailable(
            f"RDKit could not read the chemistry reference {chemistry_asset.path.name}"
        )

    structure_text = structure_asset.path.read_text(encoding="utf-8", errors="ignore")

    return BranchResult(
        entry_point="reference",
        system_id=manifest.system,
        ligand=normalize_ligand(Chem.RemoveHs(template)),
        topology=_topology_from_pdb_text(structure_text),
        pose=_reference_pose_from_pdb(structure_text, reference.ligand or {}),
        transformations=(),
        notes=(
            f"chemistry from {chemistry_asset.provenance.get('source', 'unknown')} "
            f"{chemistry_asset.provenance.get('identifier', '')}".strip(),
            f"pose and receptor topology from {structure_asset.provenance.get('source', 'unknown')} "
            f"{structure_asset.provenance.get('identifier', '')}".strip(),
            "built without invoking dock2md, so a defect in the software under test "
            "cannot move the reference",
        ),
    )


# ==========================================================
# Entry-point builders
# ==========================================================


@dataclass(frozen=True)
class EntryPointSpec:
    """
    One entry point: what it needs, and how to run it.

    `required_asset_roles` is what lets the driver decide whether a
    branch can run WITHOUT calling it -- so an unrunnable branch is
    reported as a skip naming the missing asset, rather than as
    whatever exception the builder would have raised on its way to the
    same conclusion.
    """

    entry_point: str
    description: str
    required_asset_roles: tuple[str, ...]
    builder: Optional[Callable[[Any], BranchResult]] = None

    @property
    def implemented(self) -> bool:
        return self.builder is not None


def build_ep2_cocrystal(manifest) -> BranchResult:
    """
    EP-2 -- co-crystal ligand extracted in place, through Dock2MD's own
    code path.

    This is the real thing, not a re-implementation: `detect_ligand_residue`
    (DD-107's single detector) finds the ligand, and
    `restore_ligand_chemistry_from_complex` rebuilds it with bond orders
    from the CCD template and coordinates from the deposit. Both are the
    functions `prepare-complex`, `md run --complex` and
    `validate-docking --complex` call, so a defect here is a defect a
    user would hit.

    What the three oracles actually ask of it:

    * O1 -- did the extract-and-restore round trip reproduce the CCD's
      chemistry? `AssignBondOrdersFromTemplate` can match the wrong
      substructure embedding and transfer bond orders onto the wrong
      atoms; DD-087 is exactly that defect, found in exactly this
      function.
    * O2 -- did the ligand keep its deposited coordinates? DD-125 is a
      ligand that came through with correct chemistry and no position.
    * O3 -- did removing the ligand leave the receptor untouched?
    """

    from dock2md.ligand_chemistry_restoration import (
        resolve_ligand_resname,
        restore_ligand_chemistry_from_complex,
    )
    from dock2md.receptor_ligand_extraction import (
        extract_and_clean_receptor,
        identify_receptor_bound_ligand,
    )

    reference = manifest.canonical_reference
    structure = manifest.by_id(reference.structure_asset)
    chemistry = manifest.by_id(reference.chemistry_asset)
    if not (structure.available and chemistry.available):
        raise BranchUnavailable("EP-2 requires both the structure and chemistry assets")

    #
    # The resname is RESOLVED by Dock2MD rather than read from
    # `assets.yaml`, even though the manifest states it. That is the
    # point of the branch: detection is under test here, and taking the
    # declared answer would test everything except the step that has
    # produced the most defects.
    #
    resolved_resname = resolve_ligand_resname(
        structure.path, _resname_from_selector(manifest.ligand_selector),
    )
    candidate, _audit = identify_receptor_bound_ligand(
        structure.path, explicit_id=manifest.ligand_selector,
    )
    _coordinates, cleaned_receptor = extract_and_clean_receptor(structure.path, candidate)

    molecule = restore_ligand_chemistry_from_complex(
        structure.path, chemistry.path, resolved_resname,
    )

    return BranchResult(
        entry_point="EP-2",
        system_id=manifest.system,
        ligand=normalize_ligand(molecule),
        topology=_topology_from_pdb_text(cleaned_receptor),
        pose=normalize_pose(molecule),
        transformations=(
            {
                "operation": "identify_receptor_bound_ligand",
                "stage": "ligand_detection",
                "chosen": candidate.canonical_id,
                "reason": "automatic co-crystal ligand detection (DD-107)",
            },
            {
                "operation": "extract_and_clean_receptor",
                "stage": "receptor_extraction",
                "reason": "ligand HETATM/CONECT lines removed by line filter; "
                          "all other records preserved byte-for-byte",
            },
            {
                "operation": "restore_ligand_chemistry_from_complex",
                "stage": "ligand_chemistry_restoration",
                "reason": "bond orders from the CCD template, coordinates from the deposit",
            },
        ),
        notes=(f"Dock2MD resolved the ligand as '{resolved_resname}' ({candidate.canonical_id}).",),
    )


def build_ep3_external_docking(manifest) -> BranchResult:
    """
    EP-3 -- externally generated docking output.

    The molecule arrives from a real docking engine rather than from
    Dock2MD, which makes this the parser-regression branch: framework
    §2.2's axis, and the one the roadmap ranks highest because it is
    where the GOLD multi-file defect already appeared. It drives
    `parse_generic_pose`, the `--engine generic` path (DD-102/DD-108),
    on a real smina run's own output file.

    **Pose-generating, so it is outside O2 by construction.** A docked
    pose is *supposed* to differ from the crystal pose; comparing them
    would silently turn this evidence run into a docking-accuracy
    benchmark, which is `validate-docking`'s question (DD-097), asked
    elsewhere against different criteria. `pose=None` records that as a
    property of the entry point, never as a failure.

    `topology` is `None` for the same kind of reason: a docking output
    file carries a ligand and no receptor, so there is nothing for O3
    to assert. Both absences reach the report as skips with distinct,
    honest reasons.

    Hydrogens are stripped before normalization. **O1 is defined on the
    heavy-atom graph**, which is what every other branch and the
    reference already compare on, so this keeps EP-3 on the same basis
    rather than making a new entry point the occasion to redefine an
    oracle. smina emits the ligand with polar hydrogens only (11 atoms:
    10 heavy plus the phenol OH), which is neither the reference's zero
    nor a complex's full complement -- a good illustration of why
    hydrogen counts are a separate scientific question rather than an
    incidental field.
    """

    from rdkit import Chem

    from dock2md.generic_parser import parse_generic_pose

    outputs = [a for a in manifest.assets if a.role == "docking_output" and a.available]
    if not outputs:
        raise BranchUnavailable(
            "EP-3 requires an available docking_output asset"
        )
    docking_asset = outputs[0]

    pose = parse_generic_pose(docking_asset.path, 1)
    if pose.chemistry is None:
        #
        # The parser refuses to trust chemistry it cannot verify (a
        # bond table without hydrogens is a known-bad state, DD-082/083).
        # Recovering it would need the reference-ligand mapping pipeline,
        # which is DD-103's open investigation -- so this is reported as
        # unavailable rather than worked around.
        #
        raise BranchUnavailable(
            f"'{docking_asset.path.name}' carries no trustworthy chemistry; recovering it "
            "needs the reference-ligand atom-mapping pipeline (DD-103, open)"
        )

    heavy_only = Chem.RemoveHs(Chem.Mol(pose.chemistry.rdkit_mol))

    return BranchResult(
        entry_point="EP-3",
        system_id=manifest.system,
        ligand=normalize_ligand(heavy_only),
        topology=None,
        pose=None,
        transformations=(
            {
                "operation": "parse_generic_pose",
                "stage": "docking_output_parsing",
                "chosen": f"pose 1 of {docking_asset.provenance.get('identifier', 'output')}",
                "reason": "engine-independent pose input (DD-102); chemistry read from the file",
            },
            {
                "operation": "Chem.RemoveHs",
                "stage": "normalization",
                "atoms_removed": pose.chemistry.rdkit_mol.GetNumAtoms() - heavy_only.GetNumAtoms(),
                "reason": (
                    "O1 is defined on the heavy-atom graph, as every other branch and the "
                    "reference already are; the engine's polar-hydrogen convention is not "
                    "a chemistry difference"
                ),
            },
        ),
        notes=(
            "Pose-generating: outside O2 by construction, not failing it.",
            "A docking output carries no receptor, so O3 does not apply.",
        ),
    )


def build_ep4_generic_complex(manifest) -> BranchResult:
    """
    EP-4 -- a generic pre-made complex, the file a user already has.

    Distinct from EP-2 in the code it drives, which is the only reason
    it is worth having. EP-2 hands `restore_ligand_chemistry_from_complex`
    a raw deposit full of waters, BME and phosphates; EP-4 hands it a
    cleaned protein+ligand complex, which is the shape
    `select_ligand_lines` documents as Dock2MD's own convention ("every
    docking-derived complex writes its ligand as record type HETATM").
    That convention is a real precondition with a real failure mode: on
    a raw deposit the same call selects all 244 heteroatoms and builds
    a "molecule" of JZ4 plus 234 waters. EP-4 is the branch that
    asserts the convention holds on the input it was written for.

    It mirrors `complex_preparation.prepare_complex`'s actual sequence
    -- `resolve_ligand_resname`, then restoration against the CCD
    template, then `filter_out_ligand_lines` for the protein side --
    because a branch that approximated the real flow would validate
    something no user runs.

    **Where the oracles are read is a deliberate boundary.** The real
    flow's next step is `Chem.AddHs(..., addCoords=True)` (DD-083),
    since an MD-standard complex needs explicit hydrogens. The
    normalized records are taken BEFORE that step, and the step is
    recorded in `transformations` instead. The reason is not
    convenience: O1 compares `explicit_hydrogen_count` with zero
    tolerance, so normalizing after `AddHs` would report
    `HYDROGEN.EXCESS` against a hydrogen-free reference on every
    correct run, forever. That is a false defect in the evidence
    record, which is worse than a deferred question. The deferral is
    Stream B's `explicit_hydrogen_count` decision, and EP-4 -- not
    EP-5 -- is where it actually becomes concrete.
    """

    from rdkit import Chem

    from dock2md.ligand_chemistry_restoration import (
        resolve_ligand_resname,
        restore_ligand_chemistry_from_complex,
    )
    from dock2md.md_receptor_extraction import filter_out_ligand_lines

    reference = manifest.canonical_reference
    chemistry = manifest.by_id(reference.chemistry_asset)
    complexes = [a for a in manifest.assets if a.role == "complex" and a.available]
    if not complexes or not chemistry.available:
        raise BranchUnavailable(
            "EP-4 requires an available complex asset and the chemistry reference"
        )
    complex_asset = complexes[0]

    resolved_resname = resolve_ligand_resname(
        complex_asset.path, _resname_from_selector(manifest.ligand_selector),
    )
    molecule = restore_ligand_chemistry_from_complex(
        complex_asset.path, chemistry.path, resolved_resname,
    )

    protein_lines = filter_out_ligand_lines(
        complex_asset.path.read_text(encoding="utf-8", errors="ignore").splitlines(
            keepends=True
        ),
        resolved_resname,
    )

    hydrogenated = Chem.AddHs(molecule, addCoords=True)

    return BranchResult(
        entry_point="EP-4",
        system_id=manifest.system,
        ligand=normalize_ligand(molecule),
        topology=_topology_from_pdb_text("".join(protein_lines)),
        pose=normalize_pose(molecule),
        transformations=(
            {
                "operation": "resolve_ligand_resname",
                "stage": "ligand_detection",
                "chosen": resolved_resname,
                "reason": "auto-detected from the complex, not read from the manifest",
            },
            {
                "operation": "restore_ligand_chemistry_from_complex",
                "stage": "ligand_chemistry_restoration",
                "reason": (
                    "HETATM-convention selection; bond orders from the CCD template, "
                    "coordinates from the complex"
                ),
            },
            {
                "operation": "Chem.AddHs",
                "stage": "ligand_protonation",
                "atoms_created": hydrogenated.GetNumAtoms() - molecule.GetNumAtoms(),
                "reason": (
                    "DD-083: an MD-standard complex needs explicit hydrogens. Applied by "
                    "the real flow and recorded here, but downstream of where the oracles "
                    "read -- O1's explicit_hydrogen_count would otherwise report "
                    "HYDROGEN.EXCESS for correct behaviour"
                ),
            },
        ),
        notes=(
            f"Dock2MD resolved the ligand as '{resolved_resname}' from a cleaned complex.",
            f"AddHs created {hydrogenated.GetNumAtoms() - molecule.GetNumAtoms()} hydrogens, "
            "recorded rather than compared.",
        ),
    )


def build_ep6_apo(manifest) -> BranchResult:
    """
    EP-6 -- apo receptor, no ligand at all.

    The only entry point that participates in a single oracle, and that
    is a structural property rather than a degenerate case: a branch
    carrying no ligand can assert exactly one thing, that the RECEPTOR
    survived transformation unchanged. `normalize.py` was written for
    this shape (`ligand=None`, `pose=None`), and O1/O2 record it as
    skipped-by-construction rather than as missing evidence.

    It runs `derive_protein_only_receptor`, which is what `md run`'s
    apo mode itself calls before `prepare_apo` -- a pure line filter
    over real records, no binaries, so this stays inside T1. What O3
    then asks is a real question with a real failure mode: stripping
    the ligand, the waters, the BME and the two phosphate ions must
    leave every chain, residue and sequence position exactly as
    deposited. A filter that took one residue too many, or that
    dropped a chain along with the heteroatoms it contained, is
    precisely the `META.CHAIN_LOST` / `BEHAVIOR.SILENT_DISCARD` class
    this oracle exists for.

    The filter also carries DD-111's rule that a genuine monatomic
    metal ion is PRESERVED where an ordinary HETATM is stripped. 3HTB
    has no metal, so this branch does not exercise that path -- noted
    because the obvious next system that does (VAL-005, 1CIL, zinc)
    would exercise it for free, with no new builder.
    """

    import tempfile

    from dock2md.md_receptor_extraction import derive_protein_only_receptor

    reference = manifest.canonical_reference
    if reference is not None:
        structure = manifest.by_id(reference.structure_asset)
    else:
        #
        # Apo system without a canonical_reference (e.g. an AlphaFold
        # model or any deposit where the structure is the whole object
        # and no differential ligand comparison is possible). The
        # reference only exists for O1/O2; O3 -- the only oracle EP-6
        # participates in -- requires nothing more than a structural
        # asset that declares this entry point.
        #
        ep6_assets = [a for a in manifest.for_entry_point("EP-6") if a.available]
        if not ep6_assets:
            raise BranchUnavailable(
                f"{manifest.system} declares no available structural asset for EP-6"
            )
        structure = ep6_assets[0]
    if not structure.available:
        raise BranchUnavailable(
            f"EP-6 requires the structure asset: {structure.unavailable_reason}"
        )

    #
    # The ligand's residue name is resolved by Dock2MD rather than read
    # from the manifest, for the same reason EP-2 does it: which
    # residue counts as "the ligand" is under test here, not an input.
    # A true apo system (no ligand_selector) skips this step entirely;
    # derive_protein_only_receptor then runs with ligand_resname=None,
    # which strips all non-metal HETATM records -- the correct
    # operation on a structure that carries no docked ligand.
    #
    if manifest.ligand_selector is not None:
        from dock2md.ligand_chemistry_restoration import resolve_ligand_resname
        resolved_resname = resolve_ligand_resname(
            structure.path, _resname_from_selector(manifest.ligand_selector),
        )
    else:
        resolved_resname = None

    with tempfile.TemporaryDirectory(prefix="dock2md-ep6-") as scratch:
        #
        # Named after the source asset rather than a literal: the
        # scratch file is an output, but hardcoding any structure
        # filename here would put a second copy of a system's layout in
        # the source, free to disagree with `assets.yaml`.
        #
        apo_path = derive_protein_only_receptor(
            structure.path,
            Path(scratch) / structure.path.name,
            ligand_resname=resolved_resname,
        )
        apo_text = apo_path.read_text(encoding="utf-8", errors="ignore")

    return BranchResult(
        entry_point="EP-6",
        system_id=manifest.system,
        ligand=None,
        topology=_topology_from_pdb_text(apo_text),
        pose=None,
        transformations=(
            {
                "operation": "resolve_ligand_resname",
                "stage": "ligand_detection",
                "chosen": resolved_resname,
                "reason": "the residue the apo filter must remove (DD-107)",
            },
            {
                "operation": "derive_protein_only_receptor",
                "stage": "receptor_extraction",
                "reason": (
                    "line filter removing the ligand, CONECT records and every "
                    "non-metal HETATM; monatomic metal ions preserved (DD-111)"
                ),
            },
        ),
        notes=(
            "Carries no ligand by construction, so it participates in O3 alone -- "
            "a structural property of an apo entry point, not an exemption.",
        ),
    )


#
# The registry. Every entry point in framework §12 appears, including
# the ones with no builder yet: a run must be able to report that EP-5
# was not exercised, and an entry point silently absent from a registry
# is indistinguishable from one that passed.
#
ENTRY_POINTS: tuple[EntryPointSpec, ...] = (
    EntryPointSpec(
        "EP-1", "receptor + ligand, Dock2MD docks",
        required_asset_roles=("receptor", "ligand_reference"),
    ),
    EntryPointSpec(
        "EP-2", "co-crystal, ligand extracted in place",
        required_asset_roles=("receptor", "ligand_reference"),
        builder=build_ep2_cocrystal,
    ),
    EntryPointSpec(
        "EP-3", "external docking output",
        required_asset_roles=("docking_output", "ligand_reference"),
        builder=build_ep3_external_docking,
    ),
    EntryPointSpec(
        "EP-4", "generic pre-made complex",
        required_asset_roles=("complex", "ligand_reference"),
        builder=build_ep4_generic_complex,
    ),
    EntryPointSpec(
        "EP-5", "CHARMM-GUI export directory",
        required_asset_roles=("charmm_gui_package",),
    ),
    EntryPointSpec(
        "EP-6", "apo receptor, no ligand",
        required_asset_roles=("receptor",),
        builder=build_ep6_apo,
    ),
    EntryPointSpec(
        "EP-7", "batch / multi-ligand",
        required_asset_roles=("receptor", "ligand_reference"),
    ),
)


def entry_point_spec(entry_point: str) -> EntryPointSpec:
    for spec in ENTRY_POINTS:
        if spec.entry_point == entry_point:
            return spec
    raise KeyError(f"'{entry_point}' is not a registered entry point.")
