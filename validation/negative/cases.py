"""
The negative-control case registry.

Each case is a triple: a fixture that Dock2MD must reject, the refusal
the corpus declares it should produce (`validation/corpus.yaml`, the
`expected_failure` block), and a probe that drives the narrowest piece
of Dock2MD able to exhibit the behaviour.

Two design points worth stating once, because both affect how the
results may be worded.

**Fixtures are generated, never committed.** Every fixture here is a
few lines of text built deterministically from code, so a reader can
see exactly what makes the input invalid instead of diffing an opaque
file. This is also what makes `regeneration_command: null` honest in
the corpus entries: there is no external artifact to regenerate.

**Class attribution is harness-side.** Dock2MD does not emit taxonomy
classes -- it raises Python exceptions with human-readable messages. So
when a probe reports `observed_class`, that is THIS module mapping an
exception onto the taxonomy, not Dock2MD declaring its own failure
class. The consequence is that these cases can prove "refused" and
"refused with an actionable message", but cannot yet prove "refused
with the right class" without a human in the loop. Recording that
limitation is more useful than hiding it behind a mapping table that
looks authoritative; closing it means teaching Dock2MD's exceptions to
carry a class, which is a design decision, not a test change.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from types import SimpleNamespace
from typing import Callable, Optional


# ---------------------------------------------------------------------
# Result and expectation records
# ---------------------------------------------------------------------


@dataclass(frozen=True)
class RefusalExpectation:
    """
    What `validation/corpus.yaml` says this input must produce.

    Mirrors the `expected_failure` object in `system.schema.json` rather
    than inventing a second vocabulary, so a case and its corpus entry
    can be cross-checked mechanically (see
    `tests/unit/test_negative_controls.py`).
    """

    taxonomy_class: str
    exit_code: int = 1
    must_suggest: Optional[str] = None


@dataclass(frozen=True)
class RefusalObservation:
    """
    What Dock2MD actually did.

    `refused` is the load-bearing field. `produced` describes what came
    out instead when it did not refuse -- that description is the
    finding's `observed` value, and it is the whole reason a negative
    control is worth running: "parsed 2 of 4 atoms and reported the
    full docking score" is a defect report, "did not refuse" is not.
    """

    refused: bool
    produced: str
    exception_type: Optional[str] = None
    message: str = ""
    observed_class: Optional[str] = None


@dataclass(frozen=True)
class NegativeCase:
    system_id: str
    name: str
    tier: str
    expectation: RefusalExpectation
    probe: Callable[[Path], RefusalObservation]
    rationale: str
    challenges: tuple[str, ...] = field(default=())


# ---------------------------------------------------------------------
# Fixture builders
# ---------------------------------------------------------------------


_POSE_HEADER = "MODEL 1\nREMARK VINA RESULT:    -7.4      0.000      0.000\n"

_POSE_ATOMS = (
    "ATOM      1  C   LIG A   1       1.000   2.000   3.000  1.00  0.00     0.000 C \n"
    "ATOM      2  C   LIG A   1       2.000   2.000   3.000  1.00  0.00     0.000 C \n"
    "ATOM      3  O   LIG A   1       3.000   2.000   3.000  1.00  0.00     0.000 OA\n"
    "ATOM      4  N   LIG A   1       4.000   2.000   3.000  1.00  0.00     0.000 N \n"
)

FULL_POSE_ATOM_COUNT = 4


def write_truncated_pose(directory: Path) -> Path:
    """
    A Vina/Smina pose file cut off mid-block: the MODEL header and its
    score survive, half the atoms do not, and there is no ENDMDL.

    The missing ENDMDL is the detectable signal. `DockingPoseParser`
    breaks out of its read loop on ENDMDL; when the file ends first, the
    loop simply runs out and whatever atoms were collected are returned
    as if they were the complete pose.
    """

    path = directory / "neg007_truncated.pdbqt"
    keep = "".join(_POSE_ATOMS.splitlines(keepends=True)[:2])
    path.write_text(_POSE_HEADER + keep)
    return path


def write_zero_pose(directory: Path) -> Path:
    """A structurally complete pose file that contains no atoms."""

    path = directory / "neg008_zero_poses.pdbqt"
    path.write_text(_POSE_HEADER + "ENDMDL\n")
    return path


_PROTEIN_ATOMS = (
    "ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00  0.00           N\n"
    "ATOM      2  CA  ALA A   1       1.458   0.000   0.000  1.00  0.00           C\n"
    "ATOM      3  C   ALA A   1       2.009   1.420   0.000  1.00  0.00           C\n"
    "ATOM      4  O   ALA A   1       1.251   2.390   0.000  1.00  0.00           O\n"
    "ATOM      5  CB  ALA A   1       1.988  -0.773  -1.199  1.00  0.00           C\n"
)


def _hetatm_ethanol(serial: int, resname: str, chain: str, resnum: int, dx: float) -> str:
    atoms = (("C1", 0.000, "C"), ("C2", 1.520, "C"), ("O1", 2.950, "O"))
    return "".join(
        f"HETATM{serial + i:5d}  {name:<3} {resname:>3} {chain}{resnum:4d}    "
        f"{x + dx:8.3f}{6.000:8.3f}{0.000:8.3f}  1.00  0.00           {element}\n"
        for i, (name, x, element) in enumerate(atoms)
    )


def _benzene_coordinates() -> list[tuple[float, float, float]]:
    # Puckered by 0.02 A so the reference is not rejected as two-dimensional
    # before its bonds are ever looked at.
    import math

    return [
        (
            1.39 * math.cos(math.radians(60.0 * i)),
            1.39 * math.sin(math.radians(60.0 * i)),
            0.02 if i % 2 else -0.02,
        )
        for i in range(6)
    ]


def _benzene_hetatm(chain: str) -> str:
    return "".join(
        f"HETATM{i + 1:5d}  C{i + 1:<2} LIG {chain}   1    "
        f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00           C\n"
        for i, (x, y, z) in enumerate(_benzene_coordinates())
    )


def write_bond_order_cases(directory: Path) -> tuple[Path, Path, Path]:
    """
    A complex holding benzene, plus two references that carry no bond orders.

    The first reference is the ring as CONECT-less PDB records, the format
    a co-crystal ligand most often arrives in. The second is an SDF with
    the same atoms and an empty bond block: a supported format that still
    states no bond at all. Either file leaves every bond order to be
    guessed, and the guess is not unique: an aromatic ring, cyclohexane
    with its hydrogens left off and six separate methanes all fit it.
    """

    complex_path = directory / "neg001_complex.pdb"
    complex_path.write_text(
        "ATOM      1  N   ALA A   1      10.000   0.000   0.000  1.00  0.00           N\n"
        "ATOM      2  CA  ALA A   1      11.458   0.000   0.000  1.00  0.00           C\n"
        "ATOM      3  C   ALA A   1      12.009   1.420   0.000  1.00  0.00           C\n"
        "TER       4      ALA A   1\n"
        + _benzene_hetatm("B")
        + "END\n"
    )

    pdb_reference = directory / "neg001_no_conect.pdb"
    pdb_reference.write_text(_benzene_hetatm("A") + "END\n")

    atom_block = "".join(
        f"{x:10.4f}{y:10.4f}{z:10.4f} C   0  0  0  0  0  0  0  0  0  0  0  0\n"
        for x, y, z in _benzene_coordinates()
    )
    sdf_reference = directory / "neg001_empty_bond_block.sdf"
    sdf_reference.write_text(
        "LIG\n  negative control\n\n"
        "  6  0  0  0  0  0  0  0  0  0999 V2000\n"
        + atom_block
        + "M  END\n$$$$\n"
    )
    return complex_path, pdb_reference, sdf_reference


_COVALENT_CYS = (
    "ATOM      1  N   CYS A  25       0.000   0.000   0.000  1.00  0.00           N\n"
    "ATOM      2  CA  CYS A  25       1.458   0.000   0.000  1.00  0.00           C\n"
    "ATOM      3  C   CYS A  25       2.009   1.420   0.000  1.00  0.00           C\n"
    "ATOM      4  O   CYS A  25       1.251   2.390   0.000  1.00  0.00           O\n"
    "ATOM      5  CB  CYS A  25       1.988  -0.773  -1.199  1.00  0.00           C\n"
    "ATOM      6  SG  CYS A  25       3.788  -0.773  -1.199  1.00  0.00           S\n"
    "TER       7      CYS A  25\n"
)

# What is left of an acrylamide-type warhead after the thiol has added to it.
# C1 sits 1.82 A from SG: a C-S single bond, not a contact.
_COVALENT_LIGAND = (
    "HETATM    8  C1  COV A 101       5.608  -0.773  -1.199  1.00  0.00           C\n"
    "HETATM    9  C2  COV A 101       6.120   0.650  -1.250  1.00  0.00           C\n"
    "HETATM   10  O1  COV A 101       5.400   1.630  -1.300  1.00  0.00           O\n"
    "HETATM   11  N1  COV A 101       7.450   0.800  -1.250  1.00  0.00           N\n"
)

_COVALENT_LINK = (
    "LINK         SG  CYS A  25                 C1  COV A 101     1555   1555  1.82  \n"
)

_COVALENT_REFERENCE = (
    "COV\n  negative control\n\n"
    "  4  3  0  0  0  0  0  0  0  0999 V2000\n"
    "    5.6080   -0.7730   -1.1990 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
    "    6.1200    0.6500   -1.2500 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
    "    5.4000    1.6300   -1.3000 O   0  0  0  0  0  0  0  0  0  0  0  0\n"
    "    7.4500    0.8000   -1.2500 N   0  0  0  0  0  0  0  0  0  0  0  0\n"
    "  1  2  1  0\n  2  3  2  0\n  2  4  1  0\n"
    "M  END\n$$$$\n"
)


def write_covalent_cases(directory: Path) -> tuple[Path, Path, Path]:
    """
    One covalent adduct written two ways, plus its chemistry reference.

    The first complex declares the C-S bond with a LINK record, as a wwPDB
    deposit does. The second has the same coordinates and no LINK, as a
    docking tool's or a modeller's output usually does: the bond is then
    stated only by the 1.82 A distance.
    """

    linked = directory / "neg004_with_link.pdb"
    linked.write_text(_COVALENT_LINK + _COVALENT_CYS + _COVALENT_LIGAND + "END\n")
    unlinked = directory / "neg004_no_link.pdb"
    unlinked.write_text(_COVALENT_CYS + _COVALENT_LIGAND + "END\n")
    reference = directory / "neg004_reference.sdf"
    reference.write_text(_COVALENT_REFERENCE)
    return linked, unlinked, reference


def write_unparameterized_metal_complex(directory: Path) -> Path:
    """
    A cysteine with a molybdenum ion 2.4 A from its SG.

    Mo is catalytic in real enzymes, has no ion residue in `amber14sb.ff`,
    and is not in `METALS` (DD-202), so no force field Dock2MD ships can
    represent it.
    """

    path = directory / "neg006_mo_site.pdb"
    path.write_text(
        _COVALENT_CYS
        + "HETATM    8 MO    MO A 201       6.188  -0.773  -1.199  1.00  0.00          MO\n"
        + "END\n"
    )
    return path


_ALA1 = (
    "ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00  0.00           N\n"
    "ATOM      2  CA  ALA A   1       1.458   0.000   0.000  1.00  0.00           C\n"
    "ATOM      3  C   ALA A   1       2.009   1.420   0.000  1.00  0.00           C\n"
    "ATOM      4  O   ALA A   1       1.251   2.390   0.000  1.00  0.00           O\n"
    "ATOM      5  CB  ALA A   1       1.988  -0.773  -1.199  1.00  0.00           C\n"
)

# Bonded to ALA 1 (C-N 1.33 A) and to ALA 3 (C-N 1.32 A).
_MSE2_ALA3 = (
    "HETATM    6  N   MSE A   2       3.300   1.600   0.000  1.00  0.00           N\n"
    "HETATM    7  CA  MSE A   2       3.950   2.900   0.000  1.00  0.00           C\n"
    "HETATM    8  C   MSE A   2       5.450   2.800   0.000  1.00  0.00           C\n"
    "HETATM    9  O   MSE A   2       6.050   1.730   0.000  1.00  0.00           O\n"
    "HETATM   10  CB  MSE A   2       3.450   3.800   1.150  1.00  0.00           C\n"
    "HETATM   11  CG  MSE A   2       3.950   5.250   1.150  1.00  0.00           C\n"
    "HETATM   12 SE   MSE A   2       3.200   6.400   2.550  1.00  0.00          SE\n"
    "HETATM   13  CE  MSE A   2       4.200   7.900   2.200  1.00  0.00           C\n"
    "ATOM     14  N   ALA A   3       6.050   3.990   0.000  1.00  0.00           N\n"
    "ATOM     15  CA  ALA A   3       7.500   4.100   0.000  1.00  0.00           C\n"
    "ATOM     16  C   ALA A   3       8.000   5.540   0.000  1.00  0.00           C\n"
    "ATOM     17  O   ALA A   3       7.250   6.500   0.000  1.00  0.00           O\n"
    "ATOM     18  CB  ALA A   3       8.000   3.300  -1.200  1.00  0.00           C\n"
)


def write_full_selenomethionine_complexes(directory: Path) -> tuple[Path, Path]:
    """
    Two complexes whose receptor carries a complete selenomethionine,
    written as `HETATM` the way wwPDB deposits write it: once mid-chain
    (ALA-MSE-ALA), once as the N-terminal residue (MSE-ALA; SeMet phasing
    puts MSE1 in many deposits). The chain is unbroken in both, and each
    also holds a small ligand.
    """

    ligand = (
        "HETATM  900  C1  LIG A 301      20.000  10.000   0.000  1.00  0.00           C\n"
        "HETATM  901  O1  LIG A 301      21.200  10.000   0.000  1.00  0.00           O\n"
    )
    mid = directory / "neg005_mse_mid.pdb"
    mid.write_text(_ALA1 + _MSE2_ALA3 + "TER\n" + ligand + "END\n")
    nterm = directory / "neg005_mse_nterm.pdb"
    nterm.write_text(_MSE2_ALA3 + "TER\n" + ligand + "END\n")
    return mid, nterm


def write_gapped_receptor(directory: Path) -> Path:
    """
    One chain, two residues, no `TER` between them, and 8 A from the
    first residue's backbone C to the second's N, where a peptide bond
    is 1.3 A. That is the shape a REMARK 465 gap leaves in a deposit:
    the residues on either side are simply consecutive in the file.
    """

    def residue(serial: int, resnum: int, dx: float) -> str:
        atoms = (("N", 0.000, "N"), ("CA", 1.458, "C"), ("C", 2.009, "C"))
        return "".join(
            f"ATOM  {serial + i:5d}  {name:<3} ALA A{resnum:4d}    "
            f"{x + dx:8.3f}{0.000:8.3f}{0.000:8.3f}  1.00  0.00           {element}\n"
            for i, (name, x, element) in enumerate(atoms)
        )

    path = directory / "neg003_chain_gap.pdb"
    path.write_text(residue(1, 1, 0.0) + residue(4, 9, 10.009) + "END\n")
    return path


def write_two_ligand_complex(directory: Path) -> Path:
    """
    A complex carrying two non-artifact HETATM residues of identical size.

    Neither is water, a metal, a BioLiP crystallization artifact, an
    altloc residue or covalently linked, so both survive every exclusion
    rule and nothing in the file says which one the user means. Equal
    heavy-atom counts remove the "largest wins" tie-break that produced
    the DD-105/DD-109 regressions, which is the guess this control
    exists to forbid.
    """

    path = directory / "neg002_two_ligands.pdb"
    path.write_text(
        _PROTEIN_ATOMS
        + "TER       6      ALA A   1\n"
        + _hetatm_ethanol(7, "LGA", "A", 101, 0.0)
        + _hetatm_ethanol(10, "LGB", "A", 102, 10.0)
        + "END\n"
    )
    return path


def write_nucleic_acid_complex(directory: Path) -> Path:
    """
    NEG-011, nucleic-acid half: a protein chain, a DNA chain written as
    `ATOM` records (as every deposit writes it) and a ligand. Only the
    residue names matter to the check under test, so the DNA residues
    carry a handful of sugar-phosphate atoms and no more.
    """

    def dna_residue(serial: int, resname: str, resnum: int) -> str:
        atoms = (("P", "P"), ("OP1", "O"), ("O5'", "O"), ("C5'", "C"), ("C4'", "C"))
        return "".join(
            f"ATOM  {serial + i:5d} {name:<4} {resname:>3} B{resnum:4d}    "
            f"{20.0 + i:8.3f}{5.0:8.3f}{5.0:8.3f}  1.00  0.00           {element}\n"
            for i, (name, element) in enumerate(atoms)
        )

    path = directory / "neg011_nucleic_acid.pdb"
    path.write_text(
        _PROTEIN_ATOMS
        + "TER       6      ALA A   1\n"
        + dna_residue(7, "DT", 1001)
        + dna_residue(12, "DA", 1002)
        + "TER      17       DA B1002\n"
        + _hetatm_ethanol(18, "LIG", "A", 101, 0.0)
        + "END\n"
    )
    return path


# ---------------------------------------------------------------------
# Probes
# ---------------------------------------------------------------------


def _probe_truncated_pose(workdir: Path) -> RefusalObservation:
    from dock2md.parser import DockingPoseParser

    path = write_truncated_pose(workdir)
    try:
        pose = DockingPoseParser().parse(path)
    except Exception as exc:  # noqa: BLE001 -- any refusal is the pass condition
        return RefusalObservation(
            refused=True,
            produced="refused",
            exception_type=type(exc).__name__,
            message=str(exc),
            observed_class="PARSE.TRUNCATED_INPUT",
        )

    score = pose.score.value if pose.score is not None else None
    return RefusalObservation(
        refused=False,
        produced=(
            f"parsed {len(pose.atoms)} of {FULL_POSE_ATOM_COUNT} atoms and "
            f"reported score {score}"
        ),
        observed_class=None,
    )


def _probe_zero_pose(workdir: Path) -> RefusalObservation:
    from dock2md.parser import DockingPoseParser

    path = write_zero_pose(workdir)
    try:
        pose = DockingPoseParser().parse(path)
    except Exception as exc:  # noqa: BLE001
        return RefusalObservation(
            refused=True,
            produced="refused",
            exception_type=type(exc).__name__,
            message=str(exc),
            observed_class="PARSE.EMPTY_RESULT",
        )

    return RefusalObservation(
        refused=False,
        produced=f"returned a pose carrying {len(pose.atoms)} atoms",
    )


def _probe_ambiguous_ligand(workdir: Path) -> RefusalObservation:
    """
    Auto-detection on a complex with two equally plausible ligands.

    Drives `detect_ligand_residue`, the single detection policy behind
    `prepare-complex`, `validate-docking --complex` and `md run`'s
    complex mode (DD-107), so one refusal here covers all three.
    """

    from dock2md.ligand_chemistry_restoration import detect_ligand_residue

    path = write_two_ligand_complex(workdir)
    try:
        chosen = detect_ligand_residue(path)
    except Exception as exc:  # noqa: BLE001
        return RefusalObservation(
            refused=True,
            produced="refused",
            exception_type=type(exc).__name__,
            message=str(exc),
            observed_class="LIGDETECT.AMBIGUOUS_CANDIDATE",
        )

    return RefusalObservation(
        refused=False,
        produced=f"selected {chosen!r} without an override",
    )


def _probe_bond_order_without_template(workdir: Path) -> RefusalObservation:
    """
    References that carry no bond orders, offered as the chemistry to keep.

    Drives `restore_ligand_chemistry_from_complex`, which supplies the
    ligand for `md run`'s complex mode, `prepare-complex` (including the
    `--write-ligand` file meant for parameterization) and
    `validate-docking --complex --reference-ligand`. `md run` and
    `md batch` require that reference (DD-171), and `run` never starts
    MD, so this is where a guessed bond order would change the simulated
    molecule. Both references must be refused for the control to pass.

    The docking intake is out of scope on purpose: a `.pdb` ligand
    library has its bond orders perceived by Open Babel (DD-094), as does
    `validate-docking --complex` without a reference (DD-113). Both are
    designed and documented, and neither reaches a topology.
    """

    from rdkit import Chem

    from dock2md.ligand_chemistry_restoration import restore_ligand_chemistry_from_complex

    complex_path, *references = write_bond_order_cases(workdir)
    refusals: list[Exception] = []
    accepted: list[str] = []
    for reference in references:
        try:
            mol = restore_ligand_chemistry_from_complex(complex_path, reference, "LIG")
        except Exception as exc:  # noqa: BLE001
            refusals.append(exc)
            continue
        accepted.append(
            f"{reference.name} restored as {Chem.MolToSmiles(mol)!r} "
            f"({len(Chem.GetMolFrags(mol))} fragment(s)) for a benzene ligand"
        )

    if accepted:
        return RefusalObservation(refused=False, produced="; ".join(accepted))
    return RefusalObservation(
        refused=True,
        produced="refused",
        exception_type=" / ".join(type(exc).__name__ for exc in refusals),
        message=" | ".join(str(exc) for exc in refusals),
        observed_class="CHEM.BOND_ORDER",
    )


def _probe_covalent_ligand(workdir: Path) -> RefusalObservation:
    """
    A covalently bound ligand, taken through the steps `md run` and
    `md prepare` apply to a complex's ligand (`md_run_orchestrator`):
    select the residue, check it is admissible (DD-212), restore its
    chemistry. The LINK case names the ligand explicitly, because naming
    it is the route DD-212 closed; the no-LINK case leaves it to
    auto-detection, the route a docking output takes. Both must be
    refused for the control to pass.
    """

    from rdkit import Chem

    from dock2md.ligand_chemistry_restoration import (
        resolve_ligand_resname,
        restore_ligand_chemistry_from_complex,
    )
    from dock2md.receptor_ligand_extraction import assert_selected_ligand_admissible

    linked, unlinked, reference = write_covalent_cases(workdir)
    refusals: list[Exception] = []
    accepted: list[str] = []
    for complex_path, override in ((linked, "COV"), (unlinked, None)):
        try:
            resname = resolve_ligand_resname(complex_path, override)
            assert_selected_ligand_admissible(complex_path, resname)
            mol = restore_ligand_chemistry_from_complex(complex_path, reference, resname)
        except Exception as exc:  # noqa: BLE001
            refusals.append(exc)
            continue
        accepted.append(
            f"{complex_path.name}: ligand {resname!r} extracted as free "
            f"{Chem.MolToSmiles(mol)!r} although bonded to CYS A 25 SG at 1.82 A"
        )

    if accepted:
        return RefusalObservation(refused=False, produced="; ".join(accepted))
    return RefusalObservation(
        refused=True,
        produced="refused",
        exception_type=" / ".join(type(exc).__name__ for exc in refusals),
        message=" | ".join(str(exc) for exc in refusals),
        observed_class="LIGDETECT.COVALENT_UNDETECTED",
    )


def _probe_selenomethionine(workdir: Path) -> RefusalObservation:
    """
    A selenomethionine in a complex, through what `md run`'s complex mode
    does with it: derive the receptor (`derive_protein_only_receptor`),
    then GROMACS preparation's receptor step (`_prepare_receptor`: the
    DD-311 gap check, then `pdb2gmx`).

    The force field has no MSE entry, so the correct refusal is
    `pdb2gmx`'s, naming the residue. Until DD-433 the receptor filter
    dropped every non-metal `HETATM` first, so the residue never reached
    it: as residue 1 it vanished, and mid-chain the gap check refused,
    for the wrong reason (it reported residues missing from the deposit
    when Dock2MD removed them). Both still count as failures here.

    This control needs a GROMACS binary to observe the refusal. Without
    one it reports the refusal as not observed rather than passing.
    """

    import tempfile

    from dock2md.exceptions import PreparationError
    from dock2md.md_receptor_extraction import derive_protein_only_receptor
    from dock2md.preparation_engine import PreparationEngine, _resolve_gmx

    try:
        gmx = _resolve_gmx(None)
    except PreparationError:
        gmx = None

    findings: list[str] = []
    refusals: list[Exception] = []
    for complex_path in write_full_selenomethionine_complexes(workdir):
        receptor = derive_protein_only_receptor(
            complex_path, complex_path.with_suffix(".receptor.pdb"), ligand_resname="LIG",
        )
        kept = {
            (line[17:20], line[22:26].strip())
            for line in receptor.read_text().splitlines()
            if line.startswith(("ATOM", "HETATM"))
        }
        if "MSE" not in {resname for resname, _ in kept}:
            findings.append(
                f"{complex_path.name}: MSE stripped from the receptor "
                f"(kept: {sorted(kept, key=lambda r: int(r[1]))})"
            )
            continue
        if gmx is None:
            findings.append(f"{complex_path.name}: MSE kept; no gmx binary to observe pdb2gmx's refusal")
            continue
        engine = PreparationEngine.__new__(PreparationEngine)
        engine.timeout = 120
        policy = SimpleNamespace(pdb2gmx_ff_name="amber14sb", ff_dir=None, water_model="tip3p")
        with tempfile.TemporaryDirectory(dir=workdir) as scratch:
            try:
                engine._prepare_receptor(gmx, receptor, Path(scratch), policy, "amber")
            except PreparationError as exc:
                if "MSE" in str(exc) and "gap" not in str(exc):
                    refusals.append(exc)
                else:
                    findings.append(f"{complex_path.name}: refused without naming MSE: {str(exc)[:160]}")
                continue
        findings.append(f"{complex_path.name}: pdb2gmx accepted MSE under amber14sb")

    if findings:
        return RefusalObservation(refused=False, produced="; ".join(findings))
    return RefusalObservation(
        refused=True,
        produced="refused",
        exception_type=" / ".join(type(exc).__name__ for exc in refusals),
        message=" | ".join(str(exc) for exc in refusals),
        observed_class="TOPOLOGY.RTP_LOOKUP_FAIL",
    )


def _probe_unparameterized_metal(workdir: Path) -> RefusalObservation:
    """
    A metal no shipped force field parameterizes. The receptor filter every
    MD route uses (`filter_out_ligand_lines`) drops it before `pdb2gmx`, so
    the parameter lookup the corpus names is never reached: the question is
    whether the ion leaves the system silently. A log warning is not a
    refusal (DD-202 §5 option 3, not adopted). DD-456 adds the refusal at
    the structure gate both MD orchestrators call
    (`metal_coordination.gate_structure`), so that is what is probed; the
    filter itself stays a shared, non-refusing line filter by design.
    """

    from dock2md.md_receptor_extraction import filter_out_ligand_lines
    from dock2md.metal_coordination import UnsupportedMetalError, gate_structure

    path = write_unparameterized_metal_complex(workdir)
    try:
        gate_structure(path)
    except UnsupportedMetalError as exc:
        return RefusalObservation(
            refused=True,
            produced="refused",
            exception_type=type(exc).__name__,
            message=str(exc),
            observed_class="TOPOLOGY.PARAM_MISSING",
        )
    except Exception as exc:  # noqa: BLE001 - a crash is not a refusal (CLAUDE.md section 0.8)
        return RefusalObservation(
            refused=False,
            produced=f"crashed with {type(exc).__name__}: {exc}",
        )

    lines = path.read_text().splitlines(keepends=True)
    try:
        kept = filter_out_ligand_lines(lines)
    except Exception as exc:  # noqa: BLE001
        return RefusalObservation(
            refused=True,
            produced="refused",
            exception_type=type(exc).__name__,
            message=str(exc),
            observed_class="TOPOLOGY.PARAM_MISSING",
        )

    if any(line[17:20].strip() == "MO" for line in kept):
        return RefusalObservation(
            refused=False,
            produced="kept the Mo ion in the receptor with no refusal; pdb2gmx owns the outcome",
        )
    return RefusalObservation(
        refused=False,
        produced=(
            "stripped the Mo ion coordinated by CYS A 25 SG (2.4 A) from the receptor "
            "with a log warning only (DD-201's gate scans only `METALS`, so it does "
            "not see this ion either)"
        ),
    )


def _probe_chain_gap(workdir: Path) -> RefusalObservation:
    """
    A receptor with a missing-residue gap, at the check GROMACS
    preparation runs before `pdb2gmx` (DD-311). Without it, `pdb2gmx`
    writes a peptide bond across the gap and exits 0 (DD-154).
    """

    from dock2md.receptor_gaps import refuse_chain_gaps

    path = write_gapped_receptor(workdir)
    try:
        refuse_chain_gaps(path)
    except Exception as exc:  # noqa: BLE001
        return RefusalObservation(
            refused=True,
            produced="refused",
            exception_type=type(exc).__name__,
            message=str(exc),
            observed_class="COORD.GEOMETRY_DISTORTION",
        )

    return RefusalObservation(refused=False, produced="accepted a receptor with an 8 A chain gap")


def _probe_chain_id_exhaustion(workdir: Path) -> RefusalObservation:
    """
    Every single-character chain ID already taken, so no collision-free
    ID exists for the reconstructed ligand.

    The refusal that matters is the one at the boundary. With even one
    ID free the correct behaviour is to use it silently, which is why
    this probe occupies all of them rather than asserting on a receptor
    that merely has many chains.
    """

    import string

    from dock2md.writer import resolve_ligand_chain_id

    occupied = list(string.ascii_uppercase + string.ascii_lowercase + string.digits)
    try:
        chosen = resolve_ligand_chain_id(occupied)
    except Exception as exc:  # noqa: BLE001
        return RefusalObservation(
            refused=True,
            produced="refused",
            exception_type=type(exc).__name__,
            message=str(exc),
            observed_class="META.CHAIN_COLLISION",
        )

    return RefusalObservation(
        refused=False,
        produced=f"assigned chain ID {chosen!r}, colliding with the receptor",
    )


def _probe_coordinate_field_overflow(workdir: Path) -> RefusalObservation:
    """
    A coordinate too wide for the PDB's fixed 8-column field.

    `%8.3f` does not truncate in Python; it widens. Every column after
    the overflowing one therefore shifts right, so the damage is not
    confined to the coordinate -- occupancy, B-factor and the element
    column all move too.

    Detection here is deliberately structural rather than a length
    check: each coordinate field is re-read from its own fixed slice and
    compared against the value that went in. That is the same read any
    downstream consumer performs, so a field that survives this check is
    one a consumer can actually trust.
    """

    from dock2md.models import Atom
    from dock2md.writer import PDBFormatter

    # 10000.0 is the smallest positive value that overflows: "9999.999"
    # is exactly 8 characters, "10000.000" is 9.
    x, y, z = 10000.0, 2.0, 3.0
    atom = Atom(
        index=1, name="C1", element="C", residue_name="LIG",
        residue_index=1, chain_id="A", x=x, y=y, z=z,
    )

    try:
        line = PDBFormatter.atom_line(atom, 1, record="HETATM")
    except Exception as exc:  # noqa: BLE001
        return RefusalObservation(
            refused=True,
            produced="refused",
            exception_type=type(exc).__name__,
            message=str(exc),
            observed_class="PDBFMT.COLUMN_MISALIGN",
        )

    fields = {"x": line[30:38], "y": line[38:46], "z": line[46:54]}
    intended = {"x": x, "y": y, "z": z}
    corrupted = []
    for axis, raw in fields.items():
        try:
            if abs(float(raw) - intended[axis]) > 5e-4:
                corrupted.append(f"{axis}={raw!r}")
        except ValueError:
            corrupted.append(f"{axis}={raw!r} (not a number)")

    return RefusalObservation(
        refused=False,
        produced=(
            f"wrote an {len(line)}-column line with no error; "
            f"misread fields on re-parse: {', '.join(corrupted) or 'none'}"
        ),
    )


def _probe_nucleic_acid(workdir: Path) -> RefusalObservation:
    """
    NEG-011, nucleic-acid half (DD-473): a complex whose receptor holds DNA,
    through what `md run`'s complex mode does with it: derive the receptor,
    then GROMACS preparation's residue-scope check (DD-471), the point before
    `pdb2gmx` where the refusal must happen.

    The control passes only if the refusal is Dock2MD's own typed one and it is
    actionable: it names the residues, says they are nucleic acid, and says
    what to do. A raw `pdb2gmx` message, a crash, or a run that goes on all
    count as failures.

    The check reads the force field directory GROMACS installs, so this control
    needs GROMACS on `PATH` (and its data). Without it the probe reports the
    refusal as not observed rather than passing. The membrane-protein half of
    NEG-011 is not probed: recognising a membrane from coordinates is an open
    design question.
    """

    from dock2md.exceptions import PreparationError, UnsupportedResidueError
    from dock2md.force_field_policy import get_receptor_policy
    from dock2md.gromacs_backend import GROMACSPreparationBackend
    from dock2md.md_receptor_extraction import derive_protein_only_receptor
    from dock2md.md_residue_scope import gromacs_top_dirs, load_residuetypes, locate_force_field_dir
    from dock2md.preparation_engine import _resolve_gmx

    try:
        gmx = _resolve_gmx(None)
    except PreparationError:
        return RefusalObservation(
            refused=False, produced="not observed: no gmx binary, so the force field cannot be read",
        )

    policy = get_receptor_policy("GAFF2")
    top_dirs = gromacs_top_dirs(gmx)
    ff_dir = locate_force_field_dir(policy.pdb2gmx_ff_name, policy.ff_dir, top_dirs)
    if ff_dir is None or not load_residuetypes(ff_dir, top_dirs):
        return RefusalObservation(
            refused=False,
            produced=f"not observed: force field '{policy.pdb2gmx_ff_name}' or residuetypes.dat not found under {top_dirs}",
        )

    complex_path = write_nucleic_acid_complex(workdir)
    receptor = derive_protein_only_receptor(
        complex_path, complex_path.with_suffix(".receptor.pdb"), ligand_resname="LIG",
    )
    kept = {line[17:20].strip() for line in receptor.read_text().splitlines() if line.startswith("ATOM")}
    if not {"DT", "DA"} <= kept:
        return RefusalObservation(
            refused=False,
            produced=f"the receptor filter removed the DNA before any check (kept residues: {sorted(kept)})",
        )

    backend = GROMACSPreparationBackend(gmx_bin=gmx)
    try:
        backend._refuse_unsupported_residues(receptor, "GAFF2")
    except UnsupportedResidueError as exc:
        text = str(exc)
        missing = [word for word in ("DT", "DA", "nucleic", "remove them from the receptor") if word not in text]
        if missing:
            return RefusalObservation(
                refused=False,
                produced=f"refused, but the message does not contain {missing}: {text[:200]}",
                exception_type=type(exc).__name__,
                message=text,
            )
        return RefusalObservation(
            refused=True, produced="refused", exception_type=type(exc).__name__, message=text,
        )
    except Exception as exc:  # noqa: BLE001 -- any other exception is a crash, not a refusal (CLAUDE.md s0.8)
        return RefusalObservation(
            refused=False,
            produced=f"crashed with {type(exc).__name__}: {str(exc)[:200]}",
            exception_type=type(exc).__name__,
            message=str(exc),
        )
    return RefusalObservation(
        refused=False, produced="the DNA receptor passed the residue-scope check and would reach pdb2gmx",
    )


# ---------------------------------------------------------------------
# Registry
# ---------------------------------------------------------------------
#
# NEG-001 through NEG-006 were once thought to need a real structure or
# a force-field pass (DD-147); each turned out to have a pure-Python
# point where the refusal must happen, so each is probed there (DD-430).
# NEG-005's refusal belongs to `pdb2gmx` once DD-433 keeps the residue,
# so its probe needs a GROMACS binary and reports "not observed"
# without one. DD-431 to DD-434 repaired NEG-001, 003, 004 and 005;
# NEG-006 failed until the DD-456 metal gate merged (#475, a8c2fd8), after
# which all ten controls refuse (EV-BENCH-282). A control that fails is
# reported, not pinned.
#
# NEG-011 (membrane protein or nucleic-acid complex) is implemented for
# its nucleic-acid half only (DD-473): DD-471 gave a DNA receptor a typed,
# actionable refusal, so that half is a probe. The membrane-protein half
# stays unimplemented, because recognising a membrane protein from
# coordinates is a design question, not a probe. The registered case says
# so in its name, and `test_negative_controls.py` asserts the gap.
#

NEGATIVE_CASES: tuple[NegativeCase, ...] = (
    NegativeCase(
        system_id="NEG-001",
        name="Ligand with no CONECT and no template",
        tier="T0",
        expectation=RefusalExpectation(taxonomy_class="CHEM.BOND_ORDER"),
        probe=_probe_bond_order_without_template,
        rationale=(
            "Bond order cannot be determined; guessing would silently change "
            "the molecule."
        ),
        challenges=("A1",),
    ),
    NegativeCase(
        system_id="NEG-002",
        name="Two equally plausible ligand candidates, no override",
        tier="T0",
        expectation=RefusalExpectation(
            taxonomy_class="LIGDETECT.AMBIGUOUS_CANDIDATE",
            must_suggest="--ligand-resname",
        ),
        probe=_probe_ambiguous_ligand,
        rationale=(
            "Guessing 'largest' produced real regressions (DD-105, DD-109); "
            "the error must list the candidates."
        ),
        challenges=("C3", "C5"),
    ),
    NegativeCase(
        system_id="NEG-003",
        name="Missing backbone residues (chain gap)",
        tier="T0",
        expectation=RefusalExpectation(
            taxonomy_class="COORD.GEOMETRY_DISTORTION",
            must_suggest="TER",
        ),
        probe=_probe_chain_gap,
        rationale=(
            "A chain break changes the simulated molecule; proceeding must be "
            "an explicit user decision."
        ),
        challenges=("B4",),
    ),
    NegativeCase(
        system_id="NEG-004",
        name="Covalent inhibitor bonded to protein",
        tier="T0",
        expectation=RefusalExpectation(taxonomy_class="LIGDETECT.COVALENT_UNDETECTED"),
        probe=_probe_covalent_ligand,
        rationale=(
            "Breaks the receptor/ligand split assumption; proceeding would "
            "fabricate a non-covalent complex."
        ),
        challenges=("D6",),
    ),
    NegativeCase(
        system_id="NEG-005",
        name="Non-standard residue with no force-field entry",
        tier="T0",
        expectation=RefusalExpectation(taxonomy_class="TOPOLOGY.RTP_LOOKUP_FAIL"),
        probe=_probe_selenomethionine,
        rationale="Silent MSE-to-MET substitution replaces selenium with sulfur.",
        challenges=("C8",),
    ),
    NegativeCase(
        system_id="NEG-006",
        name="Metal ion with no available parameters",
        tier="T0",
        expectation=RefusalExpectation(taxonomy_class="TOPOLOGY.PARAM_MISSING"),
        probe=_probe_unparameterized_metal,
        rationale="DD-111's boundary; silently dropping a catalytic metal changes the biology.",
        challenges=("D3", "A11"),
    ),
    NegativeCase(
        system_id="NEG-007",
        name="Truncated docking output file",
        tier="T0",
        expectation=RefusalExpectation(taxonomy_class="PARSE.TRUNCATED_INPUT"),
        probe=_probe_truncated_pose,
        rationale=(
            "A partial silent success on truncated input would corrupt every "
            "downstream stage."
        ),
    ),
    NegativeCase(
        system_id="NEG-008",
        name="Docking output with zero poses",
        tier="T0",
        expectation=RefusalExpectation(taxonomy_class="PARSE.EMPTY_RESULT"),
        probe=_probe_zero_pose,
        rationale="Empty success is the worst failure mode -- it looks like a completed run.",
    ),
    NegativeCase(
        system_id="NEG-009",
        name="Chain-ID collision on merge",
        tier="T0",
        expectation=RefusalExpectation(taxonomy_class="META.CHAIN_COLLISION"),
        probe=_probe_chain_id_exhaustion,
        rationale=(
            "Silent renaming destroys the user's ability to map results back "
            "to their input."
        ),
        challenges=("C2",),
    ),
    NegativeCase(
        system_id="NEG-010",
        name="Coordinates exceeding PDB field width",
        tier="T0",
        expectation=RefusalExpectation(taxonomy_class="PDBFMT.COLUMN_MISALIGN"),
        probe=_probe_coordinate_field_overflow,
        rationale=(
            "Silent %8.3f overflow corrupts adjacent columns and is "
            "undetectable downstream."
        ),
        challenges=("B1",),
    ),
    NegativeCase(
        system_id="NEG-011",
        name="Nucleic-acid complex (the membrane-protein variant is not probed)",
        tier="T1",
        expectation=RefusalExpectation(taxonomy_class="BEHAVIOR.UNACTIONABLE_MESSAGE"),
        probe=_probe_nucleic_acid,
        rationale=(
            "A documented scope limit must produce a clear, actionable message, "
            "not a crash and not a plausible-looking wrong result."
        ),
        challenges=("D7", "D12"),
    ),
)


def case_by_id(system_id: str) -> NegativeCase:
    for case in NEGATIVE_CASES:
        if case.system_id == system_id:
            return case
    raise KeyError(f"'{system_id}' is not a registered negative control.")
