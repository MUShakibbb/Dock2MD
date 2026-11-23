"""
complex_preparation.py

`dock2md prepare-complex`: restores trustworthy ligand chemistry onto
an existing protein-ligand complex (any origin -- a real co-crystal, a
manually built model, another tool's output) while preserving both the
protein's and the ligand's own real coordinates, and writes the result
as a single MD-standard complex PDB.

Reuses `ligand_chemistry_restoration.py`'s `restore_ligand_chemistry_
from_complex` -- the exact `AllChem.AssignBondOrdersFromTemplate`
mechanism `dock2md md run`'s complex mode already relies on internally
-- unchanged. Deliberately NOT `chemistry.py`'s `AtomMapper`: this
command targets the "I already have a complex" starting point, not the
"I have a bare pose that needs reconciling against a docking engine's
own conventions" one `build` solves.

TODO(DD-103B), scoped to the fallback branch only by DD-217 (2026-09-06):
see `ligand_chemistry_restoration.py`'s own module docstring -- the
primary restoration path now enumerates isomorphisms and gates them on
chiral volumes; the arbitrary-single-match caveat survives only in that
function's zero-match `AssignBondOrdersFromTemplate` fallback.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

from pathlib import Path
from typing import Optional

from rdkit import Chem

from .exceptions import (
    ChemistryMismatchError,
    ChiralInversionError,
    Dock2MDError,
    FileParsingError,
    StereochemicalAmbiguityError,
)
from .ligand_chemistry_restoration import (
    LigandDetectionError,
    _refuse_flat_reference,
    _refuse_multifragment_reference,
    detect_ligand_residue,
    resolve_ligand_resname,
    restore_ligand_chemistry_from_complex,
)
from .md_receptor_extraction import filter_out_ligand_lines
from .receptor_ligand_extraction import _element_from_pdb_line, assert_selected_ligand_admissible

# Re-exported for backward compatibility: `detect_ligand_residue` now
# canonically lives in `ligand_chemistry_restoration.py` (DD-105,
# shared with `dock2md md run`'s complex mode), not duplicated here.
__all__ = [
    "ComplexPreparationError",
    "SUPPORTED_POSE_ENGINES",
    "SUPPORTED_POSE_EXTENSIONS",
    "count_poses_in_file",
    "detect_ligand_residue",
    "prepare_complex",
    "reconstruct_ligand",
    "reconstruct_ligand_from_pose",
    "write_reconstructed_ligand",
]

SUPPORTED_POSE_ENGINES: tuple[str, ...] = (
    "auto", "vina", "smina", "gnina", "autodock4", "rdock", "gold", "generic",
)
SUPPORTED_POSE_EXTENSIONS: tuple[str, ...] = (
    ".pdbqt", ".sdf", ".sd", ".mol", ".mol2", ".pdb", ".dlg",
)


def _complete_ligand_hydrogens(ligand_mol: "Chem.Mol") -> "Chem.Mol":
    """
    The one place ligand hydrogens are completed.

    Same unconditional step `md run`'s own complex mode already applies
    (DD-083) -- a real complex's ligand coordinates, X-ray-derived or
    otherwise, generally carry only heavy atoms, and an MD-standard
    ligand needs explicit hydrogens.

    Extracted so `prepare_complex` and `reconstruct_ligand` cannot drift.
    If one of them ever completed hydrogens differently from the other,
    the ligand written for external parameterization would stop being the
    ligand that went into the complex -- which is exactly the kind of
    silent divergence that is expensive to notice later.
    """

    ligand_mol = Chem.AddHs(ligand_mol, addCoords=True)
    _restore_ligand_pdb_residue_info(ligand_mol)
    return ligand_mol


def reconstruct_ligand(
    complex_path: Path,
    reference_ligand_path: Path,
    ligand_resname: Optional[str] = None,
) -> "Chem.Mol":
    """
    The reconstructed ligand ALONE -- chemically complete, on the
    complex's own real coordinates.

    This is precisely what `prepare_complex` builds internally and then
    merges into a complex, and until now the package computed it and
    threw it away. `ligand_chemistry_restoration.py`'s own docstring
    already anticipated the use: a chemically complete ligand "stands on
    its own for inspection and for external submission, e.g. CGenFF
    web-service upload".

    The reference file supplies bond orders and formal charges; the
    complex supplies the pose. Nothing is inferred from 3D geometry, so
    a ligand's protonation state is whatever the reference says it is --
    which is the entire point when the protonation state is the thing
    being studied.
    """

    complex_path = _require_real_file("Complex", complex_path)
    resolved_resname = resolve_ligand_resname(complex_path, ligand_resname)
    assert_selected_ligand_admissible(complex_path, resolved_resname)
    ligand_mol = _restore_ligand_checked(
        complex_path, Path(reference_ligand_path), resolved_resname,
        preserve_all_dock2md_errors=True,
    )
    return _complete_ligand_hydrogens(ligand_mol)


def _validate_reconstructed_ligand_suffix(output_path: Path) -> str:
    output_path = Path(output_path)
    suffix = output_path.suffix.lower()
    if suffix not in (".sdf", ".mol", ".pdb"):
        raise ComplexPreparationError(
            f"Cannot write a reconstructed ligand to '{output_path.name}': "
            f"unsupported extension '{suffix or "(none)"}'.",
            fix_suggestion=(
                "Use .sdf (recommended -- keeps bond orders and formal "
                "charges), .mol, or .pdb for inspection only."
            ),
        )
    return suffix


def write_reconstructed_ligand(ligand_mol: "Chem.Mol", output_path: Path) -> Path:
    """
    Write a reconstructed ligand, dispatching on suffix only.

    `.sdf`/`.mol` keep bond orders and formal charges, which is what an
    external parameterization service needs; `.pdb` does not, and is
    offered only for inspection. Refusing an unknown suffix rather than
    guessing keeps a typo from silently producing a format that drops the
    chemistry this function exists to preserve.
    """

    output_path = Path(output_path)
    suffix = _validate_reconstructed_ligand_suffix(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    if suffix == ".pdb":
        output_path.write_text(Chem.MolToPDBBlock(ligand_mol), encoding="utf-8")
    elif suffix == ".sdf":
        mol_block = Chem.MolToMolBlock(ligand_mol)
        if not mol_block.endswith("\n"):
            mol_block += "\n"
        output_path.write_text(mol_block + "$$$$\n", encoding="utf-8")
    else:
        Chem.MolToMolFile(ligand_mol, str(output_path))
    return output_path




class ComplexPreparationError(Dock2MDError):
    """`dock2md prepare-complex` failed -- never a raw exception reaching the caller."""


def _require_real_file(label: str, path: Path) -> Path:

    path = Path(path)
    if not path.exists():
        raise ComplexPreparationError(
            f"{label} not found: '{path}'.",
            expected="an existing file",
            found="no such file",
            fix_suggestion=f"Check the --{label.lower().replace(' ', '-')} path.",
        )
    if path.is_dir():
        raise ComplexPreparationError(
            f"{label} path is a directory, not a file: '{path}'.",
            expected="an existing file",
            found="a directory",
            fix_suggestion=f"Point --{label.lower().replace(' ', '-')} at a file.",
        )
    return path


def _restore_ligand_checked(
    complex_path: Path,
    reference_ligand_path: Path,
    ligand_resname: str,
    *,
    preserve_all_dock2md_errors: bool = False,
) -> "Chem.Mol":
    try:
        return restore_ligand_chemistry_from_complex(
            complex_path, reference_ligand_path, ligand_resname,
        )
    except Exception as exc:
        if preserve_all_dock2md_errors and isinstance(exc, Dock2MDError):
            raise
        if isinstance(
            exc,
            (
                ComplexPreparationError,
                LigandDetectionError,
                StereochemicalAmbiguityError,
                ChiralInversionError,
            ),
        ):
            raise
        raise ComplexPreparationError(
            f"Could not restore ligand chemistry from '{reference_ligand_path}' "
            f"onto '{complex_path}': {exc}",
            fix_suggestion=(
                "Confirm the reference ligand is the same compound as the complex's "
                "own ligand, and that the complex's ligand records are complete."
            ),
        ) from exc


_BASE36_DIGITS = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"


_MAX_PDB_HYDROGEN_COUNTER = 999 + 36**3


def _format_pdb_hydrogen_name(counter: int) -> str:
    """Format a guaranteed 4-character PDB hydrogen atom name (DD-502)."""
    if counter < 100:
        return f" H{counter:<2d}"
    if counter < 1000:
        return f"H{counter:03d}"
    if counter > _MAX_PDB_HYDROGEN_COUNTER:
        raise ComplexPreparationError(
            f"Ligand exceeds the maximum number of unique 4-character PDB hydrogen atom names ({_MAX_PDB_HYDROGEN_COUNTER}).",
            expected="a small-molecule ligand fitting PDB 4-character atom-name space",
            found=f"hydrogen counter {counter}",
        )
    # Base-36 suffix for ligands with >=1000 hydrogens (fits 3 chars up to 47,655).
    n = counter - 1000
    chars: list[str] = []
    for _ in range(3):
        chars.append(_BASE36_DIGITS[n % 36])
        n //= 36
    return "H" + "".join(reversed(chars))


def _restore_ligand_pdb_residue_info(mol: Chem.Mol) -> None:
    """
    `Chem.AddHs(mol, addCoords=True)` does not give newly added
    hydrogens the same `AtomPDBResidueInfo` (residue name/chain id/
    residue number) their parent heavy atom carries -- RDKit leaves
    them with none at all, which `Chem.MolToPDBBlock` then writes as a
    separate, blank-chain "UNL" residue instead of the ligand's own
    residue. Confirmed directly against a real file (3HTB + JZ4): every
    added hydrogen came back as `UNL     1` instead of `JZ4 A 167`.
    Copies each new hydrogen's residue identity from the one heavy atom
    it's bonded to -- there is always exactly one, since these are the
    hydrogens `AddHs` just attached.
    """

    used_names: set[str] = set()
    for atom in mol.GetAtoms():
        info = atom.GetPDBResidueInfo()
        if info is not None:
            used_names.add(info.GetName().strip())

    h_counter = 1
    for atom in mol.GetAtoms():

        if atom.GetAtomicNum() != 1 or atom.GetPDBResidueInfo() is not None:
            continue

        heavy_neighbor = next(
            (neighbor for neighbor in atom.GetNeighbors() if neighbor.GetAtomicNum() != 1),
            None,
        )
        if heavy_neighbor is None or heavy_neighbor.GetPDBResidueInfo() is None:
            continue

        parent_info = heavy_neighbor.GetPDBResidueInfo()
        while True:
            atom_name = _format_pdb_hydrogen_name(h_counter)
            h_counter += 1
            if atom_name.strip() not in used_names:
                used_names.add(atom_name.strip())
                break
        atom.SetMonomerInfo(
            Chem.AtomPDBResidueInfo(
                atomName=atom_name,
                residueName=parent_info.GetResidueName(),
                residueNumber=parent_info.GetResidueNumber(),
                chainId=parent_info.GetChainId(),
                insertionCode=parent_info.GetInsertionCode(),
                isHeteroAtom=parent_info.GetIsHeteroAtom(),
            )
        )


def prepare_complex(
    complex_path: Path,
    reference_ligand_path: Path,
    output_path: Path,
    ligand_resname: Optional[str] = None,
) -> Path:
    """
    Restores the reference ligand's real chemistry onto `complex_path`'s
    own ligand coordinates, and writes a single complex PDB combining
    the input's unchanged protein records with the chemistry-restored,
    now fully-hydrogenated ligand.
    """

    complex_path = _require_real_file("Complex", complex_path)
    reference_ligand_path = _require_real_file("Reference ligand", reference_ligand_path)

    #
    # DD-105: auto-detect the ligand residue only when the caller
    # didn't already specify one -- an explicit `--ligand-resname`
    # (e.g. the CHARMM-GUI ATOM-typed-ligand case, where detection's
    # HETATM-only scan wouldn't find anything anyway) always wins,
    # unchanged. Shared with `dock2md md run`'s complex mode
    # (`md_run_orchestrator.py::_load_docked_mol`) via the same
    # `resolve_ligand_resname` -- one detection policy, not two.
    #
    ligand_resname = resolve_ligand_resname(complex_path, ligand_resname)
    # DD-432: the output is an MD-standard complex, so the residue must pass the
    # same admissibility check `md run` applies (DD-212): not covalently bound to
    # the protein, by LINK/CONECT or by distance, no altlocs, one MODEL.
    assert_selected_ligand_admissible(complex_path, ligand_resname)

    ligand_mol = _restore_ligand_checked(complex_path, reference_ligand_path, ligand_resname)
    ligand_mol = _complete_ligand_hydrogens(ligand_mol)

    protein_lines = filter_out_ligand_lines(
        complex_path.read_text(encoding="utf-8-sig", errors="ignore").splitlines(keepends=True),
        ligand_resname,
    )
    # The input's own terminal `END` (if any) must not end up in the
    # middle of the output, before the restored ligand's records are
    # appended -- a single `END` is added once, below, for the whole
    # combined file.
    protein_lines = [line for line in protein_lines if not line.startswith("END")]
    ligand_block = Chem.MolToPDBBlock(ligand_mol)
    ligand_lines = [
        line for line in ligand_block.splitlines(keepends=True)
        if line.startswith(("HETATM", "ATOM"))
    ]

    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text("".join(protein_lines) + "".join(ligand_lines) + "END\n", encoding="utf-8")

    return output_path


def _validate_pose_engine(engine: str) -> str:
    norm = str(engine).strip().lower()
    if norm not in SUPPORTED_POSE_ENGINES:
        raise ComplexPreparationError(
            f"Unsupported docking engine '{engine}' for pose reconstruction.",
            expected=f"one of {', '.join(SUPPORTED_POSE_ENGINES)}",
            found=repr(engine),
            fix_suggestion="Pass --engine auto (default) or one of the supported engine names.",
        )
    return norm


def _validate_pose_index(pose: int) -> int:
    if isinstance(pose, bool) or not isinstance(pose, int) or pose < 1:
        raise ComplexPreparationError(
            f"Pose number must be a positive integer (>= 1), got {pose!r}.",
            expected="a 1-based positive integer (--pose 1, 2, ...)",
            found=repr(pose),
            fix_suggestion="Pass --pose 1 for the first pose, or any 1-based pose index present in the file.",
        )
    return pose


def _split_mol2_blocks(text: str) -> list[str]:
    marker = "@<TRIPOS>MOLECULE"
    blocks: list[str] = []
    cur: list[str] = []
    for line in text.splitlines(keepends=True):
        if line.strip().startswith(marker):
            if cur:
                blocks.append("".join(cur))
            cur = [line]
        elif cur:
            cur.append(line)
    if cur:
        blocks.append("".join(cur))
    return blocks


def _split_pdb_model_blocks(text: str) -> list[list[str]]:
    models: list[list[str]] = []
    cur: list[str] = []
    in_model = False
    has_model = False
    for line in text.lstrip("\ufeff").splitlines():
        rec = line[:6].strip()
        if rec == "MODEL":
            has_model = True
            if in_model and cur:
                models.append(cur)
            cur = []
            in_model = True
            continue
        if rec == "ENDMDL":
            if in_model:
                models.append(cur)
                cur = []
                in_model = False
            continue
        if rec in ("ATOM", "HETATM"):
            cur.append(line)
    if in_model and cur:
        models.append(cur)
    if not has_model:
        return [cur] if cur else []
    return [m for m in models if m]


def _non_empty_pdbqt_model_numbers(text: str) -> list[int]:
    """
    Return the physical 1-based MODEL numbers (or `[1]` when unframed) for
    every non-empty ligand pose block in a `.pdbqt` file, skipping flexible
    receptor side chains (`BEGIN_RES .. END_RES`).
    """
    has_model = False
    in_model = False
    in_flex = False
    cur_has_atom = False
    cur_num = 0
    non_empty: list[int] = []
    for line in text.lstrip("\ufeff").splitlines():
        rec = line[:6].strip()
        if rec == "MODEL":
            has_model = True
            if in_model and cur_has_atom:
                non_empty.append(cur_num)
            try:
                cur_num = int(line.split()[1])
            except (IndexError, ValueError):
                cur_num += 1
            in_model = True
            in_flex = False
            cur_has_atom = False
            continue
        if rec == "ENDMDL":
            if in_model and cur_has_atom:
                non_empty.append(cur_num)
            in_model = False
            in_flex = False
            cur_has_atom = False
            continue
        if line.startswith("BEGIN_RES"):
            in_flex = True
            continue
        if line.startswith("END_RES"):
            in_flex = False
            continue
        if not in_flex and rec in ("ATOM", "HETATM"):
            cur_has_atom = True
    if in_model and cur_has_atom:
        non_empty.append(cur_num)
    if not has_model:
        return [1] if cur_has_atom else []
    return non_empty


def _check_pose_engine_extension(pose_path: Path, suffix: str, norm_engine: str) -> None:
    if norm_engine == "autodock4" and suffix != ".dlg":
        raise ComplexPreparationError(
            f"Engine 'autodock4' requires a .dlg docking log, but got '{pose_path.name}'.",
            expected="a .dlg file when --engine autodock4 is set",
            found=f"'{pose_path.name}' ({suffix})",
            fix_suggestion="Omit --engine (use auto) or select --engine vina/smina/gnina/generic.",
        )
    if suffix == ".dlg" and norm_engine not in ("auto", "autodock4"):
        raise ComplexPreparationError(
            f"Engine '{norm_engine}' cannot read AutoDock 4 .dlg file '{pose_path.name}'.",
            expected="--engine auto or --engine autodock4 for .dlg files",
            found=f"--engine {norm_engine}",
            fix_suggestion="Pass --engine autodock4 or omit --engine.",
        )


def count_poses_in_file(pose_path: Path, engine: str = "auto") -> int:
    """
    Count how many poses are present in a single- or multi-pose docking file
    (DD-504). Used by both `reconstruct_ligand_from_pose` for bounds checking
    and the Colab Stage 4b UI to hide the pose selector on single-pose files.
    """

    pose_path = _require_real_file("Pose file", pose_path)
    norm_engine = _validate_pose_engine(engine)
    suffix = pose_path.suffix.lower()
    if suffix not in SUPPORTED_POSE_EXTENSIONS:
        raise ComplexPreparationError(
            f"Unsupported pose file format '{suffix or '(none)'}' for '{pose_path.name}'.",
            expected=f"one of {', '.join(SUPPORTED_POSE_EXTENSIONS)}",
            found=f"'{pose_path.name}'",
            fix_suggestion=(
                "Supply a docked ligand pose in .pdbqt, .sdf/.sd, .mol, .mol2, .pdb, or .dlg format, "
                "or use --complex for a protein-ligand complex PDB."
            ),
        )

    _check_pose_engine_extension(pose_path, suffix, norm_engine)

    if suffix == ".dlg":
        from .autodock4_parser import _parse_docked_section
        return len(_parse_docked_section(pose_path))

    if suffix == ".pdbqt":
        text = pose_path.read_text(encoding="utf-8-sig", errors="ignore")
        return len(_non_empty_pdbqt_model_numbers(text))

    if suffix == ".pdb":
        text = pose_path.read_text(encoding="utf-8-sig", errors="ignore")
        return len(_split_pdb_model_blocks(text))

    if suffix == ".mol":
        mol = Chem.MolFromMolFile(str(pose_path), sanitize=False, removeHs=False)
        return 1 if (mol is not None and mol.GetNumAtoms() > 0) else 0

    if suffix in (".sdf", ".sd"):
        supplier = Chem.SDMolSupplier(str(pose_path), sanitize=False, removeHs=False)
        return sum(1 for mol in supplier if mol is not None and mol.GetNumAtoms() > 0)

    if suffix == ".mol2":
        text = pose_path.read_text(encoding="utf-8-sig", errors="ignore")
        return len(_split_mol2_blocks(text))

    return 0


def _docking_pose_from_rdkit_mol(mol: "Chem.Mol", pose_number: int, filename: str):
    from .models import Atom, DockingPose

    if mol.GetNumConformers() == 0:
        raise FileParsingError(
            f"Pose {pose_number} in '{filename}' has no 3D coordinates.",
            expected="a 3D ligand pose conformer",
            found="0 conformers",
        )
    conf = mol.GetConformer()
    atoms = []
    for idx, atom in enumerate(mol.GetAtoms()):
        pos = conf.GetAtomPosition(idx)
        sym = atom.GetSymbol()
        atoms.append(
            Atom(
                index=idx + 1,
                name=f"{sym}{idx + 1}",
                element=sym,
                residue_name="LIG",
                residue_index=1,
                chain_id="L",
                x=float(pos.x),
                y=float(pos.y),
                z=float(pos.z),
                occupancy=1.0,
                bfactor=0.0,
                charge=float(atom.GetFormalCharge()),
                record_type="HETATM",
                name_is_synthetic=True,
            )
        )
    if not atoms:
        raise FileParsingError(f"Pose {pose_number} in '{filename}' contains no atoms.")
    return DockingPose(pose_number=pose_number, atoms=atoms, score=None, filename=filename)


def _docking_pose_from_mol2_block(block: str, pose_number: int, filename: str):
    from .models import Atom, DockingPose

    pt = Chem.GetPeriodicTable()
    in_atoms = False
    atoms = []
    for raw in block.splitlines():
        s = raw.strip()
        if not s:
            continue
        if s.startswith("@<TRIPOS>"):
            in_atoms = s.upper().startswith("@<TRIPOS>ATOM")
            continue
        if not in_atoms:
            continue
        parts = s.split()
        if len(parts) < 6:
            continue
        try:
            idx = int(parts[0])
            name = parts[1]
            x, y, z = float(parts[2]), float(parts[3]), float(parts[4])
            sybyl = parts[5]
        except ValueError as exc:
            raise FileParsingError(
                f"Malformed @<TRIPOS>ATOM line in '{filename}' pose {pose_number}: {raw!r}"
            ) from exc
        raw_el = sybyl.split(".", 1)[0]
        if raw_el.upper() in ("DU", "LP", "ANY", "HEV", "HET", "HAL"):
            raise FileParsingError(
                f"Unsupported dummy/pseudo atom type '{sybyl}' in '{filename}' pose {pose_number}."
            )
        elem = raw_el[0].upper() + raw_el[1:].lower() if len(raw_el) > 1 else raw_el.upper()
        try:
            pt.GetAtomicNumber(elem)
        except Exception as exc:
            raise FileParsingError(
                f"Unrecognized element '{raw_el}' (from '{sybyl}') in '{filename}' pose {pose_number}."
            ) from exc
        atoms.append(
            Atom(
                index=idx,
                name=name,
                element=elem,
                residue_name="LIG",
                residue_index=1,
                chain_id="L",
                x=x,
                y=y,
                z=z,
                occupancy=1.0,
                bfactor=0.0,
                charge=0.0,
                record_type="HETATM",
            )
        )
    if not atoms:
        raise FileParsingError(f"Pose {pose_number} in '{filename}' contains no @<TRIPOS>ATOM records.")
    return DockingPose(pose_number=pose_number, atoms=atoms, score=None, filename=filename)


def _docking_pose_from_pdb_lines(lines: list[str], pose_number: int, filename: str):
    from .models import Atom, DockingPose

    pt = Chem.GetPeriodicTable()
    atoms = []
    for i, line in enumerate(lines, start=1):
        rec = line[:6].strip()
        if rec not in ("ATOM", "HETATM") or len(line) < 54:
            continue
        name = line[12:16].strip()
        elem = _element_from_pdb_line(line)
        if not elem:
            raise FileParsingError(f"Cannot determine element for PDB atom {name!r} in '{filename}'.")
        try:
            pt.GetAtomicNumber(elem)
        except Exception as exc:
            raise FileParsingError(
                f"Unrecognized element '{elem}' in '{filename}' pose {pose_number}."
            ) from exc
        try:
            atom_idx = int(line[6:11]) if line[6:11].strip() else i
            res_idx = int(line[22:26]) if line[22:26].strip() else 1
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
        except ValueError as exc:
            raise FileParsingError(
                f"Malformed coordinate line in '{filename}' pose {pose_number}: {line!r}"
            ) from exc
        atoms.append(
            Atom(
                index=atom_idx,
                name=name or f"{elem}{i}",
                element=elem,
                residue_name=line[17:20].strip() or "LIG",
                residue_index=res_idx,
                chain_id=line[21].strip() or "L",
                x=x,
                y=y,
                z=z,
                occupancy=1.0,
                bfactor=0.0,
                charge=0.0,
                record_type=rec,
            )
        )
    if not atoms:
        raise FileParsingError(f"Pose {pose_number} in '{filename}' contains no ATOM/HETATM records.")
    return DockingPose(pose_number=pose_number, atoms=atoms, score=None, filename=filename)


def _parse_pose_for_reconstruction(pose_path: Path, pose: int, engine: str):
    from .autodock4_parser import parse_autodock4_pose
    from .gnina_parser import parse_gnina_pose
    from .gold_parser import parse_gold_pose
    from .parser import DockingPoseParser
    from .rdock_parser import parse_rdock_pose
    from .smina_parser import parse_smina_pose

    suffix = pose_path.suffix.lower()
    _check_pose_engine_extension(pose_path, suffix, engine)

    pdbqt_pose = pose
    if suffix == ".pdbqt" and engine != "gnina":
        model_nums = _non_empty_pdbqt_model_numbers(
            pose_path.read_text(encoding="utf-8-sig", errors="ignore")
        )
        if 1 <= pose <= len(model_nums):
            pdbqt_pose = model_nums[pose - 1]

    if engine == "vina":
        return DockingPoseParser().parse(pose_path, pose=pdbqt_pose)
    if engine == "smina" and suffix == ".pdbqt":
        return parse_smina_pose(pose_path, pdbqt_pose)
    if engine == "gnina" and suffix == ".pdbqt":
        return parse_gnina_pose(pose_path, pose)
    if engine == "autodock4" or suffix == ".dlg":
        return parse_autodock4_pose(pose_path, pose)
    if engine == "rdock":
        return parse_rdock_pose(pose_path, pose)
    if engine == "gold" and pose_path.name.lower().startswith("gold_soln_"):
        return parse_gold_pose(pose_path, pose)

    if suffix == ".pdbqt":
        return DockingPoseParser().parse(pose_path, pose=pdbqt_pose)

    if suffix == ".mol":
        mol = Chem.MolFromMolFile(str(pose_path), sanitize=False, removeHs=False)
        if mol is None:
            raise FileParsingError(f"Unable to read MDL molfile pose '{pose_path}'.")
        return _docking_pose_from_rdkit_mol(mol, pose, pose_path.name)

    if suffix in (".sdf", ".sd"):
        supplier = Chem.SDMolSupplier(str(pose_path), sanitize=False, removeHs=False)
        valid = [m for m in supplier if m is not None and m.GetNumAtoms() > 0]
        if pose > len(valid):
            raise ComplexPreparationError(
                f"Pose {pose} requested, but '{pose_path.name}' contains {len(valid)} pose(s)."
            )
        return _docking_pose_from_rdkit_mol(valid[pose - 1], pose, pose_path.name)

    if suffix == ".mol2":
        blocks = _split_mol2_blocks(pose_path.read_text(encoding="utf-8-sig", errors="ignore"))
        if pose > len(blocks):
            raise ComplexPreparationError(
                f"Pose {pose} requested, but '{pose_path.name}' contains {len(blocks)} pose(s)."
            )
        return _docking_pose_from_mol2_block(blocks[pose - 1], pose, pose_path.name)

    if suffix == ".pdb":
        models = _split_pdb_model_blocks(pose_path.read_text(encoding="utf-8-sig", errors="ignore"))
        if pose > len(models):
            raise ComplexPreparationError(
                f"Pose {pose} requested, but '{pose_path.name}' contains {len(models)} pose(s)."
            )
        return _docking_pose_from_pdb_lines(models[pose - 1], pose, pose_path.name)

    raise ComplexPreparationError(
        f"Unsupported pose file format '{suffix or '(none)'}' for '{pose_path.name}'."
    )


def _load_reference_ligand_for_pose(reference_ligand_path: Path):
    from .models import Atom, Ligand
    from .parser import LigandParser
    from .rdkit_utils import RDKitTopologyExtractor

    suffix = reference_ligand_path.suffix.lower()
    if suffix == ".mol":
        mol = Chem.MolFromMolFile(str(reference_ligand_path), removeHs=False)
        if mol is None:
            raise FileParsingError(
                f"Unable to parse MDL molfile reference '{reference_ligand_path}'."
            )
        if mol.GetNumConformers() == 0:
            raise FileParsingError(
                f"Reference molfile '{reference_ligand_path}' contains no 3D conformer."
            )
        conf = mol.GetConformer()
        atoms = [
            Atom(
                index=i + 1,
                name=f"{a.GetSymbol()}{i + 1}",
                element=a.GetSymbol(),
                residue_name="LIG",
                residue_index=1,
                chain_id="L",
                x=float(conf.GetAtomPosition(i).x),
                y=float(conf.GetAtomPosition(i).y),
                z=float(conf.GetAtomPosition(i).z),
                occupancy=1.0,
                bfactor=0.0,
                charge=float(a.GetFormalCharge()),
                record_type="HETATM",
                name_is_synthetic=True,
            )
            for i, a in enumerate(mol.GetAtoms())
        ]
        bonds = RDKitTopologyExtractor.extract_bonds(mol)
        ref_ligand = Ligand(
            filename=reference_ligand_path.name,
            name=reference_ligand_path.stem,
            rdkit_mol=mol,
            atoms=atoms,
            bonds=bonds,
            formal_charge=Chem.GetFormalCharge(mol),
            heavy_atom_count=mol.GetNumHeavyAtoms(),
            total_atom_count=mol.GetNumAtoms(),
        )
    else:
        ref_ligand = LigandParser().parse(reference_ligand_path)

    ref_mol = ref_ligand.rdkit_mol
    if ref_mol is None:
        ref_mol = RDKitTopologyExtractor.to_rdkit(ref_ligand)
    _refuse_flat_reference(ref_mol, reference_ligand_path)
    _refuse_multifragment_reference(ref_mol, reference_ligand_path)
    return ref_ligand


def reconstruct_ligand_from_pose(
    pose_path: Path,
    reference_ligand_path: Path,
    pose: int = 1,
    engine: str = "auto",
) -> "Chem.Mol":
    """
    DD-504: Reconstruct a standalone MD-ready ligand directly from a single-
    or multi-pose docked ligand file plus an authoritative reference ligand,
    without requiring a protein-ligand complex PDB.

    Applies Dock2MD's exact `AtomMapper` -> `CoordinateTransfer` (DD-242 /
    DD-479 / DD-495 tetrahedral & E/Z stereochemistry + geometry gates) ->
    `HydrogenOptimizer` -> `BondOrderPreserver` chain, then ensures explicit
    hydrogens are present and relaxed with heavy atoms fixed.
    """

    from .chemistry import (
        AtomMapper,
        BondOrderPreserver,
        CoordinateTransfer,
        HydrogenOptimizer,
    )
    from .dependency_tracking import record_use

    pose_path = _require_real_file("Pose file", pose_path)
    reference_ligand_path = _require_real_file("Reference ligand", reference_ligand_path)
    norm_engine = _validate_pose_engine(engine)
    pose_num = _validate_pose_index(pose)

    total_poses = count_poses_in_file(pose_path, engine=norm_engine)
    if total_poses < 1:
        raise ComplexPreparationError(
            f"Pose file '{pose_path.name}' contains no readable ligand poses.",
            expected="at least 1 docked ligand pose",
            found="0 poses",
            fix_suggestion="Confirm the file is a non-empty docking output or pose structure.",
        )
    if pose_num > total_poses:
        raise ComplexPreparationError(
            f"Pose {pose_num} requested, but '{pose_path.name}' contains {total_poses} pose(s).",
            expected=f"a pose number between 1 and {total_poses}",
            found=f"--pose {pose_num}",
            fix_suggestion=f"Choose a pose between 1 and {total_poses} (default: 1).",
        )

    docking_pose = _parse_pose_for_reconstruction(pose_path, pose_num, norm_engine)
    reference_ligand = _load_reference_ligand_for_pose(reference_ligand_path)

    mapping = AtomMapper(reference_ligand, docking_pose).map()
    reconstructed = CoordinateTransfer(reference_ligand, mapping).transfer()
    reconstructed = HydrogenOptimizer(reconstructed).optimize()

    if reference_ligand.rdkit_mol is not None and reconstructed.rdkit_mol is not None:
        if not BondOrderPreserver.verify(reference_ligand.rdkit_mol, reconstructed.rdkit_mol):
            raise ChemistryMismatchError(
                "Bond-order preservation check failed: the reconstructed ligand's "
                "bonds no longer match the reference ligand's bonds."
            )

    mol = reconstructed.rdkit_mol
    if mol is None:
        from .rdkit_utils import RDKitTopologyExtractor
        mol = RDKitTopologyExtractor.to_rdkit(reconstructed)

    # Ensure explicit hydrogens are complete even when the user's reference SDF
    # stored implicit hydrogens, relaxing only newly added Hs with heavy atoms fixed.
    needs_hs = any(a.GetTotalNumHs(includeNeighbors=False) > 0 for a in mol.GetAtoms())
    if needs_hs:
        mol = _complete_ligand_hydrogens(mol)
        from .models import Atom as _Atom, Ligand as _Ligand
        from .rdkit_utils import RDKitTopologyExtractor as _RTE

        conf = mol.GetConformer()
        atoms_h = [
            _Atom(
                index=i + 1,
                name=f"{a.GetSymbol()}{i + 1}",
                element=a.GetSymbol(),
                residue_name="LIG",
                residue_index=1,
                chain_id="L",
                x=float(conf.GetAtomPosition(i).x),
                y=float(conf.GetAtomPosition(i).y),
                z=float(conf.GetAtomPosition(i).z),
                occupancy=1.0,
                bfactor=0.0,
                charge=float(a.GetFormalCharge()),
                record_type="HETATM",
                name_is_synthetic=True,
            )
            for i, a in enumerate(mol.GetAtoms())
        ]
        lig_h = _Ligand(
            filename=reference_ligand.filename,
            name=reference_ligand.name,
            rdkit_mol=mol,
            atoms=atoms_h,
            bonds=_RTE.extract_bonds(mol),
            formal_charge=Chem.GetFormalCharge(mol),
            heavy_atom_count=mol.GetNumHeavyAtoms(),
            total_atom_count=mol.GetNumAtoms(),
        )
        lig_h = HydrogenOptimizer(lig_h).optimize()
        if lig_h.rdkit_mol is not None:
            mol = lig_h.rdkit_mol
    else:
        _restore_ligand_pdb_residue_info(mol)

    record_use("rdkit", detail="standalone pose ligand reconstruction")
    return mol
