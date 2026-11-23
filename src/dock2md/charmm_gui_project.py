"""
charmm_gui_project.py

DD-090: resolves a real CHARMM-GUI "PDB Reader & Manipulator" +
"Ligand Reader & Modeler" job directory into the fixed set of files
Dock2MD's CHARMM/CGenFF preparation path needs. CHARMM-GUI's own
filenames are a fixed convention it generates itself, not user-chosen
-- discovered by exact expected path, never guessed at. Any other
CHARMM-GUI module's output (Solution Builder, Membrane Builder, ...)
produces a different directory layout and is refused with a
structured, itemized error naming exactly what is missing, not
silently accepted or partially supported.

Pure path resolution -- no OpenMM/ParmEd import, no file content is
read or parsed here (DD-090 Phase 1). What each file is used for is
`OpenMMPreparationBackend`'s own concern.

`resolve_charmm_ligand_resname` (below) is a deliberate, later
exception to that purity, not an erosion of it: it lazily imports
ParmEd (same lazy-import style already used elsewhere in this
project) and reads real file content, but only when a caller actually
calls it -- `resolve_charmm_gui_project` itself never calls it, so
path resolution stays pure. It lives here rather than inside a
specific backend because the ligand's residue name is a property of
the CHARMM-GUI project itself, not of whichever backend happens to
consume it -- both the OpenMM and GROMACS preparation paths need the
same answer.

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
from typing import Optional

from .exceptions import Dock2MDError
from .optional_imports import optional_dependency

_EXPECTED_LAYOUT = 'a CHARMM-GUI "PDB Reader & Manipulator" + "Ligand Reader & Modeler" job directory'

# CHARMM-GUI's own fixed output filenames for this one supported job
# type (validated against CHARMM-GUI V3.7, July 2026 -- DD-090).
#
# DD-090 bug fix: `toppar/top_all36_prot.rtf`/`par_all36m_prot.prm`
# (base CHARMM36 protein topology/parameters) were required here but
# never read anywhere downstream -- `OpenMMPreparationBackend.
# prepare_charmm()` sources the protein force field from
# `openmmforcefields`'s own bundled `charmm/charmm36.xml`, not from the
# CHARMM-GUI job's own copies. Requiring them made this validation
# stricter than the code it was validating for, so a real CHARMM-GUI
# job missing/lacking those two files (which the pipeline never
# touches) was rejected for no reason. Removed rather than left unused,
# per this project's own "validation must not be stricter than the
# implementation" standard.
#
# `ligand_rtf`/`ligand_prm`/`ligand_sdf`/`ligand_mol2` are deliberately
# NOT listed here -- see `_find_ligand_directory` (DD-117 bug fix).
_FIXED_RELATIVE_PATHS: dict[str, str] = {
    "complex_pdb": "step1_pdbreader.pdb",
    "cgenff_rtf": "toppar/top_all36_cgenff.rtf",
    "cgenff_prm": "toppar/par_all36_cgenff.prm",
}

# Top-level subdirectories that are never a ligand's own directory,
# regardless of what a real job names the ligand one after.
_RESERVED_TOP_LEVEL_DIRS = frozenset({"toppar"})


def _find_ligand_directory(directory: Path) -> "Path | None":
    """
    DD-117 bug fix: VAL-007's own real acquisition attempt (a genuinely
    fresh CHARMM-GUI "PDB Reader & Manipulator" + "Ligand Reader &
    Modeler" job for 3HTB/JZ4, not the one historical fixture DD-090
    was built and tested against) found the previous hardcoded
    `lig/lig.rtf`/`lig/lig.prm` assumption was wrong: CHARMM-GUI names
    the ligand directory AND its `.rtf`/`.prm` files after the ligand's
    own real residue name (confirmed directly -- the fresh job's real
    ligand directory is `jz4/jz4.rtf`/`jz4/jz4.prm`, not
    `lig/lig.rtf`/`lig/lig.prm`). The one existing tested fixture
    (`charmm-gui-8471736604`) only ever worked because its own ligand
    happens to be literally named residue `LIG` (confirmed via its own
    `RESI LIG` record) -- a coincidence, not evidence CHARMM-GUI's
    convention is a fixed "lig" folder name.

    Discovers the real ligand directory by scanning `directory`'s own
    immediate subdirectories (excluding `toppar`) for one carrying ANY
    real ligand-file signal -- its own `<name>.rtf`, `<name>.prm`, a
    `*.sdf`, or a `*.mol2` -- not requiring all four to already be
    present. This keeps a partial-omission case (e.g. only `.prm`
    missing) precisely reported by the caller, the same way it always
    was, rather than degrading to "the whole ligand directory is
    missing" the moment one file inside it is absent. Returns `None`
    (never raises) when zero or more than one such directory exists --
    callers fold that into the same structured missing-files error
    every other omission already produces.
    """

    candidates = [
        entry for entry in sorted(directory.iterdir())
        if entry.is_dir() and entry.name not in _RESERVED_TOP_LEVEL_DIRS
        and (
            (entry / f"{entry.name}.rtf").is_file() or (entry / f"{entry.name}.prm").is_file()
            or any(entry.glob("*.sdf")) or any(entry.glob("*.mol2"))
        )
    ]
    return candidates[0] if len(candidates) == 1 else None


def _resolve_ligand_directory_by_resname(directory: Path, ligand_resname: str) -> "Path | None":
    """
    DD-122: an explicit `charmm_gui.ligand_resname` override always wins
    over `_find_ligand_directory`'s content-sniffing auto-detection --
    the same "auto-detect by default, explicit override always wins"
    precedence `resolve_ligand_resname` (`ligand_chemistry_restoration.py`,
    DD-107/DD-110) already established for every other complex-based
    ligand-detection entry point, kept consistent here rather than
    inventing a second policy. Not a literal call into that function --
    it auto-detects a residue INSIDE an already-assembled complex PDB
    (HETATM-based), a different problem than locating CHARMM-GUI's own
    per-ligand subdirectory on disk -- but the override-wins shape is
    shared.

    CHARMM-GUI's own real convention (confirmed against both fixtures:
    `charmm-gui-8471736604`'s `lig/lig.rtf` for resname `LIG`, and
    VAL-007's `charmm-gui-8539542692`'s `jz4/jz4.rtf` for resname `JZ4`)
    is that the directory is named after the ligand's resname in
    lowercase. Falls back to a case-insensitive scan of `directory`'s
    own immediate subdirectories for a robustness margin against a
    CHARMM-GUI version that doesn't lowercase it. Returns `None` (never
    raises) when no match exists -- folded into the same structured
    missing-files error every other omission already produces.
    """

    exact = directory / ligand_resname.lower()
    if exact.is_dir():
        return exact

    target = ligand_resname.lower()
    matches = [
        entry for entry in sorted(directory.iterdir())
        if entry.is_dir() and entry.name not in _RESERVED_TOP_LEVEL_DIRS
        and entry.name.lower() == target
    ]
    return matches[0] if len(matches) == 1 else None


class CharmmGuiProjectError(Dock2MDError):
    """A `charmm_gui.directory` does not match the one supported CHARMM-GUI job layout (DD-090)."""


def resolve_charmm_ligand_resname(ligand_rtf: Path) -> str:
    """
    Reads the single `RESI` record's name out of a CHARMM-GUI ligand
    `.rtf` -- the one place a ligand's residue name is actually defined
    (never hardcoded as "LIG" here or by any caller: a different
    CHARMM-GUI job may name its ligand something else entirely).
    Shared by every backend that needs it (OpenMM, GROMACS) so there is
    exactly one implementation of "what is this ligand's residue name",
    not one per backend.
    """

    with optional_dependency("parmed", needed_for="reading a CHARMM-GUI ligand topology"):
        import parmed

    residues = parmed.charmm.CharmmParameterSet(str(ligand_rtf)).residues
    if len(residues) != 1:
        raise CharmmGuiProjectError(
            f"Expected exactly one RESI record in '{ligand_rtf}', found {sorted(residues)} -- "
            "multi-residue CHARMM-GUI ligand topologies are not supported (DD-090).",
            expected="exactly one RESI record",
            found=f"{sorted(residues)}",
        )
    return next(iter(residues))


@dataclass(frozen=True, slots=True)
class CharmmGuiProject:
    """
    Every real file Dock2MD's CHARMM/CGenFF preparation path needs,
    resolved from one CHARMM-GUI job directory (DD-090). Consumers take
    this typed object, never a raw directory/filename -- keeps the
    preparation backend's own API stable if a second CHARMM-GUI layout
    (or a different generator entirely) is ever supported later.
    """

    directory: Path
    complex_pdb: Path  # step1_pdbreader.pdb -- protein (+ ligand), CHARMM-GUI-patched (real N-/C-terminal patches applied)
    ligand_sdf: Path  # <ligand-dir>/*.sdf -- chemically-complete ligand bond-order reference (DD-083's own reference_ligand.sdf role)
    ligand_mol2: Path  # <ligand-dir>/*.mol2 -- ligand coordinates in the format cgenff_charmm2gmx.py itself reads (GROMACS path)
    ligand_rtf: Path  # <ligand-dir>/<ligand-dir>.rtf -- ligand-specific CGenFF topology (DD-117: named after the real ligand resname, e.g. jz4/jz4.rtf, not a fixed "lig" folder)
    ligand_prm: Path  # <ligand-dir>/<ligand-dir>.prm -- ligand-specific CGenFF parameters
    cgenff_rtf: Path  # toppar/top_all36_cgenff.rtf -- base CGenFF atom types the ligand's own types reference
    cgenff_prm: Path  # toppar/par_all36_cgenff.prm

    @property
    def ligand_resname(self) -> str:
        """
        The ligand's own real residue name, read from `ligand_rtf`'s
        `RESI` record -- never hardcoded (a different CHARMM-GUI job
        may name its ligand something other than "LIG"). Computed on
        access, not cached at resolution time, keeping
        `resolve_charmm_gui_project` itself pure (path resolution only,
        no file content read -- see this module's docstring); both the
        OpenMM and GROMACS preparation paths read it from here rather
        than each re-deriving it.
        """

        return resolve_charmm_ligand_resname(self.ligand_rtf)


def _dedupe_by_content(candidates: list[Path]) -> list[Path]:
    """
    Collapses byte-identical files to one representative each -- a real
    case, not hypothetical: a standalone "Ligand Reader & Modeler" job's
    own top-level directory held the SAME `.mol2` twice under a
    cosmetically different name (a browser-download rename, space vs.
    underscore), confirmed by content hash, not two real candidates.
    """

    import hashlib

    seen: dict[str, Path] = {}
    for candidate in candidates:
        digest = hashlib.md5(candidate.read_bytes()).hexdigest()
        seen.setdefault(digest, candidate)
    return sorted(seen.values())


def _auto_detect_ligand_mol2(lig_dir: "Path | None", ligand_directory: Path) -> Path:
    """
    DD-174: mirrors `resolve_charmm_gui_project`'s own `.mol2` discovery
    for the combined mode (inside the ligand subdirectory), with one
    real fallback a standalone "Ligand Reader & Modeler" job needs: that
    job's own `.mol2` lives at `ligand_directory`'s TOP level, not inside
    its `lig/`-style subdirectory (confirmed directly -- a real such job's
    subdirectory carries only `.rtf`/`.prm`/`.log`, no chemistry file at
    all). Byte-identical duplicates are collapsed first (see
    `_dedupe_by_content`); genuine ambiguity after that raises, naming
    every candidate, rather than guessing.
    """

    if lig_dir is not None:
        in_lig_dir = sorted(lig_dir.glob("*.mol2"))
        if len(in_lig_dir) == 1:
            return in_lig_dir[0]

    candidates = _dedupe_by_content(sorted(ligand_directory.glob("*.mol2")))
    if len(candidates) == 1:
        return candidates[0]

    raise CharmmGuiProjectError(
        f"Could not auto-detect a single '.mol2' under '{ligand_directory}' -- "
        f"found {[str(c) for c in candidates]}.",
        expected="exactly one real .mol2 (after collapsing byte-identical duplicates)",
        found=f"{len(candidates)} distinct candidate(s)",
        fix_suggestion="Set 'input.charmm_gui_split.ligand_mol2' (older spelling: 'charmm_gui.mol2') "
                       "explicitly to disambiguate.",
    )


def _auto_detect_ligand_reference(lig_dir: "Path | None", ligand_directory: Path, mol2: Path) -> Path:
    """
    DD-174: prefers a real `.sdf` (same discovery order as
    `_auto_detect_ligand_mol2`: the ligand subdirectory first, then
    `ligand_directory`'s top level). Falls back to the already-resolved
    `.mol2` itself when no `.sdf` exists anywhere -- a real standalone
    ligand job may ship none at all (confirmed directly) -- mirroring
    `receptor_and_pose_cgenff`'s own documented precedent ("this may
    simply be your ligand.mol2, named here on purpose"). Ambiguity (more
    than one `.sdf` candidate) still raises rather than guessing, same as
    the mol2 side.
    """

    for directory in (d for d in (lig_dir, ligand_directory) if d is not None):
        candidates = sorted(directory.glob("*.sdf"))
        if len(candidates) == 1:
            return candidates[0]
        if len(candidates) > 1:
            raise CharmmGuiProjectError(
                f"Could not auto-detect a single '.sdf' under '{directory}' -- found {[str(c) for c in candidates]}.",
                expected="exactly one .sdf",
                found=f"{len(candidates)} candidates",
                fix_suggestion="Set 'input.charmm_gui_split.reference' (older spelling: "
                               "'charmm_gui.reference') explicitly to disambiguate.",
            )
    return mol2


def resolve_charmm_gui_split_project(
    receptor_directory: Path,
    ligand_directory: Path,
    pose: Path,
    reference: Optional[Path] = None,
    mol2: Optional[Path] = None,
    ligand_resname: Optional[str] = None,
) -> CharmmGuiProject:
    """
    DD-174: resolves a CHARMM-GUI "PDB Reader & Manipulator"-only receptor
    job and a separate "Ligand Reader & Modeler"-only ligand job -- two
    independent CHARMM-GUI submissions that never shared a job ID, unlike
    `resolve_charmm_gui_project`'s one combined directory (DD-090/117/122).
    Confirmed against two real fixtures: a receptor-only job with zero
    ligand atoms in its `step1_pdbreader.pdb`, and a ligand-only job with
    zero protein atoms at all. Neither directory carries any spatial
    relationship between receptor and ligand, so `pose` (an already-built,
    externally supplied complex PDB) is a required third input here, unlike
    the combined mode where the job's own `step1_pdbreader.pdb` already
    serves that role.

    Everything else is auto-detected, the same "point at the two real
    CHARMM-GUI job directories and go" shape the combined `charmm_gui`
    mode already offers -- `reference`/`mol2` are optional overrides
    (`None` auto-detects; an explicit value always wins, same "auto by
    default, override always wins" precedence `ligand_resname` already
    has, DD-122). Auto-detection only raises when a directory genuinely
    holds more than one real candidate with no reliable way to rank them
    (confirmed directly against a real standalone ligand job) -- never a
    silent guess (DD-171).
    """

    receptor_directory = Path(receptor_directory)
    ligand_directory = Path(ligand_directory)
    pose = Path(pose)

    if not receptor_directory.is_dir():
        raise CharmmGuiProjectError(
            f"'{receptor_directory}' is not a real directory.",
            expected='a CHARMM-GUI "PDB Reader & Manipulator" job directory',
            found="no such directory",
        )
    if not ligand_directory.is_dir():
        raise CharmmGuiProjectError(
            f"'{ligand_directory}' is not a real directory.",
            expected='a CHARMM-GUI "Ligand Reader & Modeler" job directory',
            found="no such directory",
        )

    missing: list[str] = []

    complex_pdb = receptor_directory / "step1_pdbreader.pdb"
    if not complex_pdb.is_file():
        missing.append(str(complex_pdb))
    cgenff_rtf = receptor_directory / "toppar" / "top_all36_cgenff.rtf"
    cgenff_prm = receptor_directory / "toppar" / "par_all36_cgenff.prm"
    if not cgenff_rtf.is_file():
        missing.append(str(cgenff_rtf))
    if not cgenff_prm.is_file():
        missing.append(str(cgenff_prm))
    if not pose.is_file():
        missing.append(str(pose))

    lig_dir = (
        _resolve_ligand_directory_by_resname(ligand_directory, ligand_resname)
        if ligand_resname is not None
        else _find_ligand_directory(ligand_directory)
    )
    ligand_rtf = ligand_prm = None
    if lig_dir is None:
        missing.extend([
            f"{ligand_directory}/<ligand-dir>/<ligand-dir>.rtf",
            f"{ligand_directory}/<ligand-dir>/<ligand-dir>.prm",
        ])
    else:
        ligand_rtf = lig_dir / f"{lig_dir.name}.rtf"
        ligand_prm = lig_dir / f"{lig_dir.name}.prm"
        if not ligand_rtf.is_file():
            missing.append(str(ligand_rtf))
        if not ligand_prm.is_file():
            missing.append(str(ligand_prm))

    if reference is not None and not Path(reference).is_file():
        missing.append(str(reference))
    if mol2 is not None and not Path(mol2).is_file():
        missing.append(str(mol2))

    if missing:
        raise CharmmGuiProjectError(
            f"Split CHARMM-GUI input does not match the expected layout -- missing {sorted(missing)}.",
            expected=(
                "receptor_directory/step1_pdbreader.pdb, receptor_directory/toppar/"
                "top_all36_cgenff.{rtf,prm}, a ligand_directory subdirectory carrying its own "
                ".rtf/.prm, plus a real pose file"
            ),
            found=f"missing: {sorted(missing)}",
            fix_suggestion=(
                'Point charmm_gui.receptor_directory at a CHARMM-GUI "PDB Reader & Manipulator" job '
                'and charmm_gui.ligand_directory at a separate "Ligand Reader & Modeler" job -- other '
                "CHARMM-GUI modules produce a different layout that is not yet supported (DD-174)."
            ),
        )

    resolved_mol2 = Path(mol2) if mol2 is not None else _auto_detect_ligand_mol2(lig_dir, ligand_directory)
    resolved_reference = (
        Path(reference) if reference is not None
        else _auto_detect_ligand_reference(lig_dir, ligand_directory, resolved_mol2)
    )

    return CharmmGuiProject(
        directory=receptor_directory,
        complex_pdb=pose,
        ligand_sdf=resolved_reference,
        ligand_mol2=resolved_mol2,
        ligand_rtf=ligand_rtf,
        ligand_prm=ligand_prm,
        cgenff_rtf=cgenff_rtf,
        cgenff_prm=cgenff_prm,
    )


def resolve_charmm_gui_project(
    directory: Path, ligand_resname: Optional[str] = None,
) -> CharmmGuiProject:
    """
    Resolves `directory` against the one supported CHARMM-GUI layout.
    Raises `CharmmGuiProjectError` (never a bare `FileNotFoundError`)
    naming every missing path at once, not just the first one found --
    a user fixing one omission at a time against single-error feedback
    would need as many round trips as there are missing files.

    DD-122: `ligand_resname` (`charmm_gui.ligand_resname` in the YAML,
    optional) is an explicit escape hatch for
    `_find_ligand_directory`'s auto-detection -- when given, it always
    wins, bypassing the content-sniffing scan entirely in favor of
    `_resolve_ligand_directory_by_resname`. `None` (the default)
    preserves the existing auto-detect behavior unchanged.
    """

    directory = Path(directory)
    if not directory.is_dir():
        raise CharmmGuiProjectError(
            f"'{directory}' is not a real directory.",
            expected=_EXPECTED_LAYOUT,
            found="no such directory",
        )

    resolved: dict[str, Path] = {}
    missing: list[str] = []
    for field_name, relative in _FIXED_RELATIVE_PATHS.items():
        candidate = directory / relative
        if candidate.is_file():
            resolved[field_name] = candidate
        else:
            missing.append(relative)

    # DD-117: the ligand directory's own name (and its .rtf/.prm files)
    # is CHARMM-GUI's real ligand-resname-based convention, not a fixed
    # "lig" folder -- see `_find_ligand_directory`'s own docstring.
    # DD-122: an explicit `ligand_resname` bypasses that auto-detection
    # entirely -- see `_resolve_ligand_directory_by_resname`'s docstring.
    lig_dir = (
        _resolve_ligand_directory_by_resname(directory, ligand_resname)
        if ligand_resname is not None
        else _find_ligand_directory(directory)
    )
    if lig_dir is None:
        missing.extend(["<ligand-dir>/<ligand-dir>.rtf", "<ligand-dir>/<ligand-dir>.prm"])
    else:
        ligand_rtf_path = lig_dir / f"{lig_dir.name}.rtf"
        ligand_prm_path = lig_dir / f"{lig_dir.name}.prm"
        if ligand_rtf_path.is_file():
            resolved["ligand_rtf"] = ligand_rtf_path
        else:
            missing.append(f"{lig_dir.name}/{lig_dir.name}.rtf")
        if ligand_prm_path.is_file():
            resolved["ligand_prm"] = ligand_prm_path
        else:
            missing.append(f"{lig_dir.name}/{lig_dir.name}.prm")

        # *.sdf, *.mol2 -- CHARMM-GUI names these after the ligand's own
        # resname too (e.g. jz4/JZ4.sdf) rather than a fixed filename,
        # so both are discovered by pattern, not exact name.
        ligand_sdf_candidates = sorted(lig_dir.glob("*.sdf"))
        if len(ligand_sdf_candidates) == 1:
            resolved["ligand_sdf"] = ligand_sdf_candidates[0]
        elif not ligand_sdf_candidates:
            missing.append(f"{lig_dir.name}/*.sdf")
        else:
            raise CharmmGuiProjectError(
                f"'{lig_dir}' contains more than one .sdf file -- multi-ligand CHARMM-GUI jobs are not supported (DD-090).",
                expected=f"exactly one .sdf file in {lig_dir.name}/",
                found=f"{[p.name for p in ligand_sdf_candidates]}",
            )

        ligand_mol2_candidates = sorted(lig_dir.glob("*.mol2"))
        if len(ligand_mol2_candidates) == 1:
            resolved["ligand_mol2"] = ligand_mol2_candidates[0]
        elif not ligand_mol2_candidates:
            missing.append(f"{lig_dir.name}/*.mol2")
        else:
            raise CharmmGuiProjectError(
                f"'{lig_dir}' contains more than one .mol2 file -- multi-ligand CHARMM-GUI jobs are not supported (DD-090).",
                expected=f"exactly one .mol2 file in {lig_dir.name}/",
                found=f"{[p.name for p in ligand_mol2_candidates]}",
            )

    if missing:
        raise CharmmGuiProjectError(
            f"'{directory}' does not match the one supported CHARMM-GUI layout -- missing {sorted(missing)}.",
            expected=_EXPECTED_LAYOUT,
            found=f"missing: {sorted(missing)}",
            fix_suggestion=(
                'Point charmm_gui.directory at a CHARMM-GUI job that ran both "PDB Reader & Manipulator" and '
                '"Ligand Reader & Modeler" -- other CHARMM-GUI modules (Solution Builder, Membrane Builder, ...) '
                "produce a different directory layout that is not yet supported (DD-090)."
            ),
        )

    return CharmmGuiProject(directory=directory, **resolved)
