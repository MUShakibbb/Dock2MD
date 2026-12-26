"""
restraint_generation.py

DD-157 §6/§7: Protocol v2's ligand-restraint pipeline step. Never
called by a v1 run -- wired into `md_run_orchestrator.py` only inside
the `protocol.version == "v2"` branch (authorized 2026-08-09,
controlled v1-vs-v2 experiment only). `preparation_engine.py` and
`topology_merge.py` are never edited to support this; both stay
completely v1/v2-neutral, and this module is called strictly after
they finish, as a v2-only post-processing step.

Two real gaps this module closes (found by direct source reading, not
assumed):

1. `gmx pdb2gmx` writes a protein `posre.itp` into every workspace
   already, and the receptor `.top` it produces already carries an
   unconditional `#ifdef POSRES / #include "posre.itp" / #endif`
   block -- v1 never activates it (`define` is never emitted), so it
   is dormant machinery, not a gap to build.
2. There is NO equivalent for the ligand. ACPYPE's own wrapper
   `ligand_GMX_OPLS.top` does carry a `#ifdef POSRES_LIG` block and a
   `posre_ligand.itp` file, but `preparation_engine.py` never uses
   that wrapper -- it uses the bare `ligand_GMX.itp` moleculetype file
   instead (`parameterization_backend.GromacsLigandTopology.itp_path`),
   which has no restraint block at all. So `posre_Ligand.itp` (a name
   deliberately distinct from ACPYPE's orphaned `posre_ligand.itp`)
   and its `#ifdef POSRES_LIG` topology hook are genuinely new
   artifacts this module must generate.

DD-157 §5: the restraint-release ladder's decreasing force constant
lives in the posre file's CONTENT, not in `define` (GROMACS's `define`
cannot carry a numeric value) -- `define = -DPOSRES -DPOSRES_LIG`
stays constant through stages 0-4; only the included files' `fc`
columns change between windows. Per DD-157 §6, the protein and ligand
posre files are regenerated PAIRED at the same k for every window, so
`rewrite_posres_itp_force_constant` rewrites both in one call.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import re
import shutil
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

from .exceptions import SimulationError

_FORCEFIELD_INCLUDE_RE = re.compile(r'(#include\s+"[^"]*forcefield\.itp"\s*\n)')
_LIGAND_INCLUDE_RE_TEMPLATE = r'(#include\s+"[^"]*{filename}"\s*\n)'
_INDEX_GROUP_HEADER_RE = re.compile(r"^\s*\[\s*(\S+)\s*\]\s*$", re.MULTILINE)
_POSRES_HEADER_RE = re.compile(r"\[\s*position_restraints\s*\]\s*\n")
_POSRES_ROW_RE = re.compile(
    r"^(\s*)(\d+)(\s+)(\d+)(\s+)([-\d.eE+]+)(\s+)([-\d.eE+]+)(\s+)([-\d.eE+]+)(\s*(?:;.*)?)$",
    re.MULTILINE,
)


@dataclass(frozen=True, slots=True)
class RestraintArtifacts:
    """The real files `generate_posres_ligand` writes -- referenced by
    `restraint_release`'s per-window rewrite and by the topology's own
    `#ifdef POSRES_LIG` include."""

    posres_itp_path: Path
    ndx_path: Path
    ligand_index_group: str


def _run_gmx(
    cmd: list[str], *, cwd: Path, stdin_text: str, gmx_bin: str,
    timeout: Optional[float], description: str,
) -> subprocess.CompletedProcess:
    try:
        result = subprocess.run(
            cmd, cwd=cwd, input=stdin_text, capture_output=True, text=True,
            timeout=timeout, check=False,
        )
    except subprocess.TimeoutExpired as exc:
        raise SimulationError(f"{description} timed out after {timeout}s.") from exc
    except OSError as exc:
        raise SimulationError(f"Could not execute {description} ('{gmx_bin}'): {exc}") from exc
    if result.returncode != 0:
        raise SimulationError(
            f"{description} exited {result.returncode}.\n"
            f"stdout:\n{result.stdout}\nstderr:\n{result.stderr}",
        )
    return result


def generate_posres_ligand(
    coordinate_path: Path,
    ligand_resname: str,
    workspace: Path,
    *,
    gmx_bin: str,
    force_constant_kj_mol_nm2: float,
    timeout: Optional[float] = None,
) -> RestraintArtifacts:
    """
    Builds a heavy-atom-only index group for the ligand (`gmx make_ndx`,
    selecting `r <resname> & ! a H*` -- DD-157 §3: "restraining H is
    pointless and would over-constrain" for a small molecule), then
    generates `posre_Ligand.itp` from it (`gmx genrestr`).

    `coordinate_path` is the full solvated complex (protein + ligand +
    water + ions) -- `gmx genrestr` writes atom indices as they appear
    in whatever `-f` file it is given, not renumbered per-molecule. But
    `posre_Ligand.itp` is `#include`d *inside the ligand's own
    moleculetype block* (`insert_posres_lig_include`, this module),
    which is numbered locally (1..N_ligand_atoms) like every GROMACS
    moleculetype. Running `make_ndx`/`genrestr` directly against the
    complex therefore writes global system indices (e.g. 2615) into a
    file grompp reads as if they were local (valid range 1-22) --
    confirmed as a real `grompp` fatal error ("Atom index ... out of
    bounds") during the DD-151 campaign's first v2 run, not a
    theoretical concern.

    Fixed by extracting a ligand-only coordinate file first (`gmx
    trjconv` on a whole-residue `r <resname>` index group, which
    preserves atom order and therefore reproduces the ligand
    moleculetype's own 1..N numbering) and running `make_ndx`/`genrestr`
    against THAT file instead of the complex -- exactly how `pdb2gmx`
    itself keeps the protein's `posre.itp` indices local, by having
    already generated it from a protein-only coordinate file.

    The new groups are selected by NUMERIC INDEX, not name: GROMACS
    auto-generates its own per-residue default groups (e.g. a bare
    `MOL` group already exists for most ligand residue names before
    `make_ndx` ever runs), so the freshly added group's auto-generated
    name routinely collides with a pre-existing one -- confirmed live
    (two groups both named `MOL` in the same `.ndx`, which made
    `gmx trjconv` refuse the ambiguous name and re-prompt, exhausting
    stdin). The freshly added group is always the LAST entry (index
    `len(groups) - 1`, since `make_ndx` numbers from 0), which is
    unambiguous regardless of what GROMACS chose to call it.
    """

    workspace = Path(workspace)
    extract_ndx_path = workspace / "ligand_extract.ndx"
    ligand_only_gro = workspace / "ligand_only.gro"
    ndx_path = workspace / "ligand_restraint.ndx"
    posres_path = workspace / "posre_Ligand.itp"

    _run_gmx(
        [gmx_bin, "make_ndx", "-f", str(coordinate_path), "-o", str(extract_ndx_path)],
        cwd=workspace, stdin_text=f"r {ligand_resname}\nq\n",
        gmx_bin=gmx_bin, timeout=timeout, description="gmx make_ndx (ligand extraction group)",
    )
    extract_group_names = _INDEX_GROUP_HEADER_RE.findall(extract_ndx_path.read_text())
    if not extract_group_names:
        raise SimulationError(
            f"'{extract_ndx_path}' has no readable index groups -- gmx make_ndx "
            "produced an empty or malformed file.",
        )
    extract_group_index = len(extract_group_names) - 1

    _run_gmx(
        [
            gmx_bin, "trjconv", "-f", str(coordinate_path), "-s", str(coordinate_path),
            "-n", str(extract_ndx_path), "-o", str(ligand_only_gro),
        ],
        cwd=workspace, stdin_text=f"{extract_group_index}\n",
        gmx_bin=gmx_bin, timeout=timeout, description="gmx trjconv (extract ligand-only coordinates)",
    )

    _run_gmx(
        [gmx_bin, "make_ndx", "-f", str(ligand_only_gro), "-o", str(ndx_path)],
        cwd=workspace, stdin_text=f"r {ligand_resname} & ! a H*\nq\n",
        gmx_bin=gmx_bin, timeout=timeout, description="gmx make_ndx (ligand restraint group)",
    )

    ndx_text = ndx_path.read_text()
    group_names = _INDEX_GROUP_HEADER_RE.findall(ndx_text)
    if not group_names:
        raise SimulationError(
            f"'{ndx_path}' has no readable index groups -- gmx make_ndx "
            "produced an empty or malformed file.",
        )
    ligand_group = group_names[-1]
    ligand_group_index = len(group_names) - 1

    fc = force_constant_kj_mol_nm2
    _run_gmx(
        [
            gmx_bin, "genrestr", "-f", str(ligand_only_gro), "-n", str(ndx_path),
            "-o", str(posres_path), "-fc", str(fc), str(fc), str(fc),
        ],
        cwd=workspace, stdin_text=f"{ligand_group_index}\n",
        gmx_bin=gmx_bin, timeout=timeout, description="gmx genrestr (ligand)",
    )

    return RestraintArtifacts(
        posres_itp_path=posres_path, ndx_path=ndx_path, ligand_index_group=ligand_group,
    )


def rewrite_posres_itp_force_constant(
    itp_path: Path, new_force_constant_kj_mol_nm2: float, out_path: Path,
) -> Path:
    """
    DD-157 §5/§6: per-window content rewrite, done as pure text
    substitution rather than re-running `gmx genrestr` per window --
    `[ position_restraints ]` rows are `atom  type  fx  fy  fz`, and
    only the three numeric force-constant columns change between
    windows; the restrained atom SET (which rows exist) never does.
    Applies to both the protein's `posre.itp` (pdb2gmx-generated) and
    the ligand's `posre_Ligand.itp` (`generate_posres_ligand`, above)
    -- the same function serves both, since the row format is
    identical GROMACS `.itp` syntax either way.

    Never edits `itp_path` in place (matching `topology_merge.py`'s
    own "never edit in place" convention) -- writes `out_path`, which
    the calling stage's own working directory can name however its
    per-window layout requires (e.g. the literal `posre.itp` filename
    the topology's `#include` expects, rewritten fresh in that
    window's own directory).
    """

    text = Path(itp_path).read_text()
    header_match = _POSRES_HEADER_RE.search(text)
    if header_match is None:
        raise SimulationError(
            f"'{itp_path}' has no '[ position_restraints ]' section to rewrite.",
        )

    fc = new_force_constant_kj_mol_nm2

    def _rewrite_row(match: "re.Match[str]") -> str:
        return (
            f"{match.group(1)}{match.group(2)}{match.group(3)}{match.group(4)}"
            f"{match.group(5)}{fc}{match.group(7)}{fc}{match.group(9)}{fc}{match.group(11)}"
        )

    rewritten_body = _POSRES_ROW_RE.sub(_rewrite_row, text[header_match.end():])
    new_text = text[:header_match.end()] + rewritten_body

    out_path = Path(out_path)
    out_path.write_text(new_text)
    return out_path


_BARE_INCLUDE_RE = re.compile(r'#include\s+"([^"/]+)"')


def insert_posres_lig_include(
    topology_path: Path, ligand_itp_filename: str, posres_lig_filename: str, workspace: Path,
) -> Path:
    """
    v2-only topology post-processing: inserts
    `#ifdef POSRES_LIG / #include "<posres_lig_filename>" / #endif`
    immediately after the ligand's own `#include` line in the ALREADY
    fully v1-assembled topology (`topology_merge.merge_topology`'s
    output, called unmodified beforehand) -- never touches
    `merge_topology` itself, which stays v1/v2-neutral.

    Anchored on the ligand `.itp` filename (not the full `#include`
    string), the same filename-only-regex robustness
    `topology_merge.py`'s own `_FORCEFIELD_INCLUDE_RE` uses, for the
    same documented reason: the `#include` path's prefix form is not
    guaranteed identical across how the ligand `.itp` path was passed.

    `system_v2.top` is written into `workspace` (never `topology_path`'s
    own directory -- `PreparedSystem` stays untouched), which breaks
    GROMACS's own "resolve a relative #include against the directory
    of the file being processed" rule for any RECEPTOR-side include
    the original topology carries as a bare relative filename.
    `topology_merge.merge_topology` inlines a single-moleculetype
    receptor's content directly (no `#include` at all -- VAL-002), but
    a receptor pdb2gmx splits into multiple `[ moleculetype ]` blocks
    references each one via a real `#include "receptor_<chain>.itp"`
    instead -- confirmed real on VAL-005 (protein chain + Zn2+ ion,
    DD-111): `gmx grompp` genuinely failed with "Topology include file
    ... not found" once `system_v2.top` no longer lived beside those
    files. Fixed generally, not by hardcoding "receptor_*.itp": every
    bare-relative-filename `#include` this topology references that
    resolves to a real file in `topology_path`'s own directory gets a
    symlink placed into `workspace` (same "reference, never duplicate"
    discipline `PreparedSystem` itself already follows; on `win32`,
    DD-513 falls back to `shutil.copy2` when `Path.symlink_to` fails
    with a privilege error (`PermissionError` or `WinError 1314`) and
    refreshes existing `win32` copies on re-runs sharing a workspace).
    An absolute-path include (the ligand's own -- always
    written as a full path) or a forcefield-relative include (e.g.
    "amber14sb.ff/forcefield.itp", resolved via GROMACS's own installed
    library path) never matches this pattern, so neither is touched.
    """

    workspace = Path(workspace)
    text = Path(topology_path).read_text()

    ligand_include_re = re.compile(
        _LIGAND_INCLUDE_RE_TEMPLATE.format(filename=re.escape(ligand_itp_filename)),
    )
    posres_block = f'#ifdef POSRES_LIG\n#include "{posres_lig_filename}"\n#endif\n'

    new_text, n = ligand_include_re.subn(rf"\1{posres_block}", text, count=1)
    if n == 0:
        raise SimulationError(
            f"'{topology_path}' has no '#include \"...{ligand_itp_filename}\"' "
            "line to anchor the POSRES_LIG block after.",
        )

    source_dir = Path(topology_path).parent
    for bare_filename in _BARE_INCLUDE_RE.findall(text):
        # `posre*.itp` is deliberately EXCLUDED: `run_all_stages_v2`'s
        # own restraint-ladder step must write a genuinely independent,
        # per-window-rewritten file at this exact `workspace` path for
        # every discovered receptor posre file (see its own discovery
        # loop) -- if this were a symlink back to `source_dir`, that
        # write would silently overwrite pdb2gmx's own pristine
        # original in `prep/` instead of creating an independent copy.
        if bare_filename.startswith("posre"):
            continue
        candidate = source_dir / bare_filename
        if not candidate.is_file():
            continue
        candidate_resolved = candidate.resolve()
        link_path = workspace / bare_filename
        if link_path.is_symlink():
            if link_path.resolve() == candidate_resolved:
                continue
            link_path.unlink()
        elif link_path.exists():
            if link_path.resolve() == candidate_resolved:
                continue
            if sys.platform == "win32":
                shutil.copy2(candidate_resolved, link_path)
            continue
        try:
            link_path.symlink_to(candidate_resolved)
        except OSError as exc:
            if sys.platform != "win32" or (
                not isinstance(exc, PermissionError)
                and getattr(exc, "winerror", None) != 1314
            ):
                raise
            shutil.copy2(candidate_resolved, link_path)

    out_path = workspace / "system_v2.top"
    out_path.write_text(new_text)
    return out_path
