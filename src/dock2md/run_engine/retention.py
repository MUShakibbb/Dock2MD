from __future__ import annotations

import logging
import re
import shutil
from pathlib import Path
from typing import Iterable, Mapping, Optional

from ..exceptions import WriterError

logger = logging.getLogger(__name__)


def _preserve(source_dir: Path, destination_dir: Path) -> None:
    try:
        destination_dir.mkdir(parents=True, exist_ok=True)
        for item in source_dir.iterdir():
            if item.is_file():
                shutil.copy2(item, destination_dir / item.name)
    except Exception:
        logger.exception("Failed to preserve '%s'; continuing.", source_dir)


#
# DD-297: one folder per KIND of file, every compound's files of that kind
# side by side -- no per-compound directories. A user who wants to move or
# open all the complexes selects one folder, not one per compound.
#
#   complexes/         <stem>_pose<N>_complex.pdb          (keep_complexes)
#   poses/             <stem>_out.<pdbqt|dlg|sd>           (keep_raw_docking_output)
#   ligands/           <stem>.sdf                          (keep_ligand_structures)
#   docking_inputs/    <stem>.<pdbqt|dpf|sd>               (keep_prepared_inputs)
#
# `<stem>` is `LigandCandidate.file_stem`, decided once for the whole
# library (`run_engine.file_stems`), so a name is unique without a
# directory to disambiguate it. `retention_layout: sharded` keeps meaning
# "bucket by 1000" and now buckets INSIDE each kind folder: `<kind>/NNNN/`.
#
# Roles are decided from the two paths the pipeline already holds, by
# stem -- never by a filename pattern, so a compound whose identifier
# happens to end in `_out` is not mistaken for an engine output.
#


def _split_ligand_workspace(
    workspace: Path, native_ligand_path: Path, raw_output: Path,
) -> tuple[list[Path], list[Path], list[Path]]:
    """
    Returns `(raw_outputs, structures, docking_inputs)` for one ligand
    workspace. Anything else in it -- notably `<id>_reference.sdf`,
    which `write_sdf` writes from the same molecule as `<id>.sdf` and so
    duplicates it -- belongs to no role and is never retained.
    """

    raw_stem = Path(raw_output).stem
    native_stem = Path(native_ligand_path).stem
    raw_outputs: list[Path] = []
    structures: list[Path] = []
    docking_inputs: list[Path] = []
    for item in sorted(Path(workspace).iterdir()):
        if not item.is_file():
            continue
        if item.stem == raw_stem:
            raw_outputs.append(item)
        elif item.stem == native_stem:
            (structures if item.suffix.lower() == ".sdf" else docking_inputs).append(item)
    return raw_outputs, structures, docking_inputs


RETENTION_LAYOUTS = ("flat", "sharded")


def _kind_dir(root: Path, candidate_index: int, *, layout: str = "flat") -> Path:
    """
    The directory one compound's files of one kind are written into: the
    kind folder itself (`flat`, the default), or `<kind>/NNNN/` for the
    opt-in `sharded` layout (DD-270's bucket-by-1000, now inside each kind
    folder). `candidate_index` is the compound's position in the library.
    """

    if layout not in RETENTION_LAYOUTS:
        raise ValueError(f"unknown retention layout {layout!r}; expected one of {RETENTION_LAYOUTS}")
    root = Path(root)
    return root / f"{candidate_index // 1000:04d}" if layout == "sharded" else root


def _retain_ligand_files(
    *,
    workspace: Path,
    native_ligand_path: Path,
    raw_output: Path,
    stem: str,
    candidate_index: int,
    layout: str,
    poses_root: Optional[Path],
    ligands_root: Optional[Path],
    docking_inputs_root: Optional[Path],
) -> None:
    """
    DD-297: copy each role of the ligand workspace into the one kind
    folder that owns it, renamed to the compound's `stem`, and nowhere
    else. A root that is `None` is a switch that is off: nothing of that
    kind is written, and the workspace is deleted by the caller as always.

    * `poses_root`          the raw engine output (`<stem>_out.<ext>`).
    * `ligands_root`        the 3-D SDF Dock2MD docked (`<stem>.sdf`) --
      EVERY compound, including one the user supplied unchanged. This
      folder is the one chemistry source a pose needs to be re-analysed
      (`-d poses -l ligands`) or handed to MD, and a multi-record library
      cannot be matched to a compound by file name, so a gap here would
      break `batch`/`build` for that compound (DD-297; reverses DD-294's
      "do not copy an unchanged user SDF").
    * `docking_inputs_root` what the engine was given (`<stem>.pdbqt`,
      `.dpf`, rDock `.sd`).
    """

    try:
        raw_outputs, structures, docking_inputs = _split_ligand_workspace(
            workspace, native_ligand_path, raw_output,
        )
        native_stem = Path(native_ligand_path).stem
        for root, items in (
            (poses_root, raw_outputs), (ligands_root, structures), (docking_inputs_root, docking_inputs),
        ):
            if root is None or not items:
                continue
            target = _kind_dir(root, candidate_index, layout=layout)
            target.mkdir(parents=True, exist_ok=True)
            for item in items:
                # Every engine names its files `<native_stem><suffix>`
                # (`S1.pdbqt`, `S1_out.pdbqt`, `S1_out.dlg`): swap the
                # prefix, keep the rest.
                shutil.copy2(item, target / (stem + item.name[len(native_stem):]))
    except Exception:
        logger.exception("Failed to retain files from '%s'; continuing.", workspace)


# --------------------------------------------------------------------------
# Layout detection (resume) and ownership (--overwrite)
# --------------------------------------------------------------------------

#
# What a kind folder may hold, by its role. A flat folder has no directory
# shape to prove ownership from (DD-255 used the `<index>_<id>/` shape), so
# ownership is the FILE NAME: a regular file matching the kind's pattern is
# Dock2MD's; anything else is foreign and refuses `--overwrite`.
#
_KIND_FILE_PATTERNS: dict[str, "re.Pattern[str]"] = {
    "keep_complexes": re.compile(r"^.+_pose\d+_(?:complex|visual)\.pdb$"),
    "keep_raw_docking_output": re.compile(r"^.+_out\.[A-Za-z0-9]+$"),
    "keep_ligand_structures": re.compile(r"^.+\.sdf$"),
    "keep_prepared_inputs": re.compile(r"^(?!.+_out\.)[^/\\]+\.(?:pdbqt|dpf|sd|mol2)$"),
}
_SHARD_DIR_RE = re.compile(r"^\d{4}$")


def _matches_kind(role: str, name: str) -> bool:
    pattern = _KIND_FILE_PATTERNS.get(role)
    return pattern is not None and pattern.match(name) is not None


def _detect_retention_layout(root: Path, role: str = "keep_raw_docking_output") -> Optional[str]:
    """
    DD-270/DD-297: the layout an EXISTING kind folder already uses -- None
    (missing, or nothing of its kind yet), "flat" (matching files directly
    in it), "sharded" (`NNNN/` folders holding matching files) or "mixed".
    """

    root = Path(root)
    if not root.is_dir():
        return None
    has_flat = has_sharded = False
    for child in root.iterdir():
        if child.is_symlink():
            continue
        if child.is_file() and _matches_kind(role, child.name):
            has_flat = True
        elif child.is_dir() and _SHARD_DIR_RE.match(child.name):
            if any(c.is_file() and _matches_kind(role, c.name) for c in child.iterdir()):
                has_sharded = True
    if has_flat and has_sharded:
        return "mixed"
    return "sharded" if has_sharded else ("flat" if has_flat else None)


def _resolve_retention_layout(
    configured: str, roots: Mapping[str, Optional[Path]], *, is_resuming: bool,
) -> str:
    """
    DD-270: the layout this invocation writes. A fresh run writes the
    configured layout (an `--overwrite` run has already cleared both
    shapes, DD-255). A RESUME continues in whatever layout the existing
    kind folders already use -- never mixing two layouts in one folder --
    and refuses a folder that is already mixed, or folders that disagree.
    """

    if configured not in RETENTION_LAYOUTS:
        raise ValueError(f"unknown retention layout {configured!r}; expected one of {RETENTION_LAYOUTS}")
    if not is_resuming:
        return configured
    found = {
        role: layout for role, root in roots.items()
        if root is not None and (layout := _detect_retention_layout(root, role)) is not None
    }
    mixed = [role for role, layout in found.items() if layout == "mixed"]
    if mixed or len(set(found.values())) > 1:
        detail = ", ".join(f"{role}='{roots[role]}' ({layout})" for role, layout in found.items())
        raise WriterError(
            "resume: the retained-output folders do not share one layout, so "
            "continuing would mix flat and sharded files.",
            fix_suggestion="Resume with the folders as the earlier run left them, or start a fresh "
                           "run (--overwrite, or resume: 'never') into empty directories.",
            expected="every --keep-* folder flat, or every one sharded",
            found=detail,
        )
    if found:
        adopted = next(iter(found.values()))
        if adopted != configured:
            logger.info(
                "resume: the existing retained output uses the %s layout; continuing in "
                "it (configured: %s).", adopted, configured,
            )
        return adopted
    return configured


def _scan_retention_tree(root: Path, role: str) -> tuple[list[Path], list[Path]]:
    """
    DD-255/DD-297: split a kind folder into `(owned, foreign)`.

    `owned` are the regular files whose NAME matches the kind (and shard
    folders holding only such files) -- what `--overwrite` may remove.
    `foreign` is everything else: a file of another shape, a symlink, a
    sub-folder that is not a clean `NNNN/` shard (a pre-DD-297 per-compound
    `<index>_<id>/` directory included), a hidden file such as `.DS_Store`.
    Anything foreign refuses the overwrite: the folder is the user's as
    much as ours, and shape alone can no longer say whose a file is.
    """

    root = Path(root)
    owned: list[Path] = []
    foreign: list[Path] = []
    if not root.is_dir():
        return owned, foreign
    for entry in sorted(root.iterdir()):
        if entry.is_symlink():
            foreign.append(entry)
        elif entry.is_file():
            (owned if _matches_kind(role, entry.name) else foreign).append(entry)
        elif entry.is_dir() and _SHARD_DIR_RE.match(entry.name):
            inner = sorted(entry.iterdir())
            bad = [
                c for c in inner
                if c.is_symlink() or not c.is_file() or not _matches_kind(role, c.name)
            ]
            if bad:
                foreign.extend(bad)
            else:
                owned.append(entry)
        else:
            foreign.append(entry)
    return owned, foreign


def _clear_owned_retention_trees(roots: Mapping[str, Optional[Path]]) -> dict[str, int]:
    """
    DD-255/DD-297: `--overwrite` replaces this run's outputs, and each
    kind folder IS one. Left in place, a previous run's files sat beside
    this run's and a recursive `interactions -d` analysed both.
    `--overwrite` owns the declared path: another run's files there are
    cleared too.

    Every root is scanned BEFORE anything is deleted, so a refusal leaves
    every root exactly as it was. Returns `{role: entries removed}`. Never
    called on a resume -- see `RunEngine.run`.
    """

    scans = {
        role: _scan_retention_tree(root, role)
        for role, root in roots.items() if root is not None
    }
    foreign = [(role, path) for role, (_, bad) in scans.items() for path in bad]
    if foreign:
        shown = "; ".join(f"{role} -> '{path}'" for role, path in foreign[:10])
        more = f" (and {len(foreign) - 10} more)" if len(foreign) > 10 else ""
        raise WriterError(
            "--overwrite would clear this run's retained-output folders, but one "
            "holds entries Dock2MD did not write under the names it uses "
            "(`<id>_pose<N>_complex.pdb`, `<id>_out.<ext>`, `<id>.sdf`, `<id>.pdbqt`), "
            "so it cannot tell whose they are. A per-compound '<index>_<id>/' folder "
            "from a version before DD-297 is one. Nothing was deleted.",
            fix_suggestion=(
                "Move or delete the listed entries, or write this run to a new, "
                "empty directory."
            ),
            expected="only Dock2MD-named files directly in each kind folder (or in NNNN/ shards)",
            found=shown + more,
        )
    removed: dict[str, int] = {}
    for role, (owned, _) in scans.items():
        for entry in owned:
            shutil.rmtree(entry) if entry.is_dir() else entry.unlink()
        removed[role] = len(owned)
        if owned:
            logger.info(
                "--overwrite: removed %d entr%s left by a previous run under %s '%s'.",
                len(owned), "y" if len(owned) == 1 else "ies", role, roots[role],
            )
    return removed


def _check_retention_roots_apart(
    roots: Mapping[str, Optional[Path]], run_directory: Optional[Path],
) -> None:
    """
    DD-297: refuse kind folders that overlap. `check_output_collisions` only
    catches two roots that are EXACTLY equal; with flat folders a root
    nested inside another (or equal to the run's own folder) would mix
    kinds, which is the whole thing the layout exists to prevent, and would
    make the `--overwrite` ownership scan ambiguous.
    """

    declared = {role: Path(root).resolve() for role, root in roots.items() if root is not None}
    run_dir = Path(run_directory).resolve() if run_directory is not None else None
    problems: list[str] = []
    items = list(declared.items())
    for i, (role_a, a) in enumerate(items):
        if run_dir is not None and a == run_dir:
            problems.append(f"{role_a} is the run's own output folder '{a}'")
        for role_b, b in items[i + 1:]:
            if a == b or a in b.parents or b in a.parents:
                problems.append(f"{role_a} '{a}' and {role_b} '{b}' overlap")
    if problems:
        raise WriterError(
            "The retained-output folders must be separate: each kind of file "
            "(complexes, poses, ligands, docking inputs) has its own folder.",
            fix_suggestion="Give each --keep-* option its own directory, or use "
                           "`true` to take the standard folder next to the results.",
            expected="distinct, non-nested folders, none equal to the results folder",
            found="; ".join(problems),
        )
