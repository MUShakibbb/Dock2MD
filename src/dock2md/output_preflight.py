"""
output_preflight.py

Small, shared output-path safety checks for commands that can write
more than one file per invocation (`interactions`, `fingerprint`).
`build`/`batch` already handle the single-file case correctly via
`PDBWriter.write(filename, overwrite=...)` (check-at-write-time,
`WriterError` on conflict) -- this module extends the *same*
exception type and the *same* `--overwrite` semantics to the
multi-output case, where a single per-file check isn't enough: a
command must fail before creating *any* of its planned outputs if
*any* of them would conflict, not leave a partial set of files behind
because a later one collided.

Two independent checks, deliberately never conditional on each other:

* Collision detection (are two output *roles* pointing at the same
  file?) always runs, regardless of `--overwrite` -- overwrite means
  "you may replace a pre-existing file", never "two of your own
  outputs may target the same path."
* Existing-output detection (would this *destroy* a file that already
  exists?) is the one gated by `overwrite`, exactly like
  `PDBWriter.write`'s existing convention.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Optional

from .exceptions import WriterError


def resolve_output_paths(outputs: dict[str, Path]) -> dict[str, Path]:
    """
    Normalize every planned output path to its resolved filesystem
    identity (`Path.resolve()`: absolute, symlinks followed, `.`/`..`
    collapsed). Works correctly for paths that don't exist yet --
    verified directly, not assumed -- which is the common case for a
    brand-new output file.
    """

    return {role: Path(path).resolve() for role, path in outputs.items()}


def check_output_collisions(outputs: dict[str, Path]) -> None:
    """
    Raise `WriterError` if two or more output roles resolve to the
    same filesystem path. Always runs, independent of `--overwrite`:
    permitting a pre-existing file to be replaced is a different
    question from permitting two of THIS invocation's own outputs to
    silently overwrite each other.
    """

    resolved = resolve_output_paths(outputs)

    roles_by_path: dict[Path, list[str]] = {}

    for role, path in resolved.items():
        roles_by_path.setdefault(path, []).append(role)

    conflicts = {
        path: roles for path, roles in roles_by_path.items() if len(roles) > 1
    }

    if conflicts:
        details = "; ".join(
            f"'{path}' used by: {', '.join(roles)}"
            for path, roles in conflicts.items()
        )
        raise WriterError(
            f"Output path collision: {details}.",
            fix_suggestion=(
                "Each output role must use a distinct path -- give "
                "each of the conflicting options above a different "
                "output file."
            ),
        )


def check_existing_outputs(outputs: dict[str, Path]) -> None:
    """
    Raise `WriterError` naming every planned output that already
    exists on disk. Only meaningful when `overwrite=False` -- callers
    skip this check entirely when the user passed `--overwrite`.
    """

    resolved = resolve_output_paths(outputs)

    existing = {
        role: path for role, path in resolved.items() if path.exists()
    }

    if existing:
        details = "; ".join(
            f"{role} -> '{path}'" for role, path in existing.items()
        )
        raise WriterError(
            f"Output file(s) already exist: {details}.",
            fix_suggestion="Pass --overwrite to replace existing output files.",
        )


def preflight_outputs(outputs: dict[str, Path], overwrite: bool) -> None:
    """
    Validate every planned output for one invocation before any of
    them are opened/truncated: collision check first (always), then
    the existing-file check (only when `overwrite` is False).

    `outputs` maps a human-readable role name (e.g. "interactions",
    "matrix", "screening") to its planned path; only paths that were
    actually requested should be included -- callers filter out
    unrequested optional outputs (`None`) before calling this.
    """

    check_output_collisions(outputs)

    if not overwrite:
        check_existing_outputs(outputs)


def manifest_owner(manifest_path: Path) -> tuple[bool, Optional[str]]:
    """
    `(readable, owner)` for an existing run manifest. `owner` is the
    primary output it documents, or `None` when the manifest predates
    ownership (#179) or cannot be read.
    """

    try:
        payload = json.loads(Path(manifest_path).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return False, None
    if not isinstance(payload, dict):
        return False, None
    owner = payload.get("owner")
    return True, (str(owner) if owner is not None else None)


def check_manifest_ownership(
    manifest_path: Optional[Path], owner: Path, *, allow_foreign: bool,
) -> None:
    """
    #179: refuse to overwrite a run manifest that documents a DIFFERENT
    run's outputs. Two runs whose CSVs share a directory share its
    default `run_manifest.json`; writing the second destroyed the first
    run's provenance without a word. `--overwrite` does not cover this:
    it replaces this run's own outputs, not another run's record. Only
    the explicit `--overwrite-manifest` (`allow_foreign`) does.

    A manifest that records no owner (written before this check existed)
    is taken as this run's own only if this run's primary output already
    exists beside it; otherwise it is refused as foreign.
    """

    if manifest_path is None or allow_foreign or not Path(manifest_path).exists():
        return
    readable, recorded = manifest_owner(manifest_path)
    mine = Path(owner).resolve()
    if recorded is not None and Path(recorded).resolve() == mine:
        return
    if recorded is None and readable and Path(owner).exists():
        return
    whose = (
        f"the run that wrote '{recorded}'" if recorded is not None
        else "an earlier run that recorded no owner" if readable
        else "an unreadable earlier manifest"
    )
    raise WriterError(
        f"Run manifest '{manifest_path}' belongs to {whose}, not to this run "
        f"('{owner}'). Writing it would destroy that run's provenance.",
        fix_suggestion=(
            "Write this run to its own directory, or name a different manifest "
            "path (output.run_manifest / --run-manifest). To replace the other "
            "run's manifest deliberately, pass --overwrite-manifest."
        ),
    )
