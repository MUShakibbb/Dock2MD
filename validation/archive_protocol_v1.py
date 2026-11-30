"""
archive_protocol_v1.py

DD-150 step 2: the gate that decides whether the Protocol v1 evidence
archive may be emitted at all.

`protocol_identity.py` answers one question about one run. This answers
a different question about a *set* of runs: is the archive a complete
and honest account of the Protocol v1 evidence that exists on this
machine? Those are not the same question, and the second cannot be
answered by running the first several times.

The omission problem
--------------------
The obvious gate is `protocol_identity.py <dir> <dir> <dir>` with its
existing `return 0 if all(...)`. That primitive is correct and this
module reuses it unchanged. But as a *gate for an archive* it has a
hole: it verifies exactly the paths it is handed, so a run that drifted
is excluded by not typing it, and the exit code stays 0. The archive
then makes a narrower claim than it appears to make, and nothing on
disk records that it was narrowed.

DD-152 named this failure mode for corpus defects -- an omission that
leaves no trace reads as an absence of problems -- and answered it with
`open_defects`: a place where a known failure is written down rather
than dropped. `protocol_v1_archive.yaml` is the same answer for runs.
Every `run_output_v1` directory under `run_root` must appear in the
manifest as either a member or an exclusion-with-a-reason. A directory
in neither is a hard refusal, and refusing is the entire point: the
default outcome of "someone produced a run and said nothing about it"
is that the archive will not build.

Exclusion is therefore permitted and cheap -- it costs one sentence in
version control. What is not permitted is silence.

What this does NOT check
------------------------
Only protocol identity, and only from each run's own recorded
configuration. It does not check that a trajectory is scientifically
sound, that the corpus system passes its oracles, or that the ligand
chemistry is right. VAL-012 is a member here while carrying DD-152's
stereo-loss defect under `open_defects`, and both statements are true
at once: the protocol it ran is v1, and the ligand it ran on was wrong.
Conflating those would make the archive unable to express the most
common real situation.

Both halves of the identity proof are still required. If
`test_protocol_v1_frozen.py` fails, every verdict here is a statement
about an unknown protocol -- see `protocol_identity.py`'s docstring.
This module deliberately does not re-assert that; it would be a second
owner of a rule that already has one (DD-132).

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Optional

import yaml

from protocol_identity import (
    SIM_SUBDIR,
    VERIFIED,
    ProtocolIdentityReport,
    verify_protocol_identity,
)

REPO_ROOT = Path(__file__).resolve().parent.parent
MANIFEST_PATH = Path(__file__).resolve().parent / "protocol_v1_archive.yaml"

# `mdrun` writes the final coordinate file only on reaching the last
# step, so its presence is the completion signal. The `.mdp` alone is
# not: `grompp` writes that before the stage runs.
PRODUCTION_STRUCTURE = "production.gro"

# The directory name that marks a run as a Protocol v1 candidate. The
# scan keys on this rather than on "any directory containing an .mdp"
# because the pre-v1 runs (`run_output`, `run_output_openmm`) are
# legitimately present, are known not to be v1, and would otherwise
# have to be listed as exclusions forever -- turning a live account of
# in-flight work into a permanent wall of historical text.
RUN_OUTPUT_V1 = "run_output_v1"

SUPPORTED_ARCHIVE_MAJOR = 1


@dataclass(frozen=True)
class ArchiveEntry:
    system: str
    run_dir: Path
    declared: str
    pdb: Optional[str] = None
    ligand: Optional[str] = None
    note: Optional[str] = None
    report: Optional[ProtocolIdentityReport] = None
    incomplete_reason: Optional[str] = None

    @property
    def verified(self) -> bool:
        return self.report is not None and self.report.verdict == VERIFIED

    @property
    def admitted(self) -> bool:
        """
        Verified AND complete. Both are required, and the second is not
        implied by the first.

        `protocol_identity.py` deliberately does not require every stage
        to be present -- "a run legitimately stops after NPT" -- because
        it answers "is what ran Protocol v1?", and a half-finished run
        is still honestly describable. That is the right answer to its
        question and the wrong one to this module's: a run that reached
        NVT and no further verifies happily, having produced no
        production trajectory at all.

        This was not hypothetical. VAL-010's re-run returned
        PROTOCOL_V1_VERIFIED while sitting at NVT step 43000, holding
        only `em.mdp` and `nvt.mdp`. Promoting it on that verdict would
        have archived a system with no trajectory as evidence.
        """

        return self.verified and self.incomplete_reason is None


@dataclass
class ArchiveResult:
    entries: list[ArchiveEntry] = field(default_factory=list)
    exclusions: list[dict[str, Any]] = field(default_factory=list)
    unaccounted: list[str] = field(default_factory=list)
    missing: list[str] = field(default_factory=list)
    errors: list[str] = field(default_factory=list)

    @property
    def ok(self) -> bool:
        return (
            not self.errors
            and not self.unaccounted
            and not self.missing
            and bool(self.entries)
            and all(e.admitted for e in self.entries)
        )


def _load_manifest(path: Path) -> dict[str, Any]:
    with path.open(encoding="utf-8") as handle:
        manifest = yaml.safe_load(handle)
    if not isinstance(manifest, dict):
        raise ValueError(f"{path.name} is not a mapping")

    # Version compatibility decided by field, never inferred from the
    # filename -- framework 18c, same rule `loader.py` follows.
    declared = str(manifest.get("archive_version", ""))
    try:
        major = int(declared.split(".")[0])
    except (ValueError, IndexError):
        raise ValueError(f"{path.name} declares an unparseable archive_version: {declared!r}") from None
    if major != SUPPORTED_ARCHIVE_MAJOR:
        raise ValueError(
            f"{path.name} declares archive_version {declared}, but this tool "
            f"supports major version {SUPPORTED_ARCHIVE_MAJOR}. A manifest read "
            f"by a reader of the wrong major version is not a manifest, it is a guess."
        )
    return manifest


def _completion_failure(run_dir: Path, report: ProtocolIdentityReport) -> Optional[str]:
    """
    Why this run is not a finished production run, or `None` if it is.

    Two independent checks, because they fail in different ways. A stage
    never assessed means `grompp` never even wrote its `.mdp`; a missing
    `production.gro` means `mdrun` started the stage and did not reach
    the last step (the case a bare stage-presence check would miss).
    """

    production = [s for s in report.stages if s.stage == "production"]
    if not production or not production[0].assessed:
        return "production stage never ran (no production.mdp)"
    if not (run_dir / SIM_SUBDIR / PRODUCTION_STRUCTURE).is_file():
        return f"production did not finish (no {PRODUCTION_STRUCTURE})"
    return None


def _scan_run_dirs(run_root: Path) -> set[str]:
    """Every Protocol v1 candidate on disk, as manifest-relative strings."""

    if not run_root.is_dir():
        return set()
    found: set[str] = set()
    for path in sorted(run_root.glob(f"*/{RUN_OUTPUT_V1}")):
        # `is_dir()` follows the symlink into the D: drive, which is
        # what we want: a dangling symlink is not a run, and reporting
        # it as unaccounted-for would be misleading. It surfaces
        # instead as a `missing` member if the manifest claims it.
        if path.is_dir():
            found.add(path.relative_to(run_root).as_posix())
    return found


def build_archive(manifest_path: Path = MANIFEST_PATH) -> ArchiveResult:
    result = ArchiveResult()

    try:
        manifest = _load_manifest(manifest_path)
    except (OSError, ValueError, yaml.YAMLError) as exc:
        result.errors.append(f"{type(exc).__name__}: {exc}")
        return result

    run_root = REPO_ROOT / str(manifest.get("run_root", "experiments"))
    members = manifest.get("members") or []
    exclusions = manifest.get("exclusions") or []
    result.exclusions = list(exclusions)

    accounted: set[str] = set()

    for raw in members:
        declared = str(raw.get("run_dir", "")).strip()
        if not declared:
            result.errors.append("a member entry carries no `run_dir`")
            continue
        accounted.add(declared)
        run_dir = run_root / declared
        if not run_dir.is_dir():
            result.missing.append(declared)
            continue
        report = verify_protocol_identity(run_dir)
        result.entries.append(
            ArchiveEntry(
                system=str(raw.get("system", declared)),
                run_dir=run_dir,
                declared=declared,
                pdb=raw.get("pdb"),
                ligand=raw.get("ligand"),
                note=raw.get("note"),
                report=report,
                incomplete_reason=_completion_failure(run_dir, report),
            )
        )

    for raw in exclusions:
        declared = str(raw.get("run_dir", "")).strip()
        if not declared:
            result.errors.append("an exclusion entry carries no `run_dir`")
            continue
        if not str(raw.get("reason", "")).strip():
            # An exclusion without a reason is the silence this module
            # exists to refuse, merely relocated into the manifest.
            result.errors.append(f"exclusion {declared} carries no `reason`")
        if declared in accounted:
            result.errors.append(f"{declared} is listed as both a member and an exclusion")
        accounted.add(declared)

    result.unaccounted = sorted(_scan_run_dirs(run_root) - accounted)
    return result


def render(result: ArchiveResult) -> str:
    lines: list[str] = ["Protocol v1 evidence archive", "=" * 28, ""]

    for entry in result.entries:
        mark = "OK  " if entry.admitted else "REFUSED"
        verdict = entry.report.verdict if entry.report else "NO REPORT"
        detail = "/".join(str(p) for p in (entry.pdb, entry.ligand) if p)
        label = f"{entry.system} ({detail})" if detail else entry.system
        lines.append(f"  {mark:<8} {label:<26} {verdict}")
        if entry.incomplete_reason:
            # Stated even when the verdict reads VERIFIED -- especially
            # then, since that is the combination that misleads.
            lines.append(f"           INCOMPLETE -- {entry.incomplete_reason}")
        if entry.report and not entry.verified:
            lines.extend(f"           {ln}" for ln in entry.report.render().splitlines()[1:])

    if result.exclusions:
        lines.append("")
        lines.append("  declared exclusions (present on disk, deliberately not archived):")
        for raw in result.exclusions:
            reason = " ".join(str(raw.get("reason", "")).split())
            lines.append(f"    - {raw.get('run_dir')}: {reason}")

    for label, items in (
        ("member declared but not found on disk", result.missing),
        ("present on disk but in neither members nor exclusions", result.unaccounted),
    ):
        if items:
            lines.append("")
            lines.append(f"  REFUSED -- {label}:")
            lines.extend(f"    - {i}" for i in items)

    if result.errors:
        lines.append("")
        lines.append("  REFUSED -- manifest errors:")
        lines.extend(f"    - {e}" for e in result.errors)

    if not result.entries and not result.errors:
        lines.append("  REFUSED -- the manifest declares no members")

    lines.append("")
    lines.append(
        f"ARCHIVE ADMITTED: {len(result.entries)} systems"
        if result.ok
        else "ARCHIVE REFUSED -- see above. No archive is emitted."
    )
    return "\n".join(lines)


def main(argv: Optional[list[str]] = None) -> int:
    args = list(sys.argv[1:] if argv is None else argv)
    manifest = Path(args[0]) if args else MANIFEST_PATH
    result = build_archive(manifest)
    print(render(result))
    return 0 if result.ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
