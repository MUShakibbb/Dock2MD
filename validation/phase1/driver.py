"""
driver.py

DD-145: the validation driver -- the one place the whole chain is
actually joined up.

    corpus.yaml + assets.yaml
             |
          loader.py            declared, hashed, resolved bytes
             |
       entry_points.py         Dock2MD runs; branches come back normalized
             |
        normalize.py           one record shape, whatever the file was
             |
         compare.py            three oracles against one canonical reference
             |
        taxonomy.py            a divergence becomes a classified finding
             |
     report_builder.py         one report.schema.json document
             |
          reports/

Each of those modules already existed or was written to own exactly one
of those steps. What did not exist was anything that ran them in order
against real, declared files, which is why the chain had never been
executed end to end.

**Skips are first-class.** An entry point with no builder, or whose
assets are not on this machine, contributes explicit skipped checks for
all three oracles rather than contributing nothing. A check that is
absent from a report and a check that passed are indistinguishable to
every consumer downstream, and framework §18b makes recording the
difference a schema-level obligation.

Run it directly:

    python validation/phase1/driver.py VAL-002
    python validation/phase1/driver.py VAL-002 --output reports/

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Optional

#
# Stream B's modules import each other flatly (`from normalize import
# ...`), so they run with `validation/phase1` on `sys.path` rather than
# as a package. DD-145 keeps that convention rather than converting the
# package -- and makes the seam EXPLICIT here, in one place, instead of
# leaving it an implicit property of the caller's working directory.
# `validation/` joins it so `loader` is importable by the same rule.
#
_PHASE1_DIR = Path(__file__).resolve().parent
_VALIDATION_DIR = _PHASE1_DIR.parent
for _entry in (str(_PHASE1_DIR), str(_VALIDATION_DIR)):
    if _entry not in sys.path:
        sys.path.insert(0, _entry)

import loader  # noqa: E402
from compare import ComparisonResult, compare_against_canonical  # noqa: E402
from entry_points import (  # noqa: E402
    ENTRY_POINTS,
    BranchUnavailable,
    build_canonical_reference,
)
from report_builder import ValidationReportBuilder  # noqa: E402

#
# T1 in the framework's four-tier scheme (§7): real fixture
# reconstruction, parser and chemistry only, no dynamics and no
# external binaries. RDKit is a library dependency, not a binary, so
# this run keeps T1's zero-external-binary constraint.
#
RUN_TIER = "T1"

_ORACLES = ("O1", "O2", "O3")


def _tool_versions() -> dict[str, str]:
    """
    Toolchain versions for the report's `environment`. A report that
    does not name its toolchain cannot be diffed against another, and
    engine/force-field drift is a known source of divergence.
    """

    environment = {"python": sys.version.split()[0]}
    try:
        import rdkit

        environment["rdkit"] = rdkit.__version__
    except Exception:  # pragma: no cover - environment-dependent
        pass
    try:
        from dock2md import __version__ as dock2md_version

        environment["dock2md"] = str(dock2md_version)
    except Exception:  # pragma: no cover - environment-dependent
        pass
    return environment


def _git_commit() -> Optional[str]:
    try:
        result = subprocess.run(
            ["git", "rev-parse", "HEAD"],
            cwd=_VALIDATION_DIR.parent, capture_output=True, text=True, timeout=10,
        )
    except Exception:  # pragma: no cover - environment-dependent
        return None
    commit = result.stdout.strip()
    return commit if result.returncode == 0 and commit else None


def _skipped_oracles(entry_point: str, reason: str) -> list[ComparisonResult]:
    """
    All three oracles, recorded as skipped for one reason.

    Built through `ComparisonResult`'s own `skipped` flag rather than
    through any new mechanism: the report builder already renders a
    skip with its reason, so a branch that could not run reaches the
    report by the same path as one that could.
    """

    return [
        ComparisonResult(
            oracle=oracle, entry_point=entry_point, passed=True,
            skipped=True, skip_reason=reason,
        )
        for oracle in _ORACLES
    ]


def _errored_oracles(entry_point: str, detail: str) -> list[ComparisonResult]:
    """
    All three oracles, recorded as errored because the branch's builder
    raised.

    Distinct from `_skipped_oracles` on purpose. A skip says a branch
    deliberately does not participate; this says it could not be
    evaluated, which is the difference between evidence that was never
    owed and evidence that is missing.
    """

    return [
        ComparisonResult(
            oracle=oracle, entry_point=entry_point, passed=False,
            errored=True, error_detail=detail,
        )
        for oracle in _ORACLES
    ]


def _unavailable_reason(manifest, spec) -> Optional[str]:
    """
    Why `spec` cannot run against `manifest`, or None if it can.

    Checked from the manifest rather than by attempting the build, so
    the recorded reason names the missing asset instead of whatever
    exception the builder happened to raise on its way to the same
    conclusion.
    """

    if not spec.implemented:
        return (
            f"{spec.entry_point} ({spec.description}) has no builder yet; "
            "registered so its absence is reported rather than invisible"
        )

    available_roles = {asset.role for asset in manifest.assets if asset.available}
    missing = [role for role in spec.required_asset_roles if role not in available_roles]
    if missing:
        declared = {asset.role: asset for asset in manifest.assets}
        details = []
        for role in missing:
            asset = declared.get(role)
            details.append(
                f"{role} ({asset.unavailable_reason})" if asset is not None
                else f"{role} (not declared by {manifest.system})"
            )
        return f"{spec.entry_point} requires unavailable assets: " + "; ".join(details)
    return None


def run_system(
    system_id: str,
    *,
    cache_root: Optional[Path] = None,
    systems_root: Path = loader.SYSTEMS_ROOT,
    command: Optional[str] = None,
) -> dict[str, Any]:
    """
    Execute provenance multiplication for one corpus system and return
    its `report.schema.json` document.

    Nothing is written to disk. The caller decides where a report
    lives, which keeps a run's report identical whether it is stored,
    transmitted, or merely inspected -- the same property
    `report_builder` protects for its own output.
    """

    started_at = datetime.now(timezone.utc)
    started_clock = time.monotonic()

    manifest = loader.load_system(
        system_id, systems_root=systems_root, cache_root=cache_root, verify=True,
    )
    #
    # Loading the corpus entry is not decoration: it asserts that the
    # manifest describes a system the registry actually admits, so an
    # asset directory can never drift into describing something the
    # corpus has never heard of.
    #
    entry = loader.corpus_entry(system_id)
    versions = loader.corpus_versions()

    builder = ValidationReportBuilder(
        system_id=system_id,
        tier=RUN_TIER,
        started=started_at.isoformat().replace("+00:00", "Z"),
        duration_s=0.0,
        environment=_tool_versions(),
        corpus_version=versions.get("corpus_version"),
        command=command,
    )

    reference = None
    try:
        reference = build_canonical_reference(manifest)
        builder.add_branch(reference)
    except BranchUnavailable as exc:
        #
        # Apo systems and other deposits without a canonical_reference
        # have no ground truth for differential validation. O1 and O2
        # rely on the reference, but O3 (metal count) does not, so the
        # run continues without a reference branch. The oracles that
        # need it will be skipped downstream.
        #
        pass

    branches = []
    for spec in ENTRY_POINTS:
        reason = _unavailable_reason(manifest, spec)
        if reason is not None:
            builder.add_comparisons(_skipped_oracles(spec.entry_point, reason))
            continue
        try:
            branch = spec.builder(manifest)
        except BranchUnavailable as exc:
            builder.add_comparisons(_skipped_oracles(spec.entry_point, str(exc)))
            continue
        except Exception as exc:
            #
            # DD-145 audit: one broken builder must not destroy the
            # evidence every other branch already produced. Before this,
            # any exception other than BranchUnavailable aborted the
            # whole run, so a single unlucky entry point discarded six
            # working ones. Deliberately broad -- a builder calls RDKit,
            # file parsers and Dock2MD, and the set of exceptions those
            # can raise is not enumerable. The run's outcome becomes
            # `error`, so nothing here can be mistaken for a pass.
            #
            builder.add_comparisons(
                _errored_oracles(
                    spec.entry_point, f"{type(exc).__name__}: {exc}",
                )
            )
            continue
        builder.add_branch(branch)
        branches.append(branch)

    if branches and reference is not None:
        builder.add_comparisons(compare_against_canonical(reference, branches))
    elif branches:
        #
        # Branches built, but there is no ground truth to compare them
        # against. Every oracle is differential -- O1 and O2 read the
        # reference ligand and pose directly, and O3 diffs against the
        # reference topology -- so none of them can render a verdict
        # here.
        #
        # Recorded as explicit skips rather than simply omitted. A
        # branch that ran and produced no check would otherwise leave
        # the report with no row at all for that entry point, which
        # reads identically to an entry point that was never attempted.
        # Same rule the archive gate enforces on unlisted runs and
        # DD-152's `open_defects` enforces on known failures: an
        # absence has to say why it is absent.
        #
        for branch in branches:
            builder.add_comparisons(
                _skipped_oracles(
                    branch.entry_point,
                    f"{manifest.system} declares no canonical_reference; every oracle "
                    "is differential, so a branch that built cannot be assessed",
                )
            )

    if reference is not None:
        builder.add_note(
            f"Provenance multiplication of {entry.get('name', system_id)}: "
            f"{len(branches)} of {len(ENTRY_POINTS)} entry points exercised against a "
            "canonical reference built from declared assets alone."
        )
    else:
        #
        # The note must not claim a reference this run did not have. An
        # apo system reaches its entry points and asserts nothing about
        # them, and the difference between "exercised against a
        # reference" and "built with nothing to compare against" is the
        # whole content of such a run.
        #
        builder.add_note(
            f"Provenance multiplication of {entry.get('name', system_id)}: "
            f"{len(branches)} of {len(ENTRY_POINTS)} entry points built, none assessed -- "
            f"{system_id} declares no canonical_reference, so every oracle is skipped "
            "with its reason recorded."
        )
    for warning in manifest.warnings:
        builder.add_note(f"Release readiness: {warning}.")

    report = builder.build()
    report["run"]["duration_s"] = round(time.monotonic() - started_clock, 3)
    commit = _git_commit()
    if commit:
        report["run"]["git_commit"] = commit
    return report


def write_report(report: dict[str, Any], output_dir: Path) -> Path:
    """
    Write a report under `output_dir`, named for its system and start
    time so successive runs accumulate rather than overwrite -- the
    corpus's value is in comparing runs, which a single clobbered file
    would make impossible.
    """

    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    stamp = report["run"]["started"].replace(":", "").replace("-", "")
    path = output_dir / f"{report['run']['system']}_{stamp}.json"
    path.write_text(json.dumps(report, indent=2, sort_keys=False) + "\n")
    return path


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        prog="validation/phase1/driver.py",
        description=(
            "Run provenance multiplication for one validation corpus system and emit a "
            "report.schema.json document (DD-145, framework §10)."
        ),
    )
    parser.add_argument("system", help="Corpus system id, e.g. VAL-002.")
    parser.add_argument(
        "--output", type=Path, default=None,
        help="Directory to write the report into. Printed to stdout when omitted.",
    )
    parser.add_argument(
        "--asset-cache", type=Path, default=None,
        help=(
            "Local cache root for out-of-repo assets. Defaults to "
            f"${loader.ASSET_CACHE_ENV_VAR}."
        ),
    )
    args = parser.parse_args(argv)

    try:
        report = run_system(
            args.system,
            cache_root=args.asset_cache,
            command=" ".join(["validation/phase1/driver.py", *(argv or sys.argv[1:])]),
        )
    except loader.AssetError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2

    if args.output is not None:
        path = write_report(report, args.output)
        print(f"wrote {path}")
    else:
        print(json.dumps(report, indent=2))

    #
    # A run that found defects exits non-zero; a run that merely
    # skipped branches does not. `error` is never produced by the
    # builder -- a harness failure surfaces as the exception above,
    # which is a different exit code, because a broken harness must
    # never be counted as a clean run.
    #
    return 1 if report["outcome"]["status"] == "fail" else 0


if __name__ == "__main__":
    raise SystemExit(main())
