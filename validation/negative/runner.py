"""
Runs the negative controls and emits `report.schema.json` documents.

The report is the deliverable, not the console output. A refusal matrix
that lives only in a terminal scrollback cannot be regenerated, and the
framework's regeneration rule says a number that cannot be regenerated
is not evidence (`docs/VALIDATION_FRAMEWORK.md` §1).

One inversion is worth keeping in mind while reading `evaluate_case`: a
refusal is recorded in the report's `failures` array with
`expected_failure: true`. That is not a contradiction. The array is the
record of everything the run classified, and for a negative control the
classified refusal IS the evidence -- it is what lets a reader see
WHICH refusal happened rather than only that the run passed. A genuine
defect here is the opposite shape: no refusal at all, recorded with
`expected_failure: false`.
"""

from __future__ import annotations

import argparse
import json
import platform
import subprocess
import sys
import tempfile
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Iterable, Optional

#
# `validation/phase1` is a flat script directory rather than a package,
# so it is reachable only with `validation/` itself on the path. The
# taxonomy is IMPORTED rather than reimplemented on purpose: a severity
# table copied into this module would be a second taxonomy, free to
# drift from the first (see `phase1/taxonomy.py`'s own note on that).
#
_VALIDATION_ROOT = str(Path(__file__).resolve().parents[1])
if _VALIDATION_ROOT not in sys.path:
    sys.path.insert(0, _VALIDATION_ROOT)

from phase1.taxonomy import severity_for, taxonomy_version  # noqa: E402

from .cases import NEGATIVE_CASES, NegativeCase  # noqa: E402

REPORT_VERSION = "1.0.0"


def _git_commit() -> Optional[str]:
    try:
        result = subprocess.run(
            ["git", "rev-parse", "HEAD"],
            capture_output=True, text=True, timeout=10,
            cwd=str(Path(__file__).resolve().parents[2]),
        )
    except (OSError, subprocess.SubprocessError):
        return None
    commit = result.stdout.strip()
    return commit if result.returncode == 0 and commit else None


def _environment() -> dict[str, str]:
    """
    Only what this tier actually touches.

    T0 forbids depending on GROMACS, OpenMM, CGenFF or a docking binary
    (framework §7), so recording empty slots for them would misrepresent
    the run as having exercised a toolchain it never loaded.
    """

    env = {"python": platform.python_version()}
    try:
        import rdkit  # noqa: PLC0415

        env["rdkit"] = rdkit.__version__
    except Exception:  # noqa: BLE001 -- absence is a fact about the run, not an error
        pass
    return env


def _corpus_version() -> Optional[str]:
    import yaml

    path = Path(__file__).resolve().parents[1] / "corpus.yaml"
    try:
        with path.open() as handle:
            return str(yaml.safe_load(handle).get("corpus_version"))
    except Exception:  # noqa: BLE001
        return None


def evaluate_case(case: NegativeCase, workdir: Path) -> dict[str, Any]:
    """Run one case and return its report document."""

    started = datetime.now(timezone.utc)
    clock = time.perf_counter()
    error: Optional[BaseException] = None
    try:
        observation = case.probe(workdir)
    except BaseException as exc:  # noqa: BLE001 -- harness failure, never a pass
        observation = None
        error = exc
    duration = time.perf_counter() - clock

    checks: list[dict[str, Any]] = []
    failures: list[dict[str, Any]] = []

    if error is not None:
        #
        # The harness itself broke. `error` is a distinct status from
        # `fail` precisely so this can never be counted as a refusal
        # that did not happen, which would be a fabricated defect.
        #
        checks.append({
            "name": "refusal_raised",
            "status": "error",
            "skip_reason": f"probe raised {type(error).__name__}: {error}",
            "metric_family": "execution",
        })
        return _document(case, started, duration, checks, failures, refusal_correct=None,
                         status="error", notes=f"probe failed: {type(error).__name__}")

    expected_class = case.expectation.taxonomy_class

    checks.append({
        "name": "refusal_raised",
        "status": "pass" if observation.refused else "fail",
        "evidence_level": "E5",
        "metric_family": "execution",
        "reference_source": "input",
        "observed": observation.produced,
        "expected": f"refusal classified {expected_class}",
    })

    if case.expectation.must_suggest is None:
        checks.append({
            "name": "refusal_message_actionable",
            "status": "skip",
            "skip_reason": "corpus entry declares no `must_suggest` for this case",
            "metric_family": "execution",
        })
    else:
        needle = case.expectation.must_suggest
        checks.append({
            "name": "refusal_message_actionable",
            "status": "pass" if needle in observation.message else "fail",
            "evidence_level": "E5",
            "metric_family": "execution",
            "reference_source": "input",
            "observed": observation.message,
            "expected": f"message contains {needle!r}",
        })

    if observation.refused:
        failures.append({
            "class": observation.observed_class or expected_class,
            "severity": severity_for(observation.observed_class or expected_class),
            "detected_by": "refusal_raised",
            "observed": f"{observation.exception_type}: {observation.message}",
            "expected": f"refusal classified {expected_class}",
            "evidence_level": "E5",
            "expected_failure": True,
        })
    else:
        #
        # Class here is the corpus's EXPECTED class, not an observed
        # one: nothing was observed to classify. The finding is the
        # absence of the refusal that class names.
        #
        failures.append({
            "class": expected_class,
            "severity": severity_for(expected_class),
            "detected_by": "refusal_raised",
            "observed": observation.produced,
            "expected": f"refusal classified {expected_class}",
            "evidence_level": "E5",
            "expected_failure": False,
        })

    refusal_correct = bool(observation.refused) and all(
        c["status"] in ("pass", "skip") for c in checks
    )
    status = "pass" if refusal_correct else "fail"
    return _document(case, started, duration, checks, failures,
                     refusal_correct=refusal_correct, status=status)


def _document(
    case: NegativeCase,
    started: datetime,
    duration: float,
    checks: list[dict[str, Any]],
    failures: list[dict[str, Any]],
    *,
    refusal_correct: Optional[bool],
    status: str,
    notes: Optional[str] = None,
) -> dict[str, Any]:
    real = [f for f in failures if not f.get("expected_failure")]
    outcome: dict[str, Any] = {
        "status": status,
        "blocking_failures": sum(1 for f in real if f["severity"] == "blocking"),
        "major_failures": sum(1 for f in real if f["severity"] == "major"),
        "minor_failures": sum(1 for f in real if f["severity"] == "minor"),
        "environment_failures": 0,
    }
    if notes:
        outcome["notes"] = notes

    document: dict[str, Any] = {
        "report_version": REPORT_VERSION,
        "schema_version": REPORT_VERSION,
        "taxonomy_version": taxonomy_version(),
        "run": {
            "system": case.system_id,
            "pathway": None,
            "tier": case.tier,
            "started": started.isoformat(),
            "duration_s": round(duration, 6),
            "command": f"python -m negative.runner --case {case.system_id}",
            "environment": _environment(),
        },
        "checks": checks,
        "failures": failures,
        "metrics": {"execution": {"refusal_correct": refusal_correct}},
        "outcome": outcome,
    }

    corpus_version = _corpus_version()
    if corpus_version:
        document["corpus_version"] = corpus_version
    commit = _git_commit()
    if commit:
        document["run"]["git_commit"] = commit
    return document


def build_report(documents: Iterable[dict[str, Any]]) -> dict[str, Any]:
    """Roll individual run reports into one aggregate document."""

    documents = list(documents)
    started = datetime.now(timezone.utc)

    class_counts: dict[str, int] = {}
    for document in documents:
        for failure in document.get("failures", []):
            if failure.get("expected_failure"):
                continue
            class_counts[failure["class"]] = class_counts.get(failure["class"], 0) + 1

    passed = sum(1 for d in documents if d["outcome"]["status"] == "pass")
    aggregate = {
        "runs_total": len(documents),
        "runs_passed": passed,
        "systems_covered": [d["run"]["system"] for d in documents],
        "failure_class_counts": class_counts,
        "primary_metric_rates": {
            "refusal_correct": round(passed / len(documents), 6) if documents else 0.0,
        },
    }

    return {
        "report_version": REPORT_VERSION,
        "schema_version": REPORT_VERSION,
        "taxonomy_version": taxonomy_version(),
        "run": {
            "system": "NEG-007",
            "pathway": None,
            "tier": "T0",
            "started": started.isoformat(),
            "duration_s": round(sum(d["run"]["duration_s"] for d in documents), 6),
            "command": "python -m negative.runner",
            "environment": _environment(),
        },
        "checks": [],
        "outcome": {
            "status": "pass" if passed == len(documents) else "fail",
            "blocking_failures": sum(d["outcome"]["blocking_failures"] for d in documents),
            "major_failures": sum(d["outcome"]["major_failures"] for d in documents),
            "minor_failures": sum(d["outcome"]["minor_failures"] for d in documents),
            "environment_failures": 0,
            "notes": f"{passed} of {len(documents)} negative controls refused correctly.",
        },
        "aggregate": aggregate,
    }


def run_all(workdir: Optional[Path] = None) -> list[dict[str, Any]]:
    if workdir is not None:
        return [evaluate_case(case, workdir) for case in NEGATIVE_CASES]
    with tempfile.TemporaryDirectory(prefix="dock2md-neg-") as tmp:
        return [evaluate_case(case, Path(tmp)) for case in NEGATIVE_CASES]


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description="Run Dock2MD's negative controls and emit validation reports.",
    )
    parser.add_argument("--case", help="Run a single NEG-* case instead of all of them.")
    parser.add_argument("--output-dir", type=Path, help="Write one JSON report per case here.")
    args = parser.parse_args(argv)

    with tempfile.TemporaryDirectory(prefix="dock2md-neg-") as tmp:
        workdir = Path(tmp)
        if args.case:
            from .cases import case_by_id

            documents = [evaluate_case(case_by_id(args.case), workdir)]
        else:
            documents = [evaluate_case(case, workdir) for case in NEGATIVE_CASES]

    aggregate = build_report(documents)

    if args.output_dir:
        args.output_dir.mkdir(parents=True, exist_ok=True)
        for document in documents:
            path = args.output_dir / f"{document['run']['system']}.json"
            path.write_text(json.dumps(document, indent=2) + "\n")
        (args.output_dir / "aggregate.json").write_text(
            json.dumps(aggregate, indent=2) + "\n"
        )

    for document in documents:
        system = document["run"]["system"]
        status = document["outcome"]["status"]
        marker = {"pass": "PASS", "fail": "FAIL", "error": "ERROR"}.get(status, status.upper())
        detail = ""
        for failure in document.get("failures", []):
            if not failure.get("expected_failure"):
                detail = f"  <- {failure['observed']}"
        print(f"{marker:5}  {system}  {status}{detail}")

    print(
        f"\n{aggregate['aggregate']['runs_passed']} of "
        f"{aggregate['aggregate']['runs_total']} refused correctly."
    )
    return 0 if aggregate["outcome"]["status"] == "pass" else 1


if __name__ == "__main__":
    raise SystemExit(main())
