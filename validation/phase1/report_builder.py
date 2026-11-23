"""
report_builder.py

DD-146 P-6: turns branch results and comparison results into one
`report.schema.json`-compliant object.

The builder **serializes and nothing more.** It never classifies a
failure, never assigns a severity, never decides whether a divergence
matters. Those are taxonomy questions, and the direction of the
pipeline is one-way:

    normalize  ->  compare  ->  taxonomy  ->  report_builder

A builder that reached back into classification would become a second
place where a finding's meaning is decided, and the two would drift.
Everything interpretive here is delegated to `taxonomy.py`.

It also performs **no I/O**. `build()` returns a plain dictionary;
writing it to disk, naming the file, and deciding where it lives are
the caller's business. That keeps the builder testable without a
filesystem, and keeps a validation run's report identical whether it
is written, transmitted, or merely inspected.

Two schema properties shape the design:

* `checks` records EVERY check attempted, passed or not. That is what
  makes a pass rate computable and what distinguishes "check passed"
  from "check never ran" -- so skipped oracles appear explicitly, with
  their reason, rather than being omitted.
* `failures[].detected_by` must name an entry in `checks`. Check names
  are therefore generated once, from the comparison result, and reused
  for both -- never spelled twice.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

from typing import Any, Iterable, Optional

from compare import COORDINATE_EQUIVALENCE_TOLERANCE_A, ComparisonResult
from normalize import BranchResult
from taxonomy import (
    excluded_from_defect_rate,
    severity_for,
    taxonomy_version,
)

REPORT_VERSION = "1.0.0"

#
# Framework §10: provenance multiplication is E4 evidence -- a
# differential between independent paths over the same molecule, with
# no external reference required. Recorded on every check so a reader
# knows the strength of what is being asserted, not merely its result.
#
_EVIDENCE_LEVEL = "E4"

#
# Oracle -> the §15 metric family its checks belong to. O3 maps to
# `metadata` rather than a topology family because what it asserts is
# preservation of receptor identity (chains, residues, sequence), which
# is what that family covers.
#
_METRIC_FAMILY_BY_ORACLE = {"O1": "chemistry", "O2": "coordinates", "O3": "metadata"}

_ORACLE_DESCRIPTION = {
    "O1": "chemistry_identity",
    "O2": "coordinate_preservation",
    "O3": "receptor_topology_identity",
}


def check_name(result: ComparisonResult) -> str:
    """
    The stable identifier for one oracle applied to one branch.

    Generated in exactly one place because `failures[].detected_by`
    must match a `checks[].name`; spelling the convention twice would
    let a rename break the cross-reference silently, producing a report
    whose failures point at checks that do not exist.
    """

    return f"{_ORACLE_DESCRIPTION[result.oracle]}:{result.entry_point}"


class ValidationReportBuilder:
    """
    Accumulates one provenance-multiplication run and emits its report.

    Usage is deliberately additive -- branches and comparisons go in,
    one object comes out -- so no caller can produce a partially-written
    report or interleave serialization with computation.
    """

    def __init__(
        self,
        *,
        system_id: str,
        tier: str,
        started: str,
        duration_s: float,
        environment: dict[str, str],
        corpus_version: Optional[str] = None,
        command: Optional[str] = None,
    ) -> None:
        self._system_id = system_id
        self._tier = tier
        self._started = started
        self._duration_s = duration_s
        self._environment = dict(environment)
        self._corpus_version = corpus_version
        self._command = command

        self._branches: list[BranchResult] = []
        self._comparisons: list[ComparisonResult] = []
        self._notes: list[str] = []

    # ------------------------------------------------------

    def add_branch(self, branch: BranchResult) -> None:
        self._branches.append(branch)

    def add_comparison(self, result: ComparisonResult) -> None:
        self._comparisons.append(result)

    def add_comparisons(self, results: Iterable[ComparisonResult]) -> None:
        for result in results:
            self.add_comparison(result)

    def add_note(self, note: str) -> None:
        self._notes.append(note)

    # ------------------------------------------------------

    def _build_checks(self) -> list[dict[str, Any]]:
        checks: list[dict[str, Any]] = []
        for result in self._comparisons:
            if result.errored:
                status = "error"
            elif result.skipped:
                status = "skip"
            else:
                status = "pass" if result.passed else "fail"

            entry: dict[str, Any] = {
                "name": check_name(result),
                "status": status,
                "evidence_level": _EVIDENCE_LEVEL,
                "metric_family": _METRIC_FAMILY_BY_ORACLE[result.oracle],
            }
            if result.skipped and result.skip_reason:
                entry["skip_reason"] = result.skip_reason
            if result.errored and result.error_detail:
                #
                # Recorded as `observed` rather than `skip_reason`: the
                # schema attaches `skip_reason` to a deliberate skip,
                # and reusing it for a crash would make the two
                # indistinguishable to anything reading the field.
                #
                entry["observed"] = result.error_detail
            if result.oracle == "O2" and not result.skipped:
                entry["tolerance"] = COORDINATE_EQUIVALENCE_TOLERANCE_A
            checks.append(entry)
        return checks

    def _build_failures(self) -> list[dict[str, Any]]:
        failures: list[dict[str, Any]] = []
        for result in self._comparisons:
            for finding in result.findings:
                failures.append({
                    "class": finding.taxonomy_class,
                    "severity": severity_for(finding.taxonomy_class),
                    "detected_by": check_name(result),
                    "observed": finding.detail,
                    #
                    # The expectation in provenance multiplication is
                    # always the same sentence, and stating it in the
                    # report matters: a reader must be able to see that
                    # the reference was the canonical branch, not a
                    # curated golden file (DD-146 P-4).
                    #
                    "expected": "identical to the canonical reference branch",
                    "evidence_level": _EVIDENCE_LEVEL,
                })
        return failures

    def _build_metrics(self) -> dict[str, Any]:
        """
        Only fields the schema declares -- `metrics` sets
        `additionalProperties: false` per family, so an invented key
        would make the whole report invalid.
        """

        metrics: dict[str, Any] = {}

        chemistry_results = [r for r in self._comparisons if r.oracle == "O1" and not r.skipped]
        if chemistry_results:
            smiles = {
                r.metrics.get("canonical_smiles") for r in chemistry_results
                if r.metrics.get("canonical_smiles")
            }
            chemistry: dict[str, Any] = {
                "graph_fidelity": all(r.passed for r in chemistry_results),
            }
            #
            # Reported only when every branch agrees. Emitting one
            # arbitrary SMILES while branches disagree would imply a
            # consensus that does not exist.
            #
            if len(smiles) == 1:
                chemistry["canonical_smiles"] = smiles.pop()
            metrics["chemistry"] = chemistry

        coordinate_results = [
            r for r in self._comparisons
            if r.oracle == "O2" and not r.skipped and "heavy_atom_rmsd_A" in r.metrics
        ]
        if coordinate_results:
            deviations = [r.metrics["heavy_atom_rmsd_A"] for r in coordinate_results]
            metrics["coordinates"] = {
                "max_deviation_A": max(deviations),
                "mean_deviation_A": round(sum(deviations) / len(deviations), 4),
            }

        topology_results = [r for r in self._comparisons if r.oracle == "O3" and not r.skipped]
        if topology_results:
            metrics["metadata"] = {
                "chains_preserved": all(r.passed for r in topology_results),
            }

        return metrics

    def _build_outcome(self, failures: list[dict[str, Any]]) -> dict[str, Any]:
        """
        Severity counts drive the status. `error` is reserved for the
        harness itself failing and is never produced here -- a run that
        completed and found defects failed honestly, which is not the
        same thing and must not be conflated with a broken harness.
        """

        counts = {"blocking": 0, "major": 0, "minor": 0}
        environment_failures = 0
        for failure in failures:
            if excluded_from_defect_rate(failure["class"]):
                environment_failures += 1
                continue
            counts[failure["severity"]] = counts.get(failure["severity"], 0) + 1

        #
        # An errored check outranks everything below it. Some branches
        # may have produced perfectly good evidence, and their checks
        # keep their own statuses -- but the RUN as a whole cannot be
        # reported as a clean pass when part of it could not be
        # evaluated, which is precisely what this field's schema
        # description forbids ("must never be silently counted as a
        # pass"). A blocking defect still outranks it: a run that found
        # a real defect and also hit a harness problem failed.
        #
        errored = sum(1 for r in self._comparisons if r.errored)

        if counts["blocking"]:
            status = "fail"
        elif errored:
            status = "error"
        elif counts["major"] or counts["minor"]:
            status = "pass_with_warnings"
        elif all(r.skipped for r in self._comparisons) and self._comparisons:
            status = "skipped"
        else:
            status = "pass"

        outcome: dict[str, Any] = {
            "status": status,
            "blocking_failures": counts["blocking"],
            "major_failures": counts["major"],
            "minor_failures": counts["minor"],
            "environment_failures": environment_failures,
        }

        notes = list(self._notes)
        if errored:
            notes.append(
                f"{errored} check(s) could not be evaluated because a branch builder "
                "raised; the run is reported as `error` so a partial execution is never "
                "read as a clean pass."
            )
        #
        # A taxonomy gap is surfaced in the outcome rather than left to
        # be noticed among the failures: DD-146 P-5 makes an unmappable
        # divergence a defect in the TAXONOMY, which is a different
        # action item from a defect in the software.
        #
        gap_count = sum(
            1 for r in self._comparisons for f in r.findings if f.is_taxonomy_gap
        )
        if gap_count:
            notes.append(
                f"{gap_count} divergence(s) could not be mapped to a taxonomy class "
                "and are recorded as UNKNOWN.UNCLASSIFIED; per DD-146 P-5 this is a "
                "taxonomy defect requiring triage, not an implementation detail."
            )
        if notes:
            outcome["notes"] = " ".join(notes)

        return outcome

    # ------------------------------------------------------

    def build(self) -> dict[str, Any]:
        """
        Return the report as a plain dictionary. No file is written and
        nothing is mutated -- the caller decides what to do with it.
        """

        failures = self._build_failures()

        run: dict[str, Any] = {
            "system": self._system_id,
            "tier": self._tier,
            "started": self._started,
            "duration_s": self._duration_s,
            "environment": self._environment,
        }
        if self._command is not None:
            run["command"] = self._command

        report: dict[str, Any] = {
            "report_version": REPORT_VERSION,
            "schema_version": REPORT_VERSION,
            "taxonomy_version": taxonomy_version(),
            "run": run,
            "checks": self._build_checks(),
            "outcome": self._build_outcome(failures),
        }
        if self._corpus_version is not None:
            report["corpus_version"] = self._corpus_version
        if failures:
            report["failures"] = failures
        metrics = self._build_metrics()
        if metrics:
            report["metrics"] = metrics

        #
        # `ledger` is deliberately absent. The Transformation Ledger is
        # unbuilt Phase 0 infrastructure (see DD-146's dependency note),
        # and the schema requires `sha256`/`event_count`/`balanced` if
        # the object is present at all. Emitting a fabricated or empty
        # ledger would assert an atom-accounting reconciliation that
        # never happened.
        #
        return report
