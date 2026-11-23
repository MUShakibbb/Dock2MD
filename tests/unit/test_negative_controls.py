"""
test_negative_controls.py

The refusal side of the validation framework: given an input that
cannot be reconstructed correctly, does Dock2MD stop?

What these tests deliberately do NOT assert is the current outcome of
every case. An open defect is recorded in the emitted report -- the
evidence artifact -- and left unasserted here, because pinning a
failure would create exactly the trap this project has already hit
once: a test that encodes a defect as the expected behaviour, then
keeps passing after the defect is fixed and quietly blocks the fix from
being noticed. Cases that refuse correctly ARE asserted, because
locking in working refusal behaviour is real regression protection.

The promotion is an obligation of whichever entry repairs a defect,
not a later cleanup. NEG-007 moved into the pinned set in DD-148
(`test_docking_pose_truncation.py`) and NEG-010 in DD-149
(`test_coordinate_field_overflow.py`). DD-430 added NEG-001..006, and
DD-431 to DD-434 repaired NEG-001, 003 and 004 (pinned below) and 005.
NEG-005 is not pinned: its refusal is `pdb2gmx`'s, so it needs a GROMACS
binary. NEG-006 was repaired by DD-456 (a refusal at `gate_structure`) and is pinned below.

The report is validated against `report.schema.json` on every run. A
negative control whose output cannot be serialized into the contract is
not usable as evidence no matter what it observed.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

pytest.importorskip("yaml")
pytest.importorskip("jsonschema")

import yaml  # noqa: E402
from jsonschema import Draft202012Validator, FormatChecker  # noqa: E402

REPO_ROOT = Path(__file__).resolve().parents[2]
VALIDATION = REPO_ROOT / "validation"
for _entry in (str(VALIDATION / "phase1"), str(VALIDATION)):
    if _entry not in sys.path:
        sys.path.insert(0, _entry)

from negative.cases import NEGATIVE_CASES, case_by_id  # noqa: E402
from negative.runner import build_report, evaluate_case  # noqa: E402

REPORT_SCHEMA = json.loads((VALIDATION / "schema" / "report.schema.json").read_text())
CORPUS = yaml.safe_load((VALIDATION / "corpus.yaml").read_text())
TAXONOMY = yaml.safe_load((VALIDATION / "failure_taxonomy.yaml").read_text())

KNOWN_CLASSES = {
    f"{area}.{name}"
    for area, body in TAXONOMY["areas"].items()
    for name in (body.get("classes") or {})
}

CORPUS_BY_ID = {
    entry["id"]: entry
    for key in ("systems", "negative_controls")
    for entry in (CORPUS.get(key) or [])
}


@pytest.fixture(scope="module")
def documents(tmp_path_factory) -> dict[str, dict]:
    workdir = tmp_path_factory.mktemp("negative")
    return {
        case.system_id: evaluate_case(case, workdir) for case in NEGATIVE_CASES
    }


# ---------------------------------------------------------------------
# The case registry agrees with the corpus
# ---------------------------------------------------------------------


@pytest.mark.parametrize("case", NEGATIVE_CASES, ids=lambda c: c.system_id)
def test_case_is_declared_in_the_corpus(case):
    assert case.system_id in CORPUS_BY_ID, (
        f"{case.system_id} is implemented but not declared in corpus.yaml."
    )


@pytest.mark.parametrize("case", NEGATIVE_CASES, ids=lambda c: c.system_id)
def test_expected_class_matches_the_corpus_entry(case):
    """
    The harness must not invent its own expectation. `corpus.yaml` is
    the declaration of what Dock2MD owes the user; this module only
    executes it.
    """

    declared = CORPUS_BY_ID[case.system_id]["expected_failure"]
    assert case.expectation.taxonomy_class == declared["class"]
    assert case.expectation.exit_code == declared["exit_code"]
    assert case.expectation.must_suggest == declared.get("must_suggest")


@pytest.mark.parametrize("case", NEGATIVE_CASES, ids=lambda c: c.system_id)
def test_expected_class_exists_in_the_taxonomy(case):
    assert case.expectation.taxonomy_class in KNOWN_CLASSES


def test_every_declared_control_is_registered_and_the_partial_one_says_so():
    """
    Every declared control has a probe since DD-473, but NEG-011 ("membrane
    protein or nucleic-acid complex") is probed for its nucleic-acid half only:
    recognising a membrane protein from coordinates is a design question. The
    gap is asserted rather than ignored so that "the negative controls pass"
    can never be read as "the membrane case ran".
    """

    declared = {
        entry["id"] for entry in (CORPUS.get("negative_controls") or [])
    }
    implemented = {case.system_id for case in NEGATIVE_CASES}
    assert implemented == declared
    name = next(case.name for case in NEGATIVE_CASES if case.system_id == "NEG-011")
    assert "membrane-protein variant is not probed" in name


def test_neg011_reports_not_observed_without_gromacs(tmp_path, monkeypatch):
    """No gmx binary means the force field cannot be read: not observed, never a pass."""

    from dock2md.exceptions import PreparationError
    # Import before patching: `gromacs_backend` binds `_resolve_gmx` when it is first imported,
    # and importing it for the first time under the patch would keep the patched function.
    import dock2md.gromacs_backend  # noqa: F401
    from negative import cases

    def _no_gmx(_override):
        raise PreparationError("no gmx")

    monkeypatch.setattr("dock2md.preparation_engine._resolve_gmx", _no_gmx)
    observation = cases.case_by_id("NEG-011").probe(tmp_path)
    assert observation.refused is False
    assert observation.produced.startswith("not observed")


# ---------------------------------------------------------------------
# The emitted report is usable as evidence
# ---------------------------------------------------------------------


@pytest.mark.parametrize("system_id", [c.system_id for c in NEGATIVE_CASES])
def test_report_conforms_to_schema(documents, system_id):
    validator = Draft202012Validator(REPORT_SCHEMA, format_checker=FormatChecker())
    errors = sorted(validator.iter_errors(documents[system_id]), key=lambda e: e.path)
    assert not errors, "\n".join(f"{list(e.path)}: {e.message}" for e in errors)


def test_aggregate_conforms_to_schema(documents):
    validator = Draft202012Validator(REPORT_SCHEMA, format_checker=FormatChecker())
    errors = sorted(
        validator.iter_errors(build_report(documents.values())), key=lambda e: e.path
    )
    assert not errors, "\n".join(f"{list(e.path)}: {e.message}" for e in errors)


@pytest.mark.parametrize("system_id", [c.system_id for c in NEGATIVE_CASES])
def test_every_reported_class_resolves(documents, system_id):
    for failure in documents[system_id].get("failures", []):
        assert failure["class"] in KNOWN_CLASSES


@pytest.mark.parametrize("system_id", [c.system_id for c in NEGATIVE_CASES])
def test_harness_error_is_never_reported_as_a_pass(documents, system_id):
    """
    `error` and `fail` are distinct statuses for a reason: a probe that
    crashed observed nothing, and counting that as a refusal that did
    not happen would fabricate a defect.
    """

    document = documents[system_id]
    assert document["outcome"]["status"] in {"pass", "fail"}, (
        f"{system_id} probe errored: {document['outcome'].get('notes')}"
    )


@pytest.mark.parametrize("system_id", [c.system_id for c in NEGATIVE_CASES])
def test_outcome_agrees_with_refusal_metric(documents, system_id):
    document = documents[system_id]
    refusal_correct = document["metrics"]["execution"]["refusal_correct"]
    assert (document["outcome"]["status"] == "pass") is bool(refusal_correct)


# ---------------------------------------------------------------------
# Refusals that already work, locked in
# ---------------------------------------------------------------------


@pytest.mark.parametrize("system_id", ["NEG-001", "NEG-002", "NEG-003", "NEG-004", "NEG-006", "NEG-007", "NEG-008", "NEG-009", "NEG-010"])
def test_working_refusals_do_not_regress(documents, system_id):
    document = documents[system_id]
    assert document["outcome"]["status"] == "pass", (
        f"{system_id} refused correctly when this test was written; it no longer does."
    )
    assert any(f.get("expected_failure") for f in document["failures"])


def test_a_refusal_is_recorded_as_an_expected_failure(documents):
    """
    The inversion at the heart of the refusal matrix: for a negative
    control the classified refusal is the evidence, so it appears in
    `failures` with `expected_failure: true` and does not count toward
    any defect total.
    """

    document = documents["NEG-009"]
    assert document["outcome"]["blocking_failures"] == 0
    assert document["failures"][0]["expected_failure"] is True


def test_case_lookup_rejects_unknown_ids():
    with pytest.raises(KeyError):
        case_by_id("NEG-999")


_GROMACS_BIN = Path("/usr/local/gromacs/bin/gmx")


@pytest.mark.skipif(not _GROMACS_BIN.exists(), reason="needs the GROMACS force field data to observe the check")
def test_neg011_probe_can_fail_when_the_residue_check_is_disabled(tmp_path, monkeypatch):
    """A control that cannot fail proves nothing: with the DD-471 check turned off the DNA reaches pdb2gmx."""

    from dock2md.gromacs_backend import GROMACSPreparationBackend

    monkeypatch.setattr("dock2md.preparation_engine._resolve_gmx", lambda _override: str(_GROMACS_BIN))
    monkeypatch.setattr(GROMACSPreparationBackend, "_refuse_unsupported_residues", lambda self, path, family: None)
    observation = case_by_id("NEG-011").probe(tmp_path)
    assert observation.refused is False
    assert "would reach pdb2gmx" in observation.produced


@pytest.mark.skipif(not _GROMACS_BIN.exists(), reason="needs the GROMACS force field data to observe the check")
def test_neg011_probe_refuses_with_the_check_on(tmp_path, monkeypatch):
    monkeypatch.setattr("dock2md.preparation_engine._resolve_gmx", lambda _override: str(_GROMACS_BIN))
    observation = case_by_id("NEG-011").probe(tmp_path)
    assert observation.refused is True
    assert observation.exception_type == "UnsupportedResidueError"
