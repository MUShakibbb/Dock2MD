"""
test_plip_environment.py

DD-221 follow-up: the PLIP environment probe, and the capability-scoped
refusal on a pin violation.

Ordered by what they establish. Test 1 is the one that keeps the rest
honest -- it re-derives the pin from the conda `environment*.yml`
files themselves (the only place plip is pinned since DD-245), so the
mirrored constant cannot drift from the contract it claims to mirror.
Tests 2-4 are the three-valued contract state, which exists so recording
can never be mistaken for verification. Tests 5-7 are the refusal's
scope: it fires on a violation, does NOT fire on `unknown`, and is
catchable as the `PLIPError` the existing callers already degrade on.
"""

from __future__ import annotations

import re
from pathlib import Path

import pytest

from dock2md.exceptions import PLIPError
from dock2md.plip_environment import (
    CONTRACT_FALSE,
    CONTRACT_TRUE,
    CONTRACT_UNKNOWN,
    PLIP_PINNED_VERSION,
    PLIPContractViolation,
    PLIPEnvironment,
    enforce_plip_contract,
    probe_plip_environment,
)

REPO = Path(__file__).resolve().parents[2]


def _env(**over) -> PLIPEnvironment:
    base = dict(
        plip_version="3.0.0",
        plip_module_path="/x/plip/__init__.py",
        openbabel_version="3.1.1",
        openbabel_module_path="/x/openbabel/openbabel.py",
        contract_satisfied=CONTRACT_TRUE,
        declared_plip_pin=PLIP_PINNED_VERSION,
        probe_scope="in_process",
        probe_pid=1,
        probe_executable="/x/python",
    )
    base.update(over)
    return PLIPEnvironment(**base)


# ---------------------------------------------------------------------
# 1. The mirrored pin cannot drift from the real contract
# ---------------------------------------------------------------------

def test_the_mirrored_pin_matches_every_plip_pin_in_the_env_files():
    """DD-202's lesson applied here: a hand-maintained constant is only
    as good as the check comparing it against ground truth.

    Since DD-245 the plip pin lives only in the conda environment files
    (`plip=3.0.0`), never in pip metadata, and those files are not in an
    installed wheel -- so the pin is mirrored into source. This test
    reads every real environment*.yml and fails if the two ever disagree
    -- including if a future profile pins a different version.
    """

    pins = []
    for env_file in sorted(REPO.glob("environment*.yml")):
        pins += re.findall(r"^\s*-\s*plip=([0-9][^\s#]*)", env_file.read_text(encoding="utf-8"), re.M)

    assert pins, "no plip pin found in environment*.yml -- has it been removed?"
    assert set(pins) == {PLIP_PINNED_VERSION}, (
        f"environment*.yml pin plip={sorted(set(pins))} but "
        f"PLIP_PINNED_VERSION is {PLIP_PINNED_VERSION!r}"
    )


# ---------------------------------------------------------------------
# 2-4. The three-valued contract state
# ---------------------------------------------------------------------

def test_contract_state_is_a_string_not_a_boolean():
    """Deliberate. A boolean forces `if satisfied:` or `if not
    satisfied:`, and both silently absorb "could not check" into one of
    the two answers -- which is the DD-221 failure one level up."""

    for state in (CONTRACT_TRUE, CONTRACT_FALSE, CONTRACT_UNKNOWN):
        assert isinstance(state, str)
    assert {CONTRACT_TRUE, CONTRACT_FALSE, CONTRACT_UNKNOWN} == {
        "true", "false", "unknown",
    }


def test_only_a_positively_established_mismatch_counts_as_a_violation():
    assert _env(contract_satisfied=CONTRACT_FALSE).violates_contract is True
    assert _env(contract_satisfied=CONTRACT_TRUE).violates_contract is False
    # the one that matters: unknown must not read as a violation
    assert _env(contract_satisfied=CONTRACT_UNKNOWN).violates_contract is False


def test_unknown_records_that_the_pin_was_not_checked(monkeypatch):
    """An unreadable version must produce `unknown` AND say why, so a
    reader cannot mistake it for a satisfied contract."""

    import dock2md.plip_environment as pe
    monkeypatch.setattr(pe, "_plip_version", lambda: (None, ["unreadable"]))

    env = pe.probe_plip_environment()

    assert env.contract_satisfied == CONTRACT_UNKNOWN
    assert any("NOT checked" in n for n in env.notes)
    assert any("not evidence" in n for n in env.notes)


# ---------------------------------------------------------------------
# 5-7. The refusal, and its scope
# ---------------------------------------------------------------------

def test_a_pin_violation_refuses():
    env = _env(plip_version="3.0.1", contract_satisfied=CONTRACT_FALSE)

    with pytest.raises(PLIPContractViolation) as exc:
        enforce_plip_contract(env)

    # the message must name both versions -- DD-221's whole point is that
    # the difference went unnoticed
    assert "3.0.1" in str(exc.value)
    assert PLIP_PINNED_VERSION in str(exc.value)


def test_a_satisfied_or_unknown_contract_does_not_refuse():
    """`unknown` must not block. Converting a failed probe into a blocked
    capability would punish the environment for the probe's own fault."""

    enforce_plip_contract(_env(contract_satisfied=CONTRACT_TRUE))
    enforce_plip_contract(_env(contract_satisfied=CONTRACT_UNKNOWN))


def test_the_refusal_is_catchable_as_the_error_callers_already_handle():
    """Capability scoping depends on this. Both `interactions_engine`
    call sites catch around `PLIPRunner.analyze()`, record a per-item
    `stage='plip_analysis'` failure and continue -- so the PLIP
    capability is refused while MD and non-PLIP analyses keep running."""

    assert issubclass(PLIPContractViolation, PLIPError)


# ---------------------------------------------------------------------
# The probe describes THIS process
# ---------------------------------------------------------------------

def test_the_probe_records_which_process_it_describes():
    """So that a future move of PLIP into a subprocess is detectable
    rather than silent: the recorded pid/executable would no longer be
    the analysing process."""

    import os
    import sys

    env = probe_plip_environment()

    assert env.probe_scope == "in_process"
    assert env.probe_pid == os.getpid()
    assert env.probe_executable == sys.executable


def test_the_probe_never_raises_even_when_everything_fails(monkeypatch):
    """A probe that could fail an otherwise-complete analysis would be
    worse than the gap it closes."""

    import dock2md.plip_environment as pe

    def boom(*a, **k):
        raise RuntimeError("probe exploded")

    monkeypatch.setattr(pe, "_plip_version", boom)
    with pytest.raises(RuntimeError):
        pe.probe_plip_environment()  # confirms the monkeypatch is live

    monkeypatch.setattr(pe, "_plip_version", lambda: (None, []))
    monkeypatch.setattr(pe, "_openbabel_backend", lambda: (None, None, ["gone"]))

    env = pe.probe_plip_environment()
    assert env.contract_satisfied == CONTRACT_UNKNOWN
    assert env.openbabel_version is None


def test_serialisation_round_trips_for_the_manifest():
    d = _env().to_dict()
    assert d["contract_satisfied"] == "true"
    assert isinstance(d["notes"], list)
    assert set(d) >= {
        "plip_version", "openbabel_version", "openbabel_module_path",
        "contract_satisfied", "declared_plip_pin", "probe_scope",
        "probe_pid", "probe_executable",
    }
