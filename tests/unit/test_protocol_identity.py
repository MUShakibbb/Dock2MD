"""
test_protocol_identity.py

Tests for `validation/protocol_identity.py`.

The tests that matter here are the ones proving the utility can FAIL,
and can fail for the *right one* of two different reasons. A verifier
that returns VERIFIED unconditionally passes forever and archives
anything; a verifier that cannot distinguish drift from a declared
override demotes DD-136's reference arm along with its control.

Every fixture is synthetic and built in `tmp_path`. The real corpus
runs live on the D: drive (heavy, machine-specific, and outside the
repo), so they are used for manual calibration -- recorded in the DD --
and deliberately not as test dependencies.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
for _entry in (str(REPO_ROOT / "validation"), str(REPO_ROOT / "src")):
    if _entry not in sys.path:
        sys.path.insert(0, _entry)

from dock2md.force_field_policy import get_receptor_policy  # noqa: E402
from protocol_identity import (  # noqa: E402
    DRIFT,
    NOT_ASSESSABLE,
    OVERRIDDEN,
    STAGES,
    VERIFIED,
    _generate_all,
    strip_protocol_shaping,
    verify_protocol_identity,
)

# A representative GAFF2 run: short, seeded, and declaring nothing that
# shapes the protocol. Every stage length is a free input, so this is
# Protocol v1 by construction.
_FREE_ONLY_PROTOCOL = {
    "temperature_k": 300.0,
    "nvt_length_ps": 100.0,
    "npt_length_ps": 100.0,
    "production_length_ns": 1.0,
    "trajectory_interval_ps": 10.0,
    "seed": 42,
}


def _make_run(
    tmp_path: Path, protocol: dict, force_field_family: str = "GAFF2",
    *, write_provenance: bool = True, mdp_protocol: dict | None = None,
) -> Path:
    """
    Builds a run directory the way a real `md run` leaves one: a
    provenance file recording the config, and `sim/<stage>.mdp` files.

    `mdp_protocol` lets a test write `.mdp` files generated from a
    DIFFERENT config than the one recorded -- which is exactly what
    protocol drift looks like on disk.
    """

    run_dir = tmp_path / "run_output"
    sim = run_dir / "sim"
    sim.mkdir(parents=True)

    for stage, text in _generate_all(force_field_family, mdp_protocol or protocol).items():
        (sim / f"{stage}.mdp").write_text(text)

    if write_provenance:
        (run_dir / "md.ledger.run_provenance.json").write_text(json.dumps({
            "dock2md_version": "0.2.0",
            "effective_config": {
                "mode": "complex", "identifier": "LIG",
                "force_field_family": force_field_family, "protocol": protocol,
            },
        }, indent=2))
    return run_dir


# ==========================================================
# The happy path, and what it is allowed to include
# ==========================================================


def test_a_run_generated_by_the_current_protocol_verifies(tmp_path):
    report = verify_protocol_identity(_make_run(tmp_path, _FREE_ONLY_PROTOCOL))
    assert report.verdict == VERIFIED
    assert report.is_protocol_v1 and report.reproducible
    assert [s.stage for s in report.stages if s.matches] == list(STAGES)


def test_free_run_inputs_do_not_demote_a_run(tmp_path):
    """
    The freeze deliberately does not pin temperature, stage lengths or
    seed. A criterion that fired on a legitimately shorter or hotter run
    would fire on almost the entire corpus -- DD-150's broken-convergence
    lesson, in a different module.
    """

    protocol = {**_FREE_ONLY_PROTOCOL, "temperature_k": 310.0, "production_length_ns": 50.0, "seed": 7}
    assert verify_protocol_identity(_make_run(tmp_path, protocol)).verdict == VERIFIED


def test_charmm_verifies_too(tmp_path):
    """The protocol is one shape across force-field families; only the family's own derived values differ."""

    assert verify_protocol_identity(_make_run(tmp_path, _FREE_ONLY_PROTOCOL, "CHARMM")).verdict == VERIFIED


# ==========================================================
# Drift -- the utility must be able to fail
# ==========================================================


@pytest.mark.parametrize("stage", STAGES)
def test_a_single_edited_mdp_line_is_drift(tmp_path, stage):
    """
    One character on one line of one stage. If this passes, the whole
    module is decoration -- the same mutation test the freeze pin itself
    was subjected to rather than assumed.
    """

    run_dir = _make_run(tmp_path, _FREE_ONLY_PROTOCOL)
    path = run_dir / "sim" / f"{stage}.mdp"
    path.write_text(path.read_text().replace("rvdw                    = 1.2", "rvdw                    = 1.1"))

    report = verify_protocol_identity(run_dir)
    assert report.verdict == DRIFT
    assert not report.reproducible
    assert [s.stage for s in report.stages if not s.matches] == [stage]
    assert any("rvdw" in line for line in next(s for s in report.stages if s.stage == stage).diff)


def test_a_changed_default_is_drift_not_an_override(tmp_path):
    """
    The historical case: `VAL-005/run_output_dd136` ran at 1.0 nm
    because the shipped default was 1.0 at the time, and declared
    nothing. Regenerating from its provenance today gives 1.2, so it
    does not reproduce -- which is drift, not a declared override.

    Simulated here by writing `.mdp` files from a protocol that declares
    the old value while recording provenance that declares nothing.
    """

    run_dir = _make_run(
        tmp_path, _FREE_ONLY_PROTOCOL,
        mdp_protocol={**_FREE_ONLY_PROTOCOL, "advanced": {"cutoff_nm": 1.0}},
    )
    assert verify_protocol_identity(run_dir).verdict == DRIFT


# ==========================================================
# Membership vs. reproducibility -- the four-state distinction
# ==========================================================


def test_a_declared_override_is_reproducible_but_not_protocol_v1(tmp_path):
    """DD-136's 1.0 nm control arm: honest, reproducible, and not v1 evidence."""

    protocol = {**_FREE_ONLY_PROTOCOL, "advanced": {"cutoff_nm": 1.0}}
    report = verify_protocol_identity(_make_run(tmp_path, protocol))

    assert report.verdict == OVERRIDDEN
    assert report.reproducible and not report.is_protocol_v1
    assert report.effective_overrides == ("advanced.cutoff_nm",)
    # Every stage still regenerates exactly -- that is what makes it
    # reproducible rather than drifted.
    assert all(s.matches for s in report.stages)
    assert any("rvdw" in line for line in report.override_diff)


def test_declaring_the_protocols_own_value_does_not_demote_a_run(tmp_path):
    """
    The regression that a first implementation got wrong, and the reason
    membership is decided by override EFFECT rather than override
    SIGNAL.

    `VAL-006/run_output_cutoff12` declares `cutoff_nm = 1.2` -- already
    GAFF2's own value -- because it is the reference arm of an
    experiment whose control declared 1.0. Detecting the presence of a
    declaration would demote it, and it is one of only two runs in the
    whole corpus that IS Protocol v1.
    """

    gaff2_own_cutoff = get_receptor_policy("GAFF2", require_ff_dir=False).cutoff_nm
    protocol = {**_FREE_ONLY_PROTOCOL, "advanced": {"cutoff_nm": gaff2_own_cutoff}}

    report = verify_protocol_identity(_make_run(tmp_path, protocol))
    assert report.verdict == VERIFIED
    assert report.effective_overrides == ()


def test_an_unclassified_protocol_key_is_treated_as_shaping(tmp_path):
    """
    The fail-safe direction, and what makes this future-proof for
    Protocol v2. A key the module has never heard of must demote a run
    out of v1 rather than be silently absorbed into it -- so when v2
    exposes restraints or a thermostat algorithm, no edit here is
    needed for a v2 run to stop being archivable as v1.
    """

    protocol = {**_FREE_ONLY_PROTOCOL, "tcoupl": "nose-hoover"}
    report = verify_protocol_identity(_make_run(tmp_path, protocol))

    assert report.verdict == OVERRIDDEN
    assert "tcoupl" in report.effective_overrides


def test_stripping_shaping_keys_reaches_the_shipped_defaults(tmp_path):
    """
    The baseline really is the frozen protocol, not merely a different
    dict: stripping a declared override must land on the force field's
    own value, read from the policy table rather than copied here.

    This is the seam where this module meets
    `tests/unit/test_protocol_v1_frozen.py`. That test proves the
    generator still emits v1; this proves the baseline this module
    compares against is what the generator emits by default. Neither
    half is sufficient alone.
    """

    declared = {**_FREE_ONLY_PROTOCOL, "advanced": {"cutoff_nm": 1.0}, "tcoupl": "nose-hoover"}
    assert strip_protocol_shaping(declared) == _FREE_ONLY_PROTOCOL

    baseline = _generate_all("GAFF2", strip_protocol_shaping(declared))
    expected_cutoff = get_receptor_policy("GAFF2", require_ff_dir=False).cutoff_nm
    assert f"rvdw                    = {expected_cutoff}" in baseline["production"]
    assert "tcoupl                  = v-rescale" in baseline["production"]


def test_output_cadence_declarations_are_free(tmp_path):
    """They change how often frames are written, never the physics -- DD-138's own reasoning."""

    protocol = {**_FREE_ONLY_PROTOCOL, "advanced": {"energy_output_interval_ps": 20.0}}
    report = verify_protocol_identity(_make_run(tmp_path, protocol))
    assert report.verdict == VERIFIED
    assert report.effective_overrides == ()


# ==========================================================
# Not assessable -- absence of evidence must not become evidence
# ==========================================================


def test_a_run_without_provenance_is_not_assessable(tmp_path):
    """
    Every OpenMM run in the corpus lands here. It is neither verified
    nor drifted, and reporting it as either would let a directory that
    cannot answer the question be archived as though it had.
    """

    run_dir = _make_run(tmp_path, _FREE_ONLY_PROTOCOL, write_provenance=False)
    report = verify_protocol_identity(run_dir)
    assert report.verdict == NOT_ASSESSABLE
    assert not report.reproducible and not report.is_protocol_v1
    assert "predates run provenance" in report.reason


def test_provenance_without_an_effective_config_is_not_assessable(tmp_path):
    run_dir = _make_run(tmp_path, _FREE_ONLY_PROTOCOL)
    (run_dir / "md.ledger.run_provenance.json").write_text(json.dumps({"dock2md_version": "0.1.0"}))
    assert verify_protocol_identity(run_dir).verdict == NOT_ASSESSABLE


def test_unparseable_provenance_is_not_assessable(tmp_path):
    run_dir = _make_run(tmp_path, _FREE_ONLY_PROTOCOL)
    (run_dir / "md.ledger.run_provenance.json").write_text("{not json")
    report = verify_protocol_identity(run_dir)
    assert report.verdict == NOT_ASSESSABLE
    assert "could not be read" in report.reason


def test_a_directory_with_no_mdp_files_is_not_assessable(tmp_path):
    run_dir = _make_run(tmp_path, _FREE_ONLY_PROTOCOL)
    for stage in STAGES:
        (run_dir / "sim" / f"{stage}.mdp").unlink()
    report = verify_protocol_identity(run_dir)
    assert report.verdict == NOT_ASSESSABLE
    assert "no stage `.mdp` files" in report.reason


def test_an_unreplayable_configuration_is_not_assessable_rather_than_drift(tmp_path):
    """
    A refusal raised while rebuilding the plan means the question could
    not be answered, which is not the same as answering "this drifted".
    """

    run_dir = _make_run(tmp_path, _FREE_ONLY_PROTOCOL)
    path = run_dir / "md.ledger.run_provenance.json"
    payload = json.loads(path.read_text())
    payload["effective_config"]["force_field_family"] = "NOT_A_FORCE_FIELD"
    path.write_text(json.dumps(payload))

    report = verify_protocol_identity(run_dir)
    assert report.verdict == NOT_ASSESSABLE
    assert "could not be replayed" in report.reason


def test_a_run_missing_later_stages_still_reports_which(tmp_path):
    """An incomplete directory can be v1, but must not look whole."""

    run_dir = _make_run(tmp_path, _FREE_ONLY_PROTOCOL)
    (run_dir / "sim" / "production.mdp").unlink()
    report = verify_protocol_identity(run_dir)
    assert report.verdict == VERIFIED
    assert "production" in report.reason
