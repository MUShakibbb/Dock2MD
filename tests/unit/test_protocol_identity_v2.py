"""
test_protocol_identity_v2.py

Real coverage for `validation/protocol_identity_v2.py`, including the
one defect this implementation found and fixed by direct testing (not
assumed correct): a v2 run reusing the literal stage name `production`
would make v1's completely UNMODIFIED `protocol_identity.py` falsely
certify it as `PROTOCOL_V1_VERIFIED`, because v2's production stage is
deliberately byte-identical to v1's own, and v1's verifier tolerates
other stages being absent. The fix renamed v2's production stage to
`production_v2` (DD-153's own naming philosophy, actually wired here).
This file is the regression test for that fix -- if it is ever
reverted, `test_v1_module_never_false_positives_on_a_v2_run` below
catches it immediately.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

VALIDATION_DIR = Path(__file__).resolve().parents[2] / "validation"
if str(VALIDATION_DIR) not in sys.path:
    sys.path.insert(0, str(VALIDATION_DIR))

import protocol_identity as piv1  # noqa: E402
import protocol_identity_v2 as piv2  # noqa: E402
from dock2md.execution_policy import ExecutionPolicy  # noqa: E402
from dock2md.mdp_generator import generate_mdp_v2, resolve_stage_settings_v2  # noqa: E402


def _write_real_v2_run(tmp_path: Path, protocol: dict) -> Path:
    sim = tmp_path / "sim"
    sim.mkdir()
    system = piv2._ProtocolOnlySystemV2(force_field_family="GAFF2")
    plan = ExecutionPolicy().build_gromacs_plan_v2(system, protocol)
    for stage in piv2.STAGES_V2:
        text = generate_mdp_v2(stage, resolve_stage_settings_v2(plan, stage))
        (sim / f"{stage}.mdp").write_text(text)
    provenance = {"effective_config": {"force_field_family": "GAFF2", "protocol": protocol}}
    (tmp_path / piv2.PROVENANCE_FILENAME).write_text(json.dumps(provenance))
    return tmp_path


def test_verifies_a_real_v2_run(tmp_path):
    run_dir = _write_real_v2_run(tmp_path, {"version": "v2"})
    report = piv2.verify_protocol_identity_v2(run_dir)
    assert report.verdict == piv2.PROTOCOL_V2_VERIFIED
    assert report.is_protocol_v2


def test_router_dispatches_v2_runs_to_the_v2_verifier(tmp_path):
    run_dir = _write_real_v2_run(tmp_path, {"version": "v2"})
    report = piv2.verify_protocol_identity_any(run_dir)
    assert report.verdict == piv2.PROTOCOL_V2_VERIFIED


def test_router_dispatches_default_no_version_runs_to_v1():
    """No `protocol.version` recorded (every pre-v2 run) must route to v1, not v2."""

    report = piv2.verify_protocol_identity_any("/nonexistent/run/dir")
    assert report.verdict == piv1.NOT_ASSESSABLE


def test_v1_module_never_false_positives_on_a_v2_run(tmp_path):
    """
    The regression test for the real defect this implementation found:
    v1's `protocol_identity.py` -- completely UNMODIFIED -- must never
    report PROTOCOL_V1_VERIFIED for a directory that actually ran
    Protocol v2.
    """

    run_dir = _write_real_v2_run(tmp_path, {"version": "v2"})
    v1_report = piv1.verify_protocol_identity(run_dir)
    assert v1_report.verdict != piv1.VERIFIED
    assert v1_report.verdict == piv1.NOT_ASSESSABLE


def test_drift_detected_when_a_stage_file_is_corrupted(tmp_path):
    run_dir = _write_real_v2_run(tmp_path, {"version": "v2"})
    (run_dir / "sim" / "thermalize.mdp").write_text("garbage")
    report = piv2.verify_protocol_identity_v2(run_dir)
    assert report.verdict == piv2.PROTOCOL_V2_DRIFT_DETECTED


def test_not_assessable_when_no_provenance_file_exists(tmp_path):
    (tmp_path / "sim").mkdir()
    report = piv2.verify_protocol_identity_v2(tmp_path)
    assert report.verdict == piv2.NOT_ASSESSABLE


def test_restraint_force_constant_is_invisible_to_mdp_text_comparison(tmp_path):
    """
    Real, honest scope boundary (found by testing, not assumed): DD-157
    §5 puts the restraint force constant in `posre.itp`'s CONTENT, never
    in `define` (GROMACS's `define` cannot carry a number) -- so
    `opening_force_constant_kj_mol_nm2` never appears in generated
    `.mdp` TEXT at all, and this module (which, like v1's, compares
    only regenerated `.mdp` text) cannot see it change. A declared
    override here therefore still verifies -- this mirrors the same
    "declaration without a text EFFECT does not demote" rule v1's own
    `VAL-006/run_output_cutoff12` regression guard already established,
    just for a v2-only key. The actual force constant used is recorded
    elsewhere: `MDStageDetailV2.restraint_k_per_stage`
    (`simulation_engine.build_md_stage_detail_v2`), a different
    provenance layer than this module's mdp-text regeneration.
    """

    protocol = {"version": "v2", "v2": {"opening_force_constant_kj_mol_nm2": 5000.0}}
    run_dir = _write_real_v2_run(tmp_path, protocol)
    report = piv2.verify_protocol_identity_v2(run_dir)
    assert report.verdict == piv2.PROTOCOL_V2_VERIFIED


def test_declared_stage_length_override_is_free_not_shaping(tmp_path):
    """Stage lengths DO appear in generated `.mdp` text (via `nsteps`),
    but are classified free -- matching v1's own `nvt_length_ps`/
    `npt_length_ps` precedent that stage duration is a user-set input,
    not a protocol-identity-defining choice."""

    protocol = {"version": "v2", "v2": {"solvent_relax_length_ps": 500.0}}
    run_dir = _write_real_v2_run(tmp_path, protocol)
    report = piv2.verify_protocol_identity_v2(run_dir)
    assert report.verdict == piv2.PROTOCOL_V2_VERIFIED


def test_free_v2_key_with_default_value_still_verifies(tmp_path):
    """A declared free key whose value matches the shipped default has
    no effect -- must not demote the run (mirrors v1's own regression
    guard against signal-vs-effect conflation)."""

    protocol = {"version": "v2", "v2": {"rmsd_tolerance_nm": [0.2, 0.3]}}
    run_dir = _write_real_v2_run(tmp_path, protocol)
    report = piv2.verify_protocol_identity_v2(run_dir)
    assert report.verdict == piv2.PROTOCOL_V2_VERIFIED


def test_shared_shaping_key_with_real_text_effect_demotes_to_overridden(tmp_path):
    """Proves the classifier mechanism genuinely fires, not just
    defaults to VERIFIED: `advanced.tau_t_ps` is v1's own shaping key,
    reused unchanged by v2's `_stage_settings_v2`, and it DOES appear
    in generated `.mdp` text (`tau-t`) -- a real, visible effect."""

    protocol = {"version": "v2", "advanced": {"tau_t_ps": 0.5}}
    run_dir = _write_real_v2_run(tmp_path, protocol)
    report = piv2.verify_protocol_identity_v2(run_dir)
    assert report.verdict == piv2.PROTOCOL_V2_WITH_DECLARED_OVERRIDES
    assert "advanced.tau_t_ps" in report.effective_overrides


def test_strip_protocol_shaping_v2_keeps_only_free_keys():
    protocol = {
        "temperature_k": 310.0, "version": "v2",
        "v2": {"opening_force_constant_kj_mol_nm2": 5000.0, "rmsd_tolerance_nm": [0.1, 0.2]},
    }
    baseline = piv2.strip_protocol_shaping_v2(protocol)
    assert baseline == {"temperature_k": 310.0, "v2": {"rmsd_tolerance_nm": [0.1, 0.2]}}
