"""
protocol_identity_v2.py

Protocol v2 identity verification (DD-151/DD-157, authorized
2026-08-09 for the controlled v1-vs-v2 experiment only) -- the v2
analog of `protocol_identity.py`, deliberately a SEPARATE module
rather than a branch added inside that file.

Why separate, not a branch in `protocol_identity.py`
------------------------------------------------------
That module's entire mechanism (`STAGES`, `_generate_all`,
`_FREE_RUN_INPUT_KEYS`) is architecturally v1-shaped: four stages, one
`ExecutionPolicy.build_gromacs_plan` call. Adding v2 branching inside
it would mean an `if` at nearly every function in the file -- the same
"generalize a frozen shared object" pattern the user explicitly
rejected for `ExecutionPlan` in `execution_policy.py`, just relocated
to this file. A parallel file keeps the *proof structure* legible on
its own terms and leaves `protocol_identity.py` at zero lines changed.

`protocol_identity.py` already stays safe against a v2 run, for free
------------------------------------------------------------------------
Confirmed by direct trace, not merely assumed: `verify_protocol_identity`
(unmodified) calls `ExecutionPolicy().build_gromacs_plan` (the v1-only
method), which reads only specific known `protocol` keys and never
inspects `protocol["version"]`/`protocol["v2"]`. So handing it a v2
run's `effective_config` regenerates v1's own four `.mdp` files
(`em`/`nvt`/`npt`/`production`), which never match what's actually on
disk for a v2 run (`minimize.mdp`/`solvent_relax.mdp`/...). Every
stage in `STAGES` reports `assessed=False` ("not present"), and
`verify_protocol_identity` treats all-absent as `NOT_ASSESSABLE`
(never `VERIFIED`) -- so a v2 run passed to the unmodified v1 module
never produces a false-positive v1 verdict. This module's own job is
the POSITIVE half: actually verifying a v2 run as v2.

Two questions, same as v1
--------------------------
1. Is the run reproducible (regenerates exactly from its own recorded
   configuration)?
2. Is it admissible as archived Protocol v2 evidence?

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import difflib
import json
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Optional

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT / "src") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "src"))

from dock2md.execution_policy import ExecutionPolicy, _STAGES_V2_CANONICAL  # noqa: E402
from dock2md.mdp_generator import generate_mdp_v2, resolve_stage_settings_v2  # noqa: E402

import protocol_identity as _v1  # noqa: E402 -- reused constants/helpers only, never edited

# Single source of truth, imported not re-declared.
STAGES_V2: tuple[str, ...] = _STAGES_V2_CANONICAL
PROVENANCE_FILENAME = _v1.PROVENANCE_FILENAME
SIM_SUBDIR = _v1.SIM_SUBDIR

PROTOCOL_V2_VERIFIED = "PROTOCOL_V2_VERIFIED"
PROTOCOL_V2_WITH_DECLARED_OVERRIDES = "PROTOCOL_V2_WITH_DECLARED_OVERRIDES"
PROTOCOL_V2_DRIFT_DETECTED = "PROTOCOL_V2_DRIFT_DETECTED"
NOT_ASSESSABLE = _v1.NOT_ASSESSABLE

# v2's own free/shaping split, nested under `protocol["v2"]`. Same
# fail-safe direction as v1's `_FREE_RUN_INPUT_KEYS`: anything not
# listed here (including a future new v2 key) is treated as
# protocol-shaping by default -- no edit needed here when DD-157's
# design grows.
#
# `rmsd_tolerance_nm` and the four per-stage lengths are free: none of
# them are ever read by `resolve_stage_settings_v2`/`generate_mdp_v2`
# except the lengths (which only change `nsteps`, matching v1's own
# `nvt_length_ps`/`npt_length_ps` precedent of being free/user-set).
# `opening_force_constant_kj_mol_nm2`, `restraint_release_ks`, and
# `stage_sequence` are shaping -- they change the restraint physics or
# (for `stage_sequence`) the stage chain shape itself.
_FREE_RUN_INPUT_KEYS_V2_TOP: frozenset[str] = frozenset({
    "temperature_k", "seed", "production_length_ns",
    "trajectory_interval_ps", "energy_output_interval_ps",
})
_FREE_V2_SUBBLOCK_KEYS: frozenset[str] = frozenset({
    "rmsd_tolerance_nm",
    "solvent_relax_length_ps", "thermalize_length_ps",
    "density_relax_length_ps", "restraint_release_window_ps",
})


@dataclass(frozen=True)
class _ProtocolOnlySystemV2:
    """
    v2 analog of `protocol_identity._ProtocolOnlySystem` -- `has_ligand`
    is the one extra field v2's `ExecutionPolicy.build_plan_v2` reads
    beyond `force_field_family` (its own apo-scope refusal). Always
    `True` here: a directory being verified as a v2 run is, by
    definition, one that ran the complex-only v2 chain.
    """

    force_field_family: str
    has_ligand: bool = True


@dataclass(frozen=True)
class StageComparisonV2:
    stage: str
    assessed: bool
    matches: bool
    reason: Optional[str] = None
    diff: tuple[str, ...] = ()


@dataclass(frozen=True)
class ProtocolIdentityReportV2:
    run_dir: Path
    verdict: str
    reason: Optional[str] = None
    force_field_family: Optional[str] = None
    protocol: dict[str, Any] = field(default_factory=dict)
    stages: tuple[StageComparisonV2, ...] = ()
    effective_overrides: tuple[str, ...] = ()
    override_diff: tuple[str, ...] = ()

    @property
    def reproducible(self) -> bool:
        return self.verdict in (PROTOCOL_V2_VERIFIED, PROTOCOL_V2_WITH_DECLARED_OVERRIDES)

    @property
    def is_protocol_v2(self) -> bool:
        return self.verdict == PROTOCOL_V2_VERIFIED

    def render(self) -> str:
        lines = [f"{self.verdict}  {self.run_dir}"]
        if self.reason:
            lines.append(f"  {self.reason}")
        if self.force_field_family:
            lines.append(f"  force field: {self.force_field_family}")
        if self.effective_overrides:
            lines.append(
                f"  reproducible, but NOT Protocol v2 -- declared overrides in effect: "
                f"{', '.join(self.effective_overrides)}"
            )
            lines.extend(f"    {d}" for d in self.override_diff)
        for stage in self.stages:
            if not stage.assessed:
                lines.append(f"  {stage.stage:<22} not assessed -- {stage.reason}")
            elif stage.matches:
                lines.append(f"  {stage.stage:<22} identical to regenerated output")
            else:
                lines.append(f"  {stage.stage:<22} DIFFERS from regenerated output")
                lines.extend(f"    {d}" for d in stage.diff)
        return "\n".join(lines)


def strip_protocol_shaping_v2(protocol: dict[str, Any]) -> dict[str, Any]:
    """v2 analog of `protocol_identity.strip_protocol_shaping`."""

    baseline = {
        k: v for k, v in protocol.items()
        if k not in ("advanced", "v2") and k in _FREE_RUN_INPUT_KEYS_V2_TOP
    }
    advanced = protocol.get("advanced") or {}
    free_advanced = {k: v for k, v in advanced.items() if k in _v1._FREE_RUN_INPUT_KEYS}
    if free_advanced:
        baseline["advanced"] = free_advanced
    v2_section = protocol.get("v2") or {}
    free_v2 = {k: v for k, v in v2_section.items() if k in _FREE_V2_SUBBLOCK_KEYS}
    if free_v2:
        baseline["v2"] = free_v2
    return baseline


def _declared_shaping_keys_v2(protocol: dict[str, Any]) -> tuple[str, ...]:
    declared = [
        k for k in protocol
        if k not in ("advanced", "v2") and k not in _FREE_RUN_INPUT_KEYS_V2_TOP
    ]
    declared += [
        f"advanced.{k}" for k in (protocol.get("advanced") or {})
        if k not in _v1._FREE_RUN_INPUT_KEYS
    ]
    declared += [
        f"v2.{k}" for k in (protocol.get("v2") or {})
        if k not in _FREE_V2_SUBBLOCK_KEYS
    ]
    return tuple(sorted(declared))


def _generate_all_v2(force_field_family: str, protocol: dict[str, Any]) -> dict[str, str]:
    """v2 analog of `protocol_identity._generate_all` -- the same three
    calls `SimulationEngine.run_all_stages_v2` makes
    (`build_gromacs_plan_v2` -> `resolve_stage_settings_v2` ->
    `generate_mdp_v2`), in the same order, no substitutions."""

    system = _ProtocolOnlySystemV2(force_field_family=force_field_family)
    plan = ExecutionPolicy().build_gromacs_plan_v2(system, protocol)
    return {stage: generate_mdp_v2(stage, resolve_stage_settings_v2(plan, stage)) for stage in STAGES_V2}


def _unified(expected: str, actual: str, from_label: str, to_label: str) -> tuple[str, ...]:
    return tuple(
        line.rstrip("\n")
        for line in difflib.unified_diff(
            expected.splitlines(keepends=True), actual.splitlines(keepends=True),
            fromfile=from_label, tofile=to_label, n=0,
        )
    )


def _compare_stage_v2(stage: str, sim_dir: Path, expected: str) -> StageComparisonV2:
    actual_path = sim_dir / f"{stage}.mdp"
    if not actual_path.is_file():
        return StageComparisonV2(stage, assessed=False, matches=False, reason=f"{actual_path.name} is not present")
    try:
        actual = actual_path.read_text(encoding="utf-8")
    except OSError as exc:
        return StageComparisonV2(stage, assessed=False, matches=False, reason=f"unreadable: {exc}")

    if actual == expected:
        return StageComparisonV2(stage, assessed=True, matches=True)
    return StageComparisonV2(
        stage, assessed=True, matches=False,
        diff=_unified(expected, actual, f"regenerated/{stage}.mdp", str(actual_path)),
    )


def verify_protocol_identity_v2(run_dir: Path) -> ProtocolIdentityReportV2:
    """v2 analog of `protocol_identity.verify_protocol_identity`."""

    run_dir = Path(run_dir)
    effective_config, reason = _v1._read_effective_config(run_dir)
    if effective_config is None:
        return ProtocolIdentityReportV2(run_dir=run_dir, verdict=NOT_ASSESSABLE, reason=reason)

    force_field_family = effective_config["force_field_family"]
    protocol = dict(effective_config["protocol"])

    def _unassessable(exc: Exception, what: str) -> ProtocolIdentityReportV2:
        return ProtocolIdentityReportV2(
            run_dir=run_dir, verdict=NOT_ASSESSABLE,
            reason=f"{what} could not be replayed through the current v2 generator: {type(exc).__name__}: {exc}",
            force_field_family=force_field_family, protocol=protocol,
        )

    try:
        as_run = _generate_all_v2(force_field_family, protocol)
    except Exception as exc:  # noqa: BLE001
        return _unassessable(exc, "the recorded configuration")

    try:
        v2_baseline = _generate_all_v2(force_field_family, strip_protocol_shaping_v2(protocol))
    except Exception as exc:  # noqa: BLE001
        return _unassessable(exc, "the frozen-protocol baseline for this run's free inputs")

    sim_dir = run_dir / SIM_SUBDIR
    stages = tuple(_compare_stage_v2(stage, sim_dir, as_run[stage]) for stage in STAGES_V2)
    assessed = [s for s in stages if s.assessed]

    if not assessed:
        return ProtocolIdentityReportV2(
            run_dir=run_dir, verdict=NOT_ASSESSABLE,
            reason=f"no stage `.mdp` files found under {sim_dir}",
            force_field_family=force_field_family, protocol=protocol, stages=stages,
        )

    if not all(s.matches for s in assessed):
        return ProtocolIdentityReportV2(
            run_dir=run_dir, verdict=PROTOCOL_V2_DRIFT_DETECTED,
            force_field_family=force_field_family, protocol=protocol, stages=stages,
        )

    missing = [s.stage for s in stages if not s.assessed]
    missing_note = f"stages not present and therefore not assessed: {', '.join(missing)}" if missing else None

    differing = [stage for stage in STAGES_V2 if as_run[stage] != v2_baseline[stage]]
    if not differing:
        return ProtocolIdentityReportV2(
            run_dir=run_dir, verdict=PROTOCOL_V2_VERIFIED, reason=missing_note,
            force_field_family=force_field_family, protocol=protocol, stages=stages,
        )

    first = differing[0]
    return ProtocolIdentityReportV2(
        run_dir=run_dir, verdict=PROTOCOL_V2_WITH_DECLARED_OVERRIDES, reason=missing_note,
        force_field_family=force_field_family, protocol=protocol, stages=stages,
        effective_overrides=_declared_shaping_keys_v2(protocol),
        override_diff=_unified(
            v2_baseline[first], as_run[first],
            f"protocol_v2/{first}.mdp", f"as_run/{first}.mdp",
        ),
    )


def verify_protocol_identity_any(run_dir: Path):
    """
    Router: reads `effective_config["protocol"].get("version", "v1")`
    and dispatches to the matching verifier. The one place both
    modules are imported together -- kept out of `protocol_identity.py`
    entirely, per this module's own header.
    """

    run_dir = Path(run_dir)
    effective_config, reason = _v1._read_effective_config(run_dir)
    if effective_config is None:
        return _v1.ProtocolIdentityReport(run_dir=run_dir, verdict=NOT_ASSESSABLE, reason=reason)

    version = effective_config.get("protocol", {}).get("version", "v1")
    if version == "v2":
        return verify_protocol_identity_v2(run_dir)
    return _v1.verify_protocol_identity(run_dir)


def main(argv: Optional[list[str]] = None) -> int:
    args = list(sys.argv[1:] if argv is None else argv)
    if not args:
        print(f"usage: {Path(__file__).name} <md-run-output-dir> [...]", file=sys.stderr)
        return 2

    reports = [verify_protocol_identity_v2(Path(a)) for a in args]
    for report in reports:
        print(report.render())
        print()

    return 0 if all(r.is_protocol_v2 for r in reports) else 1


if __name__ == "__main__":
    raise SystemExit(main())
