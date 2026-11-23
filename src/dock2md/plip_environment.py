"""
plip_environment.py

DD-221 follow-up: capture the environment that actually performs PLIP
interaction perception, and refuse PLIP-dependent analysis when the
declared PLIP pin is violated.

Why this exists
---------------
DD-221 recorded three findings from the DD-151 campaign. Two were
instances -- five runs used PLIP 3.0.1 against an exact `plip==3.0.0`
pin, and the installed Open Babel differed from the declared version.
The third was the cause: Dock2MD records a dependency version only when
Dock2MD itself invokes the tool, so the library PLIP's perception
actually depends on was never captured. For any run, the provenance
record was insufficient to reconstruct the environment its interaction
results were produced in.

This module closes that gap for future runs. It does NOT retrofit
anything onto historical manifests, which are frozen under CLAUDE.md
section 5's provenance freeze.

Two different responses, deliberately
-------------------------------------
* **PLIP is exact-pinned**, so a violation is a contract breach and this
  module **refuses** -- see `PLIPContractViolation`.
* **Open Babel is deliberately undeclared in pip metadata** (see
  `pyproject.toml`'s DD-245 comment on why declaring it -- or plip --
  makes pip shadow the conda-forge install),
  so there is no contract to violate. It is **recorded, never gated**.

Recording is not verifying
--------------------------
`contract_satisfied` is a three-valued STRING -- `"true"`, `"false"`,
`"unknown"` -- and not a JSON boolean, on purpose. A boolean field forces
a reader into `if satisfied:` or `if not satisfied:`, and both silently
absorb the "we could not check" case into one of the two answers. That
absorption is exactly the failure DD-221 documents one level up: a
populated field reading as "this was checked". Three values cannot be
truthiness-tested by accident.

Describing the right process
----------------------------
The probe must describe *the process and library that actually performed
the perception*, not whatever this interpreter happens to import later.
So it is called from inside `plip_runner.PLIPRunner.analyze()`, in the
same interpreter, immediately around the analysis, and it reads the
modules already loaded in `sys.modules` rather than importing by name.

It also records `probe_scope`, `probe_pid` and `probe_executable`. Today
PLIP runs in-process and `probe_scope` is `"in_process"`. If PLIP is ever
moved to a subprocess, this probe stops describing the analysing process
-- and the recorded pid/executable is what makes that detectable rather
than silent. Whoever makes that change owns moving the probe with it;
`probe_scope` is the field that must change when they do.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import logging
import os
import sys
from dataclasses import dataclass, asdict
from typing import Any, Optional

from .exceptions import PLIPError

logger = logging.getLogger(__name__)


# The PLIP version this codebase is pinned to. Mirrored from the conda
# `environment*.yml` files, which pin `plip=3.0.0` in every profile that
# needs it (DD-159; conda-only since DD-245, never in pip metadata).
# Mirrored rather than parsed because those files are not present in an
# installed wheel -- and kept honest by
# `tests/unit/test_plip_environment.py`, which reads the real env files
# and fails if the two ever disagree. That test is the
# DD-202 lesson applied here: a hand-maintained constant is only as good
# as the check that compares it against ground truth.
PLIP_PINNED_VERSION = "3.0.0"

# DD-280 (DN-014 option c): the Open Babel every environment*.yml declares
# (`openbabel=3.1.1`), mirrored here for the same reason as the plip pin and
# checked against those files by the same kind of test. It is DECLARED, not
# enforced: conda-forge has no 3.1.1 build for Python 3.13 (Colab), so a
# 3.2.1 backend is recorded and reported, never refused (DN-014).
OPENBABEL_DECLARED_VERSION = "3.1.1"

# What the declared package reports ITSELF as. conda-forge's
# openbabel-3.1.1 (build py312hbfe4552_9, checked 2026-09-29) answers
# `OBReleaseVersion()` and `obabel -V` with "3.1.0" -- the release string
# was never bumped. The probe records the self-report, so this, not the
# package pin, is what a correct install is compared against. Limitation:
# a genuine 3.1.0 build reports the same string and cannot be told apart.
OPENBABEL_DECLARED_SELF_REPORT = "3.1.0"

CONTRACT_TRUE = "true"
CONTRACT_FALSE = "false"
CONTRACT_UNKNOWN = "unknown"


class PLIPContractViolation(PLIPError):
    """
    The installed PLIP violates the declared pin, so PLIP-dependent
    interaction analysis is refused.

    Subclasses `PLIPError` deliberately. Both call sites in
    `interactions_engine` already catch broadly around
    `PLIPRunner.analyze()`, record a per-item `stage="plip_analysis"`
    failure, and continue -- so this refusal degrades exactly as intended:
    **the PLIP capability is refused, the rest of the workflow is not.**
    MD, trajectory analysis and every non-PLIP analyzer are on different
    code paths and are unaffected.

    That scoping is the point. An environment/provisioning fault
    discovered at analysis time must not invalidate or force the repeat
    of an expensive simulation that already completed correctly.
    """


@dataclass(frozen=True)
class PLIPEnvironment:
    """What actually performed the perception, as observed at analysis time."""

    plip_version: Optional[str]
    plip_module_path: Optional[str]

    # Open Babel as PLIP's BACKEND LIBRARY -- distinct from Dock2MD's own
    # `obabel` executable invocations (recorded separately as the
    # "openbabel" dependency) and from the installed distribution's
    # metadata version. `OBReleaseVersion()` is the library's own
    # self-report and is used because it works regardless of packaging:
    # conda-forge's Open Babel registers no pip-visible metadata at all,
    # so `importlib.metadata` returns nothing for exactly the install the
    # project's own docs say is the correct one.
    openbabel_version: Optional[str]
    openbabel_module_path: Optional[str]

    contract_satisfied: str
    declared_plip_pin: Optional[str]

    probe_scope: str
    probe_pid: int
    probe_executable: str

    notes: tuple[str, ...] = ()

    def to_dict(self) -> dict[str, Any]:
        d = asdict(self)
        d["notes"] = list(self.notes)
        return d

    @property
    def violates_contract(self) -> bool:
        """True ONLY for a positively-established violation.

        `unknown` is not a violation -- refusing on it would turn an
        unreadable version into a blocked capability.
        """

        return self.contract_satisfied == CONTRACT_FALSE


def _loaded_module_path(module_name: str) -> Optional[str]:
    """Resolved file of an ALREADY-LOADED module, or None.

    Reads `sys.modules` rather than importing, so it reports what the
    analysing process actually loaded instead of what a fresh import
    would resolve to now.
    """

    mod = sys.modules.get(module_name)
    path = getattr(mod, "__file__", None) if mod is not None else None
    return os.path.realpath(path) if path else None


def _plip_version() -> tuple[Optional[str], list[str]]:
    notes: list[str] = []
    try:
        from importlib.metadata import version
        return version("plip"), notes
    except Exception as exc:  # pragma: no cover - environment-dependent
        notes.append(f"plip version unreadable: {type(exc).__name__}")
        return None, notes


def _openbabel_backend() -> tuple[Optional[str], Optional[str], list[str]]:
    """PLIP's Open Babel backend, as the library reports itself."""

    notes: list[str] = []
    try:
        from openbabel import openbabel as ob
    except Exception as exc:
        notes.append(f"openbabel backend not importable: {type(exc).__name__}")
        return None, None, notes

    path = os.path.realpath(getattr(ob, "__file__", "") or "") or None
    try:
        return str(ob.OBReleaseVersion()), path, notes
    except Exception as exc:  # pragma: no cover - environment-dependent
        notes.append(f"OBReleaseVersion() failed: {type(exc).__name__}")
        return None, path, notes


def probe_plip_environment() -> PLIPEnvironment:
    """
    Observe the PLIP/Open Babel environment of THIS process.

    Never raises. A probe that could fail an otherwise-complete analysis
    would be worse than the gap it closes, so every failure degrades to
    a recorded note and `contract_satisfied="unknown"`.
    """

    plip_version, notes = _plip_version()
    ob_version, ob_path, ob_notes = _openbabel_backend()
    notes = notes + ob_notes

    if plip_version is None:
        contract = CONTRACT_UNKNOWN
        notes.append(
            "contract_satisfied=unknown: the installed PLIP version could "
            "not be read, so the pin was NOT checked. This is not evidence "
            "that the pin holds."
        )
    elif plip_version == PLIP_PINNED_VERSION:
        contract = CONTRACT_TRUE
    else:
        contract = CONTRACT_FALSE

    return PLIPEnvironment(
        plip_version=plip_version,
        plip_module_path=_loaded_module_path("plip"),
        openbabel_version=ob_version,
        openbabel_module_path=ob_path,
        contract_satisfied=contract,
        declared_plip_pin=PLIP_PINNED_VERSION,
        # Set to "in_process" because this function is called from inside
        # the same interpreter that runs PDBComplex.analyze(). It is a
        # claim about topology, and it must be revisited by anyone who
        # changes where PLIP runs.
        probe_scope="in_process",
        probe_pid=os.getpid(),
        probe_executable=sys.executable,
        notes=tuple(notes),
    )


def enforce_plip_contract(env: PLIPEnvironment) -> None:
    """
    Refuse PLIP-dependent analysis on a positively-established pin
    violation. Records nothing and blocks nothing otherwise.

    Refuses on `"false"` only. An `"unknown"` contract state does not
    block: a version that could not be read is a gap in knowledge, and
    converting it into a blocked capability would punish the environment
    for the probe's own failure. It is recorded instead, which is what
    the three-valued field exists for.
    """

    if not env.violates_contract:
        return

    raise PLIPContractViolation(
        f"PLIP {env.plip_version} is installed, but this codebase pins "
        f"plip=={env.declared_plip_pin}. PLIP-dependent interaction "
        "analysis is refused; MD and non-PLIP analyses are unaffected.",
        fix_suggestion=(
            f"Install the pinned version (e.g. `conda install -c conda-forge "
            f"plip={env.declared_plip_pin}`) in the environment Dock2MD "
            "runs in, or change the pin deliberately and record why. "
            "DD-221 documents what an unnoticed PLIP version difference "
            "cost the DD-151 campaign."
        ),
    )
