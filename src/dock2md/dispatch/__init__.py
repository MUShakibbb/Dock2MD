"""
dock2md.dispatch

DD-143: the execution-dispatch layer -- WHERE and HOW a Dock2MD
invocation runs, kept strictly separate from WHAT it computes.

Why this is a subpackage, and why it is not called `execution`
-------------------------------------------------------------
The flat `dock2md` namespace already owns two `execution_*` modules
that mean something entirely different: `execution_policy.py` is the
SCIENTIFIC gatekeeper (DD-066) deciding whether a simulation stage is
executable at all, and `execution_preferences.py` (DD-085) carries
engine-agnostic device/thread intent. Naming this layer `execution_*`
would put infrastructure concerns in the same namespace as those two
and blur the exact boundary this checkpoint exists to draw. `dispatch`
names the actual verb: a run is dispatched somewhere.

It is a subpackage rather than eight flat modules for the same reason.
The boundary is meant to be mechanically checkable, not merely
promised in a docstring -- `dock2md.dispatch` imports nothing from
`workflow_config`/`md_workflow_config` except at the one declared
seam (`staging.py`'s read-only portability preflight), and a test
enforces that.

The two axes
------------
Dock2MD deliberately does NOT model Slurm as a sibling of SSH.

* A **backend** is a TRANSPORT: how Dock2MD reaches the machine that
  will run the command (`local`, `ssh`; later `docker`, cloud).
* A **scheduler** is JOB CONTROL: how the command is queued once that
  machine is reachable (`none`, `slurm`; later `pbs`, `lsf`).

They compose. `backend: ssh` + `scheduler: slurm` is an HPC cluster;
`backend: local` + `scheduler: slurm` is a login node you are already
sitting on -- a real case a `SlurmBackend` sibling could not express.
Modelling Slurm as a backend would force SSH connection handling to be
reimplemented once per scheduler; modelling it as a scheduler makes
PBS a class with six string-producing methods and no transport code at
all. `backend: slurm` remains a valid PROFILE spelling and is
normalized to this pair by the loader, so the user-facing vocabulary
is unaffected by the internal factoring.

The universal-path invariant
----------------------------
Every `dock2md run` goes through `DispatchEngine`, including a bare
invocation with no `--execution` profile (which resolves to the
default attached `LocalBackend`). One path means logging, provenance,
cancellation and monitoring are written once and work for every
backend that will ever exist.

That is only safe because of one hard invariant, stated here because
it is what backward compatibility rests on:

    An ATTACHED local dispatch calls the run entry point DIRECTLY, in
    this process. It never re-invokes `dock2md` as a subprocess.

A subprocess boundary would change tracebacks, signal handling, exit
codes, and the progress writer -- all user-visible. Because the call
is literally the same one `cli.py` made before this layer existed,
behaviour is preserved by construction rather than by testing for it
afterwards (though `tests/unit/test_dispatch_backcompat.py` tests for
it anyway). The corollary is that a `RunEngine` exception propagates
UNCHANGED through an attached local dispatch and is never wrapped in
`JobFailedError`; only a run that genuinely crossed a process
boundary can report failure as an exit code plus a log tail.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

from .backend import (
    ExecutionBackend,
    JobHandle,
    JobState,
    JobStatus,
    RunCommand,
    Workspace,
)
from .profile import (
    Connection,
    Environment,
    ExecutionProfile,
    Monitor,
    Resources,
    TransferSpec,
    load_execution_profile,
)
from .registry import available_backends, register_backend, resolve_backend
from .staging import Selection, StagingPlan, build_staging_plan

__all__ = [
    "Connection",
    "Environment",
    "ExecutionBackend",
    "ExecutionProfile",
    "JobHandle",
    "JobState",
    "JobStatus",
    "Monitor",
    "Resources",
    "RunCommand",
    "Selection",
    "StagingPlan",
    "TransferSpec",
    "Workspace",
    "available_backends",
    "build_staging_plan",
    "load_execution_profile",
    "register_backend",
    "resolve_backend",
]
