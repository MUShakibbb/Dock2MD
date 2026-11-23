"""
DD-144's primary acceptance criterion, as an executable check.

DD-143 claimed that the execution layer could absorb a second command
without changing its interfaces. Phase 5 tested that claim against a
second SCHEDULER and it held. DD-144 tests it against a second
COMMAND -- `dock2md md run`, whose workload (hours of GPU simulation,
gigabyte trajectories, its own checkpoint semantics) is nothing like
docking's.

The claim is asserted structurally rather than by reading a diff,
because a diff is evidence about one commit and this is a property
that has to keep holding. If a later change needs one of these
signatures to move, this test fails and that failure is the evidence
for a new DD -- not something to edit away.

Deliberately NOT frozen here: `TransferSpec.download_trajectories`,
which DD-144 widened from `bool` to `Optional[bool]`. That is a
profile value type, not one of the three interfaces, and the change is
recorded in the DD rather than hidden by omitting it from a test.
"""

from __future__ import annotations

import ast
import inspect

from dock2md.dispatch import backend as backend_module
from dock2md.dispatch import scheduler as scheduler_module
from dock2md.dispatch.engine import DispatchEngine

#
# The frozen signatures. Written out literally rather than derived, so
# that changing the source and changing this file are two separate,
# visible acts.
#
EXECUTION_BACKEND = {
    "preflight": "(self) -> None",
    "prepare": "(self, plan: StagingPlan) -> Workspace",
    "upload": "(self, plan: StagingPlan, workspace: Workspace) -> None",
    "submit": "(self, command: RunCommand, workspace: Workspace) -> JobHandle",
    "poll": "(self, handle: JobHandle) -> JobStatus",
    "tail_log": "(self, handle: JobHandle, offset: int) -> tuple[str, int]",
    "download": "(self, plan: StagingPlan, workspace: Workspace) -> None",
    "cancel": "(self, handle: JobHandle) -> None",
    "cleanup": "(self, workspace: Workspace) -> None",
}

SCHEDULER = {
    "render_script": "(self, command: RunCommand, resources: Resources, environment: Environment) -> str",
    "submit_argv": "(self, script_path: str) -> list[str]",
    "parse_job_id": "(self, stdout: str) -> str",
    "poll_argv": "(self, job_id: str) -> list[str]",
    "parse_state": "(self, stdout: str, stderr: str, returncode: int) -> JobStatus",
    "cancel_argv": "(self, job_id: str) -> list[str]",
}


def _signature(obj, name: str) -> str:
    #
    # `from __future__ import annotations` makes every annotation a
    # string, so `inspect` renders them quoted. The quotes are an
    # artifact of how the module is written, not part of the contract
    # being frozen, so they are stripped -- which also keeps the
    # expected signatures above readable.
    #
    return str(inspect.signature(getattr(obj, name))).replace("'", "")


def _strip_class_docstring(source: str) -> str:
    #
    # Remove the leading class-docstring statement from
    # `inspect.getsource` output. The previous approach --
    # `source.replace(cls.__doc__ or "", "")` -- silently stopped
    # working on Python 3.13+: the compiler now DEDENTS docstrings, so
    # `__doc__` no longer appears verbatim inside the indented source
    # `getsource` returns and the replace no-ops (verified against 3.12
    # vs 3.13). A strip that looks like it works but does not is worse
    # than no strip at all, so the docstring statement is located
    # structurally instead and its absence is an error.
    #
    tree = ast.parse(source)
    class_def = tree.body[0]
    assert isinstance(class_def, ast.ClassDef), "expected a class definition"
    first = class_def.body[0]
    is_docstring = (
        isinstance(first, ast.Expr)
        and isinstance(first.value, ast.Constant)
        and isinstance(first.value.value, str)
    )
    assert is_docstring, "class has no leading docstring statement to strip"
    lines = source.splitlines(keepends=True)
    del lines[first.lineno - 1: first.end_lineno]
    return "".join(lines)


def test_execution_backend_protocol_is_unchanged():
    protocol = backend_module.ExecutionBackend
    assert set(EXECUTION_BACKEND) == {
        n for n in dir(protocol)
        if not n.startswith("_") and callable(getattr(protocol, n, None))
    }
    for name, expected in EXECUTION_BACKEND.items():
        assert _signature(protocol, name) == expected, (
            f"ExecutionBackend.{name} changed. DD-143 and DD-144 both rest on "
            "this protocol absorbing new backends and new commands without "
            "moving. If it genuinely must move, that is a new DD."
        )


def test_scheduler_protocol_is_unchanged():
    protocol = scheduler_module.Scheduler
    assert set(SCHEDULER) == {
        n for n in dir(protocol)
        if not n.startswith("_") and callable(getattr(protocol, n, None))
    }
    for name, expected in SCHEDULER.items():
        assert _signature(protocol, name) == expected, (
            f"Scheduler.{name} changed. Phase 5 proved a second scheduler "
            "needs no change here; a change now is evidence, and belongs in "
            "a DD before it belongs in the code."
        )


def test_dispatch_engine_public_surface_is_unchanged():
    """
    `DispatchEngine` is the piece both DD-143 phase 5 and DD-144 were
    meant to leave alone. Its constructor and its one public method are
    the surface every command and backend reaches it through.
    """
    assert _signature(DispatchEngine, "__init__") == (
        "(self, backend: ExecutionBackend, profile: ExecutionProfile, *, "
        "detach: bool = False, emit: Optional[Callable[[str], None]] = None)"
    )
    assert _signature(DispatchEngine, "run") == (
        "(self, plan: StagingPlan, command: RunCommand) -> DispatchResult"
    )
    public = {n for n in dir(DispatchEngine) if not n.startswith("_")}
    assert public == {"run"}, (
        f"DispatchEngine grew a public method: {sorted(public - {'run'})}. "
        "The lifecycle is meant to be one entry point; a second one is a "
        "second way to execute, which is what DD-143 exists to prevent."
    )


def test_the_engine_still_holds_no_backend_specific_knowledge():
    """
    The rule that makes the abstraction real: if a line in
    `DispatchEngine` ever needs to know WHICH backend it has, the fix
    belongs in the backend, not in a branch here.
    """
    #
    # The class docstring itself states this rule, quoting the very
    # pattern it forbids, so it is stripped before the search -- an
    # architectural rule written down must not trip the test that
    # enforces it.
    #
    source = _strip_class_docstring(inspect.getsource(DispatchEngine))
    for smell in ("backend ==", "backend.name ==", "isinstance(self.backend",
                  "== 'ssh'", '== "ssh"', "== 'local'", '== "local"',
                  "== 'slurm'", '== "slurm"'):
        assert smell not in source, (
            f"DispatchEngine branches on the backend ({smell!r}). "
            "That is the abstraction failing, not a special case."
        )


def test_the_dispatch_packages_public_api_did_not_grow():
    """
    DD-144 added a second command on top of this layer. If absorbing it
    had required exporting something new, the layer would have been
    incomplete rather than reusable -- so the export list is frozen
    too, not just the protocols.

    (`md run` learning nothing about the layer's internals is the other
    half; `test_dispatch_separation.py` enforces that the layer learns
    nothing about the science, including any MD-specific import.)
    """
    import dock2md.dispatch as dispatch_package

    assert set(dispatch_package.__all__) == {
        "Connection", "Environment", "ExecutionBackend", "ExecutionProfile",
        "JobHandle", "JobState", "JobStatus", "Monitor", "Resources",
        "RunCommand", "Selection", "StagingPlan", "TransferSpec", "Workspace",
        "available_backends", "build_staging_plan", "load_execution_profile",
        "register_backend", "resolve_backend",
    }
