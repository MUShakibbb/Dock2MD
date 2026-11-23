"""
profile.py

DD-143: the execution profile -- a second YAML that says WHERE and HOW
a run executes, and contains no scientific parameter of any kind.

The separation is mechanical, not aspirational. This module imports
nothing from `workflow_config`/`md_workflow_config`, defines its own
closed key vocabulary, and rejects anything outside it. There is no
key here a chemist would recognize and none in the workflow schema an
administrator would; a test asserts the two allowed-key vocabularies
do not intersect, so the boundary cannot erode by accident.

Conventions are the house ones, deliberately: `meta.schema_version`
(DD-052B-1), strict unknown-key rejection with the section named in
the message, and `_require_*` helpers that report `Expected:`/`Found:`
through `Dock2MDError`'s structured fields (DD-069) rather than as
free prose.

Two validation rules worth naming, because both refuse a document
that YAML alone would happily accept:

* `resources:` with no scheduler is an ERROR, not a silent ignore.
  CPUs, walltime and partitions are things a SCHEDULER consumes; a
  profile that declares `walltime: 24:00:00` and then runs `nohup`
  has expressed an expectation nothing will honour, and discovering
  that 24 hours later is the worst possible time.
* `cleanup: remove` together with `download.results: false` is an
  ERROR. Individually each is reasonable; together they delete a run's
  only copy of its own output.

No `notifications:` namespace is reserved. An empty placeholder would
be a configuration key for an unimplemented capability, and the
project already has the mechanism that makes reserving one
unnecessary: purely-additive keys do not gate on a schema version
bump (see `workflow_config.py`'s own note on this at the
`binding_site` addition), so `notifications:` can be added later at
`schema_version: 1` without breaking a single existing profile.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Optional

import yaml

from ..exceptions import ExecutionProfileError

CURRENT_SCHEMA_VERSION = 1
SUPPORTED_SCHEMA_VERSIONS = (1,)

BACKENDS = ("local", "ssh")
SCHEDULERS = ("none", "slurm")
#
# `scp` is deliberately absent, and its absence is a finding rather
# than an omission. `scp` has no exclusion mechanism at all: a profile
# saying `transfer.upload.exclude: [".git/", "*.xtc"]` could only be
# honoured by ignoring it, which for a project directory that has ever
# held a trajectory means silently uploading gigabytes the user
# explicitly asked to skip. `tar` over the same SSH connection is the
# portable fallback that CAN express the filter, needs only a tool
# every POSIX host already has (unlike `rsync`, which many clusters
# lack), and is what the scp-shaped request actually wants. Writing
# `method: scp` produces an error that says exactly this.
#
TRANSFER_METHODS = ("rsync", "tar")
_REJECTED_TRANSFER_METHODS = {
    "scp": (
        "'scp' cannot honour 'transfer.upload.exclude' -- it has no "
        "exclusion mechanism, so every pattern you listed would be "
        "silently ignored. Use 'method: tar', which streams over the same "
        "SSH connection, needs no rsync on the remote host, and does "
        "support exclusions."
    ),
}
CLEANUP_POLICIES = ("keep", "remove")

#
# `backend: slurm` / `backend: pbs` are accepted spellings, normalized
# to the (transport, scheduler) pair they actually mean. Users think
# "I am running on Slurm"; the code needs "SSH transport, Slurm job
# control" so that adding PBS costs one scheduler class and no
# transport code at all. Both vocabularies are real -- this table is
# where they meet, and it is the only place either has to know about
# the other.
#
_BACKEND_ALIASES = {
    "slurm": ("ssh", "slurm"),
}

_TOP_LEVEL_KEYS = {
    "meta", "backend", "scheduler", "connection", "remote_workdir",
    "environment", "transfer", "resources", "monitor", "cleanup",
}
_META_KEYS = {"schema_version"}
_CONNECTION_KEYS = {"host", "username", "port", "identity_file", "ssh_options"}
_ENVIRONMENT_KEYS = {"modules", "conda_env", "prelude"}
_TRANSFER_KEYS = {"method", "upload", "download"}
_TRANSFER_UPLOAD_KEYS = {"exclude"}
_TRANSFER_DOWNLOAD_KEYS = {"results", "trajectories", "logs", "on_failure"}
_RESOURCES_KEYS = {"cpus", "memory", "gpus", "walltime", "partition", "account", "extra_directives"}
_MONITOR_KEYS = {"poll_interval", "stream_logs", "timeout"}


# ==========================================================
# Helpers (house pattern -- see workflow_config.py / md_workflow_config.py)
# ==========================================================


def _reject_unknown(section: str, mapping: dict, allowed: set) -> None:
    unknown = sorted(set(mapping) - allowed)
    if unknown:
        raise ExecutionProfileError(
            f"Unknown key(s) in '{section}': {', '.join(unknown)}.",
            "Remove the key, or check its spelling against "
            "docs/EXECUTION.md. An execution profile carries only "
            "execution settings -- scientific parameters belong in the "
            "workflow file.",
            expected=f"only {', '.join(sorted(allowed))}",
            found=", ".join(unknown),
        )


def _require_mapping(section: str, value: Any) -> dict:
    if not isinstance(value, dict):
        raise ExecutionProfileError(
            f"'{section}' must be a YAML mapping.",
            f"Write '{section}:' followed by indented 'key: value' lines.",
            expected="a mapping", found=type(value).__name__,
        )
    return value


def _optional_mapping(document: dict, key: str) -> dict:
    if key not in document or document[key] is None:
        return {}
    return _require_mapping(key, document[key])


def _require_string(path: str, value: Any) -> str:
    if not isinstance(value, str) or not value.strip():
        raise ExecutionProfileError(
            f"'{path}' must be a non-empty string.",
            f"Give '{path}' a text value.",
            expected="a non-empty string", found=repr(value),
        )
    return value.strip()


def _require_bool(path: str, value: Any, *, default: bool) -> bool:
    if value is None:
        return default
    if not isinstance(value, bool):
        raise ExecutionProfileError(
            f"'{path}' must be true or false.",
            f"Write '{path}: true' or '{path}: false'.",
            expected="a YAML boolean", found=repr(value),
        )
    return value


def _require_positive_int(path: str, value: Any) -> int:
    if isinstance(value, bool) or not isinstance(value, int) or value < 1:
        raise ExecutionProfileError(
            f"'{path}' must be a positive integer.",
            f"Write '{path}: 8'.",
            expected="an integer >= 1", found=repr(value),
        )
    return value


def _require_choice(path: str, value: Any, choices: tuple[str, ...]) -> str:
    text = _require_string(path, value).lower()
    if text not in choices:
        raise ExecutionProfileError(
            f"'{path}' is not a supported value.",
            f"Use one of: {', '.join(choices)}.",
            expected=" | ".join(choices), found=repr(value),
        )
    return text


def _require_string_list(path: str, value: Any) -> tuple[str, ...]:
    if value is None:
        return ()
    if isinstance(value, str) or not isinstance(value, (list, tuple)):
        raise ExecutionProfileError(
            f"'{path}' must be a YAML list of strings.",
            f"Write '{path}:' followed by indented '- value' lines.",
            expected="a list of strings", found=type(value).__name__,
        )
    return tuple(_require_string(f"{path}[{i}]", item) for i, item in enumerate(value))


def _validate_walltime(value: Any) -> str:
    """
    Accept the two spellings every scheduler in scope understands --
    `HH:MM:SS` and `D-HH:MM:SS` -- and reject anything else here,
    locally, in milliseconds. The alternative is a submission the
    scheduler rejects after the upload has already completed.
    """
    text = _require_string("resources.walltime", value)
    body = text.split("-", 1)[-1]
    parts = body.split(":")
    if len(parts) != 3 or not all(p.isdigit() for p in parts):
        raise ExecutionProfileError(
            "'resources.walltime' is not a recognized duration.",
            "Use 'HH:MM:SS' (e.g. '24:00:00') or 'D-HH:MM:SS' (e.g. '2-12:00:00'). "
            "Quote it, so YAML does not read it as a sexagesimal number.",
            expected="HH:MM:SS or D-HH:MM:SS", found=repr(value),
        )
    return text


# ==========================================================
# Value types
# ==========================================================


@dataclass(frozen=True)
class Connection:
    """How to reach a remote host. Absent entirely for `backend: local`."""

    host: str
    username: Optional[str] = None
    port: Optional[int] = None
    identity_file: Optional[str] = None
    ssh_options: tuple[str, ...] = ()

    @property
    def destination(self) -> str:
        return f"{self.username}@{self.host}" if self.username else self.host


@dataclass(frozen=True)
class Environment:
    """
    How to make `dock2md` (and the scientific tools it drives) findable
    on the execution host.

    This is in v1 rather than deferred because without it the feature
    demonstrates well and fails on every real cluster: a
    non-interactive SSH session does not source an interactive shell
    profile -- most distributions' `.bashrc` short-circuits at the top
    for non-interactive shells -- so `module`, `conda activate`, and
    anything a user added to their profile are simply absent. Every
    other part of this layer can be built incrementally; this part is
    load-bearing on contact with reality.
    """

    modules: tuple[str, ...] = ()
    conda_env: Optional[str] = None
    prelude: Optional[str] = None

    def as_shell_lines(self) -> tuple[str, ...]:
        """
        Render as shell, in the only order that works: modules first
        (they mutate `PATH`), then conda (it prepends to whatever
        `PATH` then is), then the user's own prelude last -- so a
        prelude can always override both.
        """
        lines: list[str] = []
        for name in self.modules:
            lines.append(f"module load {name}")
        if self.conda_env:
            #
            # `conda activate` is a shell FUNCTION, defined by the
            # hook, not a binary on PATH -- calling it in a
            # non-interactive shell without sourcing the hook first is
            # the single most common way a remote job dies instantly.
            #
            lines.append('eval "$(conda shell.bash hook)"')
            lines.append(f"conda activate {self.conda_env}")
        if self.prelude:
            lines.extend(self.prelude.strip().splitlines())
        return tuple(lines)


@dataclass(frozen=True)
class TransferSpec:
    method: str = "rsync"
    upload_exclude: tuple[str, ...] = ()
    download_results: bool = True
    #
    # DD-144: `None` means "the profile did not say", which is a third
    # state distinct from `false`, and the distinction is load-bearing.
    # The right default depends on the COMMAND, not on the environment:
    # `dock2md run` produces no trajectories at all, while for
    # `dock2md md run` the trajectory IS the scientific result -- a
    # researcher who dispatches a 24-hour simulation and gets back
    # everything except the trajectory has been failed by a default
    # that was correct one command over.
    #
    # The profile still knows nothing about commands. It records what
    # the user asked for, including "did not ask"; the caller supplies
    # the default for its own command. Collapsing the three states into
    # a bool here would make an explicit `trajectories: false` for an
    # MD run indistinguishable from silence, and silently override it.
    #
    download_trajectories: Optional[bool] = None
    download_logs: bool = True
    #
    # Default TRUE, and this is a deliberate scientific-workflow
    # judgement rather than a neutral default: the case that matters
    # most is a long simulation killed at its walltime limit, where
    # the partial output is the entire value of the 24 hours already
    # spent. A framework that discards it on failure is worse than no
    # framework.
    #
    download_on_failure: bool = True


@dataclass(frozen=True)
class Resources:
    """Scheduler resource requests. Only meaningful -- and only ACCEPTED -- when a scheduler exists."""

    cpus: Optional[int] = None
    memory: Optional[str] = None
    gpus: Optional[int] = None
    walltime: Optional[str] = None
    partition: Optional[str] = None
    account: Optional[str] = None
    extra_directives: tuple[str, ...] = ()

    @property
    def declared(self) -> bool:
        return any(
            v not in (None, ()) for v in
            (self.cpus, self.memory, self.gpus, self.walltime,
             self.partition, self.account, self.extra_directives)
        )


@dataclass(frozen=True)
class Monitor:
    poll_interval: int = 30
    stream_logs: bool = True
    timeout: Optional[int] = None


@dataclass(frozen=True)
class ExecutionProfile:
    backend: str = "local"
    scheduler: str = "none"
    connection: Optional[Connection] = None
    remote_workdir: Optional[str] = None
    environment: Environment = field(default_factory=Environment)
    transfer: TransferSpec = field(default_factory=TransferSpec)
    resources: Resources = field(default_factory=Resources)
    monitor: Monitor = field(default_factory=Monitor)
    cleanup: str = "keep"
    source: Optional[Path] = None

    @classmethod
    def default_local(cls) -> "ExecutionProfile":
        """
        The profile a bare `dock2md run` uses.

        This is what makes the dispatch layer universal without making
        it intrusive: with no `--execution` flag there is still a
        profile, still a backend, still a lifecycle -- and the backend
        it names runs the command in this process, so the user-visible
        behaviour is the pre-DD-143 behaviour exactly.
        """
        return cls()

    @property
    def is_local(self) -> bool:
        return self.backend == "local"

    @property
    def crosses_process_boundary(self) -> bool:
        """
        True when the run cannot be a direct in-process call -- the
        single predicate that decides whether a `RunEngine` exception
        survives as itself or can only be reported as an exit code.
        """
        return self.backend != "local" or self.scheduler != "none"


# ==========================================================
# Loader
# ==========================================================


def _validate_schema_version(meta: dict) -> int:
    if "schema_version" not in meta:
        raise ExecutionProfileError(
            "'meta.schema_version' is required when 'meta' is present.",
            f"Add 'schema_version: {CURRENT_SCHEMA_VERSION}' under 'meta:'.",
            expected="a YAML integer", found="missing",
        )
    value = meta["schema_version"]
    if isinstance(value, bool) or not isinstance(value, int):
        raise ExecutionProfileError(
            "'meta.schema_version' must be a YAML integer.",
            f"Write 'schema_version: {CURRENT_SCHEMA_VERSION}'.",
            expected="an integer", found=repr(value),
        )
    if value not in SUPPORTED_SCHEMA_VERSIONS:
        raise ExecutionProfileError(
            f"'meta.schema_version' {value} is not supported by this Dock2MD.",
            f"Use one of: {', '.join(str(v) for v in SUPPORTED_SCHEMA_VERSIONS)}.",
            expected=" | ".join(str(v) for v in SUPPORTED_SCHEMA_VERSIONS),
            found=str(value),
        )
    return value


def _parse_connection(document: dict) -> Optional[Connection]:
    raw = _optional_mapping(document, "connection")
    if not raw:
        return None
    _reject_unknown("connection", raw, _CONNECTION_KEYS)
    if "host" not in raw:
        raise ExecutionProfileError(
            "'connection.host' is required.",
            "Add 'host: your.cluster.edu' under 'connection:'.",
            expected="a hostname", found="missing",
        )
    port = raw.get("port")
    return Connection(
        host=_require_string("connection.host", raw["host"]),
        username=_require_string("connection.username", raw["username"]) if raw.get("username") else None,
        port=_require_positive_int("connection.port", port) if port is not None else None,
        identity_file=_require_string("connection.identity_file", raw["identity_file"]) if raw.get("identity_file") else None,
        ssh_options=_require_string_list("connection.ssh_options", raw.get("ssh_options")),
    )


def _parse_environment(document: dict) -> Environment:
    raw = _optional_mapping(document, "environment")
    _reject_unknown("environment", raw, _ENVIRONMENT_KEYS)
    return Environment(
        modules=_require_string_list("environment.modules", raw.get("modules")),
        conda_env=_require_string("environment.conda_env", raw["conda_env"]) if raw.get("conda_env") else None,
        prelude=raw["prelude"] if raw.get("prelude") else None,
    )


def _parse_transfer(document: dict) -> TransferSpec:
    raw = _optional_mapping(document, "transfer")
    _reject_unknown("transfer", raw, _TRANSFER_KEYS)
    upload = _require_mapping("transfer.upload", raw["upload"]) if raw.get("upload") else {}
    _reject_unknown("transfer.upload", upload, _TRANSFER_UPLOAD_KEYS)
    download = _require_mapping("transfer.download", raw["download"]) if raw.get("download") else {}
    _reject_unknown("transfer.download", download, _TRANSFER_DOWNLOAD_KEYS)
    if raw.get("method") and str(raw["method"]).strip().lower() in _REJECTED_TRANSFER_METHODS:
        method = str(raw["method"]).strip().lower()
        raise ExecutionProfileError(
            f"'transfer.method: {method}' is not supported.",
            _REJECTED_TRANSFER_METHODS[method],
            expected=" | ".join(TRANSFER_METHODS), found=method,
        )
    return TransferSpec(
        method=_require_choice("transfer.method", raw["method"], TRANSFER_METHODS) if raw.get("method") else "rsync",
        upload_exclude=_require_string_list("transfer.upload.exclude", upload.get("exclude")),
        download_results=_require_bool("transfer.download.results", download.get("results"), default=True),
        download_trajectories=(
            _require_bool("transfer.download.trajectories", download["trajectories"], default=False)
            if download.get("trajectories") is not None else None
        ),
        download_logs=_require_bool("transfer.download.logs", download.get("logs"), default=True),
        download_on_failure=_require_bool("transfer.download.on_failure", download.get("on_failure"), default=True),
    )


def _parse_resources(document: dict, scheduler: str) -> Resources:
    raw = _optional_mapping(document, "resources")
    _reject_unknown("resources", raw, _RESOURCES_KEYS)
    if raw and scheduler == "none":
        raise ExecutionProfileError(
            "'resources:' was given, but this profile has no scheduler to "
            "honour it. CPU counts, memory, GPUs, walltime, partitions and "
            "accounts are requests a SCHEDULER grants -- a direct launch "
            "ignores every one of them.",
            "Either add 'scheduler: slurm', or remove the 'resources:' "
            "section and set thread counts through 'environment.prelude' "
            "(for example: export OMP_NUM_THREADS=8).",
            expected="'resources:' only alongside a scheduler",
            found=f"scheduler: {scheduler}, with resources: {', '.join(sorted(raw))}",
        )
    gpus = raw.get("gpus")
    cpus = raw.get("cpus")
    return Resources(
        cpus=_require_positive_int("resources.cpus", cpus) if cpus is not None else None,
        memory=_require_string("resources.memory", raw["memory"]) if raw.get("memory") else None,
        gpus=_require_positive_int("resources.gpus", gpus) if gpus is not None else None,
        walltime=_validate_walltime(raw["walltime"]) if raw.get("walltime") else None,
        partition=_require_string("resources.partition", raw["partition"]) if raw.get("partition") else None,
        account=_require_string("resources.account", raw["account"]) if raw.get("account") else None,
        extra_directives=_require_string_list("resources.extra_directives", raw.get("extra_directives")),
    )


def _parse_monitor(document: dict) -> Monitor:
    raw = _optional_mapping(document, "monitor")
    _reject_unknown("monitor", raw, _MONITOR_KEYS)
    timeout = raw.get("timeout")
    return Monitor(
        poll_interval=_require_positive_int("monitor.poll_interval", raw["poll_interval"]) if raw.get("poll_interval") is not None else 30,
        stream_logs=_require_bool("monitor.stream_logs", raw.get("stream_logs"), default=True),
        timeout=_require_positive_int("monitor.timeout", timeout) if timeout is not None else None,
    )


def load_execution_profile(path: Path) -> ExecutionProfile:
    """
    Read and validate an execution profile.

    Every failure is an `ExecutionProfileError` raised BEFORE anything
    is created, uploaded or submitted -- a profile is cheap to get
    wrong and expensive to discover wrong on a cluster queue.
    """
    path = Path(path)
    if not path.is_file():
        raise ExecutionProfileError(
            "The execution profile file does not exist.",
            "Check the path given to --execution, or start from a shipped "
            "template -- src/dock2md/templates/execution_local.yaml and "
            "execution_remote_ssh.yaml. See docs/EXECUTION.md.",
            expected="a readable YAML file", found=str(path),
        )

    try:
        document = yaml.safe_load(path.read_text(encoding="utf-8"))
    except yaml.YAMLError as exc:
        raise ExecutionProfileError(
            "The execution profile is not valid YAML.",
            "Fix the syntax error reported below.",
            expected="a YAML mapping", found=str(exc),
        ) from exc

    if document is None:
        document = {}
    document = _require_mapping("the execution profile", document)
    _reject_unknown("the execution profile", document, _TOP_LEVEL_KEYS)

    #
    # `"meta" in document`, not `if meta:` -- an empty `meta:` block is
    # a document that opted into the versioning contract and then
    # failed to state a version, which is a different (and more
    # confusing) mistake than omitting `meta:` altogether. Truthiness
    # cannot tell those apart.
    #
    if "meta" in document:
        meta = _optional_mapping(document, "meta")
        _reject_unknown("meta", meta, _META_KEYS)
        _validate_schema_version(meta)

    backend = _require_choice("backend", document["backend"], BACKENDS + tuple(_BACKEND_ALIASES)) if document.get("backend") else "local"
    #
    # Presence, not value: `scheduler: none` written explicitly is a
    # user assertion, while an omitted key is a default. Only the
    # first can contradict `backend: slurm`, and collapsing them into
    # one string would silently accept a self-contradictory document.
    #
    scheduler_declared = "scheduler" in document and document["scheduler"] is not None
    scheduler = _require_choice("scheduler", document["scheduler"], SCHEDULERS) if scheduler_declared else "none"

    if backend in _BACKEND_ALIASES:
        alias_backend, alias_scheduler = _BACKEND_ALIASES[backend]
        if scheduler_declared and scheduler != alias_scheduler:
            raise ExecutionProfileError(
                f"'backend: {backend}' already means '{alias_scheduler}' job "
                f"control, but 'scheduler: {scheduler}' was also given.",
                f"Write 'backend: {alias_backend}' with 'scheduler: {scheduler}', "
                f"or drop the 'scheduler:' line.",
                expected=f"scheduler: none | {alias_scheduler}", found=f"scheduler: {scheduler}",
            )
        backend, scheduler = alias_backend, alias_scheduler

    connection = _parse_connection(document)
    transfer = _parse_transfer(document)
    resources = _parse_resources(document, scheduler)
    monitor = _parse_monitor(document)
    environment = _parse_environment(document)
    cleanup = _require_choice("cleanup", document["cleanup"], CLEANUP_POLICIES) if document.get("cleanup") else "keep"

    remote_workdir = _require_string("remote_workdir", document["remote_workdir"]) if document.get("remote_workdir") else None

    if backend == "ssh":
        if connection is None:
            raise ExecutionProfileError(
                "'backend: ssh' requires a 'connection:' section.",
                "Add 'connection:' with at least a 'host:' key.",
                expected="a connection section", found="missing",
            )
        if remote_workdir is None:
            raise ExecutionProfileError(
                "'backend: ssh' requires 'remote_workdir'.",
                "Add e.g. 'remote_workdir: ~/dock2md/runs'. A per-dispatch "
                "subdirectory is created inside it, so two runs never collide.",
                expected="a remote directory path", found="missing",
            )
    elif connection is not None:
        raise ExecutionProfileError(
            f"'connection:' is meaningless for 'backend: {backend}'.",
            "Remove the 'connection:' section, or set 'backend: ssh'.",
            expected="no connection section for a local backend",
            found=f"connection.host: {connection.host}",
        )

    if cleanup == "remove" and not transfer.download_results:
        raise ExecutionProfileError(
            "'cleanup: remove' with 'transfer.download.results: false' would "
            "delete the run's only copy of its own output.",
            "Either keep the workspace ('cleanup: keep') or retrieve the "
            "results ('transfer.download.results: true').",
            expected="results retrieved before the workspace is removed",
            found="cleanup: remove, download.results: false",
        )

    return ExecutionProfile(
        backend=backend,
        scheduler=scheduler,
        connection=connection,
        remote_workdir=remote_workdir,
        environment=environment,
        transfer=transfer,
        resources=resources,
        monitor=monitor,
        cleanup=cleanup,
        source=path.resolve(),
    )
