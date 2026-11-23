"""
staging.py

DD-143: what gets uploaded, what comes back, and the portability
preflight that refuses a dispatch which could not possibly work
remotely -- computed as PURE data, with no filesystem writes, no
network, and no scientific-schema knowledge.

The unit of transfer is a DIRECTORY, not a parsed input list
-----------------------------------------------------------
Dock2MD does not extract `receptor:`/`ligands:` from the workflow file
and upload them individually. That design would make the dispatch
layer a consumer of the scientific schema, and every new workflow key
would become a latent remote-execution bug. Instead the directory
containing the workflow file IS the payload: it is uploaded whole
(minus exclusions), and the ordinary local command runs inside it on
the far side. Because `load_workflow_config`/`load_md_workflow_config`
already resolve relative paths against the config file's own
directory, an unmodified `receptor: receptor/receptor.pdb` resolves
identically at `~/dock2md/runs/<id>/`.

The portability preflight knows no key names
--------------------------------------------
The one thing that CAN break the directory-as-payload model is a
config that reaches outside the directory -- an absolute
`/home/me/data/receptor.pdb`, or a `../shared/library.sdf`. Those must
be refused locally, loudly, before any bytes move.

The obvious implementation -- check `receptor`, check `ligands`, check
`ligand_reference`, ... -- would hardcode the scientific schema here
and silently stop covering any path key added later. So the check is
structural instead: walk the RESOLVED config object's dataclass
fields, and require every `Path`-valued one (input or output, at any
depth) to live under the staging root. A new path field is covered the
day it is added, by nobody's effort. This module consequently imports
NOTHING from `workflow_config`/`md_workflow_config` -- the caller
passes the already-loaded object -- which is what makes the
layer-separation guard in `test_dispatch_separation.py` a real,
mechanical check rather than a promise.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import dataclasses
from dataclasses import dataclass
from pathlib import Path, PurePosixPath
from typing import Any, Iterable, Optional, Sequence

from ..exceptions import ExecutionProfileError

#
# File classes the download selection can switch off. Extension-based
# on purpose: it is the one classification that stays true across
# every engine Dock2MD drives, and it does not require the dispatch
# layer to know which analyzer produced which file.
#
# The trajectory class exists because it is the expensive one -- a
# production MD trajectory is routinely gigabytes, and pulling it back
# over a login node by default would make the first remote run a bad
# experience. `.cpt` is included here despite being small: it is
# meaningful only alongside the trajectory it checkpoints.
#
TRAJECTORY_SUFFIXES = ("*.xtc", "*.trr", "*.cpt", "*.edr", "*.dcd", "*.nc", "*.h5")
LOG_SUFFIXES = ("*.log",)

#
# Never uploaded, under any profile. Version-control metadata, Python
# caches and editor scratch are irrelevant to a run and can easily
# dwarf the real inputs -- a `.git/` directory in a project that has
# ever held a trajectory is the common case, not a corner case.
#
DEFAULT_UPLOAD_EXCLUDES = (
    ".git/",
    ".hg/",
    "__pycache__/",
    "*.pyc",
    ".DS_Store",
    ".ipynb_checkpoints/",
)


@dataclass(frozen=True)
class Selection:
    """
    A transfer filter, in the include/exclude vocabulary every real
    transfer tool already speaks (`rsync --include/--exclude`, and the
    same semantics reproducible by hand with `scp` or SFTP).

    Kept as plain glob strings rather than compiled predicates so a
    `--execution-dry-run` can show the user exactly what will be
    passed to the transfer tool, and so a profile's own
    `transfer.upload.exclude` list passes through unaltered.
    """

    include: tuple[str, ...] = ()
    exclude: tuple[str, ...] = ()

    def merged_with(self, other: "Selection") -> "Selection":
        return Selection(
            include=self.include + tuple(p for p in other.include if p not in self.include),
            exclude=self.exclude + tuple(p for p in other.exclude if p not in self.exclude),
        )


@dataclass(frozen=True)
class StagingPlan:
    """
    Everything a backend needs to know about files, decided once,
    up front, with no I/O performed.

    `root` is the local project directory (the config file's parent):
    the thing that gets uploaded and the thing results come back to.
    `config_relative` is the config file's path RELATIVE to that root,
    which is what the remote command line will name -- never the local
    absolute path, which would not exist on the far side.
    """

    root: Path
    config_relative: str
    upload: Selection
    download: Selection
    #
    # `download_enabled=False` is fire-and-forget: run it there, leave
    # the output there, analyze it in place. A separate boolean rather
    # than an empty/sentinel `Selection`, because "retrieve nothing"
    # and "retrieve everything not excluded" are different DECISIONS,
    # and encoding the first as a magic pattern string inside the
    # second is exactly the kind of thing that reads fine here and
    # misfires in a backend six months from now.
    #
    download_enabled: bool = True
    download_on_failure: bool = True


def _iter_paths(value: Any, *, _depth: int = 0) -> Iterable[Path]:
    """
    Yield every `Path` reachable from a resolved config value.

    Recurses through dataclasses, mappings and sequences because real
    config objects nest (a retention setting holding a directory, a
    tuple of reference files). `_depth` is bounded purely as a
    cycle guard -- config objects are trees in practice, but a bad
    `__eq__`-free cyclic structure should degrade to "checked less",
    never to a hang.
    """
    if _depth > 6:
        return
    if isinstance(value, Path):
        yield value
    elif dataclasses.is_dataclass(value) and not isinstance(value, type):
        for f in dataclasses.fields(value):
            yield from _iter_paths(getattr(value, f.name, None), _depth=_depth + 1)
    elif isinstance(value, dict):
        for item in value.values():
            yield from _iter_paths(item, _depth=_depth + 1)
    elif isinstance(value, (list, tuple, set, frozenset)):
        for item in value:
            yield from _iter_paths(item, _depth=_depth + 1)


def check_portability(resolved_config: Any, root: Path) -> tuple[str, ...]:
    """
    Return the paths in `resolved_config` that fall outside `root`.

    Empty result means the project directory is self-contained and can
    be relocated to another machine unchanged. Structural, not
    key-driven: see this module's own docstring for why.
    """
    root = root.resolve()
    offenders: list[str] = []
    for candidate in _iter_paths(resolved_config):
        try:
            resolved = candidate if candidate.is_absolute() else (root / candidate)
            resolved.resolve().relative_to(root)
        except ValueError:
            text = str(candidate)
            if text not in offenders:
                offenders.append(text)
    return tuple(offenders)


def build_staging_plan(
    *,
    config_path: Optional[Path],
    resolved_config: Any,
    upload_exclude: Sequence[str] = (),
    download_results: bool = True,
    download_trajectories: bool = False,
    download_logs: bool = True,
    download_on_failure: bool = True,
    root: Optional[Path] = None,
    enforce_portability: bool = True,
) -> StagingPlan:
    """
    Compute the plan. Pure: reads no file, writes no file, opens no
    connection. That purity is what makes `--execution-dry-run` a
    complete preview and what lets most of this layer's tests run with
    no network and no fixtures.

    `enforce_portability=False` exists for the LOCAL backend, where a
    config reaching outside the project directory is perfectly valid
    (nothing is being relocated) and refusing it would break existing
    users -- the single most important backward-compatibility detail
    in this module.
    """
    #
    # `config_path=None` is the flag-only invocation
    # (`dock2md run --receptor ... --ligands ...`), which has no
    # workflow file at all. It still gets a plan and still goes
    # through the lifecycle -- one execution path, no exceptions --
    # but there is no config file to name on a remote command line,
    # which is precisely why `--execution` requires `--config`.
    #
    if config_path is None:
        root = (root or Path.cwd()).resolve()
        return StagingPlan(
            root=root,
            config_relative="",
            upload=Selection(exclude=DEFAULT_UPLOAD_EXCLUDES + tuple(upload_exclude)),
            download=Selection(),
            download_enabled=download_results,
            download_on_failure=download_on_failure,
        )

    config_path = Path(config_path).resolve()
    root = (root or config_path.parent).resolve()

    try:
        config_relative = str(PurePosixPath(config_path.relative_to(root).as_posix()))
    except ValueError:
        raise ExecutionProfileError(
            "The workflow config file lies outside the staging root, so a "
            "dispatched run could not name it on the execution host.",
            "Move the config file into the project directory being staged, "
            "or set the staging root to a directory that contains it.",
            expected=f"a config file inside {root}",
            found=str(config_path),
        ) from None

    if enforce_portability:
        offenders = check_portability(resolved_config, root)
        if offenders:
            listed = "\n  ".join(offenders)
            raise ExecutionProfileError(
                "This workflow refers to files outside the project directory, "
                "so it cannot be staged to another machine unchanged. Dispatch "
                "uploads the config file's own directory and runs the ordinary "
                "command inside it; a path that escapes that directory would "
                "not exist on the execution host.",
                "Move (or symlink-resolve) these files into the project "
                "directory and refer to them with paths relative to the config "
                "file. Local execution is unaffected and needs no change.",
                expected=f"every input and output path under {root}",
                found=f"{len(offenders)} path(s) outside it:\n  {listed}",
            )

    upload = Selection(exclude=DEFAULT_UPLOAD_EXCLUDES + tuple(upload_exclude))

    download_exclude: list[str] = []
    if not download_trajectories:
        download_exclude.extend(TRAJECTORY_SUFFIXES)
    if not download_logs:
        download_exclude.extend(LOG_SUFFIXES)
    download = Selection(exclude=tuple(download_exclude))

    return StagingPlan(
        root=root,
        config_relative=config_relative,
        upload=upload,
        download=download,
        download_enabled=download_results,
        download_on_failure=download_on_failure,
    )
