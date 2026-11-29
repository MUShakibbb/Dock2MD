"""
Unit tests for DD-143 staging: the plan, and the portability preflight.

The plan is pure -- no I/O, no network -- which is what makes
`--execution-dry-run` a complete preview rather than an approximation,
and what lets these tests run with no fixtures at all.

The preflight tests matter most. They pin the property that the check
knows NO scientific key names: it walks the resolved config's dataclass
fields structurally, so a path field added to `RunConfig` next year is
covered on the day it is added, by nobody's effort.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional

import pytest

from dock2md.dispatch.staging import (
    TRAJECTORY_SUFFIXES,
    build_staging_plan,
    check_portability,
)
from dock2md.exceptions import ExecutionProfileError


@dataclass
class _Nested:
    extra: Optional[Path] = None


@dataclass
class _FakeConfig:
    """Stands in for RunConfig: some Path fields, some not, one nested."""

    receptor: Optional[Path] = None
    ligands: Optional[Path] = None
    csv_output: Optional[Path] = None
    score_threshold: float = -8.0
    engine: str = "vina"
    nested: Optional[_Nested] = None
    references: tuple = field(default_factory=tuple)


# ==========================================================
# Portability -- structural, not key-driven
# ==========================================================


def test_a_self_contained_project_is_portable(tmp_path):
    config = _FakeConfig(
        receptor=tmp_path / "receptor" / "r.pdb",
        ligands=tmp_path / "ligands" / "lib.sdf",
        csv_output=tmp_path / "out" / "interactions.csv",
    )
    assert check_portability(config, tmp_path) == ()


def test_an_absolute_path_outside_the_root_is_caught(tmp_path):
    outside = Path(tmp_path.anchor) / "etc" / "hosts"
    config = _FakeConfig(receptor=outside)
    assert check_portability(config, tmp_path) == (str(outside),)


def test_a_parent_escaping_path_is_caught(tmp_path):
    root = tmp_path / "project"
    root.mkdir()
    config = _FakeConfig(ligands=(root / ".." / "shared" / "lib.sdf"))
    assert len(check_portability(config, root)) == 1


def test_the_check_reaches_nested_dataclasses_and_sequences(tmp_path):
    """
    Structural, not a hardcoded list of key names. A path buried in a
    nested config object or a tuple is exactly the kind of thing a
    key-driven check would silently stop covering.
    """
    extra = Path(tmp_path.anchor) / "opt" / "data" / "x.pdb"
    bad = Path(tmp_path.anchor) / "var" / "tmp" / "bad.sdf"
    config = _FakeConfig(
        nested=_Nested(extra=extra),
        references=(tmp_path / "ok.sdf", bad),
    )
    offenders = check_portability(config, tmp_path)
    assert str(extra) in offenders
    assert str(bad) in offenders
    assert len(offenders) == 2


def test_relative_paths_are_resolved_against_the_root_not_the_cwd(tmp_path):
    """
    A relative path in a resolved config means "relative to the
    project", and resolving it against the process's cwd instead would
    report false offenders whenever Dock2MD is invoked from elsewhere.
    """
    config = _FakeConfig(receptor=Path("receptor/r.pdb"))
    assert check_portability(config, tmp_path) == ()


# ==========================================================
# The plan
# ==========================================================


def test_local_execution_does_not_enforce_portability(tmp_path):
    """
    The single most important backward-compatibility detail in this
    module: an absolute receptor path is perfectly valid locally --
    nothing is being relocated -- and refusing it would break existing
    users for no reason.
    """
    config_path = tmp_path / "workflow.yaml"
    config_path.write_text("receptor: /etc/hosts\n", encoding="utf-8")
    plan = build_staging_plan(
        config_path=config_path,
        resolved_config=_FakeConfig(receptor=Path("/etc/hosts")),
        enforce_portability=False,
    )
    assert plan.root == tmp_path.resolve()
    assert plan.config_relative == "workflow.yaml"


def test_remote_execution_refuses_a_non_portable_workflow(tmp_path):
    config_path = tmp_path / "workflow.yaml"
    config_path.write_text("receptor: /etc/hosts\n", encoding="utf-8")
    with pytest.raises(ExecutionProfileError, match="outside the project directory"):
        build_staging_plan(
            config_path=config_path,
            resolved_config=_FakeConfig(receptor=Path("/etc/hosts")),
            enforce_portability=True,
        )


def test_config_relative_is_posix_even_for_a_nested_config(tmp_path):
    """
    The remote command line names this path, and the execution host is
    POSIX regardless of what this machine is.
    """
    nested = tmp_path / "configs"
    nested.mkdir()
    config_path = nested / "workflow.yaml"
    config_path.write_text("x: 1\n", encoding="utf-8")
    plan = build_staging_plan(
        config_path=config_path, resolved_config=_FakeConfig(),
        root=tmp_path, enforce_portability=False,
    )
    assert plan.config_relative == "configs/workflow.yaml"
    assert "\\" not in plan.config_relative


def test_trajectories_are_excluded_from_download_by_default(tmp_path):
    config_path = tmp_path / "w.yaml"
    config_path.write_text("x: 1\n", encoding="utf-8")
    plan = build_staging_plan(
        config_path=config_path, resolved_config=_FakeConfig(), enforce_portability=False,
    )
    for pattern in TRAJECTORY_SUFFIXES:
        assert pattern in plan.download.exclude
    assert plan.download_enabled is True
    # The default that matters most: a walltime-killed 24-hour run must
    # still return whatever it produced.
    assert plan.download_on_failure is True


def test_trajectories_can_be_requested(tmp_path):
    config_path = tmp_path / "w.yaml"
    config_path.write_text("x: 1\n", encoding="utf-8")
    plan = build_staging_plan(
        config_path=config_path, resolved_config=_FakeConfig(),
        download_trajectories=True, enforce_portability=False,
    )
    assert not any(p in plan.download.exclude for p in TRAJECTORY_SUFFIXES)


def test_version_control_and_caches_are_never_uploaded(tmp_path):
    config_path = tmp_path / "w.yaml"
    config_path.write_text("x: 1\n", encoding="utf-8")
    plan = build_staging_plan(
        config_path=config_path, resolved_config=_FakeConfig(), enforce_portability=False,
    )
    assert ".git/" in plan.upload.exclude
    assert "__pycache__/" in plan.upload.exclude


def test_a_config_outside_the_staging_root_is_refused(tmp_path):
    outside = tmp_path / "elsewhere"
    outside.mkdir()
    config_path = outside / "w.yaml"
    config_path.write_text("x: 1\n", encoding="utf-8")
    root = tmp_path / "project"
    root.mkdir()
    with pytest.raises(ExecutionProfileError, match="outside the staging root"):
        build_staging_plan(
            config_path=config_path, resolved_config=_FakeConfig(),
            root=root, enforce_portability=False,
        )


def test_the_flag_only_invocation_still_gets_a_plan(tmp_path, monkeypatch):
    """
    `dock2md run --receptor ... --ligands ...` has no workflow file,
    and still goes through the lifecycle -- one execution path, no
    exceptions. It simply has no config to name remotely, which is
    why --execution requires --config.
    """
    monkeypatch.chdir(tmp_path)
    plan = build_staging_plan(config_path=None, resolved_config=_FakeConfig())
    assert plan.config_relative == ""
    assert plan.root == tmp_path.resolve()


def test_the_plan_performs_no_io(tmp_path):
    """Nothing is created: `--execution-dry-run` must be able to preview a plan safely."""
    config_path = tmp_path / "w.yaml"
    config_path.write_text("x: 1\n", encoding="utf-8")
    before = set(p.name for p in tmp_path.iterdir())
    build_staging_plan(
        config_path=config_path, resolved_config=_FakeConfig(), enforce_portability=False,
    )
    assert set(p.name for p in tmp_path.iterdir()) == before
