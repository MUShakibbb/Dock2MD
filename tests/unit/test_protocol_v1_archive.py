"""
test_protocol_v1_archive.py

Tests for `validation/archive_protocol_v1.py`.

The tests that matter here are the refusals. An archive gate that
admits is doing nothing -- `protocol_identity.py` already answers
"is this run v1?" and is tested separately. This module exists for a
different property: that the archive cannot be made to look complete
while quietly leaving something out.

So the central test is `test_refuses_run_present_on_disk_but_unlisted`.
Every other refusal path here (drift, missing member, reasonless
exclusion, double-listing, version mismatch) protects a way the
manifest could lie; that one protects against the manifest simply not
mentioning something, which is the only failure mode that leaves no
trace anywhere.

Fixtures are synthetic and built in `tmp_path`, matching
`test_protocol_identity.py`'s reasoning: the real corpus runs live on
the D: drive, are machine-specific, and must not be test dependencies.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest
import yaml

REPO_ROOT = Path(__file__).resolve().parents[2]
for _entry in (str(REPO_ROOT / "validation"), str(REPO_ROOT / "src")):
    if _entry not in sys.path:
        sys.path.insert(0, _entry)

from archive_protocol_v1 import (  # noqa: E402
    MANIFEST_PATH,
    RUN_OUTPUT_V1,
    build_archive,
    render,
)
from protocol_identity import (  # noqa: E402
    PROVENANCE_FILENAME,
    SIM_SUBDIR,
    STAGES,
    _generate_all,
)

_FREE_ONLY_PROTOCOL = {
    "temperature_k": 300.0,
    "nvt_length_ps": 100.0,
    "npt_length_ps": 100.0,
    "production_length_ns": 1.0,
    "trajectory_interval_ps": 10.0,
    "seed": 42,
}


def _make_run(
    parent: Path, name: str, protocol: dict, *,
    drift: bool = False, stages: tuple[str, ...] = STAGES,
    production_finished: bool = True,
) -> Path:
    """A synthetic completed run under `<parent>/<name>/run_output_v1`."""

    run_dir = parent / name / RUN_OUTPUT_V1
    sim = run_dir / SIM_SUBDIR
    sim.mkdir(parents=True)

    if production_finished and "production" in stages:
        (sim / "production.gro").write_text("fake final coordinates\n", encoding="utf-8")

    generated = _generate_all("GAFF2", protocol)
    for stage in stages:
        text = generated[stage]
        if drift and stage == "production":
            # A key the current generator does not emit at all -- the
            # exact shape of the real VAL-003 drift, which a key
            # allowlist could not have seen.
            text = text + "\nrlist = 1.2\n"
        (sim / f"{stage}.mdp").write_text(text, encoding="utf-8")

    (run_dir / PROVENANCE_FILENAME).write_text(
        json.dumps({
            "dock2md_version": "0.2.0",
            "effective_config": {"force_field_family": "GAFF2", "protocol": dict(protocol)},
        }),
        encoding="utf-8",
    )
    return run_dir


def _write_manifest(tmp_path: Path, run_root: Path, members, exclusions=(), version="1.0.0") -> Path:
    path = tmp_path / "archive.yaml"
    path.write_text(
        yaml.safe_dump({
            "archive_version": version,
            "protocol": "v1",
            "run_root": str(run_root),
            "members": list(members),
            "exclusions": list(exclusions),
        }),
        encoding="utf-8",
    )
    return path


@pytest.fixture()
def two_good_runs(tmp_path: Path) -> Path:
    root = tmp_path / "experiments"
    root.mkdir()
    _make_run(root, "VAL-100_AAAA", _FREE_ONLY_PROTOCOL)
    _make_run(root, "VAL-101_BBBB", _FREE_ONLY_PROTOCOL)
    return root


_M100 = {"system": "VAL-100", "run_dir": f"VAL-100_AAAA/{RUN_OUTPUT_V1}"}
_M101 = {"system": "VAL-101", "run_dir": f"VAL-101_BBBB/{RUN_OUTPUT_V1}"}


def test_admits_when_every_run_is_verified_and_accounted_for(tmp_path, two_good_runs):
    result = build_archive(_write_manifest(tmp_path, two_good_runs, [_M100, _M101]))
    assert result.ok
    assert [e.system for e in result.entries] == ["VAL-100", "VAL-101"]
    assert all(e.admitted for e in result.entries)
    assert "ARCHIVE ADMITTED: 2 systems" in render(result)


def test_refuses_run_present_on_disk_but_unlisted(tmp_path, two_good_runs):
    """
    The failure this module exists for.

    Both runs are perfectly valid Protocol v1. The manifest simply does
    not mention the second one. A gate that verifies only what it is
    handed would admit this and report success, and the archive would
    silently be an archive of one system while claiming to be the
    archive.
    """

    manifest = _write_manifest(tmp_path, two_good_runs, [_M100])
    result = build_archive(manifest)

    assert not result.ok
    assert result.unaccounted == [f"VAL-101_BBBB/{RUN_OUTPUT_V1}"]
    # ...and every run it DID assess was fine, which is exactly why the
    # verdicts alone could not have caught this.
    assert all(e.admitted for e in result.entries)
    assert "REFUSED" in render(result)


def test_excluding_a_run_in_writing_is_permitted(tmp_path, two_good_runs):
    """Exclusion is cheap; silence is not. That is the whole design."""

    result = build_archive(_write_manifest(
        tmp_path, two_good_runs, [_M100],
        exclusions=[{"run_dir": f"VAL-101_BBBB/{RUN_OUTPUT_V1}", "reason": "held back deliberately"}],
    ))
    assert result.ok
    assert not result.unaccounted
    assert "held back deliberately" in render(result)


def test_refuses_exclusion_without_a_reason(tmp_path, two_good_runs):
    result = build_archive(_write_manifest(
        tmp_path, two_good_runs, [_M100],
        exclusions=[{"run_dir": f"VAL-101_BBBB/{RUN_OUTPUT_V1}"}],
    ))
    assert not result.ok
    assert any("no `reason`" in e for e in result.errors)


def test_refuses_when_a_member_drifted(tmp_path):
    root = tmp_path / "experiments"
    root.mkdir()
    _make_run(root, "VAL-100_AAAA", _FREE_ONLY_PROTOCOL)
    _make_run(root, "VAL-102_CCCC", _FREE_ONLY_PROTOCOL, drift=True)

    result = build_archive(_write_manifest(
        tmp_path, root, [_M100, {"system": "VAL-102", "run_dir": f"VAL-102_CCCC/{RUN_OUTPUT_V1}"}],
    ))
    assert not result.ok
    drifted = [e for e in result.entries if e.system == "VAL-102"]
    assert drifted and not drifted[0].admitted
    assert "PROTOCOL_DRIFT_DETECTED" in render(result)


def test_refuses_a_verified_run_that_never_reached_production(tmp_path):
    """
    VAL-010's real shape, and the reason `admitted` is not just the
    verdict.

    The run holds `em.mdp` and `nvt.mdp` and nothing else, because
    `mdrun` is still working. `protocol_identity.py` returns
    PROTOCOL_V1_VERIFIED for it -- correctly, on its own terms: absent
    stages do not block a verdict, since a run legitimately stops after
    NPT. Archiving on that verdict alone would enter a system with no
    trajectory into the evidence record.
    """

    root = tmp_path / "experiments"
    root.mkdir()
    _make_run(root, "VAL-100_AAAA", _FREE_ONLY_PROTOCOL)
    _make_run(root, "VAL-103_DDDD", _FREE_ONLY_PROTOCOL, stages=("em", "nvt"))

    entry_dict = {"system": "VAL-103", "run_dir": f"VAL-103_DDDD/{RUN_OUTPUT_V1}"}
    result = build_archive(_write_manifest(tmp_path, root, [_M100, entry_dict]))

    partial = [e for e in result.entries if e.system == "VAL-103"][0]
    assert partial.verified, "precondition: identity verification alone accepts it"
    assert not partial.admitted
    assert "production stage never ran" in (partial.incomplete_reason or "")
    assert not result.ok
    assert "INCOMPLETE" in render(result)


def test_refuses_a_run_whose_production_started_but_did_not_finish(tmp_path):
    """
    The subtler half. `grompp` wrote `production.mdp`, so every stage is
    present and assessed and the identity check is fully satisfied --
    but `mdrun` was killed before the last step, so there is no
    `production.gro`. A stage-presence check alone would admit this.
    """

    root = tmp_path / "experiments"
    root.mkdir()
    _make_run(root, "VAL-100_AAAA", _FREE_ONLY_PROTOCOL)
    _make_run(root, "VAL-104_EEEE", _FREE_ONLY_PROTOCOL, production_finished=False)

    result = build_archive(_write_manifest(
        tmp_path, root, [_M100, {"system": "VAL-104", "run_dir": f"VAL-104_EEEE/{RUN_OUTPUT_V1}"}],
    ))

    partial = [e for e in result.entries if e.system == "VAL-104"][0]
    assert partial.verified
    assert not partial.admitted
    assert "did not finish" in (partial.incomplete_reason or "")
    assert not result.ok


def test_refuses_member_declared_but_absent(tmp_path, two_good_runs):
    result = build_archive(_write_manifest(
        tmp_path, two_good_runs, [_M100, _M101, {"system": "VAL-999", "run_dir": "VAL-999_ZZZZ/run_output_v1"}],
    ))
    assert not result.ok
    assert result.missing == ["VAL-999_ZZZZ/run_output_v1"]


def test_refuses_run_listed_as_both_member_and_exclusion(tmp_path, two_good_runs):
    result = build_archive(_write_manifest(
        tmp_path, two_good_runs, [_M100, _M101],
        exclusions=[{"run_dir": _M101["run_dir"], "reason": "contradictory"}],
    ))
    assert not result.ok
    assert any("both a member and an exclusion" in e for e in result.errors)


def test_refuses_manifest_of_a_future_major_version(tmp_path, two_good_runs):
    result = build_archive(_write_manifest(tmp_path, two_good_runs, [_M100, _M101], version="2.0.0"))
    assert not result.ok
    assert any("major version" in e for e in result.errors)


def test_refuses_empty_archive(tmp_path):
    root = tmp_path / "experiments"
    root.mkdir()
    result = build_archive(_write_manifest(tmp_path, root, []))
    assert not result.ok
    assert "declares no members" in render(result)


def test_pre_v1_run_directories_are_not_scanned(tmp_path, two_good_runs):
    """
    `run_output` and `run_output_openmm` are legitimately present in the
    corpus and are known not to be v1. Scanning them would force them
    into the manifest as permanent exclusions, burying the live
    statements about in-flight work under historical text.
    """

    (two_good_runs / "VAL-100_AAAA" / "run_output").mkdir()
    (two_good_runs / "VAL-100_AAAA" / "run_output_openmm").mkdir()

    result = build_archive(_write_manifest(tmp_path, two_good_runs, [_M100, _M101]))
    assert result.ok
    assert not result.unaccounted


def test_shipped_manifest_admits_the_real_archive():
    """
    The committed manifest against the real corpus.

    Skipped rather than failed when the D: drive runs are absent: this
    asserts a property of THIS machine's evidence, and on a machine
    without the runs there is nothing to assert. It is the one test
    here that is not synthetic, and it is what makes the shipped
    manifest a checked artifact instead of documentation.
    """

    result = build_archive(MANIFEST_PATH)
    if result.missing:
        pytest.skip(f"corpus runs not present on this machine: {result.missing}")
    assert result.ok, render(result)
    assert len(result.entries) >= 4
