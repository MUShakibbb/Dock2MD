"""
Issue #179: two runs whose outputs share a directory share its
run_manifest.json. Writing the second silently destroyed the first run's
provenance, and the legacy completion check could then read the other
run's manifest as "this run finished". A manifest now records the output
it documents (`owner`), and a run refuses to replace a manifest owned by a
different run unless --overwrite-manifest is given. --overwrite does not
cover it: that flag replaces a run's own outputs, not another run's record.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from dock2md.exceptions import WriterError
from dock2md.interactions_engine import InteractionsEngine
from dock2md.output_preflight import check_manifest_ownership
from dock2md.run_manifest import RunManifest
from dock2md.utils import InteractionsConfig

from tests.unit.test_dd183_interactions_input_modes import _make_source


def _manifest(path: Path, owner=None) -> Path:
    payload = {"command": "run"}
    if owner is not None:
        payload["owner"] = str(owner)
    path.write_text(json.dumps(payload))
    return path


# ---------- the guard ----------

def test_absent_manifest_is_fine(tmp_path):
    check_manifest_ownership(tmp_path / "run_manifest.json", tmp_path / "a.csv", allow_foreign=False)


def test_own_manifest_may_be_replaced(tmp_path):
    m = _manifest(tmp_path / "run_manifest.json", owner=(tmp_path / "a.csv").resolve())
    check_manifest_ownership(m, tmp_path / "a.csv", allow_foreign=False)


def test_another_runs_manifest_is_refused_and_named(tmp_path):
    m = _manifest(tmp_path / "run_manifest.json", owner=(tmp_path / "a.csv").resolve())
    with pytest.raises(WriterError, match="a.csv") as exc:
        check_manifest_ownership(m, tmp_path / "b.csv", allow_foreign=False)
    assert "--overwrite-manifest" in str(exc.value)


def test_the_explicit_opt_in_allows_it(tmp_path):
    m = _manifest(tmp_path / "run_manifest.json", owner=(tmp_path / "a.csv").resolve())
    check_manifest_ownership(m, tmp_path / "b.csv", allow_foreign=True)


def test_a_legacy_manifest_beside_this_runs_own_output_is_its_own(tmp_path):
    (tmp_path / "a.csv").write_text("x")
    m = _manifest(tmp_path / "run_manifest.json")
    check_manifest_ownership(m, tmp_path / "a.csv", allow_foreign=False)


def test_a_legacy_manifest_with_no_output_of_this_run_is_refused(tmp_path):
    m = _manifest(tmp_path / "run_manifest.json")
    with pytest.raises(WriterError, match="recorded no owner"):
        check_manifest_ownership(m, tmp_path / "b.csv", allow_foreign=False)


def test_an_unreadable_manifest_is_refused_not_overwritten(tmp_path):
    m = tmp_path / "run_manifest.json"
    m.write_text("{truncated")
    with pytest.raises(WriterError, match="unreadable"):
        check_manifest_ownership(m, tmp_path / "b.csv", allow_foreign=False)


def test_owner_round_trips_and_is_omitted_when_unset(tmp_path):
    RunManifest(command="run", owner="/x/a.csv").write(tmp_path / "m1.json")
    assert RunManifest.from_dict(json.loads((tmp_path / "m1.json").read_text())).owner == "/x/a.csv"
    RunManifest(command="md").write(tmp_path / "m2.json")
    assert "owner" not in json.loads((tmp_path / "m2.json").read_text())


# ---------- the #179 scenario through the real engine ----------

def test_a_second_run_in_the_same_directory_cannot_clobber_the_first_manifest(tmp_path):
    source = _make_source(tmp_path)
    out = tmp_path / "shared"
    manifest = out / "run_manifest.json"

    InteractionsEngine(InteractionsConfig(
        interactions_csv_input=source, csv_output=out / "a.csv", run_manifest=manifest,
    )).run()
    first = manifest.read_text()
    assert json.loads(first)["owner"] == str((out / "a.csv").resolve())

    with pytest.raises(WriterError, match="belongs to the run that wrote"):
        InteractionsEngine(InteractionsConfig(
            interactions_csv_input=source, csv_output=out / "b.csv", run_manifest=manifest,
            overwrite=True,  # --overwrite is not enough
        )).run()
    assert manifest.read_text() == first
    assert not (out / "b.csv").exists(), "refused before any work"

    InteractionsEngine(InteractionsConfig(
        interactions_csv_input=source, csv_output=out / "b.csv", run_manifest=manifest,
        overwrite_manifest=True,
    )).run()
    assert json.loads(manifest.read_text())["owner"] == str((out / "b.csv").resolve())


def test_rerunning_the_same_output_with_overwrite_still_works(tmp_path):
    source = _make_source(tmp_path)
    out = tmp_path / "o"
    cfg = dict(interactions_csv_input=source, csv_output=out / "a.csv",
               run_manifest=out / "run_manifest.json")
    InteractionsEngine(InteractionsConfig(**cfg)).run()
    InteractionsEngine(InteractionsConfig(**cfg, overwrite=True)).run()
