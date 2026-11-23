"""
test_dd326_replica_seed_record.py

DD-326: a replica's own workspace records the seed THAT replica ran with.

Before: in the batch-2 run `b03_VAL-004_x5` the top-level manifest listed seeds 42 to 46, but every
replica's `md.ledger.run_provenance.json` held `effective_config.protocol.seed = 42` -- the
declared seed -- and no other file in the replica workspace named a seed.

The seed is written NEXT TO `effective_config`, not into it: that dict is the resume fingerprint,
taken from the base configuration, so changing it would change what the gate compares.
"""

from __future__ import annotations

import json
from dataclasses import replace

import dock2md.md_run_orchestrator as orch
from dock2md.md_resume import MDRunProvenance, md_run_provenance_path
from tests.unit.test_md_resume import _config
from tests.unit.test_md_run_orchestrator_dispatch import _Recorder, _make_config, _patch_engines


def _read(path):
    return json.loads(path.read_text())


def test_the_replica_record_round_trips_and_sits_outside_the_fingerprint(tmp_path):
    path = tmp_path / "prov.json"
    MDRunProvenance.capture(_config(), replica={"label": "replica_03", "index": 3, "seed": 44}).write(path)

    payload = _read(path)
    assert payload["replica"] == {"label": "replica_03", "index": 3, "seed": 44}
    assert "replica" not in payload["effective_config"]
    assert MDRunProvenance.read(path).replica == {"label": "replica_03", "index": 3, "seed": 44}


def test_the_replica_record_is_not_part_of_the_comparison(tmp_path):
    path = tmp_path / "prov.json"
    MDRunProvenance.capture(_config(), replica={"label": "replica_03", "index": 3, "seed": 44}).write(path)
    MDRunProvenance.read(path).check_compatible(_config())  # same configuration: accepted


def test_a_record_without_a_replica_is_byte_for_byte_what_it_was(tmp_path):
    path = tmp_path / "prov.json"
    MDRunProvenance.capture(_config()).write(path)
    assert set(_read(path)) == {"dock2md_version", "effective_config"}
    assert MDRunProvenance.read(path).replica is None


def test_a_record_written_before_this_change_reads_back_with_no_replica(tmp_path):
    path = tmp_path / "old.json"
    path.write_text(json.dumps({"dock2md_version": "0.3.0rc2", "effective_config": {}}))
    assert MDRunProvenance.read(path).replica is None


def test_each_replica_workspace_records_its_own_seed(monkeypatch, tmp_path):
    recorder = _Recorder()
    _patch_engines(monkeypatch, recorder)
    config = replace(_make_config(tmp_path, mode="apo"), replicas=3, protocol={"seed": 42})

    orch.run_md_workflow(config)

    for index, seed in ((1, 42), (2, 43), (3, 44)):
        workspace = config.workspace / f"replica_{index:02d}"
        payload = _read(md_run_provenance_path(workspace / "md.ledger.csv"))
        assert payload["replica"] == {"label": f"replica_{index:02d}", "index": index, "seed": seed}
        # the fingerprint still carries the DECLARED seed, identically in every replica
        assert payload["effective_config"]["protocol"]["seed"] == 42


def test_a_single_replica_run_records_no_replica(monkeypatch, tmp_path):
    recorder = _Recorder()
    _patch_engines(monkeypatch, recorder)
    config = replace(_make_config(tmp_path, mode="apo"), protocol={"seed": 42})

    orch.run_md_workflow(config)

    assert "replica" not in _read(md_run_provenance_path(config.workspace / "md.ledger.csv"))


def test_a_multi_replica_resume_is_still_accepted(monkeypatch, tmp_path):
    recorder = _Recorder()
    _patch_engines(monkeypatch, recorder)
    config = replace(_make_config(tmp_path, mode="apo"), replicas=2, protocol={"seed": 42})
    orch.run_md_workflow(config)

    recorder = _Recorder()
    _patch_engines(monkeypatch, recorder)
    orch.run_md_workflow(replace(config, resume=True))  # must not raise
    assert "PreparationEngine.prepare_apo" in recorder.calls
