"""
Offline unit tests for the `dock2md chembl retrieve`/`resolve-target`
CLI handlers (DD-161). Network access is mocked by monkeypatching
`ChemblClient`'s methods at the class level -- no real HTTP request is
ever made. Handlers are invoked directly with a hand-built
`argparse.Namespace`, the same pattern this test suite already uses
for other CLI handlers, rather than going through real argv parsing.
"""

from __future__ import annotations

import argparse
import csv
import json

import pytest
import yaml

from dock2md.chembl_client import ChemblClient
from dock2md.cli import CLI

_ASPIRIN_SMILES = "CC(=O)OC1=CC=CC=C1C(=O)O"


def _write_config(tmp_path, **overrides):
    document = {
        "meta": {"version": 1},
        "target": {"chembl_id": "CHEMBL220"},
        "activity": {
            "types": ["IC50"], "relation": {"allowed": ["<="]},
            "threshold": {"value": 1000, "unit": "nM"},
        },
        "structure": {"require_structure": True},
        "output": {"format": ["sdf", "csv"], "directory": str(tmp_path / "out")},
    }
    document["target"].update(overrides.pop("target", {}))
    document.update(overrides)
    path = tmp_path / "chembl.yaml"
    path.write_text(yaml.safe_dump(document))
    return path


def test_resolve_target_never_auto_selects_and_prints_every_candidate(monkeypatch, tmp_path, capsys):
    candidates = [
        {"target_chembl_id": "CHEMBL220", "pref_name": "AChE", "target_type": "SINGLE PROTEIN", "organism": "Homo sapiens"},
        {"target_chembl_id": "CHEMBL2074", "pref_name": "AChE complex", "target_type": "PROTEIN COMPLEX", "organism": "Homo sapiens"},
    ]
    monkeypatch.setattr(ChemblClient, "search_targets_by_uniprot", lambda self, accession: candidates)

    cli = CLI()
    args = argparse.Namespace(uniprot="P22303")
    return_code = cli._run_chembl_resolve_target(args)

    assert return_code == 0
    output = capsys.readouterr().out
    assert "CHEMBL220" in output
    assert "CHEMBL2074" in output
    assert "never selects a target automatically" in output


def test_resolve_target_no_candidates_returns_failure(monkeypatch, capsys):
    monkeypatch.setattr(ChemblClient, "search_targets_by_uniprot", lambda self, accession: [])
    cli = CLI()
    return_code = cli._run_chembl_resolve_target(argparse.Namespace(uniprot="Q00000"))
    assert return_code == 1
    assert "No ChEMBL target found" in capsys.readouterr().out


def test_retrieve_end_to_end_with_mocked_client(monkeypatch, tmp_path):
    config_path = _write_config(tmp_path)

    target_record = {
        "target_chembl_id": "CHEMBL220", "pref_name": "Acetylcholinesterase",
        "organism": "Homo sapiens", "target_type": "SINGLE PROTEIN",
    }
    activities = [
        {"molecule_chembl_id": "CHEMBL_A", "activity_id": 1, "standard_type": "IC50",
         "standard_relation": "<=", "standard_value": 50, "standard_units": "nM"},
        {"molecule_chembl_id": "CHEMBL_A", "activity_id": 2, "standard_type": "IC50",
         "standard_relation": "<=", "standard_value": 300, "standard_units": "nM"},
    ]
    status = {"chembl_db_version": "ChEMBL_37", "chembl_release_date": "2024-01-01"}

    monkeypatch.setattr(ChemblClient, "fetch_target", lambda self, target_chembl_id: target_record)
    monkeypatch.setattr(ChemblClient, "fetch_status", lambda self: status)
    monkeypatch.setattr(ChemblClient, "iter_activities", lambda self, target_chembl_id, **kw: iter(activities))
    monkeypatch.setattr(
        ChemblClient, "fetch_molecules",
        lambda self, ids, batch_size=50: {mol_id: _ASPIRIN_SMILES for mol_id in ids},
    )

    cli = CLI()
    args = argparse.Namespace(config=config_path, out_dir=None)
    return_code = cli._run_chembl_retrieve(args)
    assert return_code == 0

    out_dir = tmp_path / "out"
    sdf_path = out_dir / "CHEMBL220_chembl.sdf"
    csv_path = out_dir / "CHEMBL220_chembl_metadata.csv"
    provenance_path = out_dir / "CHEMBL220_chembl_provenance.json"
    assert sdf_path.exists()
    assert csv_path.exists()
    assert provenance_path.exists()

    with csv_path.open() as handle:
        rows = list(csv.DictReader(handle))
    assert len(rows) == 2  # both qualifying activities preserved, never collapsed
    assert {row["activity_id"] for row in rows} == {"1", "2"}

    provenance = json.loads(provenance_path.read_text())
    assert provenance["activities_qualifying"] == 2
    assert provenance["molecules_retained"] == 1
    assert provenance["chembl_db_version"] == "ChEMBL_37"


def test_retrieve_never_fetches_assays_when_confidence_filter_unset(monkeypatch, tmp_path):
    """DD-162 network-politeness invariant: no /assay fetch unless configured."""

    config_path = _write_config(tmp_path)

    target_record = {
        "target_chembl_id": "CHEMBL220", "pref_name": "Acetylcholinesterase",
        "organism": "Homo sapiens", "target_type": "SINGLE PROTEIN",
    }
    activities = [
        {"molecule_chembl_id": "CHEMBL_A", "activity_id": 1, "standard_type": "IC50",
         "standard_relation": "<=", "standard_value": 50, "standard_units": "nM",
         "assay_chembl_id": "CHEMBL_ASSAY1"},
    ]

    def fail_if_called(self, ids, batch_size=50):
        raise AssertionError("fetch_assays must not be called when assay.confidence_score_min is unset")

    monkeypatch.setattr(ChemblClient, "fetch_target", lambda self, target_chembl_id: target_record)
    monkeypatch.setattr(ChemblClient, "fetch_status", lambda self: {"chembl_db_version": "x", "chembl_release_date": "y"})
    monkeypatch.setattr(ChemblClient, "iter_activities", lambda self, target_chembl_id, **kw: iter(activities))
    monkeypatch.setattr(
        ChemblClient, "fetch_molecules",
        lambda self, ids, batch_size=50: {mol_id: _ASPIRIN_SMILES for mol_id in ids},
    )
    monkeypatch.setattr(ChemblClient, "fetch_assays", fail_if_called)

    cli = CLI()
    args = argparse.Namespace(config=config_path, out_dir=None)
    assert cli._run_chembl_retrieve(args) == 0


def test_retrieve_applies_assay_confidence_filter_end_to_end(monkeypatch, tmp_path):
    config_path = _write_config(tmp_path, assay={"confidence_score_min": 7})

    target_record = {
        "target_chembl_id": "CHEMBL220", "pref_name": "Acetylcholinesterase",
        "organism": "Homo sapiens", "target_type": "SINGLE PROTEIN",
    }
    activities = [
        {"molecule_chembl_id": "CHEMBL_A", "activity_id": 1, "standard_type": "IC50",
         "standard_relation": "<=", "standard_value": 50, "standard_units": "nM",
         "assay_chembl_id": "CHEMBL_ASSAY_HIGH"},
        {"molecule_chembl_id": "CHEMBL_B", "activity_id": 2, "standard_type": "IC50",
         "standard_relation": "<=", "standard_value": 50, "standard_units": "nM",
         "assay_chembl_id": "CHEMBL_ASSAY_LOW"},
    ]

    monkeypatch.setattr(ChemblClient, "fetch_target", lambda self, target_chembl_id: target_record)
    monkeypatch.setattr(ChemblClient, "fetch_status", lambda self: {"chembl_db_version": "x", "chembl_release_date": "y"})
    monkeypatch.setattr(ChemblClient, "iter_activities", lambda self, target_chembl_id, **kw: iter(activities))
    monkeypatch.setattr(
        ChemblClient, "fetch_molecules",
        lambda self, ids, batch_size=50: {mol_id: _ASPIRIN_SMILES for mol_id in ids},
    )
    monkeypatch.setattr(
        ChemblClient, "fetch_assays",
        lambda self, ids, batch_size=50: {"CHEMBL_ASSAY_HIGH": 9.0, "CHEMBL_ASSAY_LOW": 3.0},
    )

    cli = CLI()
    args = argparse.Namespace(config=config_path, out_dir=None)
    assert cli._run_chembl_retrieve(args) == 0

    csv_path = tmp_path / "out" / "CHEMBL220_chembl_metadata.csv"
    with csv_path.open() as handle:
        rows = list(csv.DictReader(handle))
    assert {row["molecule_chembl_id"] for row in rows} == {"CHEMBL_A"}


def test_retrieve_refuses_on_target_identity_mismatch(monkeypatch, tmp_path):
    config_path = _write_config(tmp_path, target={"organism": "Homo sapiens"})

    monkeypatch.setattr(
        ChemblClient, "fetch_target",
        lambda self, target_chembl_id: {"organism": "Rattus norvegicus", "target_type": "SINGLE PROTEIN", "pref_name": "x"},
    )

    from dock2md.exceptions import ChemblError

    cli = CLI()
    args = argparse.Namespace(config=config_path, out_dir=None)
    with pytest.raises(ChemblError):
        cli._run_chembl_retrieve(args)
