"""
DD-291 (Colab F-28): `activity.pchembl.minimum` is sent to ChEMBL as
`pchembl_value__gte`, and ChEMBL computes pChEMBL only for "=" values. A
"<"/"<=" record is therefore dropped on ChEMBL's side before the relation rule
runs, uncounted. The combination is refused at config-read time, and a run that
does use the pre-filter says so in its provenance and its summary.

Everything goes through the real `chembl retrieve` handler with a mocked
client; no network.
"""

from __future__ import annotations

import argparse
import json

import pytest
import yaml

from dock2md.chembl_client import ChemblClient
from dock2md.cli import CLI

_TARGET = {
    "target_chembl_id": "CHEMBL220", "pref_name": "Acetylcholinesterase",
    "organism": "Homo sapiens", "target_type": "SINGLE PROTEIN",
}
_RECORD = {
    "activity_id": 1, "molecule_chembl_id": "M_ACTIVE", "standard_type": "IC50",
    "standard_relation": "=", "standard_value": "100", "standard_units": "nM",
    "pchembl_value": "7.0", "assay_chembl_id": "A1", "target_chembl_id": "CHEMBL220",
    "data_validity_comment": None, "potential_duplicate": 0, "standard_flag": 1,
}


def _write_config(tmp_path, relation, pchembl):
    document = {
        "meta": {"version": 1},
        "target": {"chembl_id": "CHEMBL220"},
        "activity": {
            "types": ["IC50"], "relation": {"allowed": relation},
            "threshold": {"value": 1000, "unit": "nM"},
        },
        "structure": {"require_structure": True},
        "output": {"format": ["csv"], "directory": str(tmp_path / "out")},
    }
    if pchembl is not None:
        document["activity"]["pchembl"] = {"minimum": pchembl}
    path = tmp_path / "chembl.yaml"
    path.write_text(yaml.safe_dump(document))
    return path


def _run(monkeypatch, config_path):
    calls = []

    def iter_activities(self, target, **kwargs):
        calls.append(kwargs)
        return iter([_RECORD])

    monkeypatch.setattr(ChemblClient, "fetch_target", lambda self, tid: _TARGET)
    monkeypatch.setattr(ChemblClient, "fetch_status", lambda self: {
        "chembl_db_version": "ChEMBL_37", "chembl_release_date": "2024-01-01",
    })
    monkeypatch.setattr(ChemblClient, "iter_activities", iter_activities)
    monkeypatch.setattr(
        ChemblClient, "fetch_molecules", lambda self, ids, batch_size=50: {m: "CCO" for m in ids},
    )
    code = CLI()._run_chembl_retrieve(argparse.Namespace(config=config_path, out_dir=None))
    return code, calls


@pytest.mark.parametrize("relation", [["<="], ["<"], ["=", "<", "<="]])
def test_a_qualified_relation_with_a_pchembl_minimum_is_refused_before_any_request(
    monkeypatch, tmp_path, capsys, relation,
):
    config_path = _write_config(tmp_path, relation, 5.0)
    with pytest.raises(SystemExit) as excinfo:
        _run(monkeypatch, config_path)
    assert excinfo.value.code == 2
    err = capsys.readouterr().err
    assert "chembl config:" in err and "activity.pchembl.minimum" in err
    assert "remove 'activity.pchembl'" in err and "['=']" in err


def test_exact_only_with_a_pchembl_minimum_runs_and_records_the_server_side_prefilter(
    monkeypatch, tmp_path, capsys,
):
    code, calls = _run(monkeypatch, _write_config(tmp_path, ["="], 5.0))
    assert code == 0
    assert calls[0]["pchembl_minimum"] == 5.0
    assert calls[0]["standard_relations"] == ("=",)

    printed = capsys.readouterr().out
    assert "pChEMBL >= 5: applied server-side by ChEMBL" in printed

    provenance = json.loads((tmp_path / "out" / "CHEMBL220_chembl_provenance.json").read_text())
    assert provenance["pchembl_minimum"] == 5.0
    assert "applied server-side by ChEMBL" in provenance["pchembl_prefilter"]
    assert "not counted in the funnel" in provenance["pchembl_prefilter"]


def test_qualified_relations_without_a_pchembl_minimum_run_and_record_no_prefilter(
    monkeypatch, tmp_path, capsys,
):
    code, calls = _run(monkeypatch, _write_config(tmp_path, ["=", "<", "<="], None))
    assert code == 0
    assert "pchembl_minimum" not in calls[0] or calls[0]["pchembl_minimum"] is None
    assert "applied server-side" not in capsys.readouterr().out
    provenance = json.loads((tmp_path / "out" / "CHEMBL220_chembl_provenance.json").read_text())
    assert "pchembl_prefilter" not in provenance
