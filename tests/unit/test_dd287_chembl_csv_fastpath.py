"""
DD-287: (1) the shipped chembl.yaml documented `chembl retrieve --config
chembl.yaml`, but the command takes the config positionally, so the first
thing a new user copies failed; (2) `output.format: [csv]` still ran RDKit
standardisation and 3D embedding of every retained molecule, so asking for
the activity table alone saved nothing.

Driven through the real CLI handler with `ChemblClient` mocked (no network),
the same pattern as test_dd260_chembl_allow_salts.py.
"""

from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

import pytest
import yaml

from dock2md.chembl_client import ChemblClient
from dock2md.cli import CLI
from dock2md.ligand_preparer import LigandPreparer

TEMPLATE_PATH = (
    Path(__file__).parent.parent.parent / "src" / "dock2md" / "templates" / "chembl.yaml"
)
_PARENT_SMILES = "CC(=O)OC1=CC=CC=C1C(=O)O"


def _retrieve(monkeypatch, tmp_path, capsys, formats):
    document = {
        "meta": {"version": 1},
        "target": {"chembl_id": "CHEMBL220"},
        "activity": {
            "types": ["IC50"], "relation": {"allowed": ["<="]},
            "threshold": {"value": 1000, "unit": "nM"},
        },
        "structure": {"require_structure": True},
        "output": {"format": formats, "directory": str(tmp_path / "out")},
    }
    config_path = tmp_path / "chembl.yaml"
    config_path.write_text(yaml.safe_dump(document))
    activities = [
        {"molecule_chembl_id": "CHEMBL_A", "activity_id": 1, "standard_type": "IC50",
         "standard_relation": "<=", "standard_value": 50, "standard_units": "nM"},
        {"molecule_chembl_id": "CHEMBL_B", "activity_id": 2, "standard_type": "IC50",
         "standard_relation": "<=", "standard_value": 80, "standard_units": "nM"},
    ]
    monkeypatch.setattr(ChemblClient, "fetch_target", lambda self, tid: {
        "target_chembl_id": "CHEMBL220", "pref_name": "Acetylcholinesterase",
        "organism": "Homo sapiens", "target_type": "SINGLE PROTEIN",
    })
    monkeypatch.setattr(ChemblClient, "fetch_status", lambda self: {
        "chembl_db_version": "ChEMBL_37", "chembl_release_date": "2024-01-01",
    })
    monkeypatch.setattr(ChemblClient, "iter_activities", lambda self, tid, **kw: iter(activities))
    monkeypatch.setattr(
        ChemblClient, "fetch_molecules",
        lambda self, ids, batch_size=50: {m: _PARENT_SMILES for m in ids},
    )
    prepared = {"n": 0}
    real_prepare = LigandPreparer.prepare

    def counting_prepare(self, candidate):
        prepared["n"] += 1
        return real_prepare(self, candidate)

    monkeypatch.setattr(LigandPreparer, "prepare", counting_prepare)

    assert CLI()._run_chembl_retrieve(argparse.Namespace(config=config_path, out_dir=None)) == 0
    out_dir = tmp_path / "out"
    provenance = json.loads((out_dir / "CHEMBL220_chembl_provenance.json").read_text())
    return prepared["n"], provenance, capsys.readouterr().out, out_dir


def test_csv_only_run_skips_3d_preparation_and_says_so(monkeypatch, tmp_path, capsys):
    n_prepared, provenance, out, out_dir = _retrieve(monkeypatch, tmp_path, capsys, ["csv"])

    assert n_prepared == 0
    assert provenance["molecules_missing_sdf_by_reason"] == {"sdf_not_requested": 2}
    assert provenance["molecules_with_sdf"] == 0
    assert "ligands with 3D SDF:   0 (sdf not requested -- 3D preparation skipped)" in out
    assert (out_dir / "CHEMBL220_chembl_metadata.csv").exists()
    assert not (out_dir / "CHEMBL220_chembl.sdf").exists()


def test_sdf_and_csv_run_still_prepares_every_molecule(monkeypatch, tmp_path, capsys):
    n_prepared, provenance, out, out_dir = _retrieve(monkeypatch, tmp_path, capsys, ["sdf", "csv"])

    assert n_prepared == 2
    assert provenance["molecules_with_sdf"] == 2
    assert "sdf_not_requested" not in provenance["molecules_missing_sdf_by_reason"]
    assert "ligands with 3D SDF:   2" in out
    assert (out_dir / "CHEMBL220_chembl.sdf").exists()


def test_csv_only_funnel_keeps_its_invariant(monkeypatch, tmp_path, capsys):
    _, provenance, _, _ = _retrieve(monkeypatch, tmp_path, capsys, ["csv"])
    missing = sum(provenance["molecules_missing_sdf_by_reason"].values())
    assert provenance["molecules_with_sdf"] == provenance["molecules_retained"] - missing


def test_shipped_template_documents_the_positional_invocation():
    header = TEMPLATE_PATH.read_text().splitlines()[:4]
    line = next(l for l in header if "dock2md chembl retrieve" in l)
    assert "--config" not in line

    command = re.search(r"dock2md (chembl retrieve \S+)", line).group(1).split()
    args = CLI().parser.parse_args(command)
    assert args.config == Path("chembl.yaml")


def test_the_old_config_flag_form_is_not_accepted():
    with pytest.raises(SystemExit):
        CLI().parser.parse_args(["chembl", "retrieve", "--config", "chembl.yaml"])


def test_shipped_template_explains_what_sdf_costs():
    text = TEMPLATE_PATH.read_text()
    assert "3D-embeds EVERY retained molecule" in text
    assert "[csv] alone" in text
