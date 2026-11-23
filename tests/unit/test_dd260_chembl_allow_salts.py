"""
DD-260 (colab FINDINGS F-26): `chembl retrieve` rejected every salt-form
active and its warning advised `allow_salts=True`, which `chembl.yaml`
did not accept. `structure.allow_salts` now opts into DD-045's
largest-fragment policy, the choice is recorded in the provenance JSON,
and the rejection names the option the current command accepts.

`chembl retrieve` is driven through the real CLI handler and the real
`load_chembl_config`, with `ChemblClient` mocked at the class level (no
network), the same pattern as test_chembl_cli.py.
"""

from __future__ import annotations

import argparse
import json
import logging
from pathlib import Path

import pytest
import yaml

from dock2md.chembl_client import ChemblClient
from dock2md.chembl_config import ChemblConfigError, load_chembl_config
from dock2md.cli import CLI
from dock2md.exceptions import LigandPreparationError
from dock2md.ligand_preparer import LigandCandidate, LigandPreparer

TEMPLATE_PATH = (
    Path(__file__).parent.parent.parent / "src" / "dock2md" / "templates" / "chembl.yaml"
)

# Sodium salicylate as ChEMBL records a salt form: two fragments.
_SALT_SMILES = "O=C([O-])c1ccccc1O.[Na+]"
_PARENT_SMILES = "CC(=O)OC1=CC=CC=C1C(=O)O"


def _write_config(tmp_path, structure):
    document = {
        "meta": {"version": 1},
        "target": {"chembl_id": "CHEMBL220"},
        "activity": {
            "types": ["IC50"], "relation": {"allowed": ["<="]},
            "threshold": {"value": 1000, "unit": "nM"},
        },
        "structure": structure,
        "output": {"format": ["sdf", "csv"], "directory": str(tmp_path / "out")},
    }
    path = tmp_path / "chembl.yaml"
    path.write_text(yaml.safe_dump(document))
    return path


def _retrieve(monkeypatch, tmp_path, config_path):
    target_record = {
        "target_chembl_id": "CHEMBL220", "pref_name": "Acetylcholinesterase",
        "organism": "Homo sapiens", "target_type": "SINGLE PROTEIN",
    }
    activities = [
        {"molecule_chembl_id": "CHEMBL_SALT", "activity_id": 1, "standard_type": "IC50",
         "standard_relation": "<=", "standard_value": 50, "standard_units": "nM"},
        {"molecule_chembl_id": "CHEMBL_PARENT", "activity_id": 2, "standard_type": "IC50",
         "standard_relation": "<=", "standard_value": 80, "standard_units": "nM"},
    ]
    structures = {"CHEMBL_SALT": _SALT_SMILES, "CHEMBL_PARENT": _PARENT_SMILES}
    monkeypatch.setattr(ChemblClient, "fetch_target", lambda self, target_chembl_id: target_record)
    monkeypatch.setattr(
        ChemblClient, "fetch_status",
        lambda self: {"chembl_db_version": "ChEMBL_37", "chembl_release_date": "2024-01-01"},
    )
    monkeypatch.setattr(ChemblClient, "iter_activities", lambda self, target_chembl_id, **kw: iter(activities))
    monkeypatch.setattr(
        ChemblClient, "fetch_molecules",
        lambda self, ids, batch_size=50: {mol_id: structures[mol_id] for mol_id in ids},
    )

    return_code = CLI()._run_chembl_retrieve(argparse.Namespace(config=config_path, out_dir=None))
    assert return_code == 0
    out_dir = tmp_path / "out"
    provenance = json.loads((out_dir / "CHEMBL220_chembl_provenance.json").read_text())
    sdf_text = (out_dir / "CHEMBL220_chembl.sdf").read_text()
    return provenance, sdf_text


# ==========================================================
# Config loading
# ==========================================================


def test_shipped_template_declares_allow_salts_false(tmp_path):
    path = tmp_path / "chembl.yaml"
    path.write_text(TEMPLATE_PATH.read_text().replace("CHEMBL***", "CHEMBL220"))
    raw = yaml.safe_load(path.read_text())
    assert raw["structure"]["allow_salts"] is False

    config = load_chembl_config(path)
    assert config.allow_salts is False


def test_allow_salts_defaults_to_false_when_omitted(tmp_path):
    config = load_chembl_config(_write_config(tmp_path, {"require_structure": True}))
    assert config.allow_salts is False


def test_allow_salts_must_be_a_bool(tmp_path):
    path = _write_config(tmp_path, {"require_structure": True, "allow_salts": "yes"})
    with pytest.raises(ChemblConfigError, match="structure.allow_salts"):
        load_chembl_config(path)


# ==========================================================
# chembl retrieve, both settings
# ==========================================================


def test_default_rejects_salt_and_names_the_chembl_option(monkeypatch, tmp_path, caplog):
    config_path = _write_config(tmp_path, {"require_structure": True})
    with caplog.at_level(logging.WARNING, logger="dock2md.chembl_curation"):
        provenance, sdf_text = _retrieve(monkeypatch, tmp_path, config_path)

    assert provenance["allow_salts"] is False
    assert provenance["molecules_with_sdf"] == 1
    assert provenance["molecules_missing_sdf_by_reason"] == {"structure_preparation_failed": 1}
    assert "CHEMBL_SALT" not in sdf_text

    warnings = [r.getMessage() for r in caplog.records if "CHEMBL_SALT" in r.getMessage()]
    assert len(warnings) == 1
    assert "structure.allow_salts: true" in warnings[0]
    assert "allow_salts=True" not in warnings[0]


def test_allow_salts_true_keeps_largest_fragment_and_records_it(monkeypatch, tmp_path):
    config_path = _write_config(tmp_path, {"require_structure": True, "allow_salts": True})
    provenance, sdf_text = _retrieve(monkeypatch, tmp_path, config_path)

    assert provenance["allow_salts"] is True
    assert provenance["molecules_with_sdf"] == 2
    assert provenance.get("molecules_missing_sdf_by_reason", {}) == {}
    assert "CHEMBL_SALT" in sdf_text
    assert "Na" not in sdf_text.split("CHEMBL_SALT", 1)[1].split("$$$$", 1)[0]


# ==========================================================
# The hint is caller-supplied
# ==========================================================


def _salt_candidate():
    return LigandCandidate(
        identifier="salt", id_source="synthetic_row_index",
        original_format="smiles", smiles="CC(=O)[O-].[Na+]",
    )


def test_run_engine_hint_names_the_dock_run_flag():
    from dock2md.ligand_preparer import RUN_ENGINE_SALT_OPTION_HINT

    preparer = LigandPreparer(n_conformers=1, salt_option_hint=RUN_ENGINE_SALT_OPTION_HINT)
    with pytest.raises(LigandPreparationError) as excinfo:
        preparer.prepare(_salt_candidate())
    assert "--allow-salts" in str(excinfo.value)
    assert "ligand_preparation.allow_salts: true" in str(excinfo.value)


def test_run_engine_constructs_its_preparers_with_the_run_engine_hint():
    import inspect

    from dock2md.run_engine import coordinator, workers

    for module in (coordinator, workers):
        source = inspect.getsource(module)
        assert source.count("LigandPreparer(") == source.count(
            "salt_option_hint=RUN_ENGINE_SALT_OPTION_HINT"
        ), module.__name__
