"""
DD-286: `chembl retrieve` prints an aggregate funnel (activities ->
qualifying -> retained -> SDF) with rejection reasons, and counts DD-045
salt rejections apart from other preparation failures, so a salt-form
active silently missing from the SDF (28% of a CHEMBL220 <=1 nM set) is
visible without reading one warning per molecule.

Driven through the real CLI handler and `load_chembl_config` with
`ChemblClient` mocked at the class level (no network), the same pattern as
test_dd260_chembl_allow_salts.py.
"""

from __future__ import annotations

import argparse
import json

import pytest
import yaml

from dock2md.chembl_client import ChemblClient
from dock2md.chembl_curation import ChemblFunnelCounts, format_funnel_summary
from dock2md.cli import CLI
from dock2md.exceptions import LigandPreparationError
from dock2md.ligand_preparer import LigandCandidate, LigandPreparer

_SALT_SMILES = "O=C([O-])c1ccccc1O.[Na+]"
_PARENT_SMILES = "CC(=O)OC1=CC=CC=C1C(=O)O"


def _config(tmp_path, allow_salts):
    document = {
        "meta": {"version": 1},
        "target": {"chembl_id": "CHEMBL220"},
        "activity": {
            "types": ["IC50"], "relation": {"allowed": ["<="]},
            "threshold": {"value": 1000, "unit": "nM"},
        },
        "structure": {"require_structure": True, "allow_salts": allow_salts},
        "output": {"format": ["sdf", "csv"], "directory": str(tmp_path / "out")},
    }
    path = tmp_path / "chembl.yaml"
    path.write_text(yaml.safe_dump(document))
    return path


def _retrieve(monkeypatch, tmp_path, capsys, allow_salts):
    activities = [
        {"molecule_chembl_id": "CHEMBL_SALT", "activity_id": 1, "standard_type": "IC50",
         "standard_relation": "<=", "standard_value": 50, "standard_units": "nM"},
        {"molecule_chembl_id": "CHEMBL_PARENT", "activity_id": 2, "standard_type": "IC50",
         "standard_relation": "<=", "standard_value": 80, "standard_units": "nM"},
        {"molecule_chembl_id": "CHEMBL_WEAK", "activity_id": 3, "standard_type": "IC50",
         "standard_relation": "<=", "standard_value": 90000, "standard_units": "nM"},
    ]
    structures = {
        "CHEMBL_SALT": _SALT_SMILES, "CHEMBL_PARENT": _PARENT_SMILES,
        "CHEMBL_WEAK": _PARENT_SMILES,
    }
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
        lambda self, ids, batch_size=50: {m: structures[m] for m in ids},
    )
    config_path = _config(tmp_path, allow_salts)
    assert CLI()._run_chembl_retrieve(argparse.Namespace(config=config_path, out_dir=None)) == 0
    provenance = json.loads((tmp_path / "out" / "CHEMBL220_chembl_provenance.json").read_text())
    return capsys.readouterr().out, provenance


def test_default_run_prints_the_aggregate_and_flags_the_salt(monkeypatch, tmp_path, capsys):
    out, provenance = _retrieve(monkeypatch, tmp_path, capsys, allow_salts=False)

    assert "summary: 3 activities -> 2 qualifying -> 2 molecules retained -> 1 with 3D SDF" in out
    assert "activity rejections: threshold_not_satisfied=1" in out
    assert "molecules without SDF: structure_preparation_failed=1 (of which salts: 1)" in out
    assert "WARNING: 1 retained molecule(s) are salts rejected by DD-045" in out
    assert "structure.allow_salts: true" in out
    assert provenance["molecules_salt_rejected"] == 1


def test_allow_salts_run_has_no_salt_count_and_no_warning(monkeypatch, tmp_path, capsys):
    out, provenance = _retrieve(monkeypatch, tmp_path, capsys, allow_salts=True)

    assert "summary: 3 activities -> 2 qualifying -> 2 molecules retained -> 2 with 3D SDF" in out
    assert "molecules without SDF" not in out
    assert "WARNING" not in out
    assert provenance["molecules_salt_rejected"] == 0


def test_salt_rejection_is_marked_without_changing_the_exception_type():
    # Run manifests record type(exc).__name__ (run_engine/pipeline.py), so
    # the marker must not be a subclass.
    candidate = LigandCandidate(
        identifier="NA_SALT", id_source="user_supplied",
        original_format="smiles", smiles=_SALT_SMILES,
    )
    with pytest.raises(LigandPreparationError) as excinfo:
        LigandPreparer().prepare(candidate)
    assert type(excinfo.value) is LigandPreparationError
    assert excinfo.value.salt_rejection is True


def test_other_preparation_failures_are_not_marked_as_salts():
    candidate = LigandCandidate(
        identifier="BAD", id_source="user_supplied",
        original_format="smiles", smiles="not-a-smiles",
    )
    with pytest.raises(LigandPreparationError) as excinfo:
        LigandPreparer().prepare(candidate)
    assert excinfo.value.salt_rejection is False


def test_format_funnel_summary_is_quiet_when_nothing_was_lost():
    funnel = ChemblFunnelCounts(
        activities_retrieved=4, activities_qualifying=4,
        molecules_considered=3, molecules_retained=3, molecules_with_sdf=3,
    )
    lines = format_funnel_summary(funnel, allow_salts=False)
    assert lines == [
        "  summary: 4 activities -> 4 qualifying -> 3 molecules retained -> 3 with 3D SDF"
    ]


def test_format_funnel_summary_lists_every_reason_sorted():
    funnel = ChemblFunnelCounts(
        activities_retrieved=10, activities_qualifying=6,
        activities_rejected_by_reason={"unsupported_unit:ug.mL-1": 1, "relation_not_allowed": 3},
        molecules_excluded_by_reason={"no_structure": 2},
    )
    text = "\n".join(format_funnel_summary(funnel, allow_salts=True))
    assert "relation_not_allowed=3, unsupported_unit:ug.mL-1=1" in text
    assert "molecules excluded: no_structure=2" in text
