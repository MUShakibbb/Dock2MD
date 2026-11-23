"""
DD-288: `chembl.yaml`'s opt-in `inactivity:` block retrieves MEASURED
inactives as their own concept (not a relation symbol on `activity`), with
an explicit discordance rule and no effect on the actives.

Config and curation are exercised directly; `chembl retrieve` is driven
through the real CLI handler with `ChemblClient` mocked (no network), as in
test_dd260_chembl_allow_salts.py.
"""

from __future__ import annotations

import argparse
import copy
import csv
import json
from pathlib import Path

import pytest
import yaml

from dock2md.chembl_client import ChemblClient
from dock2md.chembl_config import ChemblConfigError, load_chembl_config
from dock2md.chembl_curation import (
    curate_activities,
    curate_inactives,
    qualifying_active_activity_ids,
)
from dock2md.cli import CLI
from dock2md.exceptions import ChemblError

TEMPLATE_PATH = (
    Path(__file__).parent.parent.parent / "src" / "dock2md" / "templates" / "chembl.yaml"
)
_PARENT = "CC(=O)OC1=CC=CC=C1C(=O)O"
_OTHER = "c1ccccc1O"
_TARGET = {
    "target_chembl_id": "CHEMBL220", "pref_name": "Acetylcholinesterase",
    "organism": "Homo sapiens", "target_type": "SINGLE PROTEIN",
}


def _document(tmp_path, inactivity=None, formats=("sdf", "csv")):
    document = {
        "meta": {"version": 1},
        "target": {"chembl_id": "CHEMBL220"},
        "activity": {
            "types": ["IC50"], "relation": {"allowed": ["<=", "="]},
            "threshold": {"value": 1000, "unit": "nM"},
        },
        "structure": {"require_structure": True},
        "output": {"format": list(formats), "directory": str(tmp_path / "out")},
    }
    if inactivity is not None:
        document["inactivity"] = inactivity
    return document


def _write(tmp_path, document):
    path = tmp_path / "chembl.yaml"
    path.write_text(yaml.safe_dump(document))
    return path


_ENABLED = {
    "enabled": True,
    "relation": {"allowed": [">", ">=", "="]},
    "threshold": {"value": 10, "unit": "uM"},
    "discordant": "exclude_from_inactives",
}


def _config(tmp_path, inactivity=_ENABLED, **kwargs):
    return load_chembl_config(_write(tmp_path, _document(tmp_path, inactivity, **kwargs)))


def _rec(mol, activity_id, relation, value, units="nM", **extra):
    return {
        "molecule_chembl_id": mol, "activity_id": activity_id, "standard_type": "IC50",
        "standard_relation": relation, "standard_value": value, "standard_units": units,
        **extra,
    }


# ==========================================================
# Config
# ==========================================================


def test_absent_and_disabled_are_the_same_no_op(tmp_path):
    absent = _config(tmp_path, inactivity=None)
    disabled = _config(tmp_path, inactivity={"enabled": False})
    for config in (absent, disabled):
        assert config.inactivity_enabled is False
        assert config.inactive_relation_allowed == frozenset()
        assert config.inactive_threshold_value is None


def test_enabled_section_is_parsed(tmp_path):
    config = _config(tmp_path)
    assert config.inactivity_enabled is True
    assert config.inactive_relation_allowed == frozenset({">", ">=", "="})
    assert (config.inactive_threshold_value, config.inactive_threshold_unit) == (10, "uM")


@pytest.mark.parametrize("bad", ["<", "<="])
def test_upper_bound_relations_cannot_establish_inactivity(tmp_path, bad):
    section = {**_ENABLED, "relation": {"allowed": [">", bad]}}
    with pytest.raises(ChemblConfigError, match="can never establish"):
        _config(tmp_path, section)


@pytest.mark.parametrize("missing", ["relation", "threshold", "discordant"])
def test_enabled_requires_relation_and_threshold_with_no_default(tmp_path, missing):
    section = {k: v for k, v in _ENABLED.items() if k != missing}
    with pytest.raises(ChemblConfigError, match=f"inactivity.{missing}"):
        _config(tmp_path, section)


def test_discordant_mode_is_required_and_validated(tmp_path):
    for mode in ("exclude_from_inactives", "exclude_from_both"):
        assert _config(tmp_path, {**_ENABLED, "discordant": mode}).inactive_discordant == mode
    with pytest.raises(ChemblConfigError, match="must be one of"):
        _config(tmp_path, {**_ENABLED, "discordant": "keep_both"})
    # not needed (and not validated) while the block is disabled
    assert _config(tmp_path, {"enabled": False}).inactive_discordant is None


def test_inactive_threshold_below_the_active_one_is_refused(tmp_path):
    section = {**_ENABLED, "threshold": {"value": 500, "unit": "nM"}}  # active is 1000 nM
    with pytest.raises(ChemblConfigError, match="at or above"):
        _config(tmp_path, section)


def test_inactive_threshold_equal_to_the_active_one_is_allowed(tmp_path):
    section = {**_ENABLED, "threshold": {"value": 1, "unit": "uM"}}
    assert _config(tmp_path, section).inactivity_enabled is True


def test_unknown_inactivity_key_and_bad_unit_are_refused(tmp_path):
    with pytest.raises(ChemblConfigError, match="Unknown key"):
        _config(tmp_path, {**_ENABLED, "pchembl": {"minimum": 5}})
    with pytest.raises(ChemblConfigError, match="supported unit"):
        _config(tmp_path, {**_ENABLED, "threshold": {"value": 10, "unit": "furlong"}})


def test_lower_bound_in_activity_relation_now_points_at_inactivity(tmp_path):
    document = _document(tmp_path)
    document["activity"]["relation"]["allowed"] = [">"]
    with pytest.raises(ChemblConfigError, match="inactivity:"):
        load_chembl_config(_write(tmp_path, document))


def test_shipped_template_loads_with_inactivity_off(tmp_path):
    path = tmp_path / "chembl.yaml"
    path.write_text(TEMPLATE_PATH.read_text().replace("CHEMBL***", "CHEMBL220"))
    raw = yaml.safe_load(path.read_text())
    assert raw["inactivity"]["enabled"] is False
    assert load_chembl_config(path).inactivity_enabled is False

    # ...and its documented values are themselves valid when switched on.
    raw["inactivity"]["enabled"] = True
    path.write_text(yaml.safe_dump(raw))
    assert load_chembl_config(path).inactive_threshold_value == 10000


# ==========================================================
# Curation rules
# ==========================================================


def _curate(tmp_path, records, structures=None, **kwargs):
    config = _config(tmp_path, **kwargs)
    structures = structures or {r["molecule_chembl_id"]: _PARENT for r in records}
    actives = curate_activities(records, _TARGET, config, structures)
    inactives = curate_inactives(
        records, _TARGET, config, structures, None, qualifying_active_activity_ids(records, config),
    )
    return actives, inactives


def _ids(result):
    return sorted({row.molecule_chembl_id for row in result.metadata_rows})


def test_gt_at_or_above_cutoff_and_exact_high_value_are_inactive(tmp_path):
    actives, inactives = _curate(tmp_path, [
        _rec("M_GT", 1, ">", 10000),
        _rec("M_EQ", 2, "=", 50000),
        _rec("M_GE", 3, ">=", 20, units="uM"),
    ])
    assert _ids(inactives) == ["M_EQ", "M_GE", "M_GT"]
    assert _ids(actives) == []
    assert inactives.funnel.molecules_considered == 3


def test_gt_below_cutoff_and_gap_zone_are_neither_set(tmp_path):
    actives, inactives = _curate(tmp_path, [
        _rec("M_LOW_GT", 1, ">", 5000),   # cannot show it reached 10 uM
        _rec("M_GAP", 2, "=", 5000),      # between 1 uM and 10 uM
    ])
    assert _ids(inactives) == [] and _ids(actives) == []
    assert inactives.funnel.activities_rejected_by_reason == {"threshold_not_satisfied": 2}


def test_contradicting_measurement_excludes_the_molecule(tmp_path):
    actives, inactives = _curate(tmp_path, [
        _rec("M_X", 1, ">", 10000),
        _rec("M_X", 2, "=", 5000),   # established BELOW the inactive cutoff (not active)
    ])
    assert _ids(inactives) == []
    assert inactives.funnel.molecules_excluded_by_reason == {"inconsistent_measurements": 1}
    assert inactives.discordant == []


def test_strict_less_than_at_the_cutoff_contradicts_but_less_equal_does_not(tmp_path):
    _, strict = _curate(tmp_path, [_rec("M_A", 1, ">", 10000), _rec("M_A", 2, "<", 10000)])
    _, loose = _curate(tmp_path, [_rec("M_B", 1, ">", 10000), _rec("M_B", 2, "<=", 10000)])
    assert _ids(strict) == [] and _ids(loose) == ["M_B"]


def test_active_and_inactive_is_discordant_and_the_actives_are_unchanged(tmp_path):
    records = [
        _rec("M_BOTH", 1, "=", 500),        # active
        _rec("M_BOTH", 2, ">", 10000),      # ...and inactive-qualifying elsewhere
        _rec("M_ACTIVE", 3, "=", 300),
        _rec("M_INACTIVE", 4, ">", 10000),
    ]
    config = _config(tmp_path)
    structures = {r["molecule_chembl_id"]: _PARENT for r in records}
    actives_alone = curate_activities(records, _TARGET, config, structures)
    actives, inactives = _curate(tmp_path, records)

    assert _ids(inactives) == ["M_INACTIVE"]
    assert _ids(actives) == ["M_ACTIVE", "M_BOTH"]
    assert [r.as_row() for r in actives.metadata_rows] == [r.as_row() for r in actives_alone.metadata_rows]
    assert inactives.discordant == [{
        "molecule_chembl_id": "M_BOTH", "active_activity_ids": "1", "inactive_activity_ids": "2",
    }]
    assert inactives.funnel.molecules_excluded_by_reason == {"discordant": 1}


def test_inactive_funnel_invariant_holds(tmp_path):
    _, inactives = _curate(tmp_path, [
        _rec("M_OK", 1, ">", 10000),
        _rec("M_BOTH", 2, "=", 500), _rec("M_BOTH", 3, ">", 10000),
        _rec("M_BAD", 4, ">", 10000), _rec("M_BAD", 5, "=", 5000),
        _rec("M_NOSTRUCT", 6, ">", 10000),
    ], structures={"M_OK": _PARENT, "M_BOTH": _OTHER, "M_BAD": _OTHER, "M_NOSTRUCT": None})
    f = inactives.funnel
    assert f.molecules_considered == f.molecules_retained + sum(f.molecules_excluded_by_reason.values())
    assert f.molecules_excluded_by_reason == {
        "discordant": 1, "inconsistent_measurements": 1, "no_structure": 1,
    }


def test_pchembl_minimum_does_not_apply_to_inactives(tmp_path):
    document = _document(tmp_path, _ENABLED)
    document["activity"]["pchembl"] = {"minimum": 6.0}
    document["activity"]["relation"] = {"allowed": ["="]}  # F-28: pChEMBL exists only for "="
    config = load_chembl_config(_write(tmp_path, document))
    record = _rec("M_GT", 1, ">", 10000)  # a ">" record never carries a pChEMBL value
    inactives = curate_inactives(
        [record], _TARGET, config, {"M_GT": _PARENT}, None,
        qualifying_active_activity_ids([record], config),
    )
    assert _ids(inactives) == ["M_GT"]


def test_shared_quality_and_assay_filters_apply_to_inactives(tmp_path):
    document = _document(tmp_path, _ENABLED)
    document["quality"] = {"exclude_invalid": True}
    config = load_chembl_config(_write(tmp_path, document))
    record = _rec("M_BAD", 1, ">", 10000, data_validity_comment="Outside typical range")
    inactives = curate_inactives(
        [record], _TARGET, config, {"M_BAD": _PARENT}, None,
        qualifying_active_activity_ids([record], config),
    )
    assert _ids(inactives) == []
    assert inactives.funnel.activities_rejected_by_reason == {"invalid_data_quality": 1}


# ==========================================================
# CLI
# ==========================================================

_MEASUREMENTS = [
    _rec("M_ACTIVE", 1, "=", 300),
    _rec("M_BOTH", 2, "=", 500),
    _rec("M_BOTH", 3, ">", 10000),
    _rec("M_INACTIVE", 4, ">", 10000),
    _rec("M_INACTIVE_2", 5, "=", 60000),
]
_STRUCTURES = {
    "M_ACTIVE": _PARENT, "M_BOTH": _OTHER, "M_INACTIVE": "CCO", "M_INACTIVE_2": "CCN",
}


def _retrieve(monkeypatch, tmp_path, inactivity, formats=("sdf", "csv")):
    config_path = _write(tmp_path, _document(tmp_path, inactivity, formats))
    calls = []

    def iter_activities(self, target, **kwargs):
        calls.append(kwargs)
        records = _MEASUREMENTS
        if kwargs.get("standard_relations"):
            records = [r for r in records if r["standard_relation"] in kwargs["standard_relations"]]
        return iter(records)

    fetched = []
    monkeypatch.setattr(ChemblClient, "fetch_target", lambda self, tid: _TARGET)
    monkeypatch.setattr(ChemblClient, "fetch_status", lambda self: {
        "chembl_db_version": "ChEMBL_37", "chembl_release_date": "2024-01-01",
    })
    monkeypatch.setattr(ChemblClient, "iter_activities", iter_activities)

    def fetch_molecules(self, ids, batch_size=50):
        fetched.append(list(ids))
        return {m: _STRUCTURES[m] for m in ids}

    monkeypatch.setattr(ChemblClient, "fetch_molecules", fetch_molecules)
    assert CLI()._run_chembl_retrieve(argparse.Namespace(config=config_path, out_dir=None)) == 0
    return tmp_path / "out", calls, fetched


def _snapshot(out_dir):
    return {
        name: (out_dir / f"CHEMBL220_{name}").read_bytes()
        for name in ("chembl.sdf", "chembl_metadata.csv")
    }


def test_actives_outputs_are_byte_identical_with_and_without_inactivity(monkeypatch, tmp_path):
    off_dir = tmp_path / "off"; off_dir.mkdir()
    on_dir = tmp_path / "on"; on_dir.mkdir()
    off_out, _, _ = _retrieve(monkeypatch, off_dir, None)
    on_out, _, _ = _retrieve(monkeypatch, on_dir, _ENABLED)
    assert _snapshot(off_out) == _snapshot(on_out)


def test_disabled_writes_no_inactive_files_and_no_provenance_key(monkeypatch, tmp_path):
    out, calls, _ = _retrieve(monkeypatch, tmp_path, {"enabled": False})
    assert sorted(p.name for p in out.iterdir()) == [
        "CHEMBL220_chembl.sdf", "CHEMBL220_chembl_metadata.csv", "CHEMBL220_chembl_provenance.json",
    ]
    assert len(calls) == 1  # no second query
    assert "inactivity" not in json.loads((out / "CHEMBL220_chembl_provenance.json").read_text())


def test_enabled_writes_inactive_and_discordant_files(monkeypatch, tmp_path, capsys):
    out, calls, fetched = _retrieve(monkeypatch, tmp_path, _ENABLED)

    # a second, UNFILTERED query
    assert len(calls) == 2
    assert calls[1] == {"standard_types": ("IC50",)}
    assert "standard_relations" in calls[0] and "pchembl_minimum" in calls[0]

    rows = list(csv.DictReader((out / "CHEMBL220_chembl_inactives_metadata.csv").open()))
    assert sorted({r["molecule_chembl_id"] for r in rows}) == ["M_INACTIVE", "M_INACTIVE_2"]
    assert {r["activity_relation"] for r in rows} == {">", "="}
    assert "$$$$" in (out / "CHEMBL220_chembl_inactives.sdf").read_text()

    discordant = list(csv.DictReader((out / "CHEMBL220_chembl_discordant.csv").open()))
    assert discordant == [{
        "molecule_chembl_id": "M_BOTH", "active_activity_ids": "2", "inactive_activity_ids": "3",
    }]

    provenance = json.loads((out / "CHEMBL220_chembl_provenance.json").read_text())
    block = provenance["inactivity"]
    assert block["threshold_value"] == 10 and block["threshold_unit"] == "uM"
    assert block["molecules_retained"] == 2 and block["discordant_molecules"] == 1
    assert block["molecules_excluded_by_reason"] == {"discordant": 1}
    assert block["discordant"] == "exclude_from_inactives"

    printed = capsys.readouterr().out
    assert "inactives (measured >= 10 uM):" in printed
    assert "discordant (also active; excluded from inactives only): 1" in printed

    # structures were fetched once, for every molecule that can appear in an output
    assert len(fetched) == 1
    assert set(fetched[0]) == {"M_ACTIVE", "M_BOTH", "M_INACTIVE", "M_INACTIVE_2"}


def test_csv_only_inactivity_skips_3d_and_sdf(monkeypatch, tmp_path):
    out, _, _ = _retrieve(monkeypatch, tmp_path, _ENABLED, formats=("csv",))
    assert not (out / "CHEMBL220_chembl_inactives.sdf").exists()
    assert (out / "CHEMBL220_chembl_inactives_metadata.csv").exists()
    provenance = json.loads((out / "CHEMBL220_chembl_provenance.json").read_text())
    assert provenance["inactivity"]["molecules_missing_sdf_by_reason"] == {"sdf_not_requested": 2}


def test_inactivity_output_format_defaults_to_inheriting_output_format(tmp_path):
    config = _config(tmp_path)
    assert config.inactive_output_formats is None
    assert config.effective_inactive_output_formats == ("sdf", "csv")


def test_inactivity_output_format_is_parsed_and_overrides(tmp_path):
    config = _config(tmp_path, {**_ENABLED, "output": {"format": ["csv"]}})
    assert config.inactive_output_formats == ("csv",)
    assert config.effective_inactive_output_formats == ("csv",)
    assert config.output_formats == ("sdf", "csv")


@pytest.mark.parametrize("bad, fragment", [
    ({}, "inactivity.output.format' is required"),
    ({"format": ["pdb"]}, "unsupported"),
    ({"format": "csv"}, "inactivity.output.format"),
    ({"format": ["csv"], "directory": "x"}, "inactivity.output"),
])
def test_inactivity_output_format_is_validated(tmp_path, bad, fragment):
    with pytest.raises(ChemblConfigError, match=fragment):
        _config(tmp_path, {**_ENABLED, "output": bad})


def test_csv_only_inactives_alongside_sdf_actives_skip_inactive_3d(monkeypatch, tmp_path):
    out, _, _ = _retrieve(
        monkeypatch, tmp_path, {**_ENABLED, "output": {"format": ["csv"]}},
        formats=("sdf", "csv"),
    )
    # actives keep their SDF; the inactives are labels only
    assert "$$$$" in (out / "CHEMBL220_chembl.sdf").read_text()
    assert not (out / "CHEMBL220_chembl_inactives.sdf").exists()
    assert (out / "CHEMBL220_chembl_inactives_metadata.csv").exists()
    block = json.loads((out / "CHEMBL220_chembl_provenance.json").read_text())["inactivity"]
    assert block["molecules_missing_sdf_by_reason"] == {"sdf_not_requested": 2}
    assert block["molecules_with_sdf"] == 0
    assert block["output_formats"] == ["csv"]


def test_sdf_only_inactives_alongside_csv_only_actives(monkeypatch, tmp_path):
    out, _, _ = _retrieve(
        monkeypatch, tmp_path, {**_ENABLED, "output": {"format": ["sdf"]}},
        formats=("csv",),
    )
    assert not (out / "CHEMBL220_chembl.sdf").exists()
    assert "$$$$" in (out / "CHEMBL220_chembl_inactives.sdf").read_text()
    assert not (out / "CHEMBL220_chembl_inactives_metadata.csv").exists()
    block = json.loads((out / "CHEMBL220_chembl_provenance.json").read_text())["inactivity"]
    assert block["molecules_with_sdf"] == 2
    assert block["output_formats"] == ["sdf"]


def test_provenance_records_the_inherited_inactive_formats(monkeypatch, tmp_path):
    out, _, _ = _retrieve(monkeypatch, tmp_path, _ENABLED)
    block = json.loads((out / "CHEMBL220_chembl_provenance.json").read_text())["inactivity"]
    assert block["output_formats"] == ["sdf", "csv"]


def test_exclude_from_both_removes_the_discordant_compound_from_the_actives_too(monkeypatch, tmp_path, capsys):
    section = {**_ENABLED, "discordant": "exclude_from_both"}
    out, _, fetched = _retrieve(monkeypatch, tmp_path, section)

    actives = list(csv.DictReader((out / "CHEMBL220_chembl_metadata.csv").open()))
    assert sorted({r["molecule_chembl_id"] for r in actives}) == ["M_ACTIVE"]   # M_BOTH is gone
    inactives = list(csv.DictReader((out / "CHEMBL220_chembl_inactives_metadata.csv").open()))
    assert sorted({r["molecule_chembl_id"] for r in inactives}) == ["M_INACTIVE", "M_INACTIVE_2"]

    # still reported, so the removal is auditable
    discordant = list(csv.DictReader((out / "CHEMBL220_chembl_discordant.csv").open()))
    assert [r["molecule_chembl_id"] for r in discordant] == ["M_BOTH"]

    provenance = json.loads((out / "CHEMBL220_chembl_provenance.json").read_text())
    assert provenance["inactivity"]["discordant"] == "exclude_from_both"
    assert provenance["activities_rejected_by_reason"]["discordant_excluded"] == 1
    assert "discordant (also active; excluded from BOTH sets): 1" in capsys.readouterr().out


def test_exclude_from_inactives_leaves_the_actives_identical_to_a_run_without_the_block(monkeypatch, tmp_path):
    off = tmp_path / "off"; off.mkdir()
    on = tmp_path / "on"; on.mkdir()
    off_out, _, _ = _retrieve(monkeypatch, off, None)
    on_out, _, _ = _retrieve(monkeypatch, on, {**_ENABLED, "discordant": "exclude_from_inactives"})
    assert _snapshot(off_out) == _snapshot(on_out)


def test_a_failed_inactives_query_writes_nothing_and_says_the_actives_are_lost(monkeypatch, tmp_path):
    config_path = _write(tmp_path, _document(tmp_path, _ENABLED, ("sdf", "csv")))
    calls = []

    def iter_activities(self, target, **kwargs):
        calls.append(kwargs)
        if not kwargs.get("standard_relations"):
            raise ChemblError("ChEMBL request failed: HTTP 500")
        return iter([r for r in _MEASUREMENTS if r["standard_relation"] in kwargs["standard_relations"]])

    monkeypatch.setattr(ChemblClient, "fetch_target", lambda self, tid: _TARGET)
    monkeypatch.setattr(ChemblClient, "fetch_status", lambda self: {
        "chembl_db_version": "ChEMBL_37", "chembl_release_date": "2024-01-01",
    })
    monkeypatch.setattr(ChemblClient, "iter_activities", iter_activities)
    with pytest.raises(ChemblError) as excinfo:
        CLI()._run_chembl_retrieve(argparse.Namespace(config=config_path, out_dir=None))
    message = str(excinfo.value)
    assert "HTTP 500" in message
    assert "nothing is written until both are done" in message and "are lost" in message
    assert "inactivity.enabled: false" in message
    assert "does not shorten the inactives query" in message
    assert len(calls) == 2
    assert not (tmp_path / "out").exists() or not any((tmp_path / "out").iterdir())


def test_a_failed_structure_fetch_with_inactivity_on_says_the_actives_are_lost(monkeypatch, tmp_path):
    config_path = _write(tmp_path, _document(tmp_path, _ENABLED, ("sdf", "csv")))
    monkeypatch.setattr(ChemblClient, "fetch_target", lambda self, tid: _TARGET)
    monkeypatch.setattr(ChemblClient, "fetch_status", lambda self: {
        "chembl_db_version": "ChEMBL_37", "chembl_release_date": "2024-01-01",
    })
    monkeypatch.setattr(
        ChemblClient, "iter_activities",
        lambda self, target, **kw: iter(
            [r for r in _MEASUREMENTS if r["standard_relation"] in kw["standard_relations"]]
            if kw.get("standard_relations") else _MEASUREMENTS
        ),
    )

    def fetch_molecules(self, ids, batch_size=50):
        raise ChemblError("ChEMBL request failed: HTTP 500")

    monkeypatch.setattr(ChemblClient, "fetch_molecules", fetch_molecules)
    with pytest.raises(ChemblError, match="nothing is written until both are done: those actives are lost"):
        CLI()._run_chembl_retrieve(argparse.Namespace(config=config_path, out_dir=None))
    assert not (tmp_path / "out").exists() or not any((tmp_path / "out").iterdir())


def test_the_same_failure_without_inactivity_keeps_its_own_message(monkeypatch, tmp_path):
    config_path = _write(tmp_path, _document(tmp_path, None, ("sdf", "csv")))
    monkeypatch.setattr(ChemblClient, "fetch_target", lambda self, tid: _TARGET)
    monkeypatch.setattr(ChemblClient, "fetch_status", lambda self: {
        "chembl_db_version": "ChEMBL_37", "chembl_release_date": "2024-01-01",
    })
    monkeypatch.setattr(ChemblClient, "iter_activities", lambda self, target, **kw: iter(_MEASUREMENTS))

    def fetch_molecules(self, ids, batch_size=50):
        raise ChemblError("ChEMBL request failed: HTTP 500")

    monkeypatch.setattr(ChemblClient, "fetch_molecules", fetch_molecules)
    with pytest.raises(ChemblError) as excinfo:
        CLI()._run_chembl_retrieve(argparse.Namespace(config=config_path, out_dir=None))
    assert str(excinfo.value) == "ChEMBL request failed: HTTP 500"
