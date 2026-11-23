"""
DD-353: a chain-qualified residue that the receptor does not have is refused
at config load, instead of silently matching nothing.

Uses the real thrombin pocket fixture (DD-351): chain H residue 60 is LEU,
60A is TYR, 60D is TRP.
"""

from __future__ import annotations

import logging
from pathlib import Path

import pytest
import yaml

from dock2md.workflow_config import WorkflowConfigError, load_workflow_config
from dock2md.workflow_config.residues import _read_receptor_residue_index, _resolve_residue_key

RECEPTOR = Path(__file__).resolve().parents[1] / "fixtures" / "dd351_insertion_codes" / "thrombin_pocket_reflig.pdb"


@pytest.fixture(scope="module")
def index():
    return _read_receptor_residue_index(RECEPTOR)


# ---------- the resolver ----------


def test_wrong_name_at_existing_number_is_refused_and_names_what_is_there(index):
    with pytest.raises(WorkflowConfigError, match="does not match the receptor") as exc:
        _resolve_residue_key("H:TRP60", index, "p")
    assert "H:TRP60" in str(exc.value)
    assert "LEU" in str(exc.value)


def test_nonexistent_number_is_refused(index):
    with pytest.raises(WorkflowConfigError, match="has no residue 999"):
        _resolve_residue_key("H:ASP999", index, "p")


def test_unknown_chain_is_refused(index):
    with pytest.raises(WorkflowConfigError, match="no chain Z"):
        _resolve_residue_key("Z:LEU60", index, "p")


@pytest.mark.parametrize("token", ["H:LEU60", "H:TRP60D", "H:TYR60A"])
def test_real_residues_pass_unchanged(index, token):
    assert _resolve_residue_key(token, index, "p") == token


def test_no_receptor_means_no_check():
    assert _resolve_residue_key("H:TRP60", {}, "p") == "H:TRP60"


# ---------- through the config loader ----------


def _load(tmp_path, doc):
    base = {
        "receptor": str(RECEPTOR),
        "ligands": str(tmp_path / "ligs.sdf"),
        "output": {"interactions_csv": str(tmp_path / "out.csv"),
                   "final_ranking_csv": str(tmp_path / "final_ranking.csv")},
    }
    base.update(doc)
    # DD-464: a run with no docking box is refused; these tests are about residues.
    docking = dict(base.get("docking") or {})
    docking.setdefault("box", {"center": [0.0, 0.0, 0.0]})
    base["docking"] = docking
    path = tmp_path / "workflow.yaml"
    path.write_text(yaml.safe_dump(base))
    return load_workflow_config(path)


def test_eligibility_residue_wrong_name_refused(tmp_path):
    with pytest.raises(WorkflowConfigError, match="does not match the receptor"):
        _load(tmp_path, {"eligibility": {"mandatory": {"residue": "H:TRP60"}}})


def test_eligibility_insertion_coded_residue_accepted(tmp_path):
    cfg = _load(tmp_path, {"eligibility": {"mandatory": {"residue": "H:TRP60D"}}})
    assert "H:TRP60D" in cfg.eligibility_expression_text


def test_flexible_docking_residue_wrong_name_refused(tmp_path):
    with pytest.raises(WorkflowConfigError, match="does not match the receptor"):
        _load(tmp_path, {"docking": {"engine": "vina"}, "flexible_docking": {"enabled": True, "residues": ["H:TRP60"]}})


# ---------- the ranking parser (the exact DD-353 case) ----------


def test_ranking_binding_site_insertion_coded_accepted(tmp_path):
    ranking = {"strategy": "single", "metrics": ["binding_site_coverage"],
               "binding_site": {"residues": ["H:TRP60D"]}}
    _load(tmp_path, {"ranking": ranking})


def test_ranking_binding_site_wrong_name_refused(tmp_path):
    ranking = {"strategy": "single", "metrics": ["binding_site_coverage"],
               "binding_site": {"residues": ["H:TRP60"]}}
    with pytest.raises(WorkflowConfigError, match="does not match the receptor"):
        _load(tmp_path, {"ranking": ranking})


# ---------- fingerprint: no receptor, so warn rather than refuse ----------


def _run_fingerprint(monkeypatch, tmp_path, rows, **config_kwargs):
    from dock2md import fingerprint_engine as mod
    from dock2md.fingerprint import FeaturePolicy, parse_residue_key  # noqa: F401
    from dock2md.utils import FingerprintConfig

    monkeypatch.setattr(mod, "read_interaction_rows", lambda *_a, **_k: rows)
    monkeypatch.setattr(mod, "read_summary_rows", lambda *_a, **_k: [])
    monkeypatch.setattr(mod, "build_fingerprints", lambda *_a, **_k: ([], []))
    monkeypatch.setattr(mod, "write_sparse_csv", lambda *_a, **_k: None)
    config = FingerprintConfig(
        interactions_csv=tmp_path / "i.csv", summary_csv=tmp_path / "i.summary.csv",
        output=tmp_path / "f.csv", **config_kwargs,
    )
    mod.FingerprintEngine(config).run()


def _row(chain, resname, resnum):
    return {"protein_chain": chain, "protein_resname": resname, "protein_resnum": str(resnum)}


def test_fingerprint_warns_for_a_residue_in_no_row(monkeypatch, tmp_path, caplog):
    from dock2md.utils import resolve_feature_policy

    caplog.set_level(logging.WARNING)
    policy = resolve_feature_policy(include_residues=frozenset({"H:TRP60", "H:LEU60"}))
    _run_fingerprint(monkeypatch, tmp_path, [_row("H", "LEU", 60)], feature_policy=policy)
    messages = [r.getMessage() for r in caplog.records]
    assert any("H:TRP60" in m and "DD-353" in m for m in messages)
    assert not any("H:LEU60" in m for m in messages)


def test_fingerprint_warns_for_a_required_feature_residue_in_no_row(monkeypatch, tmp_path, caplog):
    from dock2md.utils import resolve_feature_requirement

    caplog.set_level(logging.WARNING)
    requirement = resolve_feature_requirement(
        require_features=frozenset({"H:TRP60:hydrophobic"}), require_mode="all")
    _run_fingerprint(monkeypatch, tmp_path, [_row("H", "LEU", 60)], requirement=requirement)
    assert any("H:TRP60" in r.getMessage() for r in caplog.records)


def test_fingerprint_is_silent_when_every_named_residue_is_present(monkeypatch, tmp_path, caplog):
    from dock2md.utils import resolve_feature_policy

    caplog.set_level(logging.WARNING)
    policy = resolve_feature_policy(include_residues=frozenset({"H:TRP60D"}))
    _run_fingerprint(monkeypatch, tmp_path, [_row("H", "TRP", "60D")], feature_policy=policy)
    assert not any("DD-353" in r.getMessage() for r in caplog.records)


# ---------- nested metric residues (the shipped templates' spelling) ----------


@pytest.mark.parametrize("metric", ["important_residue_coverage", "binding_site_coverage"])
def test_nested_metric_residues_wrong_name_refused(tmp_path, metric):
    ranking = {"strategy": "single", "metrics": {metric: {"residues": ["H:TRP60"]}}}
    with pytest.raises(WorkflowConfigError, match="does not match the receptor"):
        _load(tmp_path, {"meta": {"schema_version": 2}, "ranking": ranking})


def test_nested_metric_residues_valid_chainless_and_chain_qualified_accepted(tmp_path):
    ranking = {"strategy": "single",
               "metrics": {"important_residue_coverage": {"residues": ["H:TRP60D", "TYR60A"]}}}
    _load(tmp_path, {"meta": {"schema_version": 2}, "ranking": ranking})
