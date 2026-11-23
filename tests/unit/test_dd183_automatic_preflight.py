"""
test_dd183_automatic_preflight.py

DD-183 item 5 follow-up: `dock2md run`/`dock2md interactions --config`
must run the SAME ranking-config preflight `dock2md validate-config`
exposes explicitly -- automatically and silently -- before any expensive
docking/reconstruction/PLIP work begins, and the preflight's resolved
reference fingerprint must be REUSED by the subsequent ranking pass
rather than re-resolved (a second, identical PLIP call).

These tests exercise `InteractionsEngine` (not `RunEngine`, which needs a
real docking engine to construct) via the `interactions_csv_input` input
mode (DD-183 item 7) -- it needs no PLIP/GROMACS of its own, so the ONLY
PLIP-shaped work in play is the one reference-resolution call under test,
monkeypatched here to avoid a real PLIP dependency while still exercising
the real call-count/ordering contract.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.analysis_workflow_config import (
    AnalysisWorkflowConfigError,
    load_existing_docking_config,
)
from dock2md.exceptions import Dock2MDError
from dock2md.fingerprint import FeaturePolicy, InteractionFingerprint
from dock2md.interaction_dataset import InteractionRecord
from dock2md.interactions_engine import InteractionsEngine
from dock2md.reference_resolution import ReferenceResolutionError

_POLICY = FeaturePolicy.default()
_HEADER = ",".join(InteractionRecord.FIELDNAMES)


def _make_source_interactions_csv(tmp_path: Path) -> Path:
    """Header-only interactions.csv -- a valid, empty dataset (zero
    compounds), enough to prove the preflight/ranking WIRING works
    without needing a full per-compound fixture."""

    source = tmp_path / "source" / "interactions.csv"
    source.parent.mkdir(parents=True, exist_ok=True)
    source.write_text(_HEADER + "\n")
    (tmp_path / "source" / "interactions.summary.csv").write_text(
        "identifier,pose,cid,ligand_source,status,interaction_count,"
        "chemistry_basis,failure_stage,exception_type,message\n"
    )
    return source


def _pose(tmp_path: Path) -> Path:
    path = tmp_path / "known_binder.pdb"
    path.write_text(
        "HETATM    1  C1  LIG L   1       0.000   0.000   0.000  1.00  0.00           C\nEND\n"
    )
    return path


def _receptor(tmp_path: Path) -> Path:
    path = tmp_path / "receptor.pdb"
    path.write_text(
        "ATOM      1  CA  ASP A 123       0.000   0.000   0.000  1.00  0.00           C\n"
    )
    return path


def _write_workflow_with_reference(tmp_path: Path) -> Path:
    """A `dock2md interactions --config` YAML: `interactions_csv_input`
    input (no PLIP of its own), `weighted_rank_sum` ranking over
    `docking_score` + `interaction_similarity` with a `reference_compound.
    pose` reference -- the one thing the automatic preflight resolves."""

    source = _make_source_interactions_csv(tmp_path)
    receptor = _receptor(tmp_path)
    pose = _pose(tmp_path)
    path = tmp_path / "workflow.yaml"
    path.write_text(
        f"receptor: {receptor}\n"
        "interactions_csv:\n"
        "  enabled: true\n"
        f"  path: {source}\n"
        "output:\n"
        f"  interactions_csv: {tmp_path / 'out' / 'interactions.csv'}\n"
        f"  final_ranking_csv: {tmp_path / 'out' / 'final_ranking.csv'}\n"
        "ranking:\n"
        "  strategy: weighted_rank_sum\n"
        "  metrics:\n"
        "    docking_score:\n      weight: 0.6\n"
        "    interaction_similarity:\n      weight: 0.4\n"
        f"      reference_compound:\n        pose: {pose}\n"
    )
    return path


def _fake_fingerprint() -> InteractionFingerprint:
    return InteractionFingerprint(
        identifier="known_binder", pose=1, score_value=None,
        features=frozenset({"A:ASP123:hydrogen_bond"}),
        chemistry_basis="reference_chemistry",
        feature_policy_id=_POLICY.policy_id, feature_policy=_POLICY.policy_string,
    )


# ==========================================================
# 1. valid YAML -> preflight passes -> workflow may proceed
# ==========================================================


def test_valid_reference_preflight_passes_and_workflow_proceeds(tmp_path, monkeypatch):
    import dock2md.validate_config as vc

    monkeypatch.setattr(
        vc, "ensure_reference_fingerprint",
        lambda *a, **kw: (_fake_fingerprint(), "pose"),
    )

    config_path = _write_workflow_with_reference(tmp_path)
    workflow = load_existing_docking_config(config_path)

    InteractionsEngine(workflow.interactions_config, workflow=workflow).run()

    out_dir = tmp_path / "out"
    assert (out_dir / "interactions.csv").exists()
    assert (out_dir / "final_ranking.csv").exists()


# ==========================================================
# 2. invalid ranking config -> error before docking/anything runs
# ==========================================================


def test_invalid_ranking_config_rejected_before_engine_construction(tmp_path):
    """
    `single` accepts exactly one metric -- two is an invalid ranking
    config. Config loading (the cheap tier) must refuse it before an
    `InteractionsEngine` (or `RunEngine`) can even be constructed --
    structurally "before docking", since nothing capable of docking
    exists yet at the point this raises.
    """

    source = _make_source_interactions_csv(tmp_path)
    path = tmp_path / "workflow.yaml"
    path.write_text(
        "interactions_csv:\n"
        "  enabled: true\n"
        f"  path: {source}\n"
        "output:\n"
        f"  interactions_csv: {tmp_path / 'out' / 'interactions.csv'}\n"
        f"  final_ranking_csv: {tmp_path / 'out' / 'final_ranking.csv'}\n"
        "ranking:\n"
        "  strategy: single\n"
        "  metrics:\n"
        "    docking_score: {}\n"
        "    hydrogen_bonds: {}\n"
    )

    with pytest.raises(AnalysisWorkflowConfigError):
        load_existing_docking_config(path)

    # Nothing was ever produced.
    assert not (tmp_path / "out").exists()


# ==========================================================
# 3. invalid reference pose -> error before docking/the expensive work
# ==========================================================


def test_invalid_reference_pose_raises_before_any_output_is_produced(tmp_path, monkeypatch):
    """
    The automatic preflight (`InteractionsEngine.run` -> `_run_reference_
    preflight` -> `validate_config.resolve_reference_preflight`) must
    surface a bad reference BEFORE the `interactions_csv_input` copy-
    through (this mode's "expensive work" stand-in) ever happens --
    proven here by asserting the output files were never created.
    """

    import dock2md.validate_config as vc

    def _fail(*a, **kw):
        raise ReferenceResolutionError(
            "The reference pose produced no interactions with this "
            "workflow's receptor, so there is nothing to compare against."
        )

    monkeypatch.setattr(vc, "ensure_reference_fingerprint", _fail)

    config_path = _write_workflow_with_reference(tmp_path)
    workflow = load_existing_docking_config(config_path)

    with pytest.raises(Dock2MDError, match="no interactions"):
        InteractionsEngine(workflow.interactions_config, workflow=workflow).run()

    out_dir = tmp_path / "out"
    assert not (out_dir / "interactions.csv").exists()
    assert not (out_dir / "final_ranking.csv").exists()


# ==========================================================
# 4. valid reference -> preflight result reused, no duplicate PLIP call
# ==========================================================


def test_preflight_result_is_reused_not_recomputed(tmp_path, monkeypatch):
    """
    The one real expensive step (`ensure_reference_fingerprint`, which
    runs PLIP) must be called EXACTLY ONCE for the whole run -- once by
    the automatic preflight, never again by `_finalize_ranking`.
    """

    import dock2md.validate_config as vc

    calls = []

    def _counting_resolve(*a, **kw):
        calls.append((a, kw))
        return _fake_fingerprint(), "pose"

    monkeypatch.setattr(vc, "ensure_reference_fingerprint", _counting_resolve)

    config_path = _write_workflow_with_reference(tmp_path)
    workflow = load_existing_docking_config(config_path)
    engine = InteractionsEngine(workflow.interactions_config, workflow=workflow)

    engine.run()

    assert len(calls) == 1, f"expected exactly one resolution call, got {len(calls)}"
    # And the preflight's own cache is what final_ranking used -- proven
    # by wiring: `_finalize_ranking`'s only path to a resolved reference
    # in this scenario is the preflight cache, and it did not raise.
    assert engine._reference_preflight_done is True
    assert engine._resolved_reference_fingerprint is not None
