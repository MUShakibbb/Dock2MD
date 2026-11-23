"""
test_dd183_validate_config.py

DD-183 item 5: `dock2md validate-config` / `validate_config.
validate_workflow_config` -- two tiers (cheap config load, then a real
PLIP preflight call for a `reference_compound.pose` reference), combined
into one report instead of the pose-form failure only surfacing after
docking (`RunEngine._finalize_ranking`, at execution).

The PLIP preflight tier is exercised via monkeypatch (real PLIP is a
`slow`-marked, real-dependency concern already covered elsewhere) --
these tests are about validate_config.py's OWN wiring/branching: which
tier ran, what it reports, and that it never raises for an expected
validation failure.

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

from dock2md import validate_config as vc
from dock2md.reference_resolution import ReferenceResolutionError

_RESIDUES = [("ASP", "A", 123), ("GLU", "A", 166), ("HIS", "A", 57)]


def _receptor(tmp_path: Path) -> Path:
    tmp_path.mkdir(parents=True, exist_ok=True)
    path = tmp_path / "receptor.pdb"
    path.write_text("\n".join(
        f"ATOM  {i + 1:>5} CA   {rn:>3} {ch}{rs:>4}"
        "    0.000   0.000   0.000  1.00  0.00           C"
        for i, (rn, ch, rs) in enumerate(_RESIDUES)
    ) + "\n")
    return path


def _pose(tmp_path: Path, name: str = "known_binder.pdb") -> Path:
    tmp_path.mkdir(parents=True, exist_ok=True)
    path = tmp_path / name
    path.write_text(
        "HETATM    1  C1  LIG L   1       0.000   0.000   0.000  1.00  0.00           C\nEND\n"
    )
    return path


def _write_workflow(tmp_path: Path, *, with_reference: bool) -> Path:
    receptor = _receptor(tmp_path)
    (tmp_path / "ligands.sdf").write_text("")
    ranking = (
        "ranking:\n  strategy: weighted_rank_sum\n  metrics:\n"
        "    docking_score:\n      weight: 0.60\n"
        "    interaction_similarity:\n      weight: 0.40\n"
        f"      reference_compound:\n        pose: {_pose(tmp_path)}\n"
        if with_reference else
        "ranking:\n  strategy: single\n  metrics:\n    docking_score: {}\n"
    )
    path = tmp_path / "workflow.yaml"
    path.write_text(
        "meta:\n  schema_version: 2\n"
        f"receptor: {receptor}\nligands: {tmp_path / 'ligands.sdf'}\n"
        "docking:\n  box:\n    center: [0.0, 0.0, 0.0]\n"  # DD-464: a box is required
        "output:\n"
        f"  interactions_csv: {tmp_path / 'i.csv'}\n"
        f"  final_ranking_csv: {tmp_path / 'r.csv'}\n"
        + ranking
    )
    return path


def test_cheap_tier_failure_is_reported_without_running_preflight(tmp_path, monkeypatch):
    """
    An invalid YAML (missing 'receptor') must fail at the cheap tier --
    and never reach the PLIP preflight tier at all.
    """

    called = []
    monkeypatch.setattr(
        vc, "ensure_reference_fingerprint",
        lambda *a, **kw: called.append(1) or (None, None),
    )
    path = tmp_path / "workflow.yaml"
    path.write_text("meta:\n  schema_version: 2\n")  # missing receptor/ligands/output

    report = vc.validate_workflow_config(path)
    assert report.ok is False
    assert report.errors
    assert not called  # preflight tier never ran


def test_no_reference_configured_skips_preflight_tier(tmp_path, monkeypatch):
    called = []
    monkeypatch.setattr(
        vc, "ensure_reference_fingerprint",
        lambda *a, **kw: called.append(1) or (None, None),
    )
    path = _write_workflow(tmp_path, with_reference=False)

    report = vc.validate_workflow_config(path)
    assert report.ok is True
    assert report.errors == []
    assert not called


def test_preflight_tier_success_is_reported_ok(tmp_path, monkeypatch):
    from dock2md.fingerprint import FeaturePolicy, InteractionFingerprint

    policy = FeaturePolicy.default()

    def _fake_resolve(reference, *, receptor, engine="vina", ligand_resname=None):
        fp = InteractionFingerprint(
            identifier="known_binder", pose=1, score_value=None,
            features=frozenset({"A:ASP123:hydrogen_bond"}),
            chemistry_basis="reference_chemistry",
            feature_policy_id=policy.policy_id, feature_policy=policy.policy_string,
        )
        return fp, "pose"

    monkeypatch.setattr(vc, "ensure_reference_fingerprint", _fake_resolve)
    path = _write_workflow(tmp_path, with_reference=True)

    report = vc.validate_workflow_config(path)
    assert report.ok is True
    assert report.errors == []


def test_preflight_tier_failure_is_reported_not_raised(tmp_path, monkeypatch):
    """
    DD-183 item 5's exact known gap: a pose that exists and passes cheap
    config-load validation but produces zero interactions with the
    receptor. Must come back as a report entry, never an exception out of
    `validate_workflow_config` itself.
    """

    def _fake_resolve(reference, *, receptor, engine="vina", ligand_resname=None):
        raise ReferenceResolutionError(
            "The reference pose produced no interactions with this "
            "workflow's receptor, so there is nothing to compare against."
        )

    monkeypatch.setattr(vc, "ensure_reference_fingerprint", _fake_resolve)
    path = _write_workflow(tmp_path, with_reference=True)

    report = vc.validate_workflow_config(path)
    assert report.ok is False
    assert len(report.errors) == 1
    assert "no interactions" in report.errors[0]
