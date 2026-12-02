"""Unit tests for interaction-only ranking in `complexes:` mode and scoreless `RankEngine`."""

from __future__ import annotations

import csv
from pathlib import Path
from unittest.mock import patch

import pytest
import yaml

from dock2md.analysis_workflow_config import (
    AnalysisWorkflowConfigError,
    load_existing_docking_config,
)
from dock2md.interaction_dataset import (
    InteractionDatasetWriter,
    InteractionRecord,
    ProcessingSummaryRecord,
)
from dock2md.interactions_engine import InteractionsEngine
from dock2md.rank_engine import RankEngine, RankError, load_rank_config
from dock2md.ranking import POSE_SELECTABLE_METRICS
from dock2md.utils import ChemistryBasis


def _write_yaml(tmp_path: Path, doc: dict, name: str = "workflow.yaml") -> Path:
    path = tmp_path / name
    path.write_text(yaml.safe_dump(doc, sort_keys=False), encoding="utf-8")
    return path


def _write_receptor(tmp_path: Path) -> Path:
    receptor = tmp_path / "receptor.pdb"
    receptor.write_text(
        "ATOM      1  CA  GLU A 166      10.000  10.000  10.000  1.00  0.00           C\n"
        "ATOM      2  CA  HIS A  41      12.000  10.000  10.000  1.00  0.00           C\n"
        "ATOM      3  CA  CYS A 145      14.000  10.000  10.000  1.00  0.00           C\n"
        "END\n",
        encoding="utf-8",
    )
    return receptor


def _make_record(
    identifier: str,
    chain: str,
    resname: str,
    resnum: int,
    interaction_type: str = "hydrogen_bond",
    distance: float = 2.9,
) -> InteractionRecord:
    return InteractionRecord(
        identifier=identifier,
        pose=1,
        docking_engine=None,
        score_name=None,
        score_value=None,
        score_direction=None,
        score_units=None,
        interaction_type=interaction_type,
        protein_chain=chain,
        protein_resname=resname,
        protein_resnum=resnum,
        ligand_resname="LIG",
        ligand_chain="L",
        ligand_resnum=1,
        distance=distance,
        angle=160.0 if interaction_type == "hydrogen_bond" else None,
        protein_atom_ids="1",
        ligand_atom_ids="10",
        details="",
        ligand_source="docking_pose",
        chemistry_basis=ChemistryBasis.HEAVY_ATOM.value,
    )


# ---------------------------------------------------------------------------
# Config validation in complexes: mode
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("metric", sorted(POSE_SELECTABLE_METRICS))
def test_complexes_refuses_every_score_metric(tmp_path: Path, metric: str):
    complex_dir = tmp_path / "complexes"
    complex_dir.mkdir()
    path = _write_yaml(tmp_path, {
        "complexes": {"enabled": True, "path": str(complex_dir)},
        "engine": "gnina" if metric in ("cnn_score", "cnn_affinity", "minimized_affinity") else "vina",
        "ranking": {
            "strategy": "single",
            "metrics": {metric: {}},
        },
        "output": {
            "interactions_csv": str(tmp_path / "interactions.csv"),
            "final_ranking_csv": str(tmp_path / "final_ranking.csv"),
        },
    })
    with pytest.raises(AnalysisWorkflowConfigError, match="pre-built complexes carry no docking score") as exc_info:
        load_existing_docking_config(path)
    msg = str(exc_info.value)
    assert metric in msg
    assert "hydrogen_bonds" in msg
    assert "important_residue_coverage" in msg


def test_complexes_refuses_gnina_metric_even_under_default_vina_engine(tmp_path: Path):
    complex_dir = tmp_path / "complexes"
    complex_dir.mkdir()
    path = _write_yaml(tmp_path, {
        "complexes": {"enabled": True, "path": str(complex_dir)},
        "ranking": {
            "strategy": "single",
            "metrics": {"cnn_score": {}},
        },
        "output": {
            "interactions_csv": str(tmp_path / "interactions.csv"),
            "final_ranking_csv": str(tmp_path / "final_ranking.csv"),
        },
    })
    with pytest.raises(AnalysisWorkflowConfigError, match="pre-built complexes carry no docking score"):
        load_existing_docking_config(path)


def test_complexes_refuses_explicit_score_primary_metric(tmp_path: Path):
    complex_dir = tmp_path / "complexes"
    complex_dir.mkdir()
    path = _write_yaml(tmp_path, {
        "complexes": {"enabled": True, "path": str(complex_dir)},
        "ranking": {
            "strategy": "single",
            "primary_metric": "docking_score",
            "metrics": {"hydrogen_bonds": {}},
        },
        "output": {
            "interactions_csv": str(tmp_path / "interactions.csv"),
            "final_ranking_csv": str(tmp_path / "final_ranking.csv"),
        },
    })
    with pytest.raises(AnalysisWorkflowConfigError, match="primary_metric.*docking_score"):
        load_existing_docking_config(path)


def test_complexes_allows_ranking_disabled(tmp_path: Path):
    complex_dir = tmp_path / "complexes"
    complex_dir.mkdir()
    path = _write_yaml(tmp_path, {
        "complexes": {"enabled": True, "path": str(complex_dir)},
        "ranking": {
            "enabled": False,
            "strategy": "single",
            "metrics": {"docking_score": {}},
        },
        "output": {
            "interactions_csv": str(tmp_path / "interactions.csv"),
        },
    })
    cfg = load_existing_docking_config(path)
    assert cfg.ranking_spec is None
    assert cfg.complex_directory == complex_dir


def test_complexes_allows_hydrogen_bonds_without_receptor(tmp_path: Path):
    complex_dir = tmp_path / "complexes"
    complex_dir.mkdir()
    path = _write_yaml(tmp_path, {
        "complexes": {"enabled": True, "path": str(complex_dir)},
        "ranking": {
            "strategy": "single",
            "metrics": {"hydrogen_bonds": {}},
        },
        "output": {
            "interactions_csv": str(tmp_path / "interactions.csv"),
            "final_ranking_csv": str(tmp_path / "final_ranking.csv"),
        },
    })
    cfg = load_existing_docking_config(path)
    assert cfg.receptor is None
    assert cfg.ranking_spec is not None
    assert cfg.ranking_spec.metrics == ("hydrogen_bonds",)
    assert cfg.ranking_spec.primary_metric == "hydrogen_bonds"


def test_complexes_allows_residue_metrics_and_binding_requirements_with_receptor(tmp_path: Path):
    complex_dir = tmp_path / "complexes"
    complex_dir.mkdir()
    receptor = _write_receptor(tmp_path)
    path = _write_yaml(tmp_path, {
        "receptor": str(receptor),
        "complexes": {"enabled": True, "path": str(complex_dir)},
        "binding_requirements": {
            "enabled": True,
            "mode": "filter",
            "essential_residues": [
                {"residue": "A:GLU166", "interaction": "hydrogen_bond"},
            ],
        },
        "ranking": {
            "strategy": "weighted_rank_sum",
            "metrics": {
                "important_residue_coverage": {
                    "weight": 0.6,
                    "residues": [{"residue": "A:GLU166", "interaction": "hydrogen_bond"}],
                },
                "binding_site_coverage": {
                    "weight": 0.4,
                    "residues": ["A:GLU166", "A:HIS41", "A:CYS145"],
                },
            },
        },
        "output": {
            "interactions_csv": str(tmp_path / "interactions.csv"),
            "final_ranking_csv": str(tmp_path / "final_ranking.csv"),
        },
    })
    cfg = load_existing_docking_config(path)
    assert cfg.receptor == receptor
    assert cfg.eligibility_expression is not None
    assert cfg.key_contacts is not None
    assert cfg.binding_site is not None
    assert cfg.ranking_spec is not None
    assert cfg.ranking_spec.primary_metric == "key_contact_satisfaction"


def test_complexes_residue_metric_without_receptor_still_refused(tmp_path: Path):
    complex_dir = tmp_path / "complexes"
    complex_dir.mkdir()
    path = _write_yaml(tmp_path, {
        "complexes": {"enabled": True, "path": str(complex_dir)},
        "ranking": {
            "strategy": "single",
            "metrics": {
                "binding_site_coverage": {
                    "residues": ["A:GLU166"],
                },
            },
        },
        "output": {
            "interactions_csv": str(tmp_path / "interactions.csv"),
            "final_ranking_csv": str(tmp_path / "final_ranking.csv"),
        },
    })
    with pytest.raises(AnalysisWorkflowConfigError, match="needs 'receptor'"):
        load_existing_docking_config(path)


# ---------------------------------------------------------------------------
# End-to-end InteractionsEngine in complexes: mode (mocked PLIP)
# ---------------------------------------------------------------------------


def test_interactions_engine_complexes_mode_ranks_and_writes_csv(tmp_path: Path):
    complex_dir = tmp_path / "complexes"
    complex_dir.mkdir()
    for name in ("cmp_low.pdb", "cmp_high.pdb", "cmp_mid.pdb"):
        (complex_dir / name).write_text("END\n", encoding="utf-8")

    receptor = _write_receptor(tmp_path)
    interactions_csv = tmp_path / "out" / "interactions.csv"
    final_ranking_csv = tmp_path / "out" / "final_ranking.csv"

    cfg_path = _write_yaml(tmp_path, {
        "receptor": str(receptor),
        "complexes": {"enabled": True, "path": str(complex_dir)},
        "binding_requirements": {
            "enabled": True,
            "mode": "filter",
            "essential_residues": [
                {"residue": "A:GLU166", "interaction": "hydrogen_bond"},
            ],
        },
        "ranking": {
            "strategy": "single",
            "metrics": {"hydrogen_bonds": {}},
        },
        "output": {
            "interactions_csv": str(interactions_csv),
            "final_ranking_csv": str(final_ranking_csv),
        },
    })
    workflow = load_existing_docking_config(cfg_path)

    synthetic_by_id = {
        "cmp_high": [
            _make_record("cmp_high", "A", "GLU", 166, "hydrogen_bond"),
            _make_record("cmp_high", "A", "HIS", 41, "hydrogen_bond"),
        ],
        "cmp_mid": [
            _make_record("cmp_mid", "A", "GLU", 166, "hydrogen_bond"),
        ],
        "cmp_low": [
            _make_record("cmp_low", "A", "HIS", 41, "hydrophobic"),
        ],
    }

    with (
        patch("dock2md.interactions_engine.PLIPRunner.analyze", return_value={"LIG:L:1": object()}),
        patch(
            "dock2md.interactions_engine.normalize_interactions",
            side_effect=lambda _site, identifier, **_kw: list(synthetic_by_id[identifier]),
        ),
        patch("dock2md.interactions_engine.plip_id_to_file_serial", return_value={}),
        patch("dock2md.interactions_engine.remap_atom_ids", side_effect=lambda recs, *_a, **_kw: recs),
    ):
        engine = InteractionsEngine(workflow.interactions_config, workflow=workflow)
        engine.run()

    assert interactions_csv.is_file()
    assert final_ranking_csv.is_file()

    with final_ranking_csv.open("r", encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh))

    assert [r["compound_id"] for r in rows] == ["cmp_high", "cmp_mid", "cmp_low"]
    # Eligible ranked rows
    assert rows[0]["final_rank"] == "1"
    assert rows[0]["hydrogen_bonds"] == "2.0"
    assert rows[0]["docking_score"] == ""
    assert rows[0]["docking_score_direction"] == ""
    assert rows[0]["execution_primary_score"] == ""
    assert rows[0]["interaction_eligibility_pass"] == "true"

    assert rows[1]["final_rank"] == "2"
    assert rows[1]["hydrogen_bonds"] == "1.0"
    assert rows[1]["docking_score"] == ""
    assert rows[1]["docking_score_direction"] == ""

    # Ineligible row (failed binding_requirements)
    assert rows[2]["final_rank"] == ""
    assert rows[2]["interaction_eligibility_pass"] == "false"
    assert rows[2]["docking_score"] == ""
    assert rows[2]["docking_score_direction"] == ""


# ---------------------------------------------------------------------------
# RankEngine on scoreless interactions.csv (from complexes: mode)
# ---------------------------------------------------------------------------


def _write_scoreless_dataset(tmp_path: Path) -> tuple[Path, Path]:
    icsv = tmp_path / "interactions.csv"
    with InteractionDatasetWriter(icsv, overwrite=True) as writer:
        recs_a = [
            _make_record("cmp_a", "A", "GLU", 166, "hydrogen_bond"),
            _make_record("cmp_a", "A", "HIS", 41, "hydrogen_bond"),
        ]
        recs_b = [
            _make_record("cmp_b", "A", "GLU", 166, "hydrogen_bond"),
        ]
        writer.write_records(recs_a)
        writer.write_summary(ProcessingSummaryRecord(
            identifier="cmp_a", pose=1, cid=None,
            ligand_source="docking_pose", status="ok",
            interaction_count=len(recs_a),
            chemistry_basis=ChemistryBasis.HEAVY_ATOM.value,
        ))
        writer.write_records(recs_b)
        writer.write_summary(ProcessingSummaryRecord(
            identifier="cmp_b", pose=1, cid=None,
            ligand_source="docking_pose", status="ok",
            interaction_count=len(recs_b),
            chemistry_basis=ChemistryBasis.HEAVY_ATOM.value,
        ))
    return icsv, InteractionDatasetWriter.derive_summary_path(icsv)


def test_rank_engine_reranks_scoreless_csv_with_interaction_only_metrics(tmp_path: Path):
    icsv, scsv = _write_scoreless_dataset(tmp_path)
    out_rank = tmp_path / "reranked.csv"

    cfg, _warnings = load_rank_config(
        interactions_csv=icsv,
        summary_csv=scsv,
        final_ranking_csv=out_rank,
        ranking_dict={
            "strategy": "single",
            "metrics": {"hydrogen_bonds": {}},
        },
        overwrite=True,
    )
    RankEngine(cfg).run()

    with out_rank.open("r", encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh))
    assert [r["compound_id"] for r in rows] == ["cmp_a", "cmp_b"]
    assert [r["final_rank"] for r in rows] == ["1", "2"]
    assert [r["hydrogen_bonds"] for r in rows] == ["2.0", "1.0"]
    assert all(r["docking_score"] == "" and r["docking_score_direction"] == "" for r in rows)


def test_rank_engine_refuses_score_metric_on_scoreless_csv(tmp_path: Path):
    icsv, scsv = _write_scoreless_dataset(tmp_path)
    out_rank = tmp_path / "reranked_score.csv"

    cfg, _warnings = load_rank_config(
        interactions_csv=icsv,
        summary_csv=scsv,
        final_ranking_csv=out_rank,
        ranking_dict={
            "strategy": "single",
            "metrics": {"docking_score": {}},
        },
        overwrite=True,
    )
    with pytest.raises(RankError, match="No rankable compounds recovered"):
        RankEngine(cfg).run()


def test_rank_engine_scoreless_csv_primary_metric_omitted_and_explicit(tmp_path: Path):
    """BUG-2 regression: scoreless RankEngine must stamp hydrogen_bonds (not docking_score)
    when primary_metric is omitted, and accept explicit primary_metric: hydrogen_bonds."""
    icsv, scsv = _write_scoreless_dataset(tmp_path)

    out_omitted = tmp_path / "reranked_omitted.csv"
    cfg_omitted, _ = load_rank_config(
        interactions_csv=icsv,
        summary_csv=scsv,
        final_ranking_csv=out_omitted,
        ranking_dict={
            "strategy": "single",
            "metrics": {"hydrogen_bonds": {}},
        },
        overwrite=True,
    )
    assert cfg_omitted.spec.primary_metric == "hydrogen_bonds"
    RankEngine(cfg_omitted).run()
    with out_omitted.open("r", encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh))
    assert all(r["representative_pose_primary_metric"] == "hydrogen_bonds" for r in rows)

    out_explicit = tmp_path / "reranked_explicit.csv"
    cfg_explicit, _ = load_rank_config(
        interactions_csv=icsv,
        summary_csv=scsv,
        final_ranking_csv=out_explicit,
        ranking_dict={
            "strategy": "single",
            "primary_metric": "hydrogen_bonds",
            "metrics": {"hydrogen_bonds": {}},
        },
        overwrite=True,
    )
    assert cfg_explicit.spec.primary_metric == "hydrogen_bonds"
    RankEngine(cfg_explicit).run()
    with out_explicit.open("r", encoding="utf-8", newline="") as fh:
        rows_exp = list(csv.DictReader(fh))
    assert all(r["representative_pose_primary_metric"] == "hydrogen_bonds" for r in rows_exp)


def test_complexes_interaction_similarity_with_reference_pose_matches_chemistry_basis(tmp_path: Path):
    """BUG-1 regression: complexes: + interaction_similarity with reference_compound.pose:
    must resolve the reference with HEAVY_ATOM chemistry_basis so compute_retention succeeds."""
    complex_dir = tmp_path / "complexes"
    complex_dir.mkdir()
    for name in ("cmp_match.pdb", "cmp_partial.pdb"):
        (complex_dir / name).write_text("END\n", encoding="utf-8")

    receptor = _write_receptor(tmp_path)
    ref_pose = tmp_path / "ref_binder.sdf"
    ref_pose.write_text("dummy\n$$$$\n", encoding="utf-8")

    interactions_csv = tmp_path / "out" / "interactions.csv"
    final_ranking_csv = tmp_path / "out" / "final_ranking.csv"

    cfg_path = _write_yaml(tmp_path, {
        "receptor": str(receptor),
        "complexes": {"enabled": True, "path": str(complex_dir)},
        "ranking": {
            "strategy": "single",
            "metrics": {
                "interaction_similarity": {
                    "reference_compound": {"pose": str(ref_pose)},
                },
            },
        },
        "output": {
            "interactions_csv": str(interactions_csv),
            "final_ranking_csv": str(final_ranking_csv),
        },
    })
    workflow = load_existing_docking_config(cfg_path)

    synthetic_by_id = {
        "cmp_match": [
            _make_record("cmp_match", "A", "GLU", 166, "hydrogen_bond"),
            _make_record("cmp_match", "A", "HIS", 41, "hydrophobic"),
        ],
        "cmp_partial": [
            _make_record("cmp_partial", "A", "GLU", 166, "hydrogen_bond"),
        ],
    }

    def _fake_ref_normalize(_site, *, identifier, pose, docking_score, ligand_source, chemistry_basis):
        assert chemistry_basis == ChemistryBasis.HEAVY_ATOM.value
        return [
            _make_record(identifier, "A", "GLU", 166, "hydrogen_bond"),
            _make_record(identifier, "A", "HIS", 41, "hydrophobic"),
        ]

    with (
        patch("dock2md.reference_resolution._reconstruct_reference_complex", return_value=object()),
        patch("dock2md.reference_resolution.serialize_complex_for_plip", return_value=tmp_path / "ref.pdb"),
        patch("dock2md.reference_resolution.PLIPRunner.analyze", return_value={"LIG:L:1": object()}),
        patch("dock2md.reference_resolution.select_ligand_site", side_effect=lambda sets, *_a, **_kw: sets),
        patch("dock2md.reference_resolution.normalize_interactions", side_effect=_fake_ref_normalize),
        patch("dock2md.interactions_engine.PLIPRunner.analyze", return_value={"LIG:L:1": object()}),
        patch(
            "dock2md.interactions_engine.normalize_interactions",
            side_effect=lambda _site, identifier, **_kw: list(synthetic_by_id[identifier]),
        ),
        patch("dock2md.interactions_engine.plip_id_to_file_serial", return_value={}),
        patch("dock2md.interactions_engine.remap_atom_ids", side_effect=lambda recs, *_a, **_kw: recs),
    ):
        engine = InteractionsEngine(workflow.interactions_config, workflow=workflow)
        engine.run()

    assert final_ranking_csv.is_file()
    with final_ranking_csv.open("r", encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh))
    assert [r["compound_id"] for r in rows] == ["cmp_match", "cmp_partial"]
    assert [r["final_rank"] for r in rows] == ["1", "2"]
    assert float(rows[0]["fingerprint_similarity"]) == pytest.approx(1.0)
    assert float(rows[1]["fingerprint_similarity"]) == pytest.approx(0.5)


def test_complexes_refuses_non_string_primary_metric(tmp_path: Path):
    """EDGE_CASE-4 regression: non-string primary_metric raises AnalysisWorkflowConfigError, not TypeError."""
    complex_dir = tmp_path / "complexes"
    complex_dir.mkdir()
    path = _write_yaml(tmp_path, {
        "complexes": {"enabled": True, "path": str(complex_dir)},
        "ranking": {
            "strategy": "single",
            "primary_metric": ["hydrogen_bonds"],
            "metrics": {"hydrogen_bonds": {}},
        },
        "output": {
            "interactions_csv": str(tmp_path / "interactions.csv"),
            "final_ranking_csv": str(tmp_path / "final_ranking.csv"),
        },
    })
    with pytest.raises(AnalysisWorkflowConfigError, match="primary_metric must be a string"):
        load_existing_docking_config(path)
