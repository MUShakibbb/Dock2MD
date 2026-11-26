"""Regression tests for DD-508:
1. New-vocabulary ranking sections missing/non-mapping `metrics:` raise typed
   `WorkflowConfigError` (no 2-tuple unpack ValueError or KeyError).
2. `md_batch_orchestrator._write_combined_analysis` discovers real `md run`
   analysis CSVs under `<item>/analysis/` and multi-replica
   `<item>/replica_NN/analysis/` without breaking flat-directory fixtures.
"""

from __future__ import annotations

import csv
import subprocess
import sys
from pathlib import Path

import pytest

from dock2md.md_batch_config import BatchItemSpec
from dock2md.md_batch_orchestrator import (
    BatchItemRecord,
    _read_residue_series,
    _read_time_column,
    _write_combined_analysis,
)
from dock2md.workflow_config import WorkflowConfigError, load_workflow_config
from dock2md.workflow_config.ranking import _build_ranking


def _write_csv(path: Path, header: list[str], rows: list[list]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        w = csv.writer(handle)
        w.writerow(header)
        w.writerows(rows)


def _minimal_receptor_pdb(tmp_path: Path) -> Path:
    pdb = tmp_path / "receptor.pdb"
    pdb.write_text(
        "ATOM      1  CA  GLY A 216       1.000   2.000   3.000  1.00 20.00           C\n"
        "END\n",
        encoding="utf-8",
    )
    return pdb


# ---------------------------------------------------------------------------
# 1. workflow_config.ranking: missing / non-dict `metrics:` with new-vocab keys
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "ranking_block",
    [
        {"strategy": "weighted_rank_sum", "important_residues": ["A:GLY216"]},
        {"strategy": "single", "important_residues": ["A:GLY216"]},
        {"strategy": "single", "binding_site": {"residues": ["A:GLY216"]}},
        {"strategy": "single", "reference_compound": {"pdb": "ref.pdb"}},
        {"strategy": "weighted_rank_sum", "important_residues": ["A:GLY216"], "metrics": None},
        {"strategy": "single", "important_residues": ["A:GLY216"], "metrics": "docking_score"},
        {"strategy": "single", "metrics": {}},
    ],
)
def test_new_vocab_without_dict_metrics_raises_workflow_config_error(ranking_block):
    with pytest.raises(WorkflowConfigError, match="ranking.metrics"):
        _build_ranking(
            ranking_block,
            engine="vina",
            interactions_enabled=True,
            receptor_residue_index={("A", "GLY", "216")},
        )


def test_validate_config_cli_typed_error_for_ranking_missing_metrics(tmp_path):
    pdb = _minimal_receptor_pdb(tmp_path)
    lig = tmp_path / "ligands.smi"
    lig.write_text("CCO ethanol\n", encoding="utf-8")
    cfg = tmp_path / "bad_ranking.yaml"
    cfg.write_text(
        f"receptor: {pdb}\n"
        f"ligands: {lig}\n"
        "docking:\n"
        "  engine: vina\n"
        "  box:\n"
        "    center: [1.0, 2.0, 3.0]\n"
        "    size: [20.0, 20.0, 20.0]\n"
        "output:\n"
        f"  interactions_csv: {tmp_path / 'out' / 'interactions.csv'}\n"
        f"  final_ranking_csv: {tmp_path / 'out' / 'final_ranking.csv'}\n"
        "ranking:\n"
        "  strategy: single\n"
        "  important_residues:\n"
        "    - A:GLY216\n",
        encoding="utf-8",
    )
    with pytest.raises(WorkflowConfigError, match="ranking.metrics"):
        load_workflow_config(cfg)

    import os
    env = dict(os.environ)
    env["PYTHONPATH"] = str(Path(__file__).resolve().parents[2] / "src")
    proc = subprocess.run(
        [sys.executable, "-m", "dock2md", "validate-config", str(cfg)],
        capture_output=True,
        text=True,
        env=env,
        check=False,
    )
    assert proc.returncode == 1
    assert "DOCK2MD_OUTCOME: reported_failure exit_code=1" in proc.stderr
    assert "unexpected_error" not in proc.stderr
    assert "ranking.metrics (nested-mapping form) must be a non-empty mapping" in proc.stdout


def test_all_disabled_metrics_still_reports_disabled_count_message():
    ranking_block = {
        "strategy": "weighted_rank_sum",
        "metrics": {
            "docking_score": {"enabled": False, "weight": 0.5},
            "hydrogen_bonds": {"enabled": False, "weight": 0.5},
        },
    }
    with pytest.raises(WorkflowConfigError, match="switched off"):
        _build_ranking(
            ranking_block,
            engine="vina",
            interactions_enabled=True,
            receptor_residue_index={},
        )


# ---------------------------------------------------------------------------
# 2. md_batch_orchestrator: canonical `<item>/analysis/` & multi-replica layout
# ---------------------------------------------------------------------------


def test_combined_analysis_reads_canonical_analysis_subdir(tmp_path):
    """Real `md run` writes CSVs under `<item_dir>/analysis/`."""
    item1 = tmp_path / "item_01"
    item2 = tmp_path / "item_02"
    for item_dir, offset in ((item1, 0.1), (item2, 0.3)):
        an = item_dir / "analysis"
        _write_csv(an / "rmsd.csv", ["time_ps", "rmsd_nm"], [[0, offset], [1000, offset + 0.1]])
        _write_csv(
            an / "radius_of_gyration.csv",
            ["time_ps", "radius_of_gyration_nm"],
            [[0, 1.5 + offset], [1000, 1.6 + offset]],
        )
        _write_csv(
            an / "sasa.csv",
            ["time_ps", "ligand_sasa_nm2"],
            [[0, 4.0 + offset], [1000, 4.1 + offset]],
        )
        _write_csv(an / "rmsf.csv", ["residue_id", "rmsf_nm"], [[1, offset], [2, offset + 0.05]])

    # Direct helpers also resolve `<item_dir>/analysis/`
    t_vals, y_vals = _read_time_column(item1, "rmsd.csv", "rmsd_nm")
    assert t_vals == [0.0, 1.0]
    assert y_vals == pytest.approx([0.1, 0.2])
    r_ids, r_vals = _read_residue_series(item1)
    assert r_ids == [1.0, 2.0]
    assert r_vals == pytest.approx([0.1, 0.15])

    shared_cfg = {
        "input": {
            "receptor_and_pose": {
                "enabled": True,
                "receptor": "/abs/shared_receptor.pdb",
                "pose": "pose.pdb",
            }
        }
    }
    items = [
        BatchItemSpec(index=1, id="JZ4", config=shared_cfg, ligand_identity="JZ4"),
        BatchItemSpec(index=2, id="LIG2", config=shared_cfg, ligand_identity="LIG2"),
    ]
    records = [
        BatchItemRecord(index=1, id="JZ4", status="completed", workspace=str(item1)),
        BatchItemRecord(index=2, id="LIG2", status="completed", workspace=str(item2)),
    ]
    _write_combined_analysis(tmp_path, items, records, formats=("tiff",))

    for metric_file in (
        "rmsd_comparison.csv",
        "rmsd_comparison.tiff",
        "radius_of_gyration_comparison.csv",
        "sasa_comparison.csv",
        "rmsf_comparison.csv",
        "rmsf_comparison.tiff",
    ):
        assert (tmp_path / "combined" / metric_file).exists(), f"missing {metric_file}"

    rmsd_labels = {
        line.split(",")[0]
        for line in (tmp_path / "combined" / "rmsd_comparison.csv").read_text().splitlines()[1:]
    }
    assert rmsd_labels == {"JZ4", "LIG2"}
    rmsf_labels = {
        line.split(",")[0]
        for line in (tmp_path / "combined" / "rmsf_comparison.csv").read_text().splitlines()[1:]
    }
    assert rmsf_labels == {"JZ4", "LIG2"}


def test_combined_analysis_preserves_independent_replica_curves(tmp_path):
    """Multi-replica items (`replica_01/analysis/`, `replica_02/analysis/`) emit
    separate labelled curves without silently averaging or dropping replicas."""
    item1 = tmp_path / "item_01"
    for rep_idx, val in ((1, 0.12), (2, 0.24)):
        an = item1 / f"replica_{rep_idx:02d}" / "analysis"
        _write_csv(an / "rmsd.csv", ["time_ps", "rmsd_nm"], [[0, val], [1000, val + 0.05]])
        _write_csv(an / "rmsf.csv", ["residue_id", "rmsf_nm"], [[1, val], [2, val + 0.02]])

    item2 = tmp_path / "item_02"
    an2 = item2 / "analysis"
    _write_csv(an2 / "rmsd.csv", ["time_ps", "rmsd_nm"], [[0, 0.40], [1000, 0.45]])
    _write_csv(an2 / "rmsf.csv", ["residue_id", "rmsf_nm"], [[1, 0.30], [2, 0.35]])

    shared_cfg = {
        "input": {
            "receptor_and_pose": {
                "enabled": True,
                "receptor": "/abs/shared_receptor.pdb",
                "pose": "pose.pdb",
            }
        }
    }
    items = [
        BatchItemSpec(index=1, id="JZ4", config=shared_cfg, ligand_identity="JZ4"),
        BatchItemSpec(index=2, id="LIG2", config=shared_cfg, ligand_identity="LIG2"),
    ]
    records = [
        BatchItemRecord(index=1, id="JZ4", status="completed", workspace=str(item1)),
        BatchItemRecord(index=2, id="LIG2", status="completed", workspace=str(item2)),
    ]
    _write_combined_analysis(tmp_path, items, records, formats=("tiff",))

    rmsd_labels = {
        line.split(",")[0]
        for line in (tmp_path / "combined" / "rmsd_comparison.csv").read_text().splitlines()[1:]
    }
    assert rmsd_labels == {"JZ4 (replica_01)", "JZ4 (replica_02)", "LIG2"}
    rmsf_labels = {
        line.split(",")[0]
        for line in (tmp_path / "combined" / "rmsf_comparison.csv").read_text().splitlines()[1:]
    }
    assert rmsf_labels == {"JZ4 (replica_01)", "JZ4 (replica_02)", "LIG2"}


def test_combined_analysis_prefers_canonical_over_flat_and_gates_different_receptors(tmp_path):
    item1 = tmp_path / "item_01"
    _write_csv(item1 / "rmsd.csv", ["time_ps", "rmsd_nm"], [[0, 9.99]])
    _write_csv(item1 / "analysis" / "rmsd.csv", ["time_ps", "rmsd_nm"], [[0, 0.15]])
    _write_csv(item1 / "analysis" / "rmsf.csv", ["residue_id", "rmsf_nm"], [[1, 0.11]])

    item2 = tmp_path / "item_02"
    _write_csv(item2 / "analysis" / "rmsd.csv", ["time_ps", "rmsd_nm"], [[0, 0.25]])
    _write_csv(item2 / "analysis" / "rmsf.csv", ["residue_id", "rmsf_nm"], [[1, 0.21]])

    items = [
        BatchItemSpec(
            index=1,
            id="JZ4",
            config={"input": {"receptor_and_pose": {"enabled": True, "receptor": "/abs/A.pdb", "pose": "p1.pdb"}}},
            ligand_identity="JZ4",
        ),
        BatchItemSpec(
            index=2,
            id="LIG2",
            config={"input": {"receptor_and_pose": {"enabled": True, "receptor": "/abs/B.pdb", "pose": "p2.pdb"}}},
            ligand_identity="LIG2",
        ),
    ]
    records = [
        BatchItemRecord(index=1, id="JZ4", status="completed", workspace=str(item1)),
        BatchItemRecord(index=2, id="LIG2", status="completed", workspace=str(item2)),
    ]
    _write_combined_analysis(tmp_path, items, records, formats=("tiff",))

    rmsd_text = (tmp_path / "combined" / "rmsd_comparison.csv").read_text()
    assert "0.15" in rmsd_text
    assert "9.99" not in rmsd_text
    assert not (tmp_path / "combined" / "rmsf_comparison.csv").exists()


def test_combined_analysis_notes_missing_replica_analysis_and_handles_empty_analysis_dir(tmp_path, capsys):
    item1 = tmp_path / "item_01"
    _write_csv(item1 / "replica_01" / "analysis" / "rmsd.csv", ["time_ps", "rmsd_nm"], [[0, 0.1]])
    (item1 / "replica_02").mkdir(parents=True)  # replica dir exists without analysis/
    _write_csv(item1 / "replica_10" / "analysis" / "rmsd.csv", ["time_ps", "rmsd_nm"], [[0, 0.2]])

    item2 = tmp_path / "item_02"
    (item2 / "analysis").mkdir(parents=True)  # empty analysis/ dir with flat legacy CSV
    _write_csv(item2 / "rmsd.csv", ["time_ps", "rmsd_nm"], [[0, 0.3]])

    items = [
        BatchItemSpec(index=1, id="JZ4", config={"input": {}}, ligand_identity="JZ4"),
        BatchItemSpec(index=2, id="LIG2", config={"input": {}}, ligand_identity="LIG2"),
    ]
    records = [
        BatchItemRecord(index=1, id="JZ4", status="completed", workspace=str(item1)),
        BatchItemRecord(index=2, id="LIG2", status="completed", workspace=str(item2)),
    ]
    _write_combined_analysis(tmp_path, items, records, formats=("tiff",))

    out = capsys.readouterr().out
    assert "skipped JZ4 (replica_02)" in out
    rmsd_labels = [
        line.split(",")[0]
        for line in (tmp_path / "combined" / "rmsd_comparison.csv").read_text().splitlines()[1:]
    ]
    assert rmsd_labels == ["JZ4 (replica_01)", "JZ4 (replica_10)", "LIG2"]
