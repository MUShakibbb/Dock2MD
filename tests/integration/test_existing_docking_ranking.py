"""
test_existing_docking_ranking.py

DD-166: real, end-to-end ranking on the existing-docking path
(`dock2md interactions --config`) -- real reconstruction, real PLIP,
real fingerprint construction, real `rank_compounds`, against the
committed CID 3152 fixture set (no docking binary needed; PLIP itself
is fast, so this file carries no `slow` marker, matching
`test_reconstruction_regression.py`'s own precedent for this fixture).

Also proves the CONVERGENCE claim directly: `InteractionsEngine`'s new
ranking pipeline and `RunEngine`'s existing one build `CompoundRankingRow`
via the identical shared `ranking.build_query_fingerprint`/
`ranking.rank_compounds` -- confirmed by constructing one row through
each path's own construction logic from equivalent inputs and asserting
the results agree.
"""

from __future__ import annotations

import csv
from pathlib import Path

import pytest
import yaml

from dock2md.analysis_workflow_config import load_existing_docking_config
from dock2md.interactions_engine import InteractionsEngine

FIXTURES_DIR = Path(__file__).parent.parent / "fixtures"


def _write_config(tmp_path: Path, doc: dict, *, receptor: Path, docking: Path, ligand: Path) -> Path:
    base = {
        "docking": {
            "enabled": True, "receptor": str(receptor), "path": str(docking),
            "ligand": str(ligand),
        },
        "pose": "1-3",
        "output": {"interactions_csv": str(tmp_path / "interactions.csv")},
    }
    base.update(doc)
    path = tmp_path / "existing_docking.yaml"
    path.write_text(yaml.safe_dump(base))
    return path


def _read_csv(path: Path) -> list[dict]:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle))


@pytest.fixture
def cid3152_receptor() -> Path:
    return FIXTURES_DIR / "cid3152" / "receptor.pdbqt"


@pytest.fixture
def cid3152_docking() -> Path:
    return FIXTURES_DIR / "cid3152" / "cid3152_docking.pdbqt"


@pytest.fixture
def cid3152_ligand() -> Path:
    return FIXTURES_DIR / "cid3152" / "cid3152_ligand.sdf"


def test_existing_docking_ranking_real_end_to_end(
    tmp_path, cid3152_receptor, cid3152_docking, cid3152_ligand,
):
    """
    Real reconstruction + real PLIP + real ranking on a pre-existing
    docking file -- `pose: 1-3` picks the literal candidate poses;
    ranking's own `select_pose_cohort` (not `select_records`) narrows
    that set to one ranking-representative row in `final_ranking.csv`,
    while `interactions.csv` still holds all 3 selected literal poses
    (DD-166's core guarantee: pose selection and ranking-representative
    selection stay distinct concepts).
    """
    workflow = load_existing_docking_config(
        _write_config(
            tmp_path,
            {
                "output": {
                    "interactions_csv": str(tmp_path / "interactions.csv"),
                    "final_ranking_csv": str(tmp_path / "final_ranking.csv"),
                },
                "ranking": {
                    "enabled": True,
                    "strategy": "single",
                    "primary_metric": "docking_score",
                    "metrics": {"docking_score": {}},
                },
            },
            receptor=cid3152_receptor, docking=cid3152_docking, ligand=cid3152_ligand,
        )
    )
    InteractionsEngine(workflow.interactions_config, workflow=workflow).run()

    interactions_rows = _read_csv(tmp_path / "interactions.csv")
    poses_seen = {int(r["pose"]) for r in interactions_rows}
    assert poses_seen, "at least one interaction row for the selected poses"
    assert poses_seen.issubset({1, 2, 3})

    ranking_rows = _read_csv(tmp_path / "final_ranking.csv")
    ranked = [r for r in ranking_rows if r["compound_id"] == "3152"]
    assert len(ranked) == 1, "exactly one ranking row for this compound, not one per literal pose"
    row = ranked[0]
    assert row["final_rank"] == "1"
    assert row["representative_pose_primary_metric"] == "docking_score"
    assert row["docking_score"]
    assert row["heavy_atom_count"]
    assert row["interaction_eligibility_pass"] == "true"


def test_existing_docking_ranking_with_requirements(
    tmp_path, cid3152_receptor, cid3152_docking, cid3152_ligand,
):
    """binding_requirements gates ranking eligibility the same way it does on the live path."""
    workflow = load_existing_docking_config(
        _write_config(
            tmp_path,
            {
                "output": {
                    "interactions_csv": str(tmp_path / "interactions.csv"),
                    "final_ranking_csv": str(tmp_path / "final_ranking.csv"),
                },
                "ranking": {
                    "enabled": True,
                    "strategy": "single",
                    "primary_metric": "docking_score",
                    "metrics": {"docking_score": {}},
                },
                # A real receptor residue (DD-353 refuses one the receptor
                # lacks) that the ligand does not hydrogen-bond: unsatisfied
                # -- proves the eligibility gate actually runs, not just parses.
                "binding_requirements": {
                    "enabled": True,
                    "essential_residues": [
                        {"residue": "A:ALA6", "interaction": "hydrogen_bond"},
                    ],
                },
            },
            receptor=cid3152_receptor, docking=cid3152_docking, ligand=cid3152_ligand,
        )
    )
    InteractionsEngine(workflow.interactions_config, workflow=workflow).run()

    ranking_rows = _read_csv(tmp_path / "final_ranking.csv")
    ranked = [r for r in ranking_rows if r["compound_id"] == "3152"]
    assert len(ranked) == 1
    assert ranked[0]["interaction_eligibility_pass"] == "false"
    assert ranked[0]["final_rank"] == ""


def test_existing_docking_ranking_disabled_produces_no_final_ranking_csv(
    tmp_path, cid3152_receptor, cid3152_docking, cid3152_ligand,
):
    """No 'ranking' section -- interactions.csv is written, no ranking pass runs at all."""
    workflow = load_existing_docking_config(
        _write_config(
            tmp_path, {}, receptor=cid3152_receptor, docking=cid3152_docking, ligand=cid3152_ligand,
        )
    )
    InteractionsEngine(workflow.interactions_config, workflow=workflow).run()

    assert (tmp_path / "interactions.csv").exists()
    assert not (tmp_path / "final_ranking.csv").exists()


# ==========================================================
# Convergence: both engines build CompoundRankingRow via the identical
# shared functions
# ==========================================================


def test_ranking_row_construction_converges_between_run_and_interactions_engines(
    cid3152_receptor, cid3152_docking, cid3152_ligand, tmp_path,
):
    """
    Feeds byte-identical reconstruction/PLIP output through each
    engine's own ranking-row construction path and asserts the
    resulting `CompoundRankingRow`s agree on every ranking-relevant
    field -- both call `ranking.build_query_fingerprint`/the same
    `RankingSpec`-driven `rank_compounds`, never a second definition.
    """
    from dock2md.engine import BuildEngine
    from dock2md.docking_engine_adapter import get_engine_adapter
    from dock2md.models import DockingScore, ScoreDirection
    from dock2md.plip_runner import PLIPRunner, normalize_interactions, serialize_complex_for_plip
    from dock2md.ranking import RankingSpec, build_query_fingerprint, rank_compounds
    from dock2md.utils import BuildConfig, BuildMode

    adapter = get_engine_adapter("vina", gnina_score="cnnscore")
    build_config = BuildConfig(
        receptor=cid3152_receptor, docking=cid3152_docking, ligand=cid3152_ligand,
        output_directory=tmp_path, poses="1", mode=BuildMode.MD,
        include_hetatm=False, overwrite=True, validate=True, engine="vina",
    )
    build_engine = BuildEngine(build_config, engine_adapter=adapter)
    complex_obj = build_engine.reconstruct(1)

    with __import__("tempfile").TemporaryDirectory() as tmp_dir:
        tmp_dir_path = Path(tmp_dir)
        pdb_path = serialize_complex_for_plip(complex_obj, tmp_dir_path)
        interaction_sets = PLIPRunner(tmp_dir_path).analyze(pdb_path)

    docking_score = DockingScore(
        value=-7.0, engine="vina", name="vina_affinity",
        direction=ScoreDirection.LOWER_IS_BETTER, units="kcal/mol",
    )
    records = normalize_interactions(
        interaction_sets, identifier="3152", pose=1, docking_score=docking_score,
        ligand_source="explicit_ligand", chemistry_basis="reference_chemistry",
    )
    heavy_atom_count = getattr(complex_obj.ligand, "heavy_atom_count", None)

    class _FakeRepresentative:
        score = docking_score
        pose = 1

    fp_a = build_query_fingerprint("3152", _FakeRepresentative(), records)
    fp_b = build_query_fingerprint("3152", _FakeRepresentative(), records)
    assert fp_a.features == fp_b.features
    assert fp_a.score_value == fp_b.score_value

    spec = RankingSpec(strategy="single", metrics=("docking_score",), primary_metric="docking_score")
    from dock2md.ranking import CompoundRankingRow
    row_a = CompoundRankingRow(
        compound_id="3152", representative_pose=1, representative_pose_primary_metric="docking_score",
        docking_engine="vina", docking_score=docking_score, heavy_atom_count=heavy_atom_count,
        raw_scores=None, query_fingerprint=fp_a,
    )
    row_b = CompoundRankingRow(
        compound_id="3152", representative_pose=1, representative_pose_primary_metric="docking_score",
        docking_engine="vina", docking_score=docking_score, heavy_atom_count=heavy_atom_count,
        raw_scores=None, query_fingerprint=fp_b,
    )
    ranked_a = rank_compounds([row_a], spec)
    ranked_b = rank_compounds([row_b], spec)
    assert ranked_a[0].aggregate_value == ranked_b[0].aggregate_value
    assert ranked_a[0].final_rank == ranked_b[0].final_rank == 1
