"""
test_workflow_pipeline.py

End-to-end `dock2md run --config workflow.yaml` validation (DD-049/
DD-050). The full-docking cases use the real `~/E7/vina` binary and the
committed CID 3152 receptor + 2-compound SMILES library (skipped if vina
is unavailable). The ranking-layer cases exercise the ranking + CSV +
GNINA-source-verified directions directly on assembled populations (no
docking binary needed) -- deterministic, fast, and binary-independent.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

import pytest
import yaml

import dock2md.run_engine as run_engine_module
from dock2md.docking_scores import DockingScoreRecord
from dock2md.models import DockingScore, ScoreDirection
from dock2md.fingerprint import FeaturePolicy, InteractionFingerprint
from dock2md.ranking import (
    METRIC_KEY_CONTACT_SATISFACTION,
    CompoundRankingRow,
    KeyContact,
    KeyContactSet,
    RankingSpec,
    rank_compounds,
    write_final_ranking_csv,
)
from dock2md.requirement_expression import ResidueEngagementPredicate
from dock2md.run_engine import RunEngine
from dock2md.workflow_config import load_workflow_config

# DD-086: real docking-execution (vina/smina/gnina/autodock4)
# tests -- real wall time, excluded from the fast, every-push CI job.
pytestmark = pytest.mark.slow

FIXTURES_DIR = Path(__file__).parent.parent / "fixtures"


@pytest.fixture
def cid3152_receptor() -> Path:
    return FIXTURES_DIR / "cid3152" / "receptor.pdbqt"


def _require_vina(real_vina_bin):
    if real_vina_bin is None:
        pytest.skip("real vina binary not available")
    return real_vina_bin


def _run_workflow(tmp_path, doc, *, vina_bin, box):
    """Write a workflow YAML, load it, and run RunEngine on the first 2 real library rows."""
    doc.setdefault("docking", {})
    doc["docking"].setdefault("engine", "vina")
    doc["docking"]["box"] = {"center": list(box.center), "size": list(box.size)}
    path = tmp_path / "workflow.yaml"
    path.write_text(yaml.safe_dump(doc))

    workflow = load_workflow_config(path)
    # Inject the real vina binary + speed knobs the YAML deliberately does
    # not expose (test-only execution tuning).
    workflow.run_config.runner_kwargs = {"vina_bin": str(vina_bin), "exhaustiveness": 4}
    workflow.run_config.n_conformers = 5
    workflow.run_config.overwrite = True

    original = run_engine_module.discover_ligand_candidates
    run_engine_module.discover_ligand_candidates = lambda *a, **k: original(*a, **k)[:2]
    try:
        RunEngine(workflow.run_config, workflow=workflow).run()
    finally:
        run_engine_module.discover_ligand_candidates = original


def _read_csv(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle))


# ==========================================================
# Real-vina end-to-end workflows
# ==========================================================


def test_workflow_docking_score_only(tmp_path, real_vina_bin, cid3152_docking_box, cid3152_receptor):
    """Integration #1: docking-score-only single-strategy ranking end to end."""
    vina_bin = _require_vina(real_vina_bin)
    doc = {
        "receptor": str(cid3152_receptor),
        "ligands": str(FIXTURES_DIR / "ligand_library" / "smiles_library.csv"),
        "output": {
            "interactions_csv": str(tmp_path / "interactions.csv"),
            "final_ranking_csv": str(tmp_path / "final_ranking.csv"),
            "run_manifest": str(tmp_path / "manifest.json"),
        },
        "score_gate": {"threshold": 0.0},
        "ranking": {"strategy": "single", "metrics": ["docking_score"]},
    }
    _run_workflow(tmp_path, doc, vina_bin=vina_bin, box=cid3152_docking_box)

    rows = _read_csv(tmp_path / "final_ranking.csv")
    # Exactly one row per compound, at most 2 compounds.
    ids = [r["compound_id"] for r in rows]
    assert len(ids) == len(set(ids))  # no duplicate compound
    ranked = [r for r in rows if r["final_rank"]]
    assert ranked, "at least one compound ranked"
    assert {int(r["final_rank"]) for r in ranked} == set(range(1, len(ranked) + 1))
    for r in ranked:
        assert r["ranking_strategy"] == "single"
        assert r["representative_pose_primary_metric"] == "docking_score"
        assert r["docking_score"]  # populated
        assert r["docking_score_direction"] == "lower_is_better"
        assert r["heavy_atom_count"]  # DD-050 §1 persisted
        assert r["interaction_eligibility_pass"] == "true"

    manifest = json.loads((tmp_path / "manifest.json").read_text())
    assert manifest["command"] == "run"
    rs = manifest["run_stage"]
    assert rs["engine"] == "vina"
    assert rs["ranking_strategy"] == "single"
    assert rs["representative_pose_primary_metric"] == "docking_score"
    # --keep-complexes correction, disabled case: `RunManifest.write`'s
    # existing `_drop_none` (run_manifest.py) strips None-valued keys
    # entirely rather than serializing JSON null (the same convention
    # `final_ranking_csv`/`run_manifest` already follow when unset) --
    # "disabled" is therefore KEY ABSENCE, not a null value. Contrast
    # with test_workflow_keep_complexes_writes_complex_and_records_manifest
    # (enabled -> key present with the resolved directory string).
    assert "keep_complexes" not in rs["output_paths"]


def test_workflow_publication_provenance_always_on_no_flag_needed(
    tmp_path, real_vina_bin, cid3152_docking_box, cid3152_receptor,
):
    """
    DD-062B: run_manifest.json (+ its two new siblings, PROVENANCE.md/
    CITATION.txt) must be written automatically for the master-workflow
    path even when `output.run_manifest` is never set in the YAML at
    all -- unlike `interactions`/`screen`/`fingerprint`, which remain
    opt-in, unchanged. Also proves `engine_version` and the
    `embedding_seed` effective-configuration field are populated end to
    end against a real Vina binary, not merely unit-tested in isolation.
    """
    vina_bin = _require_vina(real_vina_bin)
    doc = {
        "receptor": str(cid3152_receptor),
        "ligands": str(FIXTURES_DIR / "ligand_library" / "smiles_library.csv"),
        "output": {
            "interactions_csv": str(tmp_path / "interactions.csv"),
            # Deliberately no "run_manifest" key here.
        },
        "score_gate": {"threshold": 0.0},
    }
    _run_workflow(tmp_path, doc, vina_bin=vina_bin, box=cid3152_docking_box)

    manifest_path = tmp_path / "run_manifest.json"
    provenance_path = tmp_path / "PROVENANCE.md"
    citation_path = tmp_path / "CITATION.txt"

    assert manifest_path.exists()
    assert provenance_path.exists()
    assert citation_path.exists()

    manifest = json.loads(manifest_path.read_text())
    rs = manifest["run_stage"]
    assert rs["engine"] == "vina"
    assert "vina" in rs["engine_version"].lower() or "1." in rs["engine_version"]
    # RunConfig's own dataclass default (unchanged by `_run_workflow`,
    # which only overrides n_conformers/runner_kwargs/overwrite) --
    # confirmed against real RunConfig construction, not assumed.
    assert rs["effective_configuration"]["embedding_seed"] == 42

    provenance = manifest["provenance"]
    assert provenance["python_version"]
    assert "rdkit" in provenance["dependency_versions"]

    provenance_text = provenance_path.read_text()
    assert "AutoDock Vina" in provenance_text
    assert "## Methods summary" in provenance_text

    citation_text = citation_path.read_text()
    assert "Dock2MD" in citation_text
    assert "AutoDock Vina" in citation_text
    assert "et al." not in citation_text


def test_workflow_provenance_failure_never_fails_an_otherwise_successful_run(
    tmp_path, real_vina_bin, cid3152_docking_box, cid3152_receptor, monkeypatch,
):
    """
    DD-062B review fix (item 1): an unanticipated failure inside
    provenance/manifest generation specifically must never turn an
    otherwise-successful real docking run into a reported failure.
    `RunEngine._write_run_manifest` is monkeypatched to always raise --
    `RunEngine.run()` must still return normally (no exception), proving
    the try/except around its one call site actually works end to end,
    not just in isolation.
    """
    vina_bin = _require_vina(real_vina_bin)
    doc = {
        "receptor": str(cid3152_receptor),
        "ligands": str(FIXTURES_DIR / "ligand_library" / "smiles_library.csv"),
        "output": {"interactions_csv": str(tmp_path / "interactions.csv")},
        "score_gate": {"threshold": 0.0},
    }
    doc.setdefault("docking", {})
    doc["docking"].setdefault("engine", "vina")
    doc["docking"]["box"] = {
        "center": list(cid3152_docking_box.center), "size": list(cid3152_docking_box.size),
    }
    path = tmp_path / "workflow.yaml"
    path.write_text(yaml.safe_dump(doc))

    workflow = load_workflow_config(path)
    workflow.run_config.runner_kwargs = {"vina_bin": str(vina_bin), "exhaustiveness": 4}
    workflow.run_config.n_conformers = 5
    workflow.run_config.overwrite = True

    monkeypatch.setattr(
        RunEngine, "_write_run_manifest",
        lambda self, receptor: (_ for _ in ()).throw(RuntimeError("simulated provenance failure")),
    )

    original = run_engine_module.discover_ligand_candidates
    run_engine_module.discover_ligand_candidates = lambda *a, **k: original(*a, **k)[:1]
    try:
        # Must NOT raise -- this is the entire point of the test.
        RunEngine(workflow.run_config, workflow=workflow).run()
    finally:
        run_engine_module.discover_ligand_candidates = original

    # The real scientific deliverable (interactions.csv) was written
    # regardless of the simulated provenance failure.
    assert (tmp_path / "interactions.csv").exists()
    # No manifest/provenance files exist, since _write_run_manifest
    # itself never got past raising -- but that's fine: the run as a
    # whole still succeeded.
    assert not (tmp_path / "run_manifest.json").exists()


def test_workflow_no_provenance_artifacts_written_on_genuine_pipeline_failure(
    tmp_path, real_vina_bin, cid3152_docking_box, cid3152_receptor, monkeypatch,
):
    """
    DD-062B review item 2: PROVENANCE.md/CITATION.txt/run_manifest.json
    must not exist for a run that never actually completed.

    Note on what does NOT prove this: a nonexistent receptor path was
    tried first and found NOT to trigger a genuine run()-level failure
    for Vina specifically -- `prepare_receptor` performs no Meeko
    conversion for an already-`.pdbqt` receptor (nothing to validate
    upfront), so the bad path is only ever discovered per-candidate, at
    Vina's own execution step, which IS covered by per-candidate
    failure isolation -- every candidate fails individually, logged,
    and the run still "completes" (ranking + manifest still run, now
    correctly describing a 100%-failure run). That is itself correct,
    useful behavior, not a bug -- but it means a bad receptor PATH is
    the wrong failure mode to prove this specific guarantee with.

    A genuine, ONE-TIME (non-per-candidate) failure inside receptor
    preparation itself -- forced here directly, so this test proves
    the actual structural guarantee (nothing reaches the ranking/
    manifest section at all) rather than depending on a specific
    engine's incidental validation timing.
    """
    vina_bin = _require_vina(real_vina_bin)
    doc = {
        "receptor": str(cid3152_receptor),
        "ligands": str(FIXTURES_DIR / "ligand_library" / "smiles_library.csv"),
        "output": {"interactions_csv": str(tmp_path / "interactions.csv")},
        "docking": {
            "engine": "vina",
            "box": {"center": list(cid3152_docking_box.center), "size": list(cid3152_docking_box.size)},
        },
        "score_gate": {"threshold": 0.0},
    }
    path = tmp_path / "workflow.yaml"
    path.write_text(yaml.safe_dump(doc))

    workflow = load_workflow_config(path)
    workflow.run_config.runner_kwargs = {"vina_bin": str(vina_bin)}
    workflow.run_config.overwrite = True

    from dock2md.vina_runner import VinaRunner

    monkeypatch.setattr(
        VinaRunner, "prepare_receptor",
        lambda self, *a, **k: (_ for _ in ()).throw(RuntimeError("simulated genuine receptor-prep failure")),
    )

    with pytest.raises(Exception):
        RunEngine(workflow.run_config, workflow=workflow).run()

    assert not (tmp_path / "run_manifest.json").exists()
    assert not (tmp_path / "PROVENANCE.md").exists()
    assert not (tmp_path / "CITATION.txt").exists()


def test_workflow_keep_complexes_writes_complex_and_records_manifest(
    tmp_path, real_vina_bin, cid3152_docking_box, cid3152_receptor,
):
    """
    E + F (second configuration form): proves the --keep-complexes
    correction is reachable through the `--config` workflow path (not
    just the legacy path already proven in test_run_engine.py) and that
    RunManifest.output_paths["keep_complexes"] records the EFFECTIVE
    resolved RunConfig value, not a parser default.
    """
    vina_bin = _require_vina(real_vina_bin)
    complexes_dir = tmp_path / "complexes"
    doc = {
        "receptor": str(cid3152_receptor),
        "ligands": str(FIXTURES_DIR / "ligand_library" / "smiles_library.csv"),
        "output": {
            "interactions_csv": str(tmp_path / "interactions.csv"),
            "run_manifest": str(tmp_path / "manifest.json"),
        },
        "score_gate": {"threshold": 0.0},
    }
    doc.setdefault("docking", {})
    doc["docking"].setdefault("engine", "vina")
    doc["docking"]["box"] = {
        "center": list(cid3152_docking_box.center), "size": list(cid3152_docking_box.size),
    }
    path = tmp_path / "workflow.yaml"
    path.write_text(yaml.safe_dump(doc))

    # No native YAML key exists for keep_complexes (DD-051 §2 precedent:
    # unsupported fields have no YAML representation) -- this mirrors
    # exactly how the real `--keep-complexes` CLI flag reaches
    # RunConfig.keep_complexes under `--config` (cli.py's
    # _run_run_workflow override loop), without needing a full CLI
    # subprocess for this test.
    workflow = load_workflow_config(path)
    workflow.run_config.keep_complexes = complexes_dir
    workflow.run_config.runner_kwargs = {"vina_bin": str(vina_bin), "exhaustiveness": 4}
    workflow.run_config.n_conformers = 5
    workflow.run_config.overwrite = True

    original = run_engine_module.discover_ligand_candidates
    run_engine_module.discover_ligand_candidates = lambda *a, **k: original(*a, **k)[:1]
    try:
        RunEngine(workflow.run_config, workflow=workflow).run()
    finally:
        run_engine_module.discover_ligand_candidates = original

    # DD-058F2: retained output now lives inside a candidate_index-
    # sharded subdirectory, not flat in complexes_dir -- glob recursively.
    matches = list(complexes_dir.glob("**/*_pose*_complex.pdb"))
    assert len(matches) == 1
    assert "HETATM" in matches[0].read_text()

    manifest = json.loads((tmp_path / "manifest.json").read_text())
    assert manifest["run_stage"]["output_paths"]["keep_complexes"] == str(complexes_dir)


def test_workflow_eligibility_gate(tmp_path, real_vina_bin, cid3152_docking_box, cid3152_receptor):
    """Integration #2: a mandatory contact that cannot be satisfied -> ineligible, explainable, unranked."""
    vina_bin = _require_vina(real_vina_bin)
    doc = {
        "receptor": str(cid3152_receptor),
        "ligands": str(FIXTURES_DIR / "ligand_library" / "smiles_library.csv"),
        "output": {
            "interactions_csv": str(tmp_path / "interactions.csv"),
            "final_ranking_csv": str(tmp_path / "final_ranking.csv"),
        },
        "score_gate": {"threshold": 0.0},
        # A real receptor residue (DD-353 refuses one the receptor lacks) that is never engaged as a salt bridge (an alanine)
        # -> deterministically unsatisfiable.
        "eligibility": {"mandatory": {"residue": "A:ALA6", "interaction_type": "salt_bridge"}},
        "ranking": {"strategy": "single", "metrics": ["docking_score"]},
    }
    _run_workflow(tmp_path, doc, vina_bin=vina_bin, box=cid3152_docking_box)

    rows = _read_csv(tmp_path / "final_ranking.csv")
    assert rows, "compounds present even when ineligible"
    for r in rows:
        assert r["interaction_eligibility_pass"] == "false"
        assert "A:ALA6" in r["interaction_eligibility_failure_reason"]
        assert r["final_rank"] == ""  # ineligible -> no rank, but still traceable


def test_workflow_binding_requirements_penalize_mode_never_gates(
    tmp_path, real_vina_bin, cid3152_docking_box, cid3152_receptor,
):
    """
    DD-074B, real end-to-end: the SAME deterministically-unsatisfiable
    essential residue as test_workflow_eligibility_gate above
    (A:ALA6/salt_bridge), but under 'binding_requirements.mode:
    penalize' instead of 'eligibility'. Every compound must still be
    ranked (never excluded) -- the point of penalize mode -- while
    'essential_residue_satisfaction' is a real, computed, 0.0 metric
    (A:ALA6 unsatisfied by every real compound in this library).
    """
    vina_bin = _require_vina(real_vina_bin)
    doc = {
        "meta": {"schema_version": 2},
        "receptor": str(cid3152_receptor),
        "ligands": str(FIXTURES_DIR / "ligand_library" / "smiles_library.csv"),
        "output": {
            "interactions_csv": str(tmp_path / "interactions.csv"),
            "final_ranking_csv": str(tmp_path / "final_ranking.csv"),
        },
        "score_gate": {"threshold": 0.0},
        "binding_requirements": {
            "mode": "penalize",
            "essential_residues": [{"residue": "A:ALA6", "interaction": "salt_bridge"}],
        },
        "ranking": {
            "strategy": "weighted_rank_sum",
            "metrics": {
                "docking_score": {"weight": 0.5},
                "essential_residue_satisfaction": {"weight": 0.5},
            },
        },
    }
    _run_workflow(tmp_path, doc, vina_bin=vina_bin, box=cid3152_docking_box)

    rows = _read_csv(tmp_path / "final_ranking.csv")
    assert rows, "compounds present"
    for r in rows:
        # The core DD-074B invariant, proven end-to-end: penalize mode
        # never gates -- every compound stays eligible and ranked, unlike
        # the identical residue/interaction under 'eligibility' above.
        assert r["interaction_eligibility_pass"] == "true"
        assert r["final_rank"] != ""
        assert r["essential_residue_satisfaction"] == "0.0"
        assert json.loads(r["essential_residue_satisfaction_details"]) == [
            {"contact": "feature A:ALA6:salt_bridge", "weight": 1.0, "satisfied": False}
        ]


def test_workflow_hydrogen_bonds_and_binding_site_coverage_real_metrics(
    tmp_path, real_vina_bin, cid3152_docking_box, cid3152_receptor,
):
    """
    DD-074C, real end-to-end: 'hydrogen_bonds' and 'binding_site_coverage'
    are real, computed metrics, deliberately exercised here WITHOUT any
    'meta:' section -- both are purely additive (no old-vocabulary
    equivalent being deprecated), so neither requires
    'meta.schema_version: 2', unlike 'important_residues'/
    'reference_compound'/nested-dict metrics. 'binding_site' also
    coexists here with plain OLD-style list-form 'metrics'/'weights',
    proving it never triggers the old/new vocabulary-mixing rejection.
    """
    vina_bin = _require_vina(real_vina_bin)
    doc = {
        "receptor": str(cid3152_receptor),
        "ligands": str(FIXTURES_DIR / "ligand_library" / "smiles_library.csv"),
        "output": {
            "interactions_csv": str(tmp_path / "interactions.csv"),
            "final_ranking_csv": str(tmp_path / "final_ranking.csv"),
        },
        "score_gate": {"threshold": 0.0},
        "ranking": {
            "strategy": "weighted_rank_sum",
            "metrics": ["docking_score", "hydrogen_bonds", "binding_site_coverage"],
            "weights": [0.6, 0.2, 0.2],
            # Same deterministically-unengaged synthetic residue as the
            # eligibility/penalize tests above -- guarantees a real,
            # reproducible 0.0 coverage value without depending on the
            # actual (nondeterministic-across-vina-versions) docked pose.
            "binding_site": {"residues": ["A:ALA6"]},
        },
    }
    _run_workflow(tmp_path, doc, vina_bin=vina_bin, box=cid3152_docking_box)

    rows = _read_csv(tmp_path / "final_ranking.csv")
    assert rows, "compounds present"
    for r in rows:
        assert r["interaction_eligibility_pass"] == "true"
        assert r["final_rank"] != ""
        # A real, non-negative count -- not asserting a specific number,
        # since the exact docked pose (and thus real hydrogen-bond count)
        # is not pinned by this test, only that the metric is genuinely
        # computed end-to-end.
        assert float(r["hydrogen_bonds"]) >= 0.0
        assert r["binding_site_coverage"] == "0.0"
        assert json.loads(r["binding_site_coverage_details"]) == [
            {"contact": "residue A:ALA6 engaged", "weight": 1.0, "satisfied": False}
        ]


def test_workflow_per_heavy_atom_rank_sum(tmp_path, real_vina_bin, cid3152_docking_box, cid3152_receptor):
    """Integration #4 + #7: docking_score + docking_score_per_heavy_atom via rank_sum."""
    vina_bin = _require_vina(real_vina_bin)
    doc = {
        "receptor": str(cid3152_receptor),
        "ligands": str(FIXTURES_DIR / "ligand_library" / "smiles_library.csv"),
        "output": {
            "interactions_csv": str(tmp_path / "interactions.csv"),
            "final_ranking_csv": str(tmp_path / "final_ranking.csv"),
        },
        "score_gate": {"threshold": 0.0},
        "ranking": {
            "strategy": "rank_sum",
            "metrics": ["docking_score", "docking_score_per_heavy_atom"],
        },
    }
    _run_workflow(tmp_path, doc, vina_bin=vina_bin, box=cid3152_docking_box)

    rows = _read_csv(tmp_path / "final_ranking.csv")
    ranked = [r for r in rows if r["final_rank"]]
    assert ranked
    for r in ranked:
        assert r["docking_score"] and r["docking_score_per_heavy_atom"]
        assert r["docking_score_rank"]  # component ranks present for rank_sum
        assert r["docking_score_per_heavy_atom_rank"]
        assert r["aggregate_rank_value"]


# ==========================================================
# Ranking-layer integration (binary-independent, deterministic)
# ==========================================================


def _gnina_row(cid, cnnscore, cnnaffinity, minaff, hac=20, pose=1):
    ds = DockingScore(engine="gnina", name="CNNscore", value=cnnscore,
                      direction=ScoreDirection.HIGHER_IS_BETTER, units=None)
    return CompoundRankingRow(
        compound_id=cid, representative_pose=pose,
        representative_pose_primary_metric="cnn_affinity", docking_engine="gnina",
        docking_score=ds, heavy_atom_count=hac,
        raw_scores={"CNNaffinity": cnnaffinity, "minimizedAffinity": minaff},
        query_fingerprint=None,
    )


def test_final_ranking_csv_gnina_components_and_directions(tmp_path):
    """
    Integration #6 (ranking-layer): GNINA metric components with the real,
    source-verified directions (EV-RANK-001/003). Execution primary is
    CNNscore; ranking is by cnn_affinity (higher_is_better).
    """
    rows = [
        _gnina_row("A", cnnscore=0.9, cnnaffinity=5.0, minaff=-8.0),
        _gnina_row("B", cnnscore=0.7, cnnaffinity=7.5, minaff=-9.0),  # best cnn_affinity
        _gnina_row("C", cnnscore=0.8, cnnaffinity=6.0, minaff=-7.0),
    ]
    spec = RankingSpec(strategy="single", metrics=("cnn_affinity",), primary_metric="cnn_affinity")
    from dock2md.ranking import rank_compounds
    ranked = rank_compounds(rows, spec)
    # higher cnn_affinity = better -> B, C, A
    assert [r.compound_id for r in ranked] == ["B", "C", "A"]

    out = tmp_path / "final_ranking.csv"
    write_final_ranking_csv(ranked, [], spec, out)
    data = {r["compound_id"]: r for r in _read_csv(out)}
    assert data["B"]["final_rank"] == "1"
    assert data["B"]["cnn_affinity"] == "7.5"
    # execution-vs-ranking primary distinction is explicit in the CSV
    assert data["B"]["execution_primary_score"] == "CNNscore"
    assert data["B"]["representative_pose_primary_metric"] == "cnn_affinity"


def test_ranking_reads_real_gnina_adapter_field_names():
    """
    AUDIT-hardening: the ranking layer's GNINA term names must match the
    REAL adapter output, not just synthetic dicts. Scans the committed real
    GNINA fixture (parser needs no gnina binary) and proves ranking reads
    each term + selects a representative pose from genuine raw_scores.
    """
    from dock2md.gnina_parser import scan_gnina_scores
    from dock2md.ranking import (
        GNINA_METRIC_TERMS, METRIC_CNN_AFFINITY, METRIC_MINIMIZED_AFFINITY,
        gnina_term_value, select_representative_record,
    )

    fixture = FIXTURES_DIR / "smina_gnina" / "cid3152_gnina_out.pdbqt"
    recs, failures = scan_gnina_scores([fixture], primary_score="CNNscore")
    assert not failures and len(recs) >= 2

    # Real raw_scores carry exactly the two non-primary GNINA terms.
    assert set((recs[0].raw_scores or {})) == {"CNNaffinity", "minimizedAffinity"}
    # Ranking reads them by the SAME constants the parser emits (not None).
    assert gnina_term_value(recs[0].score, recs[0].raw_scores, GNINA_METRIC_TERMS[METRIC_CNN_AFFINITY]) is not None
    assert gnina_term_value(recs[0].score, recs[0].raw_scores, GNINA_METRIC_TERMS[METRIC_MINIMIZED_AFFINITY]) is not None
    # Representative selection by cnn_affinity works on the real records.
    best = select_representative_record(recs, "cnn_affinity")
    assert best.pose in {r.pose for r in recs}


def test_final_ranking_csv_ineligible_rows_explainable(tmp_path):
    ds = DockingScore(engine="vina", name="vina_affinity", value=-10.0,
                      direction=ScoreDirection.LOWER_IS_BETTER, units="kcal/mol")

    def row(cid, eligible, reason=""):
        return CompoundRankingRow(
            compound_id=cid, representative_pose=1,
            representative_pose_primary_metric="docking_score", docking_engine="vina",
            docking_score=ds, heavy_atom_count=20, raw_scores=None, query_fingerprint=None,
            interaction_eligibility_pass=eligible,
            interaction_eligibility_failure_reason=reason,
        )

    eligible = [row("OK", True)]
    ineligible = [row("BAD", False, "missing residue A:ASP123 engaged")]
    spec = RankingSpec(strategy="single", metrics=("docking_score",), primary_metric="docking_score")
    # emulate a completed ranking pass for the eligible row
    eligible[0].final_rank = 1
    eligible[0].metric_values["docking_score"] = -10.0

    out = tmp_path / "final_ranking.csv"
    write_final_ranking_csv(eligible, ineligible, spec, out)
    data = {r["compound_id"]: r for r in _read_csv(out)}
    assert data["OK"]["final_rank"] == "1"
    assert data["OK"]["interaction_eligibility_pass"] == "true"
    assert data["BAD"]["final_rank"] == ""
    assert data["BAD"]["interaction_eligibility_pass"] == "false"
    assert data["BAD"]["interaction_eligibility_failure_reason"] == "missing residue A:ASP123 engaged"
    # DD-051 §1: requested_count is a run-configuration constant, known
    # for every row; available_count is only known for eligible/ranked
    # rows (never computed for ineligible ones).
    assert data["OK"]["ranking_metrics_requested_count"] == "1"
    assert data["OK"]["ranking_metrics_available_count"] == "1"
    assert data["BAD"]["ranking_metrics_requested_count"] == "1"
    assert data["BAD"]["ranking_metrics_available_count"] == ""


def test_final_ranking_csv_coverage_columns(tmp_path):
    """DD-051 §1: ranking_metrics_requested_count/available_count for complete, partial, and zero coverage."""
    ds = DockingScore(engine="vina", name="vina_affinity", value=-10.0,
                      direction=ScoreDirection.LOWER_IS_BETTER, units="kcal/mol")

    def row(cid):
        return CompoundRankingRow(
            compound_id=cid, representative_pose=1,
            representative_pose_primary_metric="docking_score", docking_engine="vina",
            docking_score=ds, heavy_atom_count=20, raw_scores=None, query_fingerprint=None,
        )

    complete = row("COMPLETE")
    complete.metric_values = {"docking_score": -10.0, "fingerprint_similarity": 0.5}
    complete.final_rank = 1

    partial = row("PARTIAL")
    partial.metric_values = {"docking_score": -9.0, "fingerprint_similarity": None}
    partial.final_rank = 2

    zero = row("ZERO")
    zero.metric_values = {"docking_score": None, "fingerprint_similarity": None}
    zero.final_rank = 3

    spec = RankingSpec(
        strategy="rank_sum", metrics=("docking_score", "fingerprint_similarity"),
        primary_metric="docking_score",
    )
    out = tmp_path / "final_ranking.csv"
    write_final_ranking_csv([complete, partial, zero], [], spec, out)
    data = {r["compound_id"]: r for r in _read_csv(out)}

    for cid in ("COMPLETE", "PARTIAL", "ZERO"):
        assert data[cid]["ranking_metrics_requested_count"] == "2"
    assert data["COMPLETE"]["ranking_metrics_available_count"] == "2"
    assert data["PARTIAL"]["ranking_metrics_available_count"] == "1"
    assert data["ZERO"]["ranking_metrics_available_count"] == "0"

    # Deterministic column order: both coverage columns sit in the base
    # fieldnames, right after ranking_strategy and before the per-metric
    # columns.
    with open(out, newline="") as handle:
        header = next(csv.reader(handle))
    assert header.index("ranking_metrics_requested_count") == header.index("ranking_strategy") + 1
    assert header.index("ranking_metrics_available_count") == header.index("ranking_metrics_requested_count") + 1
    assert header.index("ranking_strategy") > header.index("docking_score")  # base-fieldname order sanity


def test_final_ranking_csv_key_contact_details_round_trips_through_csv(tmp_path):
    """DD-051 §4: key_contact_details is valid, escaped-correctly, round-trippable JSON via csv.DictReader."""
    policy = FeaturePolicy.default()
    ds = DockingScore(engine="vina", name="vina_affinity", value=-10.0,
                      direction=ScoreDirection.LOWER_IS_BETTER, units="kcal/mol")

    def fp(features):
        return InteractionFingerprint(
            identifier="q", pose=1, score_value=-10.0, features=frozenset(features),
            chemistry_basis="reference_chemistry",
            feature_policy_id=policy.policy_id, feature_policy=policy.policy_string,
        )

    def row(cid, query):
        return CompoundRankingRow(
            compound_id=cid, representative_pose=1,
            representative_pose_primary_metric="docking_score", docking_engine="vina",
            docking_score=ds, heavy_atom_count=20, raw_scores=None, query_fingerprint=query,
        )

    ok = row("OK", fp(["A:ASP123:hydrogen_bond"]))
    failed = row("FAILED", None)

    contacts = KeyContactSet(contacts=(
        KeyContact(ResidueEngagementPredicate("A:ASP123"), 1.0),
    ))
    spec = RankingSpec(
        strategy="single", metrics=(METRIC_KEY_CONTACT_SATISFACTION,), primary_metric="docking_score",
    )
    ranked = rank_compounds([ok, failed], spec, key_contacts=contacts)

    out = tmp_path / "final_ranking.csv"
    write_final_ranking_csv(ranked, [], spec, out)
    data = {r["compound_id"]: r for r in _read_csv(out)}

    # Column immediately follows its parent metric column.
    with open(out, newline="") as handle:
        header = next(csv.reader(handle))
    assert header.index("key_contact_details") == header.index("key_contact_satisfaction") + 1

    entries = json.loads(data["OK"]["key_contact_details"])
    assert entries == [{"contact": "residue A:ASP123 engaged", "weight": 1.0, "satisfied": True}]
    # Technical failure -> blank, not converted to an all-false JSON array.
    assert data["FAILED"]["key_contact_details"] == ""
    assert data["FAILED"]["key_contact_satisfaction"] == ""
