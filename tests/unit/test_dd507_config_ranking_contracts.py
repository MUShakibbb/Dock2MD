"""
test_dd507_config_ranking_contracts.py

DD-507: close the four config-contract and ranking defects surfaced during the
v0.5.0 declarative workflow & ranking audit:

1. `profile_csv` receptor-PDB validation at config load (`validate-config`,
   `load_workflow_config`, `load_rank_config --receptor`, `load_existing_docking_config`)
   AND working `_` blank-chain wildcard matching in `curated_profile_coverage`,
   `compute_retention`, and `rank_compounds` (matching `templates/interaction_profile.csv`).
2. `ranking.matched_feature_keys` reading `predicate.residue` (not nonexistent
   `.residue_key`) so untyped `- A:RES` contacts under `important_residue_coverage.geometry:
   enabled: true` grade their best contact rather than degrading silently to 1.0.
3. `InteractionsEngine._run_interactions_csv_input` forwarding `eligibility_expression`
   (and reducing multi-pose datasets to one representative row per compound) so
   `dock2md interactions --config` in `interactions_csv:` mode enforces
   `binding_requirements` and `complex_requirements`.
4. `curated_site_contact_score` refused at config load (`validate-config`) when
   declared in workflow YAML (Python-API-only metric) rather than failing late at
   rank time.
"""

from __future__ import annotations

import csv
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

from dock2md.analysis_workflow_config import (
    AnalysisWorkflowConfigError,
    load_existing_docking_config,
)
from dock2md.curated_site_score import CuratedSite
from dock2md.fingerprint import FeaturePolicy, InteractionFingerprint, build_geometry_index
from dock2md.interaction_dataset import InteractionRecord
from dock2md.interaction_profile import (
    build_profile_fingerprint,
    curated_profile_coverage,
    matching_query_features,
)
from dock2md.interactions_engine import InteractionsEngine
from dock2md.models import DockingScore, ScoreDirection
from dock2md.rank_engine import load_rank_config
from dock2md.ranking import (
    CompoundRankingRow,
    GeometryScoring,
    KeyContact,
    KeyContactSet,
    METRIC_CURATED_SITE_CONTACT_SCORE,
    METRIC_DOCKING_SCORE,
    METRIC_FINGERPRINT_SIMILARITY,
    RankingSpec,
    STRATEGY_SINGLE,
    STRATEGY_WEIGHTED_RANK_SUM,
    matched_feature_keys,
    rank_compounds,
)
from dock2md.requirement_expression import ResidueEngagementPredicate
from dock2md.retention import compute_retention
from dock2md.workflow_config import WorkflowConfigError, load_workflow_config

_POLICY = FeaturePolicy.default()
_INTERACTIONS_HEADER = ",".join(InteractionRecord.FIELDNAMES)
_SUMMARY_HEADER = (
    "identifier,pose,cid,ligand_source,status,interaction_count,"
    "chemistry_basis,failure_stage,exception_type,message,"
    "heavy_atom_count,docking_engine,score_name,score_value,"
    "score_direction,score_units,raw_scores_json"
)


def _write_receptor(tmp_path: Path, residues: list[tuple[str, str, str | int]]) -> Path:
    path = tmp_path / "receptor.pdb"
    lines = []
    for idx, (resname, chain, resnum) in enumerate(residues, start=1):
        res_text = str(resnum)
        if res_text[-1].isalpha():
            num_part, icode = res_text[:-1], res_text[-1]
        else:
            num_part, icode = res_text, " "
        lines.append(
            f"ATOM  {idx:>5}  CA  {resname:>3} {chain}{int(num_part):>4}{icode}"
            "   0.000   0.000   0.000  1.00  0.00           C"
        )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def _query_fp(features, geometry_triples=(), *, identifier="cand", pose=1):
    return InteractionFingerprint(
        identifier=identifier,
        pose=pose,
        score_value=-8.0,
        features=frozenset(features),
        chemistry_basis="reference_chemistry",
        ligand_source="explicit_ligand",
        feature_policy_id=_POLICY.policy_id,
        feature_policy=_POLICY.policy_string,
        geometry=build_geometry_index(list(geometry_triples)),
    )


def _workflow_yaml(tmp_path: Path, receptor: Path, ranking_block: str) -> Path:
    tmp_path.mkdir(parents=True, exist_ok=True)
    lig = tmp_path / "ligands.sdf"
    lig.write_text("dummy\n", encoding="utf-8")
    cfg = tmp_path / "workflow.yaml"
    cfg.write_text(
        "meta:\n  schema_version: 2\n"
        f"receptor: {receptor}\n"
        f"ligands: {lig}\n"
        "docking:\n"
        "  engine: vina\n"
        "  box:\n"
        "    center:\n"
        "      enabled: true\n"
        "      coordinates: [0.0, 0.0, 0.0]\n"
        "      size: [20.0, 20.0, 20.0]\n"
        "output:\n"
        f"  interactions_csv: {tmp_path / 'i.csv'}\n"
        f"  final_ranking_csv: {tmp_path / 'r.csv'}\n"
        + ranking_block,
        encoding="utf-8",
    )
    return cfg


# ====================================================================
# 1. profile_csv receptor validation + `_` blank-chain wildcard matching
# ====================================================================


def test_profile_csv_nonexistent_explicit_residue_refused_at_config_load(tmp_path):
    receptor = _write_receptor(tmp_path, [("GLY", "H", 216), ("LEU", "H", 60), ("TRP", "H", "60D")])
    profile = tmp_path / "bad_explicit.csv"
    profile.write_text(
        "chain,residue,interaction_type\n"
        "A,TRP999,hydrogen_bond\n",
        encoding="utf-8",
    )
    cfg = _workflow_yaml(
        tmp_path,
        receptor,
        "ranking:\n"
        "  strategy: weighted_rank_sum\n"
        "  metrics:\n"
        "    docking_score:\n      weight: 0.5\n"
        "    interaction_similarity:\n      weight: 0.5\n"
        f"      reference_compound:\n        profile_csv: {profile}\n",
    )
    with pytest.raises(WorkflowConfigError, match=r"A:TRP999.*does not match the receptor"):
        load_workflow_config(cfg)


def test_profile_csv_wrong_resname_with_insertion_code_refused_at_config_load(tmp_path):
    receptor = _write_receptor(tmp_path, [("LEU", "H", 60), ("TRP", "H", "60D")])
    profile = tmp_path / "bad_icode.csv"
    profile.write_text(
        "chain,residue,interaction_type\n"
        "H,TRP60,hydrophobic\n",
        encoding="utf-8",
    )
    cfg = _workflow_yaml(
        tmp_path,
        receptor,
        "ranking:\n"
        "  strategy: weighted_rank_sum\n"
        "  metrics:\n"
        "    docking_score:\n      weight: 0.5\n"
        "    interaction_similarity:\n      weight: 0.5\n"
        f"      reference_compound:\n        profile_csv: {profile}\n",
    )
    with pytest.raises(WorkflowConfigError, match=r"chain H residue 60 is LEU"):
        load_workflow_config(cfg)


def test_profile_csv_nonexistent_blank_chain_residue_refused_at_config_load(tmp_path):
    receptor = _write_receptor(tmp_path, [("GLY", "H", 216)])
    profile = tmp_path / "bad_wildcard.csv"
    profile.write_text(
        "chain,residue,interaction_type\n"
        "_,TRP999,hydrogen_bond\n",
        encoding="utf-8",
    )
    cfg = _workflow_yaml(
        tmp_path,
        receptor,
        "ranking:\n"
        "  strategy: weighted_rank_sum\n"
        "  metrics:\n"
        "    docking_score:\n      weight: 0.5\n"
        "    interaction_similarity:\n      weight: 0.5\n"
        f"      reference_compound:\n        profile_csv: {profile}\n",
    )
    with pytest.raises(WorkflowConfigError, match=r"TRP999.*does not match any residue in the receptor"):
        load_workflow_config(cfg)


def test_profile_csv_valid_blank_chain_passes_config_load_and_wildcard_matches(tmp_path):
    receptor = _write_receptor(tmp_path, [("GLY", "H", 216), ("TRP", "H", "60D")])
    profile = tmp_path / "wildcard.csv"
    profile.write_text(
        "chain,residue,interaction_type,distance,angle\n"
        "_,GLY216,hydrogen_bond,<=3.4,\n"
        "_,TRP60D,hydrophobic,,\n",
        encoding="utf-8",
    )
    cfg = _workflow_yaml(
        tmp_path,
        receptor,
        "ranking:\n"
        "  strategy: weighted_rank_sum\n"
        "  metrics:\n"
        "    docking_score:\n      weight: 0.5\n"
        "    interaction_similarity:\n      weight: 0.5\n"
        f"      reference_compound:\n        profile_csv: {profile}\n",
    )
    loaded = load_workflow_config(cfg)
    ref = loaded.reference_fingerprint

    assert matching_query_features("_:GLY216:hydrogen_bond", {"H:GLY216:hydrogen_bond"}) == (
        "H:GLY216:hydrogen_bond",
    )

    good_q = _query_fp(
        {"H:GLY216:hydrogen_bond", "H:TRP60D:hydrophobic", "H:SER195:hydrogen_bond"},
        [("H:GLY216:hydrogen_bond", 2.9, 160.0)],
        identifier="good",
    )
    far_q = _query_fp(
        {"H:GLY216:hydrogen_bond", "H:TRP60D:hydrophobic"},
        [("H:GLY216:hydrogen_bond", 3.9, 160.0)],
        identifier="far",
    )
    assert curated_profile_coverage(good_q, ref) == pytest.approx(1.0)
    assert curated_profile_coverage(far_q, ref) == pytest.approx(0.5)

    ret = compute_retention(good_q, ref, enforce_chemistry_basis=False)
    assert ret.shared_features == frozenset({"_:GLY216:hydrogen_bond", "_:TRP60D:hydrophobic"})
    assert ret.lost_reference_features == frozenset()
    assert ret.gained_query_features == frozenset({"H:SER195:hydrogen_bond"})
    assert ret.reference_retention_fraction == pytest.approx(1.0)


def test_profile_csv_presence_only_wildcard_scores_nonzero_in_rank_compounds(tmp_path):
    profile = tmp_path / "presence_wc.csv"
    profile.write_text(
        "chain,residue,interaction_type\n"
        "_,GLY216,hydrogen_bond\n"
        ",TRP60D,hydrophobic\n",
        encoding="utf-8",
    )
    ref = build_profile_fingerprint(profile)
    row_hit = CompoundRankingRow(
        compound_id="hit",
        representative_pose=1,
        representative_pose_primary_metric=METRIC_DOCKING_SCORE,
        docking_engine="vina",
        docking_score=DockingScore("vina", "affinity", -8.0, ScoreDirection.LOWER_IS_BETTER, "kcal/mol"),
        heavy_atom_count=20,
        raw_scores=None,
        query_fingerprint=_query_fp({"H:GLY216:hydrogen_bond", "H:TRP60D:hydrophobic"}, identifier="hit"),
    )
    row_miss = CompoundRankingRow(
        compound_id="miss",
        representative_pose=1,
        representative_pose_primary_metric=METRIC_DOCKING_SCORE,
        docking_engine="vina",
        docking_score=DockingScore("vina", "affinity", -9.5, ScoreDirection.LOWER_IS_BETTER, "kcal/mol"),
        heavy_atom_count=20,
        raw_scores=None,
        query_fingerprint=_query_fp({"H:SER195:hydrogen_bond"}, identifier="miss"),
    )
    spec = RankingSpec(
        strategy=STRATEGY_WEIGHTED_RANK_SUM,
        metrics=(METRIC_DOCKING_SCORE, METRIC_FINGERPRINT_SIMILARITY),
        primary_metric=METRIC_DOCKING_SCORE,
        weights=(0.2, 0.8),
    )
    ranked = rank_compounds([row_hit, row_miss], spec, reference_fingerprint=ref)
    assert ranked[0].compound_id == "hit"
    assert ranked[0].metric_values[METRIC_FINGERPRINT_SIMILARITY] == pytest.approx(1.0)
    assert ranked[1].metric_values[METRIC_FINGERPRINT_SIMILARITY] == pytest.approx(0.0)


def test_rank_config_validates_profile_csv_when_receptor_supplied_and_allows_without(tmp_path):
    receptor = _write_receptor(tmp_path, [("GLY", "H", 216)])
    bad_profile = tmp_path / "bad.csv"
    bad_profile.write_text("chain,residue,interaction_type\nA,TRP999,hydrogen_bond\n", encoding="utf-8")
    ranking_dict = {
        "strategy": "weighted_rank_sum",
        "metrics": {
            "docking_score": {"weight": 0.5},
            "interaction_similarity": {
                "weight": 0.5,
                "reference_compound": {"profile_csv": str(bad_profile)},
            },
        },
    }
    # Without receptor: curated profile still loads (DD-205 standalone contract)
    cfg, _ = load_rank_config(
        interactions_csv=tmp_path / "i.csv",
        final_ranking_csv=tmp_path / "r.csv",
        ranking_dict=ranking_dict,
        receptor=None,
    )
    assert cfg.reference_fingerprint is not None

    # With receptor: nonexistent residue is caught at load time
    with pytest.raises(WorkflowConfigError, match=r"A:TRP999.*does not match the receptor"):
        load_rank_config(
            interactions_csv=tmp_path / "i.csv",
            final_ranking_csv=tmp_path / "r.csv",
            ranking_dict=ranking_dict,
            receptor=receptor,
        )


# ====================================================================
# 2. matched_feature_keys grades untyped ResidueEngagementPredicate
# ====================================================================


def test_matched_feature_keys_and_geometry_grade_untyped_residue_predicate():
    pred = ResidueEngagementPredicate("H:GLY216")
    good = _query_fp(
        {"H:GLY216:hydrogen_bond"},
        [("H:GLY216:hydrogen_bond", 2.9, 170.0)],
        identifier="good",
    )
    stretched = _query_fp(
        {"H:GLY216:hydrogen_bond"},
        [("H:GLY216:hydrogen_bond", 3.9, 150.0)],
        identifier="stretched",
    )
    assert matched_feature_keys(pred, stretched) == ("H:GLY216:hydrogen_bond",)

    kcs = KeyContactSet(contacts=(KeyContact(predicate=pred, weight=1.0),))
    good_score = kcs.satisfaction(good, use_geometry=True)
    stretched_score = kcs.satisfaction(stretched, use_geometry=True)

    assert good_score == pytest.approx(1.0)
    assert 0.0 < stretched_score < 0.25  # previously degraded silently to 1.0
    assert kcs.satisfaction(stretched, use_geometry=False) == pytest.approx(1.0)


def test_untyped_residue_geometry_takes_best_contact_on_that_residue():
    pred = ResidueEngagementPredicate("H:ASP189")
    # Poor H-bond (3.95 A) plus ideal salt bridge (3.5 A -> quality 1.0)
    fp = _query_fp(
        {"H:ASP189:hydrogen_bond", "H:ASP189:salt_bridge"},
        [
            ("H:ASP189:hydrogen_bond", 3.95, 130.0),
            ("H:ASP189:salt_bridge", 3.5, None),
        ],
    )
    assert matched_feature_keys(pred, fp) == (
        "H:ASP189:hydrogen_bond",
        "H:ASP189:salt_bridge",
    )
    kcs = KeyContactSet(contacts=(KeyContact(predicate=pred, weight=1.0),))
    assert kcs.satisfaction(fp, use_geometry=True) == pytest.approx(1.0)


def test_matched_feature_keys_handles_non_canonical_python_api_residue_tokens():
    pred = ResidueEngagementPredicate("a:asp0189")
    fp = _query_fp(
        {"A:ASP189:hydrogen_bond"},
        [("A:ASP189:hydrogen_bond", 3.9, 150.0)],
    )
    assert pred.evaluate(fp) is True
    assert matched_feature_keys(pred, fp) == ("A:ASP189:hydrogen_bond",)
    kcs = KeyContactSet(contacts=(KeyContact(predicate=pred, weight=1.0),))
    assert 0.0 < kcs.satisfaction(fp, use_geometry=True) < 0.25


# ====================================================================
# 3. interactions --config (interactions_csv mode) enforces eligibility
# ====================================================================


def test_interactions_csv_passthrough_enforces_eligibility_expression(tmp_path):
    receptor = _write_receptor(tmp_path, [("GLY", "H", 216), ("SER", "H", 195)])
    src_dir = tmp_path / "src"
    src_dir.mkdir()
    src_csv = src_dir / "interactions.csv"
    src_sum = src_dir / "interactions.summary.csv"

    def _irow(cid: str, pose: int, score: float, resname: str, resnum: int, itype: str) -> str:
        vals = {k: "" for k in InteractionRecord.FIELDNAMES}
        vals.update({
            "identifier": cid,
            "pose": str(pose),
            "docking_engine": "vina",
            "score_name": "affinity",
            "score_value": str(score),
            "score_direction": "lower_is_better",
            "score_units": "kcal/mol",
            "vina_score": str(score),
            "interaction_type": itype,
            "protein_chain": "H",
            "protein_resname": resname,
            "protein_resnum": str(resnum),
            "distance": "2.9",
            "angle": "165.0",
            "details": "dist_d_a=2.9",
            "ligand_source": "explicit_ligand",
            "chemistry_basis": "reference_chemistry",
        })
        return ",".join(vals[k] for k in InteractionRecord.FIELDNAMES)

    src_csv.write_text(
        _INTERACTIONS_HEADER + "\n"
        + _irow("PASS_CPD", 1, -8.5, "GLY", 216, "hydrogen_bond") + "\n"
        + _irow("PASS_CPD", 2, -7.2, "SER", 195, "hydrogen_bond") + "\n"
        + _irow("FAIL_CPD", 1, -9.8, "SER", 195, "hydrogen_bond") + "\n",
        encoding="utf-8",
    )
    src_sum.write_text(
        _SUMMARY_HEADER + "\n"
        + "PASS_CPD,1,,explicit_ligand,ok,1,reference_chemistry,,,,20,vina,affinity,-8.5,lower_is_better,kcal/mol,\n"
        + "PASS_CPD,2,,explicit_ligand,ok,1,reference_chemistry,,,,20,vina,affinity,-7.2,lower_is_better,kcal/mol,\n"
        + "FAIL_CPD,1,,explicit_ligand,ok,1,reference_chemistry,,,,20,vina,affinity,-9.8,lower_is_better,kcal/mol,\n",
        encoding="utf-8",
    )

    out_csv = tmp_path / "out" / "interactions.csv"
    out_rank = tmp_path / "out" / "final_ranking.csv"
    cfg_path = tmp_path / "existing.yaml"
    cfg_path.write_text(
        f"receptor: {receptor}\n"
        "interactions_csv:\n"
        "  enabled: true\n"
        f"  path: {src_csv}\n"
        "binding_requirements:\n"
        "  enabled: true\n"
        "  mode: filter\n"
        "  essential_residues:\n"
        "    - residue: H:GLY216\n"
        "      interaction: hydrogen_bond\n"
        "ranking:\n"
        "  enabled: true\n"
        "  strategy: single\n"
        "  metrics:\n"
        "    docking_score: {}\n"
        "output:\n"
        f"  interactions_csv: {out_csv}\n"
        f"  final_ranking_csv: {out_rank}\n",
        encoding="utf-8",
    )
    wf = load_existing_docking_config(cfg_path)
    assert wf.eligibility_expression is not None
    InteractionsEngine(wf.interactions_config, workflow=wf).run()

    rows = list(csv.DictReader(out_rank.open("r", encoding="utf-8", newline="")))
    assert len(rows) == 2  # multi-pose PASS_CPD reduced to 1 representative compound row
    by_id = {r["compound_id"]: r for r in rows}
    assert by_id["PASS_CPD"]["interaction_eligibility_pass"] == "true"
    assert by_id["PASS_CPD"]["final_rank"] == "1"
    assert by_id["FAIL_CPD"]["interaction_eligibility_pass"] == "false"
    assert by_id["FAIL_CPD"]["final_rank"] == ""
    assert "H:GLY216:hydrogen_bond" in by_id["FAIL_CPD"]["interaction_eligibility_failure_reason"]


# ====================================================================
# 4. curated_site_contact_score refused at config load in YAML
# ====================================================================


def test_curated_site_contact_score_refused_at_config_load_in_yaml(tmp_path):
    receptor = _write_receptor(tmp_path, [("GLY", "H", 216)])
    cfg = _workflow_yaml(
        tmp_path,
        receptor,
        "ranking:\n"
        "  strategy: single\n"
        "  metrics:\n"
        "    curated_site_contact_score: {}\n",
    )
    with pytest.raises(WorkflowConfigError, match="curated_site_contact_score.*workflow YAML"):
        load_workflow_config(cfg)


def test_curated_site_contact_score_still_works_via_python_api():
    site = CuratedSite(residues=frozenset({"H:GLY216"}))
    row = CompoundRankingRow(
        compound_id="cpd1",
        representative_pose=1,
        representative_pose_primary_metric=METRIC_DOCKING_SCORE,
        docking_engine="vina",
        docking_score=DockingScore("vina", "affinity", -8.0, ScoreDirection.LOWER_IS_BETTER, "kcal/mol"),
        heavy_atom_count=20,
        raw_scores=None,
        query_fingerprint=_query_fp(
            {"H:GLY216:hydrogen_bond"},
            [("H:GLY216:hydrogen_bond", 2.9, 170.0)],
            identifier="cpd1",
        ),
    )
    spec = RankingSpec(
        strategy=STRATEGY_SINGLE,
        metrics=(METRIC_CURATED_SITE_CONTACT_SCORE,),
        primary_metric=METRIC_DOCKING_SCORE,
    )
    ranked = rank_compounds([row], spec, curated_site=site)
    assert ranked[0].metric_values[METRIC_CURATED_SITE_CONTACT_SCORE] == pytest.approx(1.0)

    # load_rank_config Python API also accepts curated_site when supplied explicitly
    cfg_api, _ = load_rank_config(
        interactions_csv=Path("i.csv"),
        final_ranking_csv=Path("r.csv"),
        ranking_dict={
            "strategy": "single",
            "metrics": {"curated_site_contact_score": {}},
        },
        curated_site=site,
    )
    assert cfg_api.curated_site is site
    with pytest.raises(WorkflowConfigError, match="curated_site_contact_score.*workflow YAML"):
        load_rank_config(
            interactions_csv=Path("i.csv"),
            final_ranking_csv=Path("r.csv"),
            ranking_dict={
                "strategy": "single",
                "metrics": {"curated_site_contact_score": {}},
            },
        )


def test_curated_site_contact_score_disabled_stays_inert_and_legacy_list_refused(tmp_path):
    receptor = _write_receptor(tmp_path, [("GLY", "H", 216)])

    # DD-178: disabled metric block must remain inert
    cfg_disabled = _workflow_yaml(
        tmp_path,
        receptor,
        "ranking:\n"
        "  strategy: single\n"
        "  metrics:\n"
        "    docking_score: {}\n"
        "    curated_site_contact_score:\n"
        "      enabled: false\n",
    )
    loaded = load_workflow_config(cfg_disabled)
    assert loaded.ranking_spec.metrics == (METRIC_DOCKING_SCORE,)

    # Legacy list syntax must also refuse curated_site_contact_score at load time
    cfg_legacy = tmp_path / "legacy.yaml"
    lig = tmp_path / "ligands.sdf"
    lig.write_text("dummy\n", encoding="utf-8")
    cfg_legacy.write_text(
        "meta:\n  schema_version: 1\n"
        f"receptor: {receptor}\n"
        f"ligands: {lig}\n"
        "docking:\n"
        "  engine: vina\n"
        "  box:\n"
        "    center: [0.0, 0.0, 0.0]\n"
        "    size: [20.0, 20.0, 20.0]\n"
        "output:\n"
        f"  interactions_csv: {tmp_path / 'i.csv'}\n"
        f"  final_ranking_csv: {tmp_path / 'r.csv'}\n"
        "ranking:\n"
        "  strategy: single\n"
        "  metrics:\n"
        "    - curated_site_contact_score\n",
        encoding="utf-8",
    )
    with pytest.raises(WorkflowConfigError, match="curated_site_contact_score.*workflow YAML"):
        load_workflow_config(cfg_legacy)


def test_profile_csv_lowercase_receptor_chain_and_existing_docking_validation(tmp_path):
    receptor = _write_receptor(tmp_path, [("GLY", "a", 216)])
    good_profile = tmp_path / "good_lower.csv"
    good_profile.write_text("chain,residue,interaction_type\na,GLY216,hydrogen_bond\n", encoding="utf-8")
    bad_profile = tmp_path / "bad_lower.csv"
    bad_profile.write_text("chain,residue,interaction_type\nA,TRP999,hydrogen_bond\n", encoding="utf-8")

    cfg_ok = _workflow_yaml(
        tmp_path,
        receptor,
        "ranking:\n"
        "  strategy: single\n"
        "  metrics:\n"
        "    interaction_similarity:\n"
        f"      reference_compound:\n        profile_csv: {good_profile}\n",
    )
    assert load_workflow_config(cfg_ok).reference_fingerprint is not None

    # load_existing_docking_config must also validate profile_csv against receptor
    src_csv = tmp_path / "in.csv"
    src_csv.write_text(_INTERACTIONS_HEADER + "\n", encoding="utf-8")
    existing_bad = tmp_path / "existing_bad.yaml"
    existing_bad.write_text(
        f"receptor: {receptor}\n"
        "interactions_csv:\n"
        "  enabled: true\n"
        f"  path: {src_csv}\n"
        "ranking:\n"
        "  enabled: true\n"
        "  strategy: single\n"
        "  metrics:\n"
        "    interaction_similarity:\n"
        f"      reference_compound:\n        profile_csv: {bad_profile}\n"
        "output:\n"
        f"  interactions_csv: {tmp_path / 'out_i.csv'}\n"
        f"  final_ranking_csv: {tmp_path / 'out_r.csv'}\n",
        encoding="utf-8",
    )
    with pytest.raises(AnalysisWorkflowConfigError, match=r"A:TRP999.*does not match the receptor"):
        load_existing_docking_config(existing_bad)


def test_compute_retention_wildcard_scoped_strictly_to_curated_profile():
    # Non-curated reference with blank chain '_' must NOT wildcard-match chain 'A'
    ref_measured = _query_fp({"_:GLY216:hydrogen_bond"}, identifier="ref_measured")
    query_a = _query_fp({"A:GLY216:hydrogen_bond", "B:GLY216:hydrogen_bond"}, identifier="q")
    ret_measured = compute_retention(query_a, ref_measured)
    assert ret_measured.shared_features == frozenset()
    assert ret_measured.reference_retention_fraction == pytest.approx(0.0)

    # Curated profile with '_' matches both chain A and chain B without counting gained extras
    ref_curated = InteractionFingerprint(
        identifier="ref_curated",
        pose=1,
        score_value=None,
        features=frozenset({"_:GLY216:hydrogen_bond"}),
        chemistry_basis="curated_profile",
        ligand_source="curated_profile",
        feature_policy_id=_POLICY.policy_id,
        feature_policy=_POLICY.policy_string,
    )
    ret_curated = compute_retention(query_a, ref_curated, enforce_chemistry_basis=False)
    assert ret_curated.shared_features == frozenset({"_:GLY216:hydrogen_bond"})
    assert ret_curated.lost_reference_features == frozenset()
    assert ret_curated.gained_query_features == frozenset()
    assert ret_curated.reference_retention_fraction == pytest.approx(1.0)
    assert ret_curated.jaccard_similarity == pytest.approx(1.0)


def test_validate_config_cli_enforces_dd507_load_time_guards(tmp_path):
    receptor = _write_receptor(tmp_path, [("GLY", "H", 216)])
    bad_explicit = tmp_path / "bad_exp.csv"
    bad_explicit.write_text("chain,residue,interaction_type\nA,TRP999,hydrogen_bond\n", encoding="utf-8")
    bad_wc = tmp_path / "bad_wc.csv"
    bad_wc.write_text("chain,residue,interaction_type\n_,TRP999,hydrogen_bond\n", encoding="utf-8")
    good_wc = tmp_path / "good_wc.csv"
    good_wc.write_text("chain,residue,interaction_type\n_,GLY216,hydrogen_bond\n", encoding="utf-8")

    env = dict(os.environ)
    src_root = str(Path(__file__).resolve().parents[2] / "src")
    env["PYTHONPATH"] = src_root + (os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
    env["PYTHONNOUSERSITE"] = "1"

    def _run_validate(cfg_path: Path) -> subprocess.CompletedProcess[str]:
        return subprocess.run(
            [sys.executable, "-m", "dock2md", "validate-config", str(cfg_path)],
            capture_output=True,
            text=True,
            env=env,
            check=False,
        )

    for idx, profile in enumerate((bad_explicit, bad_wc)):
        cfg = _workflow_yaml(
            tmp_path / f"case_{idx}",
            receptor,
            "ranking:\n"
            "  strategy: single\n"
            "  metrics:\n"
            "    interaction_similarity:\n"
            f"      reference_compound:\n        profile_csv: {profile}\n",
        )
        res = _run_validate(cfg)
        assert res.returncode == 1
        assert "DOCK2MD_OUTCOME: reported_failure exit_code=1" in res.stderr
        assert "Traceback" not in res.stderr
        assert "TRP999" in (res.stdout + res.stderr)

    cfg_curated = _workflow_yaml(
        tmp_path / "case_curated",
        receptor,
        "ranking:\n"
        "  strategy: single\n"
        "  metrics:\n"
        "    curated_site_contact_score: {}\n",
    )
    res_curated = _run_validate(cfg_curated)
    assert res_curated.returncode == 1
    assert "DOCK2MD_OUTCOME: reported_failure exit_code=1" in res_curated.stderr
    assert "Traceback" not in res_curated.stderr
    assert "curated_site_contact_score" in (res_curated.stdout + res_curated.stderr)

    cfg_good = _workflow_yaml(
        tmp_path / "case_good",
        receptor,
        "ranking:\n"
        "  strategy: single\n"
        "  metrics:\n"
        "    interaction_similarity:\n"
        f"      reference_compound:\n        profile_csv: {good_wc}\n",
    )
    res_good = _run_validate(cfg_good)
    assert res_good.returncode == 0, res_good.stdout + res_good.stderr
    assert "OK:" in res_good.stdout
