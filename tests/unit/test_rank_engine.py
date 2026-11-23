"""
Regression tests for the standalone ranking capability (`dock2md rank`,
rank_engine.py).

The load-bearing property: ranking rebuilt from persisted interaction
artifacts must be BYTE-EQUIVALENT to what the fused `run` pipeline would
have written for the same compounds and ranking spec. We prove this by
building the same final_ranking.csv two ways -- once through the standalone
`RankEngine` (reads CSVs), once the way `RunEngine._finalize_ranking` does
(in-memory rows built via `run_engine._build_query_fingerprint`) -- and
asserting the two output files are identical.
"""

from __future__ import annotations

import csv
import pytest
from pathlib import Path
from types import SimpleNamespace

from dock2md.interaction_dataset import (
    InteractionRecord,
    ProcessingSummaryRecord,
)
from dock2md.models import DockingScore, ScoreDirection
from dock2md.ranking import (
    CompoundRankingRow,
    RankingError,
    RankingSpec,
    rank_compounds,
    write_final_ranking_csv,
)
from dock2md.rank_engine import (
    RankConfig,
    RankEngine,
    load_rank_config,
    reconstruct_ranking_rows,
)
from dock2md.run_engine import _build_query_fingerprint


# One compound = (identifier, pose, score value, heavy atoms, [interaction residues]).
_COMPOUNDS = [
    ("LIG_A", 1, -9.5, 30, [("A", "ASP", 189, "hydrogen_bond"), ("A", "TRP", 215, "hydrophobic")]),
    ("LIG_B", 1, -8.0, 20, [("A", "HIS", 57, "hydrogen_bond")]),
    ("LIG_C", 1, -7.2, 41, [("A", "SER", 195, "hydrophobic")]),
]
_ENGINE = "vina"
_SCORE_NAME = "vina_affinity"
_DIRECTION = "lower_is_better"
_UNITS = "kcal/mol"


def _write_dataset(tmp_path: Path) -> tuple[Path, Path]:
    interactions_csv = tmp_path / "interactions.csv"
    summary_csv = tmp_path / "interactions.summary.csv"

    with interactions_csv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=InteractionRecord.FIELDNAMES)
        w.writeheader()
        for ident, pose, score, _heavy, contacts in _COMPOUNDS:
            for chain, resname, resnum, itype in contacts:
                w.writerow(InteractionRecord(
                    identifier=ident, pose=pose,
                    docking_engine=_ENGINE, score_name=_SCORE_NAME, score_value=score,
                    score_direction=_DIRECTION, score_units=_UNITS,
                    protein_chain=chain, protein_resname=resname, protein_resnum=resnum,
                    ligand_chain="Z", ligand_resname="LIG", ligand_resnum=1,
                    interaction_type=itype, protein_atom_ids="1", ligand_atom_ids="2",
                    distance=3.0, angle=None, chemistry_basis="reference_chemistry",
                    ligand_source="explicit_ligand",
                ).to_row())

    with summary_csv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=ProcessingSummaryRecord.FIELDNAMES)
        w.writeheader()
        for ident, pose, _score, heavy, contacts in _COMPOUNDS:
            w.writerow(ProcessingSummaryRecord(
                identifier=ident, pose=pose, cid=None, ligand_source="explicit_ligand",
                status="ok", interaction_count=len(contacts),
                chemistry_basis="reference_chemistry", heavy_atom_count=heavy,
            ).to_row())

    return interactions_csv, summary_csv


def _run_equivalent_rows(primary_metric: str) -> list[CompoundRankingRow]:
    """Build the rows exactly as RunEngine does in-pipeline (via
    _build_query_fingerprint), the byte-equivalence reference."""
    rows = []
    for ident, pose, score_val, heavy, contacts in _COMPOUNDS:
        records = [
            InteractionRecord(
                identifier=ident, pose=pose,
                docking_engine=_ENGINE, score_name=_SCORE_NAME, score_value=score_val,
                score_direction=_DIRECTION, score_units=_UNITS,
                protein_chain=c[0], protein_resname=c[1], protein_resnum=c[2],
                ligand_chain="Z", ligand_resname="LIG", ligand_resnum=1,
                interaction_type=c[3], protein_atom_ids="1", ligand_atom_ids="2",
                distance=3.0, angle=None, chemistry_basis="reference_chemistry",
                ligand_source="explicit_ligand",
            )
            for c in contacts
        ]
        score = DockingScore(engine=_ENGINE, name=_SCORE_NAME, value=score_val,
                             direction=ScoreDirection(_DIRECTION), units=_UNITS)
        representative = SimpleNamespace(score=score, pose=pose, raw_scores=None)
        fp = _build_query_fingerprint(ident, representative, records)
        rows.append(CompoundRankingRow(
            compound_id=ident, representative_pose=pose,
            representative_pose_primary_metric=primary_metric,
            docking_engine=score.engine, docking_score=score,
            heavy_atom_count=heavy, raw_scores=None, query_fingerprint=fp,
            interaction_eligibility_pass=True,
        ))
    return rows


def _spec() -> RankingSpec:
    return RankingSpec(
        strategy="rank_sum",
        metrics=("docking_score", "docking_score_per_heavy_atom"),
        primary_metric="docking_score",
    )


def test_rank_output_is_byte_equivalent_to_run_pipeline(tmp_path):
    interactions_csv, summary_csv = _write_dataset(tmp_path)
    spec = _spec()

    # Path A: standalone rank from persisted CSVs.
    out_rank = tmp_path / "final_ranking_rank.csv"
    RankEngine(RankConfig(
        interactions_csv=interactions_csv, summary_csv=summary_csv,
        final_ranking_csv=out_rank, spec=spec,
    )).run()

    # Path B: the exact rows RunEngine would have built in memory.
    out_run = tmp_path / "final_ranking_run.csv"
    rows = _run_equivalent_rows(spec.primary_metric)
    ranked = rank_compounds(rows, spec)
    write_final_ranking_csv(ranked, [], spec, out_run)

    assert out_rank.read_bytes() == out_run.read_bytes()


def test_reconstructed_fingerprint_features_match_run(tmp_path):
    # The interaction-derived side: features rebuilt from interactions.csv
    # equal what _build_query_fingerprint produces, so interaction-based
    # metrics would rank identically too.
    interactions_csv, summary_csv = _write_dataset(tmp_path)
    rows, skipped = reconstruct_ranking_rows(
        interactions_csv, summary_csv, primary_metric="docking_score",
    )
    assert skipped == []
    by_id = {r.compound_id: r for r in rows}
    ref = {r.compound_id: r for r in _run_equivalent_rows("docking_score")}
    for ident in by_id:
        assert by_id[ident].query_fingerprint.features == ref[ident].query_fingerprint.features
        assert by_id[ident].docking_score.value == ref[ident].docking_score.value
        assert by_id[ident].heavy_atom_count == ref[ident].heavy_atom_count


def test_load_rank_config_uses_shared_parser(tmp_path):
    # Ranking spec comes from the single shared parser (_build_ranking),
    # so a dict identical to run's ranking: section yields the same spec.
    interactions_csv, _ = _write_dataset(tmp_path)
    ranking_dict = {
        "strategy": "rank_sum",
        "metrics": {"docking_score": {}, "docking_score_per_heavy_atom": {}},
        "primary_metric": "docking_score",
    }
    config, warnings = load_rank_config(
        interactions_csv=interactions_csv,
        final_ranking_csv=tmp_path / "final_ranking.csv",
        ranking_dict=ranking_dict, engine="vina",
    )
    assert config.spec.strategy == "rank_sum"
    assert set(config.spec.metrics) == {"docking_score", "docking_score_per_heavy_atom"}
    assert config.spec.primary_metric == "docking_score"


def test_rank_refuses_existing_output_without_overwrite(tmp_path):
    import pytest
    from dock2md.rank_engine import RankError

    interactions_csv, summary_csv = _write_dataset(tmp_path)
    out = tmp_path / "final_ranking.csv"
    out.write_text("stale\n")
    with pytest.raises(RankError, match="already exists"):
        RankEngine(RankConfig(
            interactions_csv=interactions_csv, summary_csv=summary_csv,
            final_ranking_csv=out, spec=_spec(),
        )).run()


def test_rerank_with_different_criteria_reuses_same_interactions(tmp_path):
    # The core value proposition: change criteria, rerun ONLY ranking.
    interactions_csv, summary_csv = _write_dataset(tmp_path)

    out1 = tmp_path / "rank_by_score.csv"
    RankEngine(RankConfig(
        interactions_csv=interactions_csv, summary_csv=summary_csv,
        final_ranking_csv=out1,
        spec=RankingSpec(strategy="single", metrics=("docking_score",),
                         primary_metric="docking_score"),
    )).run()

    out2 = tmp_path / "rank_by_efficiency.csv"
    RankEngine(RankConfig(
        interactions_csv=interactions_csv, summary_csv=summary_csv,
        final_ranking_csv=out2,
        spec=RankingSpec(strategy="single", metrics=("docking_score_per_heavy_atom",),
                         primary_metric="docking_score"),
    )).run()

    # Same inputs, different criteria -> different top compound, no re-docking.
    top1 = list(csv.DictReader(out1.open()))[0]["compound_id"]
    top2 = list(csv.DictReader(out2.open()))[0]["compound_id"]
    assert top1 == "LIG_A"           # best raw score
    assert top2 == "LIG_B"           # best score-per-heavy-atom (-8.0/20 = -0.40)


# ==========================================================
# M5: zero-interaction compounds stay in the ranked population
# ==========================================================

#
# A compound that docked, passed the score gate, and produced ZERO
# interactions: no interaction rows at all, but the summary CSV (post-M5)
# carries its docking-score provenance.
#
_ZERO_INTERACTION = ("LIG_Z", 1, -6.1, 25)


def _write_dataset_with_zero_interaction(tmp_path: Path) -> tuple[Path, Path]:
    """The standard 3-compound dataset PLUS a zero-interaction compound
    whose score lives only in the summary's M5 provenance columns."""
    interactions_csv, summary_csv = _write_dataset(tmp_path)

    ident, pose, score, heavy = _ZERO_INTERACTION
    with summary_csv.open("a", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=ProcessingSummaryRecord.FIELDNAMES)
        w.writerow(ProcessingSummaryRecord(
            identifier=ident, pose=pose, cid=None, ligand_source="explicit_ligand",
            status="zero_interactions", interaction_count=0,
            chemistry_basis="reference_chemistry", heavy_atom_count=heavy,
            docking_engine=_ENGINE, score_name=_SCORE_NAME, score_value=score,
            score_direction=_DIRECTION, score_units=_UNITS,
            raw_scores_json=None, candidate_index=3,
        ).to_row())
    return interactions_csv, summary_csv


def test_unitless_zero_interaction_score_survives_csv_roundtrip(tmp_path):
    interactions_csv = tmp_path / "interactions.csv"
    summary_csv = tmp_path / "interactions.summary.csv"
    with interactions_csv.open("w", newline="", encoding="utf-8") as fh:
        csv.DictWriter(fh, fieldnames=InteractionRecord.FIELDNAMES).writeheader()
    with summary_csv.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=ProcessingSummaryRecord.FIELDNAMES)
        writer.writeheader()
        writer.writerow(ProcessingSummaryRecord(
            identifier="UNITLESS", pose=1, cid=None,
            ligand_source="explicit_ligand", status="zero_interactions",
            interaction_count=0, chemistry_basis="reference_chemistry",
            heavy_atom_count=25, docking_engine="gnina", score_name="CNNscore",
            score_value=0.8, score_direction="higher_is_better", score_units=None,
        ).to_row())

    rows, skipped = reconstruct_ranking_rows(
        interactions_csv, summary_csv, primary_metric="docking_score",
    )
    assert skipped == []
    assert len(rows) == 1
    assert rows[0].docking_score == DockingScore(
        engine="gnina", name="CNNscore", value=0.8,
        direction=ScoreDirection.HIGHER_IS_BETTER, units=None,
    )
    assert rows[0].query_fingerprint.features == frozenset()





def test_rank_includes_zero_interaction_compound_from_summary_provenance(tmp_path):
    # M5: the standalone rank population must equal the fused-run
    # population -- a docked, gate-passing, zero-interaction compound is
    # ranked from its persisted summary provenance, never dropped.
    interactions_csv, summary_csv = _write_dataset_with_zero_interaction(tmp_path)
    rows, skipped = reconstruct_ranking_rows(
        interactions_csv, summary_csv, primary_metric="docking_score",
    )
    assert skipped == []
    by_id = {r.compound_id: r for r in rows}
    assert set(by_id) == {"LIG_A", "LIG_B", "LIG_C", "LIG_Z"}
    z = by_id["LIG_Z"]
    assert z.docking_score == DockingScore(
        engine=_ENGINE, name=_SCORE_NAME, value=-6.1,
        direction=ScoreDirection.LOWER_IS_BETTER, units=_UNITS,
    )
    assert z.heavy_atom_count == 25
    assert z.query_fingerprint is not None
    assert z.query_fingerprint.features == frozenset()


def test_rank_output_byte_equivalent_with_zero_interaction_compound(tmp_path):
    # The M5 contract end-to-end: rank over persisted CSVs (including the
    # zero-interaction compound recovered from summary provenance) is
    # byte-equivalent to what the fused run pipeline writes from memory.
    interactions_csv, summary_csv = _write_dataset_with_zero_interaction(tmp_path)
    spec = _spec()

    out_rank = tmp_path / "final_ranking_rank.csv"
    RankEngine(RankConfig(
        interactions_csv=interactions_csv, summary_csv=summary_csv,
        final_ranking_csv=out_rank, spec=spec,
    )).run()

    out_run = tmp_path / "final_ranking_run.csv"
    rows = _run_equivalent_rows(spec.primary_metric)
    ident, pose, score_val, heavy = _ZERO_INTERACTION
    score = DockingScore(engine=_ENGINE, name=_SCORE_NAME, value=score_val,
                         direction=ScoreDirection(_DIRECTION), units=_UNITS)
    representative = SimpleNamespace(score=score, pose=pose, raw_scores=None)
    rows.append(CompoundRankingRow(
        compound_id=ident, representative_pose=pose,
        representative_pose_primary_metric=spec.primary_metric,
        docking_engine=score.engine, docking_score=score,
        heavy_atom_count=heavy, raw_scores=None,
        query_fingerprint=_build_query_fingerprint(ident, representative, []),
        interaction_eligibility_pass=True,
    ))
    ranked = rank_compounds(rows, spec)
    write_final_ranking_csv(ranked, [], spec, out_run)

    assert out_rank.read_bytes() == out_run.read_bytes()


def test_legacy_summary_schema_still_ranks_from_interaction_rows(tmp_path):
    # Back-compat: a dataset written BEFORE the M5 summary columns exists
    # has no score provenance in its summary, so rank falls back to the
    # per-pose score on the interaction rows (zero-interaction compounds
    # have none and stay skipped -- the documented pre-M5 behavior).
    interactions_csv, summary_csv = _write_dataset(tmp_path)

    legacy_fieldnames = tuple(
        f for f in ProcessingSummaryRecord.FIELDNAMES
        if f not in (
            "docking_engine", "score_name", "score_value",
            "score_direction", "score_units", "raw_scores_json",
        )
    )
    legacy_csv = tmp_path / "legacy.summary.csv"
    with summary_csv.open(newline="") as src, legacy_csv.open("w", newline="") as dst:
        legacy_rows = list(csv.DictReader(src))
        w = csv.DictWriter(dst, fieldnames=legacy_fieldnames)
        w.writeheader()
        for row in legacy_rows:
            w.writerow({k: row[k] for k in legacy_fieldnames})

    reconstructed, skipped = reconstruct_ranking_rows(
        interactions_csv, legacy_csv, primary_metric="docking_score",
    )
    assert skipped == []
    by_id = {r.compound_id: r for r in reconstructed}
    assert set(by_id) == {"LIG_A", "LIG_B", "LIG_C"}
    assert by_id["LIG_A"].docking_score.value == -9.5
    assert by_id["LIG_A"].docking_score.direction == ScoreDirection.LOWER_IS_BETTER


# ==========================================================
# M1: homogeneous-engine direction guard in the ranking strategies
# ==========================================================

def _ranking_row(identifier: str, engine: str, score_name: str,
                 value: float, direction: ScoreDirection) -> CompoundRankingRow:
    score = DockingScore(engine=engine, name=score_name, value=value,
                         direction=direction, units=None)
    representative = SimpleNamespace(score=score, pose=1, raw_scores=None)
    return CompoundRankingRow(
        compound_id=identifier, representative_pose=1,
        representative_pose_primary_metric="docking_score",
        docking_engine=engine, docking_score=score,
        # A real heavy-atom count so `docking_score_per_heavy_atom` is
        # computable and the M1 direction guard -- not the all-null
        # metric-availability guard -- is what fires on the mixed rows.
        heavy_atom_count=20, raw_scores=None,
        query_fingerprint=_build_query_fingerprint(identifier, representative, []),
        interaction_eligibility_pass=True,
    )


def _vina_row(identifier: str, value: float) -> CompoundRankingRow:
    return _ranking_row(identifier, "vina", "vina_affinity", value,
                        ScoreDirection.LOWER_IS_BETTER)


def _gnina_row(identifier: str, value: float) -> CompoundRankingRow:
    return _ranking_row(identifier, "gnina", "CNNscore", value,
                        ScoreDirection.HIGHER_IS_BETTER)


def test_mixed_engine_population_is_refused_not_silently_misranked():
    # M1: a Vina (lower-is-better) row followed by a GNINA
    # (higher-is-better) row used to inherit row 0's direction -- the
    # whole population silently mis-ranked. Now every strategy refuses
    # the heterogeneous population loudly.
    import pytest

    from dock2md.ranking import RankingError

    mixed = [_vina_row("V1", -9.0), _vina_row("V2", -7.0), _gnina_row("G1", 0.72)]
    for spec in (
        RankingSpec(strategy="single", metrics=("docking_score",),
                    primary_metric="docking_score"),
        RankingSpec(strategy="rank_sum", metrics=("docking_score",),
                    primary_metric="docking_score"),
        # Weighted aggregate routes through the same corrected
        # `_rank_aggregate` path -- an unequal-weights case so the spec
        # is genuinely weighted, not rank_sum in disguise.
        RankingSpec(strategy="weighted_rank_sum", metrics=("docking_score", "docking_score_per_heavy_atom"),
                    weights=(0.7, 0.3), primary_metric="docking_score"),
        RankingSpec(strategy="lexicographic", metrics=("docking_score",),
                    primary_metric="docking_score"),
        RankingSpec(strategy="lexicographic",
                    metrics=("docking_score", "docking_score_per_heavy_atom"),
                    primary_metric="docking_score"),
        RankingSpec(strategy="single", metrics=("docking_score_per_heavy_atom",),
                    primary_metric="docking_score_per_heavy_atom"),
    ):
        with pytest.raises(RankingError, match="more than one"):
            rank_compounds(mixed, spec)


def test_mixed_engine_refusal_names_both_engines():
    # Diagnostic quality: the refusal must name the FULL conflicting
    # population (both engines), not just the disagreeing tail.
    import pytest

    from dock2md.ranking import RankingError

    mixed = [_vina_row("V1", -9.0), _gnina_row("G1", 0.72)]
    with pytest.raises(RankingError, match=r"\['gnina', 'vina'\]"):
        rank_compounds(
            mixed, RankingSpec(strategy="single", metrics=("docking_score",),
                               primary_metric="docking_score"),
        )


def test_pure_gnina_population_ranks_higher_is_better():
    # The guard must not regress the homogeneous higher-is-better case:
    # an all-GNINA population ranks by ITS OWN direction (largest CNN
    # score best), not by row 0's engine accidentally matching.
    rows = [_gnina_row("G_low", 0.31), _gnina_row("G_high", 0.77),
            _gnina_row("G_mid", 0.50)]
    ranked = rank_compounds(
        rows, RankingSpec(strategy="single", metrics=("docking_score",),
                          primary_metric="docking_score"),
    )
    assert [r.compound_id for r in ranked] == ["G_high", "G_mid", "G_low"]
    assert ranked[0].final_rank == 1


def test_pure_vina_population_ordering_unchanged():
    # Guard against direction-regression on the homogeneous
    # lower-is-better case (the historically correct behavior).
    rows = [_vina_row("V_best", -9.9), _vina_row("V_worst", -5.5),
            _vina_row("V_mid", -7.7)]
    ranked = rank_compounds(
        rows, RankingSpec(strategy="single", metrics=("docking_score",),
                          primary_metric="docking_score"),
    )
    assert [r.compound_id for r in ranked] == ["V_best", "V_mid", "V_worst"]


def test_homogeneous_aggregate_ranks_by_combined_metrics():
    # The aggregate path is direction-guarded too, not just `single`:
    # a homogeneous two-metric rank_sum over docking_score +
    # docking_score_per_heavy_atom ranks the compound that is best on
    # BOTH first and worst on both last (middle compound splits the two
    # metrics, landing in the middle).
    rows = [_vina_row("V_best", -9.9), _vina_row("V_worst", -5.5),
            _vina_row("V_mid", -7.7)]
    ranked = rank_compounds(
        rows, RankingSpec(strategy="rank_sum",
                          metrics=("docking_score", "docking_score_per_heavy_atom"),
                          primary_metric="docking_score"),
    )
    assert [r.compound_id for r in ranked] == ["V_best", "V_mid", "V_worst"]


# ==========================================================
# M5 integrity: summary <-> interaction provenance must agree
# ==========================================================

def _write_dataset_with_provenance_override(
    tmp_path: Path, target_identifier: str, **summary_overrides: object,
) -> tuple[Path, Path]:
    """Rewrite the standard dataset's summary row for `target_identifier`,
    overriding its M5 provenance columns with the given values (use to
    inject a conflict or a partial/corrupt provenance)."""
    import json as _json

    interactions_csv, summary_csv = _write_dataset(tmp_path)
    with summary_csv.open(newline="") as fh:
        reader = csv.DictReader(fh)
        header = list(reader.fieldnames or ProcessingSummaryRecord.FIELDNAMES)
        rows = list(reader)
    assert rows, "standard dataset must have summary rows"
    matches = [r for r in rows if r["identifier"] == target_identifier]
    assert matches, f"no summary row for {target_identifier!r}"
    target = matches[0]
    for key, value in summary_overrides.items():
        if key == "raw_scores_json" and isinstance(value, dict):
            value = _json.dumps(value, sort_keys=True)
        target[key] = "" if value is None else str(value)
    with summary_csv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=header)
        w.writeheader()
        w.writerows(rows)
    return interactions_csv, summary_csv


def test_conflicting_summary_and_interaction_scores_raise(tmp_path):
    # M5 integrity: the modern summary carries score provenance AND the
    # interaction rows carry a DIFFERENT score for the same
    # (identifier, pose) -> hard refusal, never a silent choice of one
    # side. This is the exact corruption the review flagged
    # (summary -9.50 vs interactions -6.20 for LIG_A pose 1).
    import pytest

    from dock2md.exceptions import FingerprintDatasetError

    interactions_csv, summary_csv = _write_dataset_with_provenance_override(
        tmp_path, "LIG_A",
        docking_engine=_ENGINE, score_name=_SCORE_NAME, score_value=-6.2,
        score_direction=_DIRECTION, score_units=_UNITS,
    )
    with pytest.raises(FingerprintDatasetError, match="Conflicting docking-score provenance"):
        reconstruct_ranking_rows(
            interactions_csv, summary_csv, primary_metric="docking_score",
        )


def test_partial_modern_provenance_raises_not_silent_fallback(tmp_path):
    # Corruption-mistaken-for-legacy: a modern summary carrying only
    # PART of the five M5 columns (value present, engine blank) must
    # raise -- never silently fall back to the interaction rows as if
    # the summary predated M5.
    import pytest

    from dock2md.exceptions import FingerprintDatasetError

    interactions_csv, summary_csv = _write_dataset_with_provenance_override(
        tmp_path, "LIG_A",
        docking_engine="", score_name=_SCORE_NAME, score_value=-9.5,
        score_direction=_DIRECTION, score_units=_UNITS,
    )
    # DD-240 refined the diagnosis here. Before it, this case fell through to
    # the summary-vs-interactions CONFLICT check and was reported as the two
    # artifacts disagreeing. It is not a disagreement: the summary is
    # internally malformed (engine blank, the other three present), which the
    # `ok` branch now rejects on its own terms -- exactly as the
    # `zero_interactions` branch already did. The behaviour (refuse, never
    # fall back) is unchanged; only the message is now the accurate one.
    with pytest.raises(FingerprintDatasetError, match="Partial docking-score provenance"):
        reconstruct_ranking_rows(
            interactions_csv, summary_csv, primary_metric="docking_score",
        )


def test_corrupt_summary_score_value_raises(tmp_path):
    # A non-numeric score_value in a modern summary is corruption, not
    # "missing" -- it must raise rather than degrade to a legacy-style
    # fallback onto the interaction rows.
    import pytest

    from dock2md.exceptions import FingerprintDatasetError

    interactions_csv, summary_csv = _write_dataset_with_provenance_override(
        tmp_path, "LIG_A",
        docking_engine=_ENGINE, score_name=_SCORE_NAME, score_value="not-a-number",
        score_direction=_DIRECTION, score_units=_UNITS,
    )
    with pytest.raises(FingerprintDatasetError, match="Corrupt docking-score provenance"):
        reconstruct_ranking_rows(
            interactions_csv, summary_csv, primary_metric="docking_score",
        )


def test_terminal_status_rows_never_contribute_a_ranking_score(tmp_path):
    # A `gated`/`filtered`/`docked` summary row is a terminal
    # pre/post-analysis state (no PLIP ran): it must behave like
    # "failed" (excluded from every fingerprint/ranking population),
    # and provenance smuggled onto such a row must raise rather than
    # silently enter (or silently skip) ranking.
    import pytest

    from dock2md.exceptions import FingerprintDatasetError
    from dock2md.fingerprint_dataset import build_fingerprints, read_interaction_rows, read_summary_rows

    interactions_csv, summary_csv = _write_dataset(tmp_path)
    with summary_csv.open(newline="") as fh:
        reader = csv.DictReader(fh)
        header = list(reader.fieldnames or ProcessingSummaryRecord.FIELDNAMES)
        rows = list(reader)
    gated = dict(rows[0])
    gated["identifier"] = "LIG_GATED"
    gated["status"] = "gated"
    gated["interaction_count"] = "0"
    gated["failure_stage"] = "score_threshold"
    for col in ("docking_engine", "score_name", "score_value",
                "score_direction", "score_units", "raw_scores_json"):
        gated[col] = ""
    rows.append(gated)
    with summary_csv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=header)
        w.writeheader()
        w.writerows(rows)

    interaction_rows = read_interaction_rows(interactions_csv)
    summary_rows = read_summary_rows(summary_csv)
    fingerprints, failed = build_fingerprints(interaction_rows, summary_rows)
    assert {fp.identifier for fp in fingerprints} == {"LIG_A", "LIG_B", "LIG_C"}
    assert any(r["identifier"] == "LIG_GATED" for r in failed)

    # And provenance on such a row is a writer bug -> loud refusal.
    smuggled = dict(gated)
    smuggled["docking_engine"] = _ENGINE
    smuggled["score_name"] = _SCORE_NAME
    smuggled["score_value"] = "-5.0"
    smuggled["score_direction"] = _DIRECTION
    smuggled["score_units"] = _UNITS
    smuggled_rows = [r for r in rows if r["identifier"] != "LIG_GATED"] + [smuggled]
    with summary_csv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=header)
        w.writeheader()
        w.writerows(smuggled_rows)
    with pytest.raises(FingerprintDatasetError, match="terminal status"):
        build_fingerprints(
            read_interaction_rows(interactions_csv), read_summary_rows(summary_csv),
        )


# ==========================================================
# DD-240: the ok path must refuse an AGREEING partial provenance
# ==========================================================

def _override_interaction_provenance(
    interactions_csv: Path, target_identifier: str, **overrides: object,
) -> Path:
    """Rewrite the provenance columns of the interactions.csv rows for
    `target_identifier`.

    The sibling `_write_dataset_with_provenance_override` can only rewrite the
    *summary*, so it can only ever produce a summary that DISAGREES with
    complete interaction rows. DD-240 is about the case where both artifacts
    carry the *same* partial provenance, which needs the interactions side
    rewritten too.
    """
    with interactions_csv.open(newline="") as fh:
        reader = csv.DictReader(fh)
        header = list(reader.fieldnames or [])
        rows = list(reader)
    assert rows, "standard dataset must have interaction rows"
    touched = 0
    for row in rows:
        if row["identifier"] != target_identifier:
            continue
        for key, value in overrides.items():
            assert key in header, f"{key!r} is not an interactions.csv column"
            row[key] = "" if value is None else str(value)
        touched += 1
    assert touched, f"no interaction row for {target_identifier!r}"
    with interactions_csv.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=header)
        writer.writeheader()
        writer.writerows(rows)
    return interactions_csv


def test_agreeing_partial_provenance_raises(tmp_path):
    # DD-240: BOTH artifacts carrying the SAME partial provenance.
    #
    # #159 closed the DISAGREEMENT case (partial summary vs complete
    # interactions -> "Conflicting ..."). It could not close this one: the
    # summary is neither all-absent (the documented legacy fallback) nor
    # fully populated, and the interaction rows carry exactly the same
    # half-filled key -- so the conflict check compares two equal tuples and
    # never fires. The reader used to ACCEPT it and hand the rank layer a
    # fingerprint with score_name=None and score_value=-9.0.
    import pytest

    from dock2md.exceptions import FingerprintDatasetError

    interactions_csv, summary_csv = _write_dataset_with_provenance_override(
        tmp_path, "LIG_A",
        docking_engine=_ENGINE, score_name=None, score_value=-9.0,
        score_direction=_DIRECTION, score_units=_UNITS,
    )
    _override_interaction_provenance(
        interactions_csv, "LIG_A",
        docking_engine=_ENGINE, score_name=None, score_value=-9.0,
        score_direction=_DIRECTION, score_units=_UNITS,
    )
    with pytest.raises(FingerprintDatasetError, match="Partial docking-score provenance"):
        reconstruct_ranking_rows(
            interactions_csv, summary_csv, primary_metric="docking_score",
        )


def test_agreeing_partial_provenance_matrix(tmp_path):
    # DD-240 matrix: for each of the four required components, a summary that
    # omits it while the interaction rows omit the same one must be refused.
    # Units are excluded deliberately -- they are optional (#159), so an
    # otherwise-complete key with no units is legitimate, not partial.
    import pytest

    from dock2md.exceptions import FingerprintDatasetError

    complete = {
        "docking_engine": _ENGINE,
        "score_name": _SCORE_NAME,
        "score_value": -9.0,
        "score_direction": _DIRECTION,
        "score_units": _UNITS,
    }
    for missing in ("docking_engine", "score_name", "score_value", "score_direction"):
        overrides = dict(complete)
        overrides[missing] = None
        interactions_csv, summary_csv = _write_dataset_with_provenance_override(
            tmp_path, "LIG_A", **overrides,
        )
        _override_interaction_provenance(interactions_csv, "LIG_A", **overrides)
        with pytest.raises(FingerprintDatasetError, match="Partial docking-score provenance"):
            reconstruct_ranking_rows(
                interactions_csv, summary_csv, primary_metric="docking_score",
            )


def test_units_only_omission_is_not_partial(tmp_path):
    # The control that keeps the DD-240 fix honest: dropping ONLY units --
    # from both artifacts -- is the legitimate dimensionless case #159
    # allows (GNINA CNNscore has no units), so it must still be accepted.
    interactions_csv, summary_csv = _write_dataset_with_provenance_override(
        tmp_path, "LIG_A", score_units=None,
    )
    _override_interaction_provenance(interactions_csv, "LIG_A", score_units=None)
    rows = reconstruct_ranking_rows(
        interactions_csv, summary_csv, primary_metric="docking_score",
    )
    assert rows, "a units-only omission must still produce ranking rows"


# ==========================================================
# DD-240: the same provenance rule across EVERY terminal branch
# ==========================================================
#
# `build_fingerprints` has four terminal branches and only three of them read
# the summary score provenance:
#
#   ok                     -> read at the summary key;  the DD-240 gap was here
#   zero_interactions      -> read; already had the partial check
#   gated/filtered/docked  -> read; STRICTER (refuses ANY non-absent key)
#   failed                 -> NOT read; the row never enters the ranking
#                             population, so a malformed score cannot reach it
#
# These tests pin that shape so a future edit cannot silently reopen the gap in
# a branch that is currently safe, or tighten one into a regression.

def _drop_interaction_rows(interactions_csv: Path, target_identifier: str) -> Path:
    """Remove every interaction row for `target_identifier`, so a summary row
    can be exercised in a terminal branch that forbids interaction rows."""
    with interactions_csv.open(newline="") as fh:
        reader = csv.DictReader(fh)
        header = list(reader.fieldnames or [])
        rows = list(reader)
    kept = [r for r in rows if r["identifier"] != target_identifier]
    assert len(kept) < len(rows), f"no interaction row for {target_identifier!r}"
    with interactions_csv.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=header)
        writer.writeheader()
        writer.writerows(kept)
    return interactions_csv


_PARTIAL = {
    "docking_engine": _ENGINE, "score_name": None, "score_value": -9.0,
    "score_direction": _DIRECTION, "score_units": _UNITS,
}


def test_zero_interactions_branch_refuses_partial_provenance(tmp_path):
    # This branch already had the check before DD-240 -- pinned here so it
    # cannot be lost. It is the branch whose check the `ok` branch was missing.
    import pytest

    from dock2md.exceptions import FingerprintDatasetError

    interactions_csv, summary_csv = _write_dataset_with_provenance_override(
        tmp_path, "LIG_A", status="zero_interactions", **_PARTIAL,
    )
    _drop_interaction_rows(interactions_csv, "LIG_A")
    with pytest.raises(FingerprintDatasetError, match="Partial docking-score provenance"):
        reconstruct_ranking_rows(
            interactions_csv, summary_csv, primary_metric="docking_score",
        )


def test_gated_branch_refuses_any_provenance_at_all(tmp_path):
    # Stricter than the other branches by design: these rows write no score, so
    # ANY non-absent key is a writer bug -- partial or complete alike. DD-240
    # did not change this branch; the test records that it was already safe.
    import pytest

    from dock2md.exceptions import FingerprintDatasetError

    interactions_csv, summary_csv = _write_dataset_with_provenance_override(
        tmp_path, "LIG_A", status="gated", **_PARTIAL,
    )
    _drop_interaction_rows(interactions_csv, "LIG_A")
    with pytest.raises(FingerprintDatasetError, match="carries docking-score provenance"):
        reconstruct_ranking_rows(
            interactions_csv, summary_csv, primary_metric="docking_score",
        )


def test_failed_branch_never_lets_the_row_into_the_population(tmp_path):
    # The fourth branch does NOT read the score, and that is correct rather
    # than a gap: a "failed" row goes to `failed_rows` and produces no
    # fingerprint, so a malformed score on it cannot reach ranking or the
    # endpoint population. This test asserts the *consequence* -- the compound
    # is absent from the fingerprint population -- not the absence of a check.
    from dock2md.fingerprint_dataset import build_fingerprints

    interactions_csv, summary_csv = _write_dataset_with_provenance_override(
        tmp_path, "LIG_A", status="failed", **_PARTIAL,
    )
    _drop_interaction_rows(interactions_csv, "LIG_A")

    from dock2md.fingerprint_dataset import read_interaction_rows, read_summary_rows

    fingerprints, failed = build_fingerprints(
        read_interaction_rows(interactions_csv), read_summary_rows(summary_csv),
    )
    assert not [fp for fp in fingerprints if fp.identifier == "LIG_A"], (
        "a failed row must not produce a fingerprint"
    )
    assert [r for r in failed if r["identifier"] == "LIG_A"], (
        "the failed row is collected, not silently dropped"
    )


def _write_mixed_direction_dataset(tmp_path: Path, reverse: bool) -> tuple[Path, Path]:
    interactions_csv = tmp_path / ("mixed-reversed.csv" if reverse else "mixed-forward.csv")
    summary_csv = tmp_path / ("mixed-reversed.summary.csv" if reverse else "mixed-forward.summary.csv")
    rows = [
        ("MIXED", 1, -9.0, "vina", "vina_affinity", "lower_is_better"),
        ("MIXED", 2, 0.8, "gnina", "cnnscore", "higher_is_better"),
    ]
    if reverse:
        rows.reverse()
    with interactions_csv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=InteractionRecord.FIELDNAMES)
        w.writeheader()
        for ident, pose, score, engine, name, direction in rows:
            w.writerow(InteractionRecord(
                identifier=ident, pose=pose, docking_engine=engine,
                score_name=name, score_value=score, score_direction=direction,
                score_units=None, protein_chain="A", protein_resname="ASP",
                protein_resnum=189, ligand_chain="Z", ligand_resname="LIG",
                ligand_resnum=1, interaction_type="hydrogen_bond",
                protein_atom_ids="1", ligand_atom_ids="2", distance=3.0,
                angle=None, chemistry_basis="reference_chemistry",
                ligand_source="explicit_ligand",
            ).to_row())
    with summary_csv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=ProcessingSummaryRecord.FIELDNAMES)
        w.writeheader()
        for ident, pose, score, engine, name, direction in rows:
            w.writerow(ProcessingSummaryRecord(
                identifier=ident, pose=pose, cid=None,
                ligand_source="explicit_ligand", status="ok", interaction_count=1,
                chemistry_basis="reference_chemistry", heavy_atom_count=20,
                docking_engine=engine, score_name=name, score_value=score,
                score_direction=direction, score_units=None,
            ).to_row())
    return interactions_csv, summary_csv


@pytest.mark.parametrize("reverse", [False, True])
def test_public_csv_mixed_direction_cohort_rejected_in_any_row_order(tmp_path, reverse):
    interactions_csv, summary_csv = _write_mixed_direction_dataset(tmp_path, reverse)
    rows, skipped = reconstruct_ranking_rows(
        interactions_csv, summary_csv, primary_metric="docking_score",
    )
    assert skipped == []
    with pytest.raises(RankingError, match="mixed score directions"):
        from dock2md.rank_engine import reduce_to_representative
        reduce_to_representative(rows, "docking_score", interactions_csv)


# ---------------------------------------------------------------------------
# F-37: binding_requirements / complex_requirements in `rank --config`
# ---------------------------------------------------------------------------
#
# `rank --config` read only the `ranking:` section, so a must-contact filter
# beside it was accepted and did nothing. These tests drive the real loader
# and engine, and the CLI, over the same three-compound dataset as above.

def _atom_line(serial, resname, chain, resseq):
    return (f"ATOM  {serial:>5}  CA  {resname:>3} {chain}{resseq:>4}    "
            f"{float(serial):>8.3f}   0.000   0.000  1.00  0.00           C")


@pytest.fixture
def requirements_receptor(tmp_path):
    path = tmp_path / "receptor.pdb"
    path.write_text("\n".join([
        _atom_line(1, "ASP", "A", 189), _atom_line(2, "TRP", "A", 215),
        _atom_line(3, "HIS", "A", 57), _atom_line(4, "SER", "A", 195),
    ]) + "\nEND\n")
    return path


_SINGLE_SCORE = {"strategy": "single", "primary_metric": "docking_score",
                 "metrics": {"docking_score": {}}}


def _rank_with(tmp_path, receptor, requirements, ranking=None, name="final_ranking.csv"):
    interactions_csv, _ = _write_dataset(tmp_path)
    config, _warnings = load_rank_config(
        interactions_csv=interactions_csv, final_ranking_csv=tmp_path / name,
        ranking_dict=ranking or _SINGLE_SCORE, engine="vina", receptor=receptor,
        requirements_dict=requirements, overwrite=True,
    )
    RankEngine(config).run()
    with (tmp_path / name).open(newline="") as fh:
        return {r["compound_id"]: r for r in csv.DictReader(fh)}


def test_binding_requirements_filter_excludes_compounds_failing_it(tmp_path, requirements_receptor):
    rows = _rank_with(tmp_path, requirements_receptor, {"binding_requirements": {
        "enabled": True, "mode": "filter",
        "essential_residues": [{"residue": "A:ASP189", "interaction": "hydrogen_bond"}],
    }})
    assert rows["LIG_A"]["interaction_eligibility_pass"] == "true"
    assert rows["LIG_A"]["final_rank"] == "1"
    for failed in ("LIG_B", "LIG_C"):
        assert rows[failed]["interaction_eligibility_pass"] == "false"
        assert rows[failed]["final_rank"] == ""
        assert "A:ASP189:hydrogen_bond" in rows[failed]["interaction_eligibility_failure_reason"]


def test_complex_requirements_and_or_tree_is_applied(tmp_path, requirements_receptor):
    rows = _rank_with(tmp_path, requirements_receptor, {"complex_requirements": {
        "enabled": True,
        "mandatory": {"any_of": [
            {"residue": "A:ASP189", "interaction": "hydrogen_bond"},
            {"residue": "A:HIS57", "interaction": "hydrogen_bond"},
        ]},
    }})
    assert {k: v["interaction_eligibility_pass"] for k, v in rows.items()} == {
        "LIG_A": "true", "LIG_B": "true", "LIG_C": "false"}


def test_disabled_requirements_leave_the_ranking_unchanged(tmp_path, requirements_receptor):
    plain = _rank_with(tmp_path, requirements_receptor, None, name="plain.csv")
    disabled = _rank_with(tmp_path, requirements_receptor, {"binding_requirements": {
        "enabled": False, "mode": "filter",
        "essential_residues": [{"residue": "A:ASP189", "interaction": "hydrogen_bond"}],
    }}, name="disabled.csv")
    assert plain == disabled
    assert all(r["interaction_eligibility_pass"] == "true" for r in plain.values())


def test_penalize_mode_feeds_essential_residue_satisfaction_and_excludes_nobody(tmp_path, requirements_receptor):
    rows = _rank_with(tmp_path, requirements_receptor, {"binding_requirements": {
        "enabled": True, "mode": "penalize",
        "essential_residues": [{"residue": "A:ASP189", "interaction": "hydrogen_bond"}],
    }}, ranking={"strategy": "rank_sum", "primary_metric": "docking_score",
                 "metrics": {"docking_score": {}, "essential_residue_satisfaction": {}}})
    assert all(r["interaction_eligibility_pass"] == "true" for r in rows.values())
    assert float(rows["LIG_A"]["essential_residue_satisfaction"]) == 1.0
    assert float(rows["LIG_C"]["essential_residue_satisfaction"]) == 0.0


@pytest.mark.parametrize("requirements, message", [
    ({"binding_requirements": {"enabled": True, "essential_residues": [{"residue": "A:ASP189"}]},
      "complex_requirements": {"enabled": True, "mandatory": {"residue": "A:HIS57"}}},
     "at most one"),
    ({"eligibility": {"mandatory": {"residue": "A:HIS57"}}}, "deprecated"),
    ({"binding_requirements": {"enabled": "no", "essential_residues": [{"residue": "A:ASP189"}]}}, "enabled"),
])
def test_unusable_requirements_are_refused_not_ignored(tmp_path, requirements_receptor, requirements, message):
    from dock2md.workflow_config import WorkflowConfigError
    interactions_csv, _ = _write_dataset(tmp_path)
    with pytest.raises(WorkflowConfigError, match=message):
        load_rank_config(
            interactions_csv=interactions_csv, final_ranking_csv=tmp_path / "r.csv",
            ranking_dict=_SINGLE_SCORE, receptor=requirements_receptor,
            requirements_dict=requirements,
        )


def test_requirements_without_a_receptor_are_refused(tmp_path):
    from dock2md.workflow_config import WorkflowConfigError
    interactions_csv, _ = _write_dataset(tmp_path)
    with pytest.raises(WorkflowConfigError, match="needs the receptor"):
        load_rank_config(
            interactions_csv=interactions_csv, final_ranking_csv=tmp_path / "r.csv",
            ranking_dict=_SINGLE_SCORE,
            requirements_dict={"binding_requirements": {
                "enabled": True, "essential_residues": [{"residue": "A:ASP189"}]}},
        )


def _write_two_pose_compound(tmp_path: Path) -> Path:
    """One compound, two poses. Pose 1 scores best (-9.0) and contacts ASP189; pose 2 scores -7.0 and
    contacts HIS57. The representative pose by docking score is therefore pose 1."""
    interactions_csv = tmp_path / "interactions.csv"
    poses = [(1, -9.0, ("A", "ASP", 189)), (2, -7.0, ("A", "HIS", 57))]
    with interactions_csv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=InteractionRecord.FIELDNAMES)
        w.writeheader()
        for pose, score, (chain, resname, resnum) in poses:
            w.writerow(InteractionRecord(
                identifier="LIG_M", pose=pose, docking_engine=_ENGINE, score_name=_SCORE_NAME,
                score_value=score, score_direction=_DIRECTION, score_units=_UNITS,
                protein_chain=chain, protein_resname=resname, protein_resnum=resnum,
                ligand_chain="Z", ligand_resname="LIG", ligand_resnum=1,
                interaction_type="hydrogen_bond", protein_atom_ids="1", ligand_atom_ids="2",
                distance=3.0, angle=None, chemistry_basis="reference_chemistry",
                ligand_source="explicit_ligand",
            ).to_row())
    with (tmp_path / "interactions.summary.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=ProcessingSummaryRecord.FIELDNAMES)
        w.writeheader()
        for pose, _score, _res in poses:
            w.writerow(ProcessingSummaryRecord(
                identifier="LIG_M", pose=pose, cid=None, ligand_source="explicit_ligand",
                status="ok", interaction_count=1, chemistry_basis="reference_chemistry",
                heavy_atom_count=25,
            ).to_row())
    return interactions_csv


@pytest.mark.parametrize("residue, expected_pass", [("A:ASP189", "true"), ("A:HIS57", "false")])
def test_a_compound_is_judged_on_its_representative_pose_not_on_its_best_matching_pose(
    tmp_path, requirements_receptor, residue, expected_pass
):
    """DD-416: `rank` reduces to the representative pose by the primary metric and judges eligibility on it,
    as `run` analyses only that pose. Pose 2 satisfies the HIS57 requirement, but pose 1 is the
    representative, so the compound is reported ineligible; the ASP189 requirement is met by pose 1."""
    interactions_csv = _write_two_pose_compound(tmp_path)
    config, _warnings = load_rank_config(
        interactions_csv=interactions_csv, final_ranking_csv=tmp_path / "final.csv",
        ranking_dict=_SINGLE_SCORE, engine="vina", receptor=requirements_receptor,
        requirements_dict={"binding_requirements": {
            "enabled": True, "mode": "filter",
            "essential_residues": [{"residue": residue, "interaction": "hydrogen_bond"}]}},
        overwrite=True,
    )
    RankEngine(config).run()
    with (tmp_path / "final.csv").open(newline="") as fh:
        rows = list(csv.DictReader(fh))
    assert [r["compound_id"] for r in rows] == ["LIG_M"]
    assert rows[0]["interaction_eligibility_pass"] == expected_pass
    if expected_pass == "false":
        assert residue in rows[0]["interaction_eligibility_failure_reason"]


def test_rank_cli_config_applies_binding_requirements(tmp_path, requirements_receptor, monkeypatch):
    # The reported failure end to end: the same YAML with and without the
    # filter must NOT give the same ranking.
    import sys
    import yaml
    from dock2md.cli import CLI

    interactions_csv, _ = _write_dataset(tmp_path)
    base = {"ranking": _SINGLE_SCORE, "receptor": str(requirements_receptor)}
    filtered = {**base, "binding_requirements": {
        "enabled": True, "mode": "filter",
        "essential_residues": [{"residue": "A:ASP189", "interaction": "hydrogen_bond"}]}}
    results = {}
    for label, doc in (("plain", base), ("filtered", filtered)):
        cfg = tmp_path / f"{label}.yaml"
        cfg.write_text(yaml.safe_dump(doc))
        out = tmp_path / f"{label}.csv"
        monkeypatch.setattr(sys, "argv", ["dock2md", "rank", "--config", str(cfg),
                                          "--interactions", str(interactions_csv),
                                          "-o", str(out), "--overwrite"])
        assert CLI().run() == 0
        with out.open(newline="") as fh:
            results[label] = [r["interaction_eligibility_pass"] for r in csv.DictReader(fh)]
    assert results["plain"] == ["true"] * 3
    assert sorted(results["filtered"]) == ["false", "false", "true"]
