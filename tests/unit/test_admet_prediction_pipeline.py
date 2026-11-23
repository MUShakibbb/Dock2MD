"""
test_admet_prediction_pipeline.py

Unit tests for DD-056B/DD-056C's pipeline integration: ADMET prediction
runs exactly once, immediately after property_filter and before
receptor preparation/ligand preparation/docking (mirrors
test_property_filter_pipeline.py's own structure and monkeypatching
style for the analogous DD-055A stage). No real docking binaries and
no real admet-ai model load required -- `VinaRunner.prepare_receptor`,
`LigandPreparer.prepare`, and `admet_backend.predict_admet_batch` are
all monkeypatched to isolate RunEngine's own orchestration logic.

`admet_endpoint_thresholds` is `dict[str, tuple[Optional[float],
Optional[float]]]` as of DD-056C (generalized from DD-056B's min-only
`dict[str, float]`) -- every threshold below is an explicit `(min,
max)` pair.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

from dock2md.exceptions import DockingRunnerError

import dock2md.admet_backend as admet_backend
import dock2md.run_engine as run_engine_module
from dock2md.docking_runner import PreparedReceptor
from dock2md.exceptions import DependencyMissingError, LigandPreparationError
from dock2md.ligand_preparer import LigandCandidate, LigandPreparer
from dock2md.run_engine import RunEngine
from dock2md.utils import RunConfig
from dock2md.vina_runner import VinaRunner


@pytest.fixture(autouse=True)
def _skip_box_receptor_overlap_check(monkeypatch):
    """F-20 / DD-256: these tests use a placeholder receptor path that is
    never read (receptor preparation is faked); the box/receptor overlap
    refusal is covered by tests/unit/test_box_receptor_overlap.py."""
    monkeypatch.setattr(
        "dock2md.run_engine.coordinator.require_box_encloses_receptor",
        lambda *a, **k: 0,
    )


ASPIRIN_SMILES = "CC(=O)OC1=CC=CC=C1C(=O)O"


def _candidate(identifier: str, smiles: str) -> LigandCandidate:
    return LigandCandidate(
        identifier=identifier, id_source="user_supplied",
        original_format="smiles", smiles=smiles,
    )


def _patch_receptor_prep(monkeypatch):
    def fake_prepare_receptor(self, receptor_path, workspace, box, flexible_residues=()):
        return PreparedReceptor(path=workspace / "receptor.pdbqt")

    monkeypatch.setattr(VinaRunner, "prepare_receptor", fake_prepare_receptor)


def _patch_ligand_preparation_sentinel(monkeypatch):
    calls: list[str] = []

    def fake_prepare(self, candidate):
        calls.append(candidate.identifier)
        raise LigandPreparationError("sentinel-reached-ligand-preparation")

    monkeypatch.setattr(LigandPreparer, "prepare", fake_prepare)
    return calls


def _base_config(tmp_path: Path, **overrides) -> RunConfig:
    kwargs = dict(
        receptor=tmp_path / "receptor.pdb",
        ligands="unused.sdf",
        csv_output=tmp_path / "out.csv",
        score_threshold=-7.0,
        box_center=(0.0, 0.0, 0.0),
        engine="vina",
        overwrite=True,
    )
    kwargs.update(overrides)
    return RunConfig(**kwargs)


def _patch_admet_available(monkeypatch):
    """
    Bypasses RunEngine's fail-fast optional-dependency check for tests
    that exercise FILTERING behavior, not the dependency-check itself
    (that is covered separately by the two fail-fast tests below, which
    deliberately force the real ImportError via sys.modules). Keeps
    every other pipeline test deterministic regardless of whether
    admet-ai actually happens to be installed in the environment
    running this suite.
    """

    monkeypatch.setattr(run_engine_module, "ensure_admet_available", lambda: None)


def _patch_admet_predict(monkeypatch, predictions_by_smiles: dict[str, dict[str, float]]):
    """
    Fakes admet_backend.predict_admet_batch to return a fixed raw
    prediction dict per SMILES, e.g. `{"BBB_Martins": 0.9, "hERG":
    0.1}` -- as many columns as a test's configured endpoints need.
    `apply_admet_filter` sends CANONICAL SMILES (via
    `_cheap_canonical_smiles`), not the raw candidate input, so
    `predictions_by_smiles`'s keys (written using each test's original
    candidate SMILES, e.g. a Kekule-form aspirin string) are
    re-canonicalized here the same way, to match what the fake
    actually receives.
    """

    from rdkit import Chem

    canonical_predictions = {
        Chem.MolToSmiles(Chem.MolFromSmiles(smiles)): prediction
        for smiles, prediction in predictions_by_smiles.items()
    }

    def fake_predict(smiles_list):
        return [canonical_predictions[smiles] for smiles in smiles_list]

    monkeypatch.setattr(admet_backend, "predict_admet_batch", fake_predict)


# ---------- backward compatibility ----------


def test_no_admet_prediction_no_regression_all_candidates_reach_preparation(monkeypatch, tmp_path):
    candidates = [_candidate("A", ASPIRIN_SMILES), _candidate("B", ASPIRIN_SMILES)]
    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", lambda *a, **k: candidates)
    _patch_receptor_prep(monkeypatch)
    calls = _patch_ligand_preparation_sentinel(monkeypatch)

    config = _base_config(tmp_path)  # admet_prediction defaults to disabled/{}
    # Every compound fails in this fake run by design; DD-372 makes that an error.
    with pytest.raises(DockingRunnerError, match="No compound was processed successfully"):
        RunEngine(config).run()

    assert calls == ["A", "B"]


def test_bbb_only_pipeline_still_works_unchanged(monkeypatch, tmp_path):
    """
    Explicit DD-056B regression check: the exact bbb-only shape that
    shipped in DD-056B must still filter identically now that hia/herg
    also exist and the internal threshold shape generalized to tuples.
    """
    candidates = [_candidate("LOW_BBB", ASPIRIN_SMILES), _candidate("HIGH_BBB", "C")]
    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", lambda *a, **k: candidates)
    _patch_receptor_prep(monkeypatch)
    calls = _patch_ligand_preparation_sentinel(monkeypatch)
    _patch_admet_available(monkeypatch)
    _patch_admet_predict(monkeypatch, {
        ASPIRIN_SMILES: {"BBB_Martins": 0.42}, "C": {"BBB_Martins": 0.90},
    })

    config = _base_config(
        tmp_path, admet_prediction_enabled=True,
        admet_endpoint_thresholds={"bbb": (0.70, None)},
    )
    engine = RunEngine(config)
    engine.run()

    assert calls == ["HIGH_BBB"]
    assert engine._funnel.admet_prediction_rejected_compound_count == 1


# ---------- fail-fast missing dependency ----------


def test_admet_prediction_enabled_missing_dependency_fails_before_discovery(monkeypatch, tmp_path):
    monkeypatch.setitem(sys.modules, "admet_ai", None)

    def fail_if_called(*a, **k):
        raise AssertionError("discover_ligand_candidates must not be called -- fail-fast check comes first")

    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", fail_if_called)

    config = _base_config(
        tmp_path, admet_prediction_enabled=True,
        admet_endpoint_thresholds={"bbb": (0.70, None)},
    )
    with pytest.raises(DependencyMissingError, match="optional dependency"):
        RunEngine(config).run()


def test_admet_prediction_enabled_all_endpoints_disabled_still_fails_fast_on_missing_dependency(monkeypatch, tmp_path):
    """
    The master switch alone drives the fail-fast check -- even with
    every individual endpoint turned off (admet_endpoint_thresholds
    empty), a missing admet-ai install must still be reported loudly,
    never silently treated as "nothing to filter, so it's fine".
    """
    monkeypatch.setitem(sys.modules, "admet_ai", None)
    monkeypatch.setattr(
        run_engine_module, "discover_ligand_candidates",
        lambda *a, **k: (_ for _ in ()).throw(AssertionError("must not be called")),
    )

    config = _base_config(tmp_path, admet_prediction_enabled=True, admet_endpoint_thresholds={})
    with pytest.raises(DependencyMissingError):
        RunEngine(config).run()


# ---------- filtering: probability_min (BBB) ----------


def test_admet_prediction_removes_candidate_before_ligand_preparation(monkeypatch, tmp_path):
    candidates = [_candidate("LOW_BBB", ASPIRIN_SMILES), _candidate("HIGH_BBB", "C")]
    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", lambda *a, **k: candidates)
    _patch_receptor_prep(monkeypatch)
    calls = _patch_ligand_preparation_sentinel(monkeypatch)
    _patch_admet_available(monkeypatch)
    _patch_admet_predict(monkeypatch, {
        ASPIRIN_SMILES: {"BBB_Martins": 0.42}, "C": {"BBB_Martins": 0.90},
    })

    config = _base_config(
        tmp_path, admet_prediction_enabled=True,
        admet_endpoint_thresholds={"bbb": (0.70, None)},
    )
    engine = RunEngine(config)
    engine.run()

    assert calls == ["HIGH_BBB"]
    assert engine._funnel.admet_prediction_rejected_compound_count == 1


def test_admet_prediction_reports_via_existing_summary_mechanism(monkeypatch, tmp_path):
    candidates = [_candidate("LOW_BBB", ASPIRIN_SMILES)]
    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", lambda *a, **k: candidates)
    _patch_receptor_prep(monkeypatch)
    _patch_ligand_preparation_sentinel(monkeypatch)
    _patch_admet_available(monkeypatch)
    _patch_admet_predict(monkeypatch, {ASPIRIN_SMILES: {"BBB_Martins": 0.42}})

    config = _base_config(
        tmp_path, admet_prediction_enabled=True,
        admet_endpoint_thresholds={"bbb": (0.70, None)},
    )
    RunEngine(config).run()

    summary_path = tmp_path / "out.summary.csv"
    text = summary_path.read_text()
    assert "LOW_BBB" in text
    assert "filtered" in text
    assert "admet_prediction" in text
    assert "bbb probability=0.42" in text


def test_admet_prediction_funnel_count_zero_when_nothing_rejected(monkeypatch, tmp_path):
    candidates = [_candidate("HIGH_BBB", ASPIRIN_SMILES)]
    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", lambda *a, **k: candidates)
    _patch_receptor_prep(monkeypatch)
    _patch_ligand_preparation_sentinel(monkeypatch)
    _patch_admet_available(monkeypatch)
    _patch_admet_predict(monkeypatch, {ASPIRIN_SMILES: {"BBB_Martins": 0.90}})

    config = _base_config(
        tmp_path, admet_prediction_enabled=True,
        admet_endpoint_thresholds={"bbb": (0.70, None)},
    )
    engine = RunEngine(config)
    # Every compound fails in this fake run by design; DD-372 makes that an error.
    with pytest.raises(DockingRunnerError, match="No compound was processed successfully"):
        engine.run()

    assert engine._funnel.admet_prediction_rejected_compound_count == 0


def test_admet_prediction_preserves_duplicate_flag_alignment_after_removal(monkeypatch, tmp_path):
    candidates = [
        _candidate("X", ASPIRIN_SMILES),   # index 0 -- duplicate id "X"
        _candidate("LOW_BBB", "C"),        # index 1 -- filtered out
        _candidate("X", ASPIRIN_SMILES),   # index 2 -- duplicate id "X"
    ]
    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", lambda *a, **k: candidates)
    _patch_receptor_prep(monkeypatch)
    _patch_admet_available(monkeypatch)
    _patch_admet_predict(monkeypatch, {
        ASPIRIN_SMILES: {"BBB_Martins": 0.90}, "C": {"BBB_Martins": 0.10},
    })

    captured: list[tuple[str, object, bool]] = []

    def fake_process_one_candidate(
        self, writer, candidate, receptor, *, candidate_index=-1, dup_id_flag,
        dup_structure_flag, **_kwargs,
    ):
        captured.append((candidate.identifier, dup_id_flag, dup_structure_flag))

    monkeypatch.setattr(RunEngine, "_process_one_candidate", fake_process_one_candidate)

    config = _base_config(
        tmp_path, admet_prediction_enabled=True,
        admet_endpoint_thresholds={"bbb": (0.70, None)},
    )
    RunEngine(config).run()

    assert captured == [
        ("X", "duplicate_id_same_chemistry", False),
        ("X", "duplicate_id_same_chemistry", False),
    ]


# ---------- filtering: probability_min (HIA) ----------


def test_hia_prediction_removes_candidate_below_minimum(monkeypatch, tmp_path):
    candidates = [_candidate("LOW_HIA", ASPIRIN_SMILES), _candidate("HIGH_HIA", "C")]
    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", lambda *a, **k: candidates)
    _patch_receptor_prep(monkeypatch)
    calls = _patch_ligand_preparation_sentinel(monkeypatch)
    _patch_admet_available(monkeypatch)
    _patch_admet_predict(monkeypatch, {
        ASPIRIN_SMILES: {"HIA_Hou": 0.20}, "C": {"HIA_Hou": 0.90},
    })

    config = _base_config(
        tmp_path, admet_prediction_enabled=True,
        admet_endpoint_thresholds={"hia": (0.70, None)},
    )
    engine = RunEngine(config)
    engine.run()

    assert calls == ["HIGH_HIA"]

    summary_text = (tmp_path / "out.summary.csv").read_text()
    assert "hia probability=0.2" in summary_text


# ---------- filtering: probability_max (hERG -- the opposite direction) ----------


def test_herg_prediction_removes_candidate_above_maximum(monkeypatch, tmp_path):
    candidates = [_candidate("HIGH_HERG", ASPIRIN_SMILES), _candidate("LOW_HERG", "C")]
    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", lambda *a, **k: candidates)
    _patch_receptor_prep(monkeypatch)
    calls = _patch_ligand_preparation_sentinel(monkeypatch)
    _patch_admet_available(monkeypatch)
    _patch_admet_predict(monkeypatch, {
        ASPIRIN_SMILES: {"hERG": 0.85}, "C": {"hERG": 0.10},
    })

    config = _base_config(
        tmp_path, admet_prediction_enabled=True,
        admet_endpoint_thresholds={"herg": (None, 0.30)},
    )
    engine = RunEngine(config)
    engine.run()

    assert calls == ["LOW_HERG"]

    summary_text = (tmp_path / "out.summary.csv").read_text()
    assert "herg probability=0.85" in summary_text
    assert "exceeds the configured maximum (0.3)" in summary_text


# ---------- DD-056D: pharmacokinetic/drug-drug-interaction endpoints ----------


def test_pgp_inhibition_removes_candidate_above_maximum(monkeypatch, tmp_path):
    candidates = [_candidate("HIGH_PGP", ASPIRIN_SMILES), _candidate("LOW_PGP", "C")]
    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", lambda *a, **k: candidates)
    _patch_receptor_prep(monkeypatch)
    calls = _patch_ligand_preparation_sentinel(monkeypatch)
    _patch_admet_available(monkeypatch)
    _patch_admet_predict(monkeypatch, {
        ASPIRIN_SMILES: {"Pgp_Broccatelli": 0.80}, "C": {"Pgp_Broccatelli": 0.10},
    })

    config = _base_config(
        tmp_path, admet_prediction_enabled=True,
        admet_endpoint_thresholds={"pgp_inhibition": (None, 0.30)},
    )
    engine = RunEngine(config)
    engine.run()

    assert calls == ["LOW_PGP"]

    summary_text = (tmp_path / "out.summary.csv").read_text()
    assert "pgp_inhibition probability=0.8" in summary_text


@pytest.mark.parametrize("cyp_key,column", [
    ("cyp1a2", "CYP1A2_Veith"),
    ("cyp2c19", "CYP2C19_Veith"),
    ("cyp2c9", "CYP2C9_Veith"),
    ("cyp2d6", "CYP2D6_Veith"),
    ("cyp3a4", "CYP3A4_Veith"),
])
def test_each_cyp_isoform_removes_candidate_above_maximum(monkeypatch, tmp_path, cyp_key, column):
    candidates = [_candidate("HIGH_INHIBITION", ASPIRIN_SMILES), _candidate("LOW_INHIBITION", "C")]
    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", lambda *a, **k: candidates)
    _patch_receptor_prep(monkeypatch)
    calls = _patch_ligand_preparation_sentinel(monkeypatch)
    _patch_admet_available(monkeypatch)
    _patch_admet_predict(monkeypatch, {
        ASPIRIN_SMILES: {column: 0.75}, "C": {column: 0.10},
    })

    config = _base_config(
        tmp_path, admet_prediction_enabled=True,
        admet_endpoint_thresholds={cyp_key: (None, 0.30)},
    )
    engine = RunEngine(config)
    engine.run()

    assert calls == ["LOW_INHIBITION"]

    summary_text = (tmp_path / "out.summary.csv").read_text()
    assert f"{cyp_key} probability=0.75" in summary_text


def test_pk_endpoint_missing_dependency_still_fails_fast(monkeypatch, tmp_path):
    """The fail-fast check is endpoint-agnostic -- proven for a DD-056D endpoint too, not just bbb."""
    monkeypatch.setitem(sys.modules, "admet_ai", None)
    monkeypatch.setattr(
        run_engine_module, "discover_ligand_candidates",
        lambda *a, **k: (_ for _ in ()).throw(AssertionError("must not be called")),
    )

    config = _base_config(
        tmp_path, admet_prediction_enabled=True,
        admet_endpoint_thresholds={"cyp3a4": (None, 0.30)},
    )
    with pytest.raises(DependencyMissingError):
        RunEngine(config).run()


# ---------- DD-056E: toxicity endpoints (final two of the ADMET v1 set) ----------


def test_ames_removes_candidate_above_maximum(monkeypatch, tmp_path):
    candidates = [_candidate("LIKELY_MUTAGENIC", ASPIRIN_SMILES), _candidate("LOW_AMES", "C")]
    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", lambda *a, **k: candidates)
    _patch_receptor_prep(monkeypatch)
    calls = _patch_ligand_preparation_sentinel(monkeypatch)
    _patch_admet_available(monkeypatch)
    _patch_admet_predict(monkeypatch, {
        ASPIRIN_SMILES: {"AMES": 0.80}, "C": {"AMES": 0.10},
    })

    config = _base_config(
        tmp_path, admet_prediction_enabled=True,
        admet_endpoint_thresholds={"ames": (None, 0.30)},
    )
    engine = RunEngine(config)
    engine.run()

    assert calls == ["LOW_AMES"]

    summary_text = (tmp_path / "out.summary.csv").read_text()
    assert "ames probability=0.8" in summary_text


def test_dili_removes_candidate_above_maximum(monkeypatch, tmp_path):
    candidates = [_candidate("LIKELY_DILI", ASPIRIN_SMILES), _candidate("LOW_DILI", "C")]
    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", lambda *a, **k: candidates)
    _patch_receptor_prep(monkeypatch)
    calls = _patch_ligand_preparation_sentinel(monkeypatch)
    _patch_admet_available(monkeypatch)
    _patch_admet_predict(monkeypatch, {
        ASPIRIN_SMILES: {"DILI": 0.75}, "C": {"DILI": 0.10},
    })

    config = _base_config(
        tmp_path, admet_prediction_enabled=True,
        admet_endpoint_thresholds={"dili": (None, 0.30)},
    )
    engine = RunEngine(config)
    engine.run()

    assert calls == ["LOW_DILI"]

    summary_text = (tmp_path / "out.summary.csv").read_text()
    assert "dili probability=0.75" in summary_text


def test_toxicity_endpoint_missing_dependency_still_fails_fast(monkeypatch, tmp_path):
    """Fail-fast check proven endpoint-agnostic for a DD-056E endpoint too."""
    monkeypatch.setitem(sys.modules, "admet_ai", None)
    monkeypatch.setattr(
        run_engine_module, "discover_ligand_candidates",
        lambda *a, **k: (_ for _ in ()).throw(AssertionError("must not be called")),
    )

    config = _base_config(
        tmp_path, admet_prediction_enabled=True,
        admet_endpoint_thresholds={"dili": (None, 0.30)},
    )
    with pytest.raises(DependencyMissingError):
        RunEngine(config).run()


# ---------- multiple endpoints combined ----------


def test_bbb_hia_herg_combine_and_reject_on_first_violated(monkeypatch, tmp_path):
    """
    All three implemented endpoints configured together on one run --
    AND-combine, reject on the first violated (declaration order).
    """
    candidates = [
        _candidate("FAILS_HERG_ONLY", ASPIRIN_SMILES),  # passes bbb/hia, fails herg
        _candidate("PASSES_ALL", "C"),
    ]
    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", lambda *a, **k: candidates)
    _patch_receptor_prep(monkeypatch)
    calls = _patch_ligand_preparation_sentinel(monkeypatch)
    _patch_admet_available(monkeypatch)
    _patch_admet_predict(monkeypatch, {
        ASPIRIN_SMILES: {"BBB_Martins": 0.90, "HIA_Hou": 0.90, "hERG": 0.85},
        "C": {"BBB_Martins": 0.90, "HIA_Hou": 0.90, "hERG": 0.10},
    })

    config = _base_config(
        tmp_path, admet_prediction_enabled=True,
        admet_endpoint_thresholds={
            "bbb": (0.70, None), "hia": (0.70, None), "herg": (None, 0.30),
        },
    )
    engine = RunEngine(config)
    engine.run()

    assert calls == ["PASSES_ALL"]
    assert engine._funnel.admet_prediction_rejected_compound_count == 1

    summary_text = (tmp_path / "out.summary.csv").read_text()
    assert "herg probability=0.85" in summary_text


def test_all_nine_endpoints_combine_end_to_end(monkeypatch, tmp_path):
    """All nine implemented endpoints (DD-056B through DD-056D) configured together on one real run."""
    candidates = [
        _candidate("FAILS_CYP3A4_ONLY", ASPIRIN_SMILES),
        _candidate("PASSES_ALL", "C"),
    ]
    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", lambda *a, **k: candidates)
    _patch_receptor_prep(monkeypatch)
    calls = _patch_ligand_preparation_sentinel(monkeypatch)
    _patch_admet_available(monkeypatch)
    _patch_admet_predict(monkeypatch, {
        ASPIRIN_SMILES: {
            "BBB_Martins": 0.90, "HIA_Hou": 0.90, "hERG": 0.10,
            "Pgp_Broccatelli": 0.10, "CYP1A2_Veith": 0.10, "CYP2C19_Veith": 0.10,
            "CYP2C9_Veith": 0.10, "CYP2D6_Veith": 0.10, "CYP3A4_Veith": 0.85,
        },
        "C": {
            "BBB_Martins": 0.90, "HIA_Hou": 0.90, "hERG": 0.10,
            "Pgp_Broccatelli": 0.10, "CYP1A2_Veith": 0.10, "CYP2C19_Veith": 0.10,
            "CYP2C9_Veith": 0.10, "CYP2D6_Veith": 0.10, "CYP3A4_Veith": 0.10,
        },
    })

    config = _base_config(
        tmp_path, admet_prediction_enabled=True,
        admet_endpoint_thresholds={
            "bbb": (0.70, None), "hia": (0.70, None), "herg": (None, 0.30),
            "pgp_inhibition": (None, 0.30), "cyp1a2": (None, 0.30), "cyp2c19": (None, 0.30),
            "cyp2c9": (None, 0.30), "cyp2d6": (None, 0.30), "cyp3a4": (None, 0.30),
        },
    )
    engine = RunEngine(config)
    engine.run()

    assert calls == ["PASSES_ALL"]
    assert engine._funnel.admet_prediction_rejected_compound_count == 1

    summary_text = (tmp_path / "out.summary.csv").read_text()
    assert "cyp3a4 probability=0.85" in summary_text


def test_all_eleven_endpoints_combine_end_to_end(monkeypatch, tmp_path):
    """The complete ADMET v1 endpoint set (DD-056A through DD-056E) configured together on one real run."""
    candidates = [
        _candidate("FAILS_DILI_ONLY", ASPIRIN_SMILES),
        _candidate("PASSES_ALL", "C"),
    ]
    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", lambda *a, **k: candidates)
    _patch_receptor_prep(monkeypatch)
    calls = _patch_ligand_preparation_sentinel(monkeypatch)
    _patch_admet_available(monkeypatch)
    _patch_admet_predict(monkeypatch, {
        ASPIRIN_SMILES: {
            "BBB_Martins": 0.90, "HIA_Hou": 0.90, "hERG": 0.10,
            "Pgp_Broccatelli": 0.10, "CYP1A2_Veith": 0.10, "CYP2C19_Veith": 0.10,
            "CYP2C9_Veith": 0.10, "CYP2D6_Veith": 0.10, "CYP3A4_Veith": 0.10,
            "AMES": 0.10, "DILI": 0.85,
        },
        "C": {
            "BBB_Martins": 0.90, "HIA_Hou": 0.90, "hERG": 0.10,
            "Pgp_Broccatelli": 0.10, "CYP1A2_Veith": 0.10, "CYP2C19_Veith": 0.10,
            "CYP2C9_Veith": 0.10, "CYP2D6_Veith": 0.10, "CYP3A4_Veith": 0.10,
            "AMES": 0.10, "DILI": 0.10,
        },
    })

    config = _base_config(
        tmp_path, admet_prediction_enabled=True,
        admet_endpoint_thresholds={
            "bbb": (0.70, None), "hia": (0.70, None), "herg": (None, 0.30),
            "pgp_inhibition": (None, 0.30), "cyp1a2": (None, 0.30), "cyp2c19": (None, 0.30),
            "cyp2c9": (None, 0.30), "cyp2d6": (None, 0.30), "cyp3a4": (None, 0.30),
            "ames": (None, 0.30), "dili": (None, 0.30),
        },
    )
    engine = RunEngine(config)
    engine.run()

    assert calls == ["PASSES_ALL"]
    assert engine._funnel.admet_prediction_rejected_compound_count == 1

    summary_text = (tmp_path / "out.summary.csv").read_text()
    assert "dili probability=0.85" in summary_text


def test_evaluation_order_is_bbb_hia_herg_regardless_of_yaml_key_order(monkeypatch, tmp_path):
    """
    Real end-to-end proof (not just apply_admet_filter's own unit test)
    that evaluation order is fixed by workflow_config.py's
    `_ADMET_ENDPOINT_NAMES = ("bbb", "hia", "herg")` -- NOT by however
    a user happens to order keys in their own YAML document. This YAML
    deliberately declares `herg` before `bbb`; if order were YAML-
    document-order-dependent (or Python dict-hash-dependent), a
    candidate violating both would report herg's rejection. It must
    still report bbb's.
    """
    import yaml

    from dock2md.workflow_config import load_workflow_config

    receptor = tmp_path / "receptor.pdb"
    receptor.write_text("END\n")
    out_dir = tmp_path / "out"

    doc = {
        "meta": {"schema_version": 1},
        "receptor": str(receptor),
        "ligands": str(tmp_path / "unused.sdf"),
        "output": {"interactions_csv": str(out_dir / "interactions.csv")},
        "docking": {"engine": "vina", "box": {"center": [0.0, 0.0, 0.0], "size": [20.0, 20.0, 20.0]}},
        "score_gate": {"threshold": -7.0},
        "admet_prediction": {
            "enabled": True,
            # herg declared FIRST in the document, bbb second.
            "herg": {"enabled": True, "probability_max": 0.30},
            "bbb": {"enabled": True, "probability_min": 0.70},
        },
    }
    config_path = tmp_path / "wf.yaml"
    config_path.write_text(yaml.safe_dump(doc, sort_keys=False))
    workflow = load_workflow_config(config_path)

    # workflow_config.py's fixed _ADMET_ENDPOINT_NAMES order wins, not
    # the YAML document's own key order.
    assert list(workflow.admet_endpoint_thresholds.keys()) == ["bbb", "herg"]

    candidates = [_candidate("FAILS_BOTH", ASPIRIN_SMILES)]
    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", lambda *a, **k: candidates)
    _patch_admet_available(monkeypatch)
    _patch_admet_predict(monkeypatch, {
        ASPIRIN_SMILES: {"BBB_Martins": 0.10, "hERG": 0.85},  # violates both
    })
    monkeypatch.setattr(
        VinaRunner, "prepare_receptor",
        lambda self, *a, **k: (_ for _ in ()).throw(AssertionError("must not be called")),
    )

    engine = RunEngine(workflow.run_config, workflow=workflow)
    engine.run()

    summary_text = (out_dir / "interactions.summary.csv").read_text()
    assert "bbb probability=0.1" in summary_text
    assert "herg probability" not in summary_text


def test_evaluation_order_holds_with_pk_endpoint_declared_first(monkeypatch, tmp_path):
    """
    Same determinism proof as the bbb/herg test above, extended to a
    DD-056D endpoint declared before bbb in the YAML -- confirms
    _ADMET_ENDPOINT_NAMES's fixed order (bbb before cyp3a4) still wins,
    not just for the two DD-056C endpoints.
    """
    import yaml

    from dock2md.workflow_config import load_workflow_config

    receptor = tmp_path / "receptor.pdb"
    receptor.write_text("END\n")
    out_dir = tmp_path / "out"

    doc = {
        "meta": {"schema_version": 1},
        "receptor": str(receptor),
        "ligands": str(tmp_path / "unused.sdf"),
        "output": {"interactions_csv": str(out_dir / "interactions.csv")},
        "docking": {"engine": "vina", "box": {"center": [0.0, 0.0, 0.0], "size": [20.0, 20.0, 20.0]}},
        "score_gate": {"threshold": -7.0},
        "admet_prediction": {
            "enabled": True,
            # cyp3a4 declared FIRST in the document, bbb second.
            "cyp3a4": {"enabled": True, "probability_max": 0.30},
            "bbb": {"enabled": True, "probability_min": 0.70},
        },
    }
    config_path = tmp_path / "wf.yaml"
    config_path.write_text(yaml.safe_dump(doc, sort_keys=False))
    workflow = load_workflow_config(config_path)

    assert list(workflow.admet_endpoint_thresholds.keys()) == ["bbb", "cyp3a4"]

    candidates = [_candidate("FAILS_BOTH", ASPIRIN_SMILES)]
    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", lambda *a, **k: candidates)
    _patch_admet_available(monkeypatch)
    _patch_admet_predict(monkeypatch, {
        ASPIRIN_SMILES: {"BBB_Martins": 0.10, "CYP3A4_Veith": 0.85},  # violates both
    })
    monkeypatch.setattr(
        VinaRunner, "prepare_receptor",
        lambda self, *a, **k: (_ for _ in ()).throw(AssertionError("must not be called")),
    )

    engine = RunEngine(workflow.run_config, workflow=workflow)
    engine.run()

    summary_text = (out_dir / "interactions.summary.csv").read_text()
    assert "bbb probability=0.1" in summary_text
    assert "cyp3a4 probability" not in summary_text


def test_property_filter_and_admet_prediction_compose(monkeypatch, tmp_path):
    """
    Real correctness risk: ADMET must run on property_filter's
    SURVIVORS only, and local-index-to-original-index remapping must
    stay correct across BOTH stages composed together.
    """
    candidates = [
        _candidate("TINY", "C"),                 # property_filter rejects (too small)
        _candidate("LOW_BBB", ASPIRIN_SMILES),    # passes property_filter, admet rejects
        _candidate("SURVIVOR", ASPIRIN_SMILES),   # passes both
    ]
    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", lambda *a, **k: candidates)
    _patch_receptor_prep(monkeypatch)
    calls = _patch_ligand_preparation_sentinel(monkeypatch)
    _patch_admet_available(monkeypatch)

    captured = {}

    def fake_predict(smiles_list):
        captured["smiles_list"] = list(smiles_list)
        # Only ASPIRIN_SMILES candidates reach here -- TINY ("C") was
        # already removed by property_filter before admet ever runs.
        return [
            {"BBB_Martins": 0.10 if i == 0 else 0.90}
            for i, _ in enumerate(smiles_list)
        ]

    monkeypatch.setattr(admet_backend, "predict_admet_batch", fake_predict)

    config = _base_config(
        tmp_path,
        property_filter={"heavy_atom_count": (5.0, None)},
        admet_prediction_enabled=True,
        admet_endpoint_thresholds={"bbb": (0.70, None)},
    )
    engine = RunEngine(config)
    engine.run()

    # TINY never reached the admet batch at all (property_filter removed it first).
    # apply_admet_filter sends CANONICAL SMILES, not the raw candidate input.
    from rdkit import Chem

    canonical_aspirin = Chem.MolToSmiles(Chem.MolFromSmiles(ASPIRIN_SMILES))
    assert captured["smiles_list"] == [canonical_aspirin, canonical_aspirin]
    # LOW_BBB reached admet (index 0 of the survivor batch, prob 0.10) and was rejected;
    # SURVIVOR (index 1, prob 0.90) passed both stages and reached ligand preparation.
    assert calls == ["SURVIVOR"]
    assert engine._funnel.property_filter_rejected_compound_count == 1
    assert engine._funnel.admet_prediction_rejected_compound_count == 1


# ---------- follow-up: admet_prediction removes EVERY candidate ----------


def test_admet_prediction_removes_every_candidate_skips_receptor_preparation(monkeypatch, tmp_path):
    candidates = [_candidate("LOW_1", ASPIRIN_SMILES), _candidate("LOW_2", "C")]
    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", lambda *a, **k: candidates)
    _patch_admet_available(monkeypatch)
    _patch_admet_predict(monkeypatch, {
        ASPIRIN_SMILES: {"BBB_Martins": 0.01}, "C": {"BBB_Martins": 0.02},
    })

    def fail_if_called(self, receptor_path, workspace, box, flexible_residues=()):
        raise AssertionError("prepare_receptor must not be called when admet_prediction rejects everyone")

    monkeypatch.setattr(VinaRunner, "prepare_receptor", fail_if_called)

    config = _base_config(
        tmp_path, admet_prediction_enabled=True,
        admet_endpoint_thresholds={"bbb": (0.70, None)},
    )
    engine = RunEngine(config)
    engine.run()  # must not raise

    assert engine._funnel.discovered_compound_count == 2
    assert engine._funnel.admet_prediction_rejected_compound_count == 2
    assert engine._funnel.selected_compound_count == 0

    summary_text = (tmp_path / "out.summary.csv").read_text()
    assert summary_text.count(",filtered,") == 2
    assert "LOW_1" in summary_text and "LOW_2" in summary_text


def test_admet_prediction_removes_every_candidate_interactions_csv_still_created(monkeypatch, tmp_path):
    candidates = [_candidate("LOW", ASPIRIN_SMILES)]
    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", lambda *a, **k: candidates)
    _patch_admet_available(monkeypatch)
    _patch_admet_predict(monkeypatch, {ASPIRIN_SMILES: {"BBB_Martins": 0.01}})
    monkeypatch.setattr(
        VinaRunner, "prepare_receptor",
        lambda self, *a, **k: (_ for _ in ()).throw(AssertionError("must not be called")),
    )

    config = _base_config(
        tmp_path, admet_prediction_enabled=True,
        admet_endpoint_thresholds={"bbb": (0.70, None)},
    )
    RunEngine(config).run()

    interactions_csv = tmp_path / "out.csv"
    assert interactions_csv.exists()
    assert len(interactions_csv.read_text().splitlines()) == 1


def test_admet_prediction_removes_every_candidate_manifest_and_ranking_stay_consistent(monkeypatch, tmp_path):
    import json

    import yaml

    from dock2md.workflow_config import load_workflow_config

    receptor = tmp_path / "receptor.pdb"
    receptor.write_text("END\n")
    out_dir = tmp_path / "out"

    doc = {
        "meta": {"schema_version": 1},
        "receptor": str(receptor),
        "ligands": str(tmp_path / "unused.sdf"),
        "output": {
            "interactions_csv": str(out_dir / "interactions.csv"),
            "final_ranking_csv": str(out_dir / "final_ranking.csv"),
            "run_manifest": str(out_dir / "run_manifest.json"),
        },
        "docking": {"engine": "vina", "box": {"center": [0.0, 0.0, 0.0], "size": [20.0, 20.0, 20.0]}},
        "score_gate": {"threshold": -7.0},
        "admet_prediction": {
            "enabled": True,
            "bbb": {"enabled": True, "probability_min": 1.0},  # impossible -- rejects everyone
        },
        "ranking": {
            "strategy": "single", "primary_metric": "docking_score", "metrics": ["docking_score"],
        },
    }
    config_path = tmp_path / "wf.yaml"
    config_path.write_text(yaml.safe_dump(doc))
    workflow = load_workflow_config(config_path)

    candidates = [_candidate("A", ASPIRIN_SMILES), _candidate("B", ASPIRIN_SMILES)]
    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", lambda *a, **k: candidates)
    _patch_admet_available(monkeypatch)
    _patch_admet_predict(monkeypatch, {ASPIRIN_SMILES: {"BBB_Martins": 0.5}})
    monkeypatch.setattr(
        VinaRunner, "prepare_receptor",
        lambda self, *a, **k: (_ for _ in ()).throw(AssertionError("must not be called")),
    )

    engine = RunEngine(workflow.run_config, workflow=workflow)
    engine.run()  # must not raise

    manifest_path = out_dir / "run_manifest.json"
    assert manifest_path.exists()
    manifest = json.loads(manifest_path.read_text())

    funnel = manifest["funnel"]
    assert funnel["discovered_compound_count"] == 2
    assert funnel["admet_prediction_rejected_compound_count"] == 2
    assert funnel.get("selected_compound_count", 0) == 0
    assert funnel.get("reconstruction_success_count", 0) == 0
    assert manifest["run_stage"].get("receptor_site_mapper") is None
    assert manifest["run_stage"]["effective_configuration"]["admet_prediction_enabled"] is True

    final_ranking_csv = out_dir / "final_ranking.csv"
    assert final_ranking_csv.exists()
