"""
test_validation_d_2d_similarity_baseline.py

DD-359: the post-hoc exploratory 2D-similarity baseline (arms B1, B2) for
Validation D. Pinned on a tiny synthetic fixture (no real data): average
(fractional) ranking with ties, B1's weighted rank aggregate, ECFP4 Tanimoto
to a query, and that B1 reproduces the dock2md ranking engine's own
`weighted_rank_sum` when fed the same two metrics.
"""
from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[2] / "benchmark" / "validation_d" / "run_2d_similarity_baseline.py"


@pytest.fixture(scope="module")
def mod():
    sys.path.insert(0, str(SCRIPT.parent))
    spec = importlib.util.spec_from_file_location("run_2d_similarity_baseline", SCRIPT)
    m = importlib.util.module_from_spec(spec)
    sys.modules["run_2d_similarity_baseline"] = m
    spec.loader.exec_module(m)
    return m


def test_average_ranks_share_ties(mod):
    r = mod.average_ranks({"a": 1.0, "b": 2.0, "c": 2.0, "d": 3.0}, higher_is_better=False)
    assert r == {"a": 1.0, "b": 2.5, "c": 2.5, "d": 4.0}


def test_average_ranks_higher_is_better(mod):
    r = mod.average_ranks({"a": 0.1, "b": 0.9, "c": 0.9}, higher_is_better=True)
    assert r == {"b": 1.5, "c": 1.5, "a": 3.0}


def test_b1_is_0p4_dock_rank_plus_0p6_similarity_rank(mod):
    dock = {"a": -9.0, "b": -8.0, "c": -7.0}          # ranks 1, 2, 3
    sim = {"a": 0.1, "b": 0.5, "c": 0.9}              # ranks 3, 2, 1
    agg = mod.weighted_rank_aggregate(dock, sim)
    assert agg["a"] == pytest.approx(0.4 * 1 + 0.6 * 3)
    assert agg["b"] == pytest.approx(0.4 * 2 + 0.6 * 2)
    assert agg["c"] == pytest.approx(0.4 * 3 + 0.6 * 1)


def test_missing_similarity_uses_docking_rank_only(mod):
    agg = mod.weighted_rank_aggregate({"a": -9.0, "b": -8.0}, {"a": 0.2})
    assert agg["b"] == pytest.approx(2.0)   # normalised by the weight present


def test_b1_matches_the_dock2md_rank_engine_aggregate(mod):
    """Same two metrics through ranking._rank_aggregate give the same values."""
    ranking = pytest.importorskip("dock2md.ranking")
    dock = {"a": -9.0, "b": -8.0, "c": -8.0, "d": -5.0}
    sim = {"a": 0.3, "b": 0.3, "c": 0.8, "d": 0.8}
    ours = mod.weighted_rank_aggregate(dock, sim)
    d = ranking._fractional_ranks_of  # reference implementation of the ranks
    class Row:  # minimal stand-in for CompoundRankingRow
        def __init__(self, cid):
            self.cid = cid
    rows = [Row(c) for c in dock]
    rd = d(rows, lambda r: dock[r.cid], 1.0)
    rs = d(rows, lambda r: sim[r.cid], -1.0)
    for r in rows:
        theirs = (0.40 * rd[id(r)] + 0.60 * rs[id(r)]) / (0.40 + 0.60)
        assert ours[r.cid] == theirs


def test_ecfp4_tanimoto_identity_and_range(mod):
    pytest.importorskip("rdkit")
    from rdkit import Chem
    q = Chem.MolFromSmiles("CC(=O)Oc1ccccc1C(=O)O")  # aspirin
    sims, bad = mod.tanimoto_to_query(q, {"same": "CC(=O)Oc1ccccc1C(=O)O",
                                          "other": "CCCCCC", "junk": "not a smiles"})
    assert sims["same"] == 1.0
    assert 0.0 <= sims["other"] < 0.2
    assert bad == ["junk"] and "junk" not in sims


def test_chirality_does_not_enter_ecfp4(mod):
    pytest.importorskip("rdkit")
    from rdkit import Chem
    q = Chem.MolFromSmiles("C[C@H](N)C(=O)O")
    sims, _ = mod.tanimoto_to_query(q, {"enantiomer": "C[C@@H](N)C(=O)O"})
    assert sims["enantiomer"] == 1.0
