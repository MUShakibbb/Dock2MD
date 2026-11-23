"""
DD-298: say so when a ligand is outside the domain where a Vina-family engine
is a reliable pose predictor. Diagnostic only: nothing is refused or changed.
"""

from __future__ import annotations

import csv
import logging
from pathlib import Path
from types import SimpleNamespace

import pytest

from dock2md.docking_reliability import (
    FLAG_BEYOND_BENCHMARK, FLAG_EXCEEDS_BOX, FLAG_FLEXIBLE, TORSDOF_BEYOND_BENCHMARK,
    TORSDOF_FLEXIBLE, assess_docking_reliability, ligand_span, read_torsdof, summarise_flags,
)


def _pdbqt(tmp_path: Path, *, torsdof=None, atoms=((0, 0, 0, "C"), (3, 4, 0, "C"))) -> Path:
    lines = ["ROOT"]
    for i, (x, y, z, t) in enumerate(atoms, 1):
        lines.append(f"ATOM  {i:5d}  C   LIG A   1    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00    +0.000 {t:<2}")
    lines.append("ENDROOT")
    if torsdof is not None:
        lines.append(f"TORSDOF {torsdof}")
    path = tmp_path / "lig.pdbqt"
    path.write_text("\n".join(lines) + "\n")
    return path


BOX = SimpleNamespace(size=(20.0, 20.0, 20.0))


def test_torsdof_is_read_from_the_pdbqt(tmp_path):
    assert read_torsdof(_pdbqt(tmp_path, torsdof=12)) == 12


def test_missing_torsdof_or_file_is_none_not_an_error(tmp_path):
    assert read_torsdof(_pdbqt(tmp_path)) is None
    assert read_torsdof(tmp_path / "nope.pdbqt") is None


def test_span_is_the_longest_heavy_atom_distance_and_ignores_hydrogens(tmp_path):
    path = _pdbqt(tmp_path, atoms=((0, 0, 0, "C"), (3, 4, 0, "C"), (100, 0, 0, "HD"), (0, 0, 50, "H")))
    assert ligand_span(path) == pytest.approx(5.0)


def test_span_needs_two_heavy_atoms(tmp_path):
    assert ligand_span(_pdbqt(tmp_path, atoms=((0, 0, 0, "C"),))) is None


@pytest.mark.parametrize("torsdof,flags", [
    (TORSDOF_FLEXIBLE, ()),                                          # 10: at the threshold, not flagged
    (TORSDOF_FLEXIBLE + 1, (FLAG_FLEXIBLE,)),
    (TORSDOF_BEYOND_BENCHMARK, (FLAG_FLEXIBLE,)),                    # 32: AutoDock4's own limit, still within
    (TORSDOF_BEYOND_BENCHMARK + 1, (FLAG_FLEXIBLE, FLAG_BEYOND_BENCHMARK)),
    (64, (FLAG_FLEXIBLE, FLAG_BEYOND_BENCHMARK)),                    # eritoran-scale
])
def test_torsion_thresholds(tmp_path, torsdof, flags):
    assert assess_docking_reliability("vina", _pdbqt(tmp_path, torsdof=torsdof), BOX).flags == flags


def test_a_ligand_longer_than_the_largest_box_edge_is_flagged(tmp_path):
    long = _pdbqt(tmp_path, torsdof=2, atoms=((0, 0, 0, "C"), (30, 0, 0, "C")))
    result = assess_docking_reliability("vina", long, BOX)
    assert result.flags == (FLAG_EXCEEDS_BOX,) and result.ligand_span_a == 30.0


def test_a_ligand_that_fits_the_largest_edge_is_not_flagged(tmp_path):
    ok = _pdbqt(tmp_path, torsdof=2, atoms=((0, 0, 0, "C"), (19, 0, 0, "C")))
    assert assess_docking_reliability("vina", ok, BOX).flags == ()


@pytest.mark.parametrize("engine", ["autodock4", "rdock", "glide", "gold"])
def test_engines_without_vinas_search_and_scoring_are_not_assessed(tmp_path, engine):
    assert assess_docking_reliability(engine, _pdbqt(tmp_path, torsdof=60), BOX) is None


@pytest.mark.parametrize("engine", ["vina", "smina", "gnina"])
def test_the_vina_family_is_assessed(tmp_path, engine):
    assert assess_docking_reliability(engine, _pdbqt(tmp_path, torsdof=12), BOX).flags == (FLAG_FLEXIBLE,)


def test_a_non_pdbqt_ligand_is_not_assessed(tmp_path):
    sd = tmp_path / "lig.sd"
    sd.write_text("x")
    assert assess_docking_reliability("vina", sd, BOX) is None


def test_the_diagnostic_never_raises(tmp_path):
    assert assess_docking_reliability("vina", tmp_path / "missing.pdbqt", object()) is not None


def test_flags_text_and_counts():
    assert summarise_flags(["flexible_ligand", "", "flexible_ligand;outside_benchmarked_torsions", None]) == {
        "flexible_ligand": 2, "outside_benchmarked_torsions": 1,
    }


def test_eritoran_scale_chain_through_real_meeko_is_flagged_not_truncated():
    """Measured, not assumed: Meeko writes every torsion of a 73-heavy-atom chain
    (no cap), so the PDBQT carries TORSDOF > 32 and the check must say so."""
    rdkit = pytest.importorskip("rdkit")
    meeko = pytest.importorskip("meeko")
    from rdkit import Chem
    from rdkit.Chem import AllChem

    mol = Chem.AddHs(Chem.MolFromSmiles("C" * 73))
    assert AllChem.EmbedMolecule(mol, randomSeed=7, useRandomCoords=True) == 0
    setup = meeko.MoleculePreparation().prepare(mol)[0]
    text, ok, _ = meeko.PDBQTWriterLegacy.write_string(setup)
    assert ok
    import tempfile

    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "chain.pdbqt"
        path.write_text(text)
        result = assess_docking_reliability("vina", path, SimpleNamespace(size=(40.0, 40.0, 40.0)))
    assert result.torsdof > TORSDOF_BEYOND_BENCHMARK
    assert FLAG_BEYOND_BENCHMARK in result.flags


def test_summary_columns_are_appended_and_blank_by_default():
    from dock2md.interaction_dataset import ProcessingSummaryRecord

    names = ProcessingSummaryRecord.FIELDNAMES
    assert names[-3:] == ("torsdof", "ligand_span_a", "docking_reliability_flags")
    row = ProcessingSummaryRecord(
        identifier="A", pose=1, cid=None, ligand_source="x", status="ok",
        interaction_count=0, chemistry_basis="reference_chemistry",
    ).to_row()
    assert row["torsdof"] is None and row["docking_reliability_flags"] == ""


def _engine_with_summary(tmp_path, rows):
    from dock2md.interaction_dataset import ProcessingSummaryRecord
    from dock2md.run_engine.coordinator import RunEngine

    csv_path = tmp_path / "interactions.csv"
    summary = tmp_path / "interactions.summary.csv"
    with summary.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=ProcessingSummaryRecord.FIELDNAMES)
        writer.writeheader()
        for torsdof, flags in rows:
            writer.writerow({"identifier": "x", "torsdof": torsdof, "docking_reliability_flags": flags})
    stub = SimpleNamespace(config=SimpleNamespace(csv_output=csv_path, engine="vina"))
    return RunEngine._docking_reliability_flag_counts.__get__(stub)


def test_run_level_counts_cover_every_assessed_row_and_warn_once(tmp_path, caplog):
    counts = _engine_with_summary(tmp_path, [(7, ""), (16, "flexible_ligand"), (40, "flexible_ligand;outside_benchmarked_torsions")])
    with caplog.at_level(logging.WARNING):
        result = counts()
    assert result == {"flexible_ligand": 2, "outside_benchmarked_torsions": 1}
    messages = [r.getMessage() for r in caplog.records if "Docking reliability" in r.getMessage()]
    assert len(messages) == 1 and "2 of 3" in messages[0] and "Nothing was refused" in messages[0]


def test_nothing_flagged_means_no_counts_and_no_warning(tmp_path, caplog):
    counts = _engine_with_summary(tmp_path, [(7, ""), (4, "")])
    with caplog.at_level(logging.WARNING):
        assert counts() is None
    assert not [r for r in caplog.records if "Docking reliability" in r.getMessage()]


def test_rows_that_were_never_assessed_are_not_counted(tmp_path):
    counts = _engine_with_summary(tmp_path, [("", ""), ("", "")])  # e.g. an engine the check does not cover
    assert counts() is None


def test_an_unreadable_summary_means_no_counts_never_a_failed_run(tmp_path):
    stub = SimpleNamespace(config=SimpleNamespace(csv_output=tmp_path / "missing.csv", engine="vina"))
    from dock2md.run_engine.coordinator import RunEngine

    assert RunEngine._docking_reliability_flag_counts.__get__(stub)() is None
