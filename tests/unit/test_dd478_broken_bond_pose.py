"""
DD-478: a docked pose whose molecule is broken is flagged `broken_bond_pose` (#523).

Meeko opens a macrocycle for docking; Vina then moves the two ends independently and can write a ring-opened
molecule. The check reads the molecule from the PDBQT's own `REMARK SMILES` / `REMARK SMILES IDX`, so it needs
no bond perception. Diagnostic only, like every DD-298 flag: nothing is refused, dropped or re-ranked.
"""

from __future__ import annotations

import logging
from pathlib import Path
from types import SimpleNamespace

import pytest

from dock2md.docking_reliability import (
    BROKEN_BOND_A, FLAG_BROKEN_BOND, DockingReliability, assess_docking_reliability, longest_pose_bond,
    summarise_flags, with_pose_check,
)

# butane written the way Meeko writes it: the SMILES, the idx pairs (smiles index, pdbqt serial), the atoms.
_HEADER = ["REMARK SMILES CCCC", "REMARK SMILES IDX 1 1 2 2 3 3 4 4"]


def _atoms(xs, start=1):
    return [f"ATOM  {i:5d}  C   UNL     1    {x:8.3f}{0:8.3f}{0:8.3f}  1.00  0.00    +0.000 C "
            for i, x in enumerate(xs, start)]


def _file(tmp_path: Path, models, *, header=_HEADER, name="pose.pdbqt") -> Path:
    lines = []
    for number, xs in enumerate(models, 1):
        lines += [f"MODEL {number}", *header, "ROOT", *_atoms(xs), "ENDROOT", "TORSDOF 0", "ENDMDL"]
    path = tmp_path / name
    path.write_text("\n".join(lines) + "\n")
    return path


CLOSED = [0.0, 1.5, 3.0, 4.5]
BROKEN = [0.0, 1.5, 20.0, 21.5]
BOX = SimpleNamespace(size=(30.0, 30.0, 30.0))


def _reliability():
    return DockingReliability(torsdof=3, ligand_span_a=4.5, flags=())


def test_the_longest_bond_is_measured_in_the_requested_model(tmp_path):
    path = _file(tmp_path, [CLOSED, BROKEN])
    assert longest_pose_bond(path, 1) == pytest.approx(1.5)
    assert longest_pose_bond(path, 2) == pytest.approx(18.5)


def test_a_pose_number_that_is_not_in_the_file_is_not_assessed(tmp_path):
    path = _file(tmp_path, [CLOSED])
    assert longest_pose_bond(path, 2) is None and longest_pose_bond(path, 0) is None


def test_a_file_without_model_records_is_one_pose(tmp_path):
    path = tmp_path / "one.pdbqt"
    path.write_text("\n".join([*_HEADER, *_atoms(BROKEN)]) + "\n")
    assert longest_pose_bond(path, 1) == pytest.approx(18.5)


def test_a_broken_pose_is_flagged_and_a_closed_one_is_not(tmp_path):
    path = _file(tmp_path, [CLOSED, BROKEN])
    ok, longest_ok = with_pose_check(_reliability(), path, 1)
    bad, longest_bad = with_pose_check(_reliability(), path, 2)
    assert ok.flags == () and longest_ok == pytest.approx(1.5)
    assert bad.flags == (FLAG_BROKEN_BOND,) and longest_bad > BROKEN_BOND_A


def test_the_flag_is_added_to_the_existing_flags_and_not_twice(tmp_path):
    path = _file(tmp_path, [BROKEN])
    first, _ = with_pose_check(DockingReliability(12, 4.5, ("flexible_ligand",)), path, 1)
    again, _ = with_pose_check(first, path, 1)
    assert first.flags == again.flags == ("flexible_ligand", FLAG_BROKEN_BOND)


def test_the_boundary_is_strict(tmp_path):
    at_limit = _file(tmp_path, [[0.0, 1.5, 3.0, 3.0 + BROKEN_BOND_A]])
    assert with_pose_check(_reliability(), at_limit, 1)[0].flags == ()


def test_hydrogen_bonds_of_the_graph_are_not_measured(tmp_path):
    header = ["REMARK SMILES [H]CCC", "REMARK SMILES IDX 2 1 3 2 4 3"]  # the H has no serial in the file
    path = _file(tmp_path, [CLOSED[:3]], header=header)
    assert longest_pose_bond(path, 1) == pytest.approx(1.5)


@pytest.mark.parametrize("header", [[], ["REMARK SMILES CCCC"], ["REMARK SMILES IDX 1 1 2 2 3 3 4 4"],
                                    ["REMARK SMILES not-a-smiles(", "REMARK SMILES IDX 1 1"]])
def test_a_file_that_does_not_describe_its_molecule_is_not_assessed(tmp_path, header):
    path = _file(tmp_path, [BROKEN], header=header)
    assert longest_pose_bond(path, 1) is None
    assert with_pose_check(_reliability(), path, 1) == (_reliability(), None)


def test_nothing_to_extend_or_not_a_pdbqt_leaves_things_unchanged(tmp_path):
    path = _file(tmp_path, [BROKEN])
    assert with_pose_check(None, path, 1) == (None, None)
    sdf = tmp_path / "pose.sdf"
    sdf.write_text("x")
    assert with_pose_check(_reliability(), sdf, 1) == (_reliability(), None)


def test_a_missing_file_never_raises(tmp_path):
    assert longest_pose_bond(tmp_path / "absent.pdbqt", 1) is None


def test_the_flag_counts_like_every_other_flag():
    assert summarise_flags([FLAG_BROKEN_BOND, f"flexible_ligand;{FLAG_BROKEN_BOND}", ""]) == {
        FLAG_BROKEN_BOND: 2, "flexible_ligand": 1}


def test_assessment_before_docking_does_not_add_the_flag(tmp_path):
    path = _file(tmp_path, [BROKEN])
    assert FLAG_BROKEN_BOND not in assess_docking_reliability("vina", path, BOX).flags


def _macrocycle_pdbqt(tmp_path: Path):
    pytest.importorskip("meeko")
    from meeko import MoleculePreparation, PDBQTWriterLegacy
    from rdkit import Chem
    from rdkit.Chem import AllChem

    mol = Chem.AddHs(Chem.MolFromSmiles("O=C1CC(C)CCCC(O)CCCC(C)CCO1"))  # a 16-membered lactone
    assert AllChem.EmbedMolecule(mol, randomSeed=7, useRandomCoords=True) == 0
    setup = MoleculePreparation().prepare(mol)[0]
    text, ok, _ = PDBQTWriterLegacy.write_string(setup)
    assert ok
    return text


def test_real_meeko_macrocycle_closed_conformer_is_not_flagged_and_an_opened_one_is(tmp_path):
    """Measured with Meeko's own output: the prepared conformer is a closed ring; moving half of its atoms the
    way an opened ring lets Vina do breaks the molecule, and the flag follows."""
    text = _macrocycle_pdbqt(tmp_path)
    assert "G0" in text, "this fixture must be a ring Meeko opened"
    closed = tmp_path / "closed.pdbqt"
    closed.write_text(text)
    assert 1.0 < longest_pose_bond(closed, 1) < BROKEN_BOND_A

    moved = []
    for line in text.splitlines():
        if line.startswith(("ATOM", "HETATM")) and int(line[6:11]) % 2 == 0:
            line = f"{line[:30]}{float(line[30:38]) + 20.0:8.3f}{line[38:]}"
        moved.append(line)
    opened = tmp_path / "opened.pdbqt"
    opened.write_text("\n".join(moved) + "\n")
    flagged, longest = with_pose_check(_reliability(), opened, 1)
    assert FLAG_BROKEN_BOND in flagged.flags and longest > 10.0


def test_the_pipeline_flags_logs_and_still_records_the_compound(tmp_path, caplog):
    """The wiring in `run_engine/pipeline.py`: the flag reaches the summary columns and a warning is logged."""
    from dock2md.run_engine import pipeline

    source = Path(pipeline.__file__).read_text()
    assert "with_pose_check(base_reliability, raw_output, best_model)" in source
    assert (
        source.index("with_pose_check(base_reliability, raw_output, best_model)")
        < source.index("passes_absolute_threshold(best.score")
    )
    path = _file(tmp_path, [BROKEN])
    with caplog.at_level(logging.WARNING):
        updated, longest = with_pose_check(_reliability(), path, 1)
    assert pipeline._reliability_fields(updated)["docking_reliability_flags"] == FLAG_BROKEN_BOND


# --- the run-level warning says what each kind of flag means (wording only; no flag, column or outcome changes) ---

def _run_level_message(tmp_path, caplog, rows):
    from tests.unit.test_dd298_docking_reliability import _engine_with_summary

    counts = _engine_with_summary(tmp_path, rows)
    with caplog.at_level(logging.WARNING):
        counts()
    messages = [r.getMessage() for r in caplog.records if "Docking reliability" in r.getMessage()]
    assert len(messages) == 1
    return messages[0]


def test_a_broken_pose_is_not_described_as_out_of_domain(tmp_path, caplog):
    message = _run_level_message(tmp_path, caplog, [(7, FLAG_BROKEN_BOND), (7, "")])
    assert "1 of 2 docked compound(s) have a docked pose whose molecule is broken" in message
    assert "outside the domain" not in message and "Nothing was refused" in message


def test_a_compound_flagged_both_ways_gets_both_explanations(tmp_path, caplog):
    message = _run_level_message(tmp_path, caplog, [(40, f"flexible_ligand;{FLAG_BROKEN_BOND}")])
    assert ("are outside the domain where vina is a reliable pose predictor "
            "or have a docked pose whose molecule is broken") in message


def test_the_out_of_domain_sentence_is_unchanged_when_no_pose_is_broken(tmp_path, caplog):
    message = _run_level_message(tmp_path, caplog, [(16, "flexible_ligand"), (40, "flexible_ligand;outside_benchmarked_torsions")])
    assert ("2 of 2 docked compound(s) are outside the domain where vina is a reliable pose predictor "
            "(flexible_ligand: 2, outside_benchmarked_torsions: 1)") in message
