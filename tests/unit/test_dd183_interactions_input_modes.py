"""
test_dd183_interactions_input_modes.py

DD-183 item 7: `InteractionsConfig` grows two alternative inputs to
`docking` -- `complex_directory` (already-reconstructed complexes, skip
reconstruction, still run PLIP) and `interactions_csv_input` (an already-
finished, schema-equivalent interactions.csv, skip reconstruction AND
PLIP entirely).

`complex_directory`'s own PLIP-running loop needs a real complex + PLIP
subprocess (a `slow`/real-dependency concern covered elsewhere); these
tests cover `InteractionsConfig.__post_init__`'s validation (exactly one
input mode, receptor requirement) and the `interactions_csv_input`
copy-through path end to end, which needs neither PLIP nor GROMACS.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.interaction_dataset import InteractionRecord
from dock2md.interactions_engine import InteractionsEngine
from dock2md.utils import InteractionsConfig

_HEADER = ",".join(InteractionRecord.FIELDNAMES)


# ---------- InteractionsConfig.__post_init__ validation ----------


def test_exactly_one_input_mode_required_zero_given():
    with pytest.raises(ValueError, match="exactly one of"):
        InteractionsConfig(receptor=Path("r.pdb"), csv_output=Path("out.csv"))


def test_exactly_one_input_mode_required_two_given():
    with pytest.raises(ValueError, match="exactly one of"):
        InteractionsConfig(
            receptor=Path("r.pdb"), docking=Path("d.pdbqt"),
            complex_directory=Path("complexes"), csv_output=Path("out.csv"),
        )


def test_docking_mode_requires_receptor():
    with pytest.raises(ValueError, match="'receptor' is required"):
        InteractionsConfig(docking=Path("d.pdbqt"), csv_output=Path("out.csv"))


def test_complex_directory_mode_does_not_require_receptor():
    """
    Confirmed against `interactions_engine.py`'s own `_run_complex_directory`:
    it PLIPs each already-built complex file directly and never reads
    `self.config.receptor` -- so, unlike `docking`, this mode has no real
    use for one.
    """
    config = InteractionsConfig(complex_directory=Path("complexes"), csv_output=Path("out.csv"))
    assert config.receptor is None
    assert config.complex_directory == Path("complexes")


def test_interactions_csv_input_mode_does_not_require_receptor():
    config = InteractionsConfig(
        interactions_csv_input=Path("source.csv"), csv_output=Path("out.csv"),
    )
    assert config.receptor is None
    assert config.docking is None
    assert config.complex_directory is None
    assert config.interactions_csv_input == Path("source.csv")


def test_complex_directory_mode_accepted_with_receptor():
    config = InteractionsConfig(
        receptor=Path("r.pdb"), complex_directory=Path("complexes"),
        csv_output=Path("out.csv"),
    )
    assert config.complex_directory == Path("complexes")
    assert config.docking is None


# ---------- interactions_csv_input: copy-through, no PLIP needed ----------


def _make_source(tmp_path: Path, *, rows: str = "") -> Path:
    source = tmp_path / "source" / "interactions.csv"
    source.parent.mkdir(parents=True, exist_ok=True)
    source.write_text(_HEADER + "\n" + rows)
    (tmp_path / "source" / "interactions.summary.csv").write_text(
        "identifier,pose,cid,ligand_source,status,interaction_count,"
        "chemistry_basis,failure_stage,exception_type,message\n"
    )
    return source


def test_interactions_csv_input_copies_through_and_validates_schema(tmp_path):
    source = _make_source(tmp_path)
    output = tmp_path / "out" / "interactions.csv"
    config = InteractionsConfig(
        interactions_csv_input=source, csv_output=output,
    )
    InteractionsEngine(config).run()

    assert output.exists()
    assert output.read_text() == source.read_text()
    summary_out = tmp_path / "out" / "interactions.summary.csv"
    assert summary_out.exists()


def test_interactions_csv_input_missing_companion_summary_rejected(tmp_path):
    source = tmp_path / "source" / "interactions.csv"
    source.parent.mkdir(parents=True, exist_ok=True)
    source.write_text(_HEADER + "\n")  # no companion .summary.csv written
    output = tmp_path / "out" / "interactions.csv"
    config = InteractionsConfig(interactions_csv_input=source, csv_output=output)

    from dock2md.exceptions import FileParsingError
    with pytest.raises(FileParsingError, match="companion summary"):
        InteractionsEngine(config).run()


def test_interactions_csv_input_wrong_schema_rejected(tmp_path):
    source = tmp_path / "source" / "interactions.csv"
    source.parent.mkdir(parents=True, exist_ok=True)
    source.write_text("not,the,right,columns\n")
    (tmp_path / "source" / "interactions.summary.csv").write_text("x\n")
    output = tmp_path / "out" / "interactions.csv"
    config = InteractionsConfig(interactions_csv_input=source, csv_output=output)

    from dock2md.exceptions import FileParsingError
    with pytest.raises(FileParsingError, match="not a Dock2MD interactions.csv"):
        InteractionsEngine(config).run()
