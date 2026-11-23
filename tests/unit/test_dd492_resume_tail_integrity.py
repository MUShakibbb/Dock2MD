"""
DD-492: a resume refuses to append to a checkpoint whose last line was cut or lost its newline.

DD-058E decision 4 discarded a malformed trailing row and carried on. The fragment
stayed in the file, so the next append glued a new row onto it, and the compound
was lost on the following read. Shown with the real writers and readers on the
`4960afa6` tree before this change:

* a complete last summary row without its newline: `read_completed_candidates`
  said `[0, 1]`, the resume wrote `...,1,,,,,,,,,C2,1,,...` on one physical line,
  and the next read said `[0]` (compounds 1 and 2 both lost);
* a summary row cut mid-field, and a `ranking_state.jsonl` last line cut or
  unterminated: the same glue, and `read_ranking_state` returned `[0]`.

Every case below must now be refused with the file's bytes untouched.
"""

from __future__ import annotations

import csv
import pathlib
from pathlib import Path

import pytest

import dock2md.run_engine as run_engine_module
from dock2md.exceptions import DockingRunnerError, WriterError
from dock2md.interaction_dataset import (
    InteractionDatasetWriter, InteractionRecord, ProcessingSummaryRecord,
)
from dock2md.resume import (
    RankingStateWriter, read_completed_candidates, read_intact_csv_rows,
    read_ranking_state, require_intact_trailing_newline,
)
from dock2md.run_engine import RunEngine
from tests.unit.test_resume import _ranking_row
from tests.unit.test_run_engine_resume_orchestration import (
    _DockOnlyRankingWorkflow, _base_config, _fake_dock_only_pipeline, _simulate_interruption,
)


@pytest.fixture(autouse=True)
def _skip_box_receptor_overlap_check(monkeypatch):
    monkeypatch.setattr(
        "dock2md.run_engine.coordinator.require_box_encloses_receptor", lambda *a, **k: 0,
    )


def _record(identifier: str) -> InteractionRecord:
    return InteractionRecord(
        identifier=identifier, pose=1, docking_engine="vina", score_name="vina",
        score_value=-8.0, score_direction="lower_is_better", score_units="kcal/mol",
        protein_chain="A", protein_resname="TRP", protein_resnum=86,
        ligand_chain="X", ligand_resname="LIG", ligand_resnum=1,
        interaction_type="hydrophobic", protein_atom_ids="1", ligand_atom_ids="2",
        distance=3.5, angle=None, chemistry_basis="reference_smiles",
        ligand_coords=(1.0, 2.0, 3.0), protein_coords=(1.5, 2.5, 3.5),
    )


def _summary(identifier: str, index: int, *, status: str = "ok", message: str = "") -> ProcessingSummaryRecord:
    return ProcessingSummaryRecord(
        identifier=identifier, pose=1, cid=None, ligand_source="x", status=status,
        interaction_count=1 if status == "ok" else 0, chemistry_basis="reference_smiles",
        candidate_index=index, message=message or None,
    )


def _dataset(tmp_path: Path, n: int = 2) -> tuple[Path, Path, Path]:
    """A finished-looking dataset: `n` compounds, each with a row in all three files."""

    csv_path = tmp_path / "interactions.csv"
    with InteractionDatasetWriter(csv_path, overwrite=True) as writer:
        for i in range(n):
            writer.write_records([_record(f"C{i}")])
            writer.write_summary(_summary(f"C{i}", i))
    return (
        csv_path,
        InteractionDatasetWriter.derive_summary_path(csv_path),
        InteractionDatasetWriter.derive_coordinates_path(csv_path),
    )


def _bytes(paths) -> list[bytes]:
    return [Path(p).read_bytes() for p in paths]


def _record_open_modes(monkeypatch) -> list[str]:
    """Every mode `Path.open` is called with from here on (the files-opened-for-append probe)."""

    modes: list[str] = []
    real_open = pathlib.Path.open

    def spy(self, mode="r", *args, **kwargs):
        modes.append(mode)
        return real_open(self, mode, *args, **kwargs)

    monkeypatch.setattr(pathlib.Path, "open", spy)
    return modes


# ---------------------------------------------------------------------------
# The helper itself
# ---------------------------------------------------------------------------


def test_helper_accepts_missing_empty_and_newline_terminated_files(tmp_path):
    require_intact_trailing_newline(tmp_path / "absent.csv", "summary")
    empty = tmp_path / "empty.csv"
    empty.write_bytes(b"")
    require_intact_trailing_newline(empty, "summary")
    ok = tmp_path / "ok.csv"
    ok.write_bytes(b"a,b\r\n1,2\r\n")
    require_intact_trailing_newline(ok, "summary")


@pytest.mark.parametrize("payload", [b"a,b\r\n1,2", b"a,b\r\n1,2\r", b"x"])
def test_helper_refuses_any_last_byte_but_a_newline(tmp_path, payload):
    path = tmp_path / "f.csv"
    path.write_bytes(payload)
    with pytest.raises(WriterError) as excinfo:
        require_intact_trailing_newline(path, "summary")
    message = str(excinfo.value)
    assert str(path) in message
    assert f"{len(payload)} bytes" in message
    assert "resume: 'never'" in str(excinfo.value.fix_suggestion)
    assert path.read_bytes() == payload


# ---------------------------------------------------------------------------
# 1. A complete last summary row that lost only its newline
# ---------------------------------------------------------------------------


def test_complete_last_summary_row_without_newline_is_refused_and_untouched(tmp_path):
    csv_path, summary_path, coordinates_path = _dataset(tmp_path)
    summary_path.write_bytes(summary_path.read_bytes()[:-2])  # drop the final CRLF; the row is intact
    paths = [csv_path, summary_path, coordinates_path]
    before = _bytes(paths)

    with pytest.raises(WriterError, match="does not end with a newline"):
        read_completed_candidates(summary_path)
    with pytest.raises(WriterError, match="does not end with a newline"):
        InteractionDatasetWriter(csv_path, resume=True)

    assert _bytes(paths) == before  # nothing appended, nothing repaired


# ---------------------------------------------------------------------------
# 2. A cut in the middle of a field, in each of the three files
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("which", ["interactions", "summary", "coordinates"])
def test_a_mid_field_cut_in_any_checkpoint_file_is_refused_and_untouched(tmp_path, which):
    csv_path, summary_path, coordinates_path = _dataset(tmp_path)
    target = {"interactions": csv_path, "summary": summary_path, "coordinates": coordinates_path}[which]
    data = target.read_bytes()
    target.write_bytes(data[: data.rfind(b"C1,") + 7])  # inside the last row
    paths = [csv_path, summary_path, coordinates_path]
    before = _bytes(paths)

    with pytest.raises(WriterError) as excinfo:
        InteractionDatasetWriter(csv_path, resume=True)

    assert target.name in str(excinfo.value)
    assert _bytes(paths) == before


def test_a_short_but_newline_terminated_trailing_row_is_refused(tmp_path):
    """The last byte is a newline, so only the row shape gives it away."""

    csv_path, summary_path, coordinates_path = _dataset(tmp_path)
    with summary_path.open("ab") as handle:
        handle.write(b"C2,1,,x,ok\r\n")  # five of the columns
    before = summary_path.read_bytes()

    with pytest.raises(WriterError, match="truncated or malformed trailing row"):
        read_completed_candidates(summary_path)
    with pytest.raises(WriterError, match="truncated or malformed trailing row"):
        InteractionDatasetWriter(csv_path, resume=True)
    assert summary_path.read_bytes() == before


def test_a_malformed_row_that_is_not_the_last_is_still_refused(tmp_path):
    """The pre-DD-492 behaviour for a corrupt row in the middle is unchanged."""

    csv_path, summary_path, _ = _dataset(tmp_path, n=3)
    lines = summary_path.read_bytes().split(b"\r\n")
    lines[1] = b"C0,1,,x,ok"  # a short row, followed by two good ones
    summary_path.write_bytes(b"\r\n".join(lines))

    with pytest.raises(WriterError, match="malformed row that is not the last row"):
        read_completed_candidates(summary_path)


# ---------------------------------------------------------------------------
# 3. A cut inside a multi-line quoted field
# ---------------------------------------------------------------------------


def test_a_cut_inside_a_multiline_quoted_message_is_refused(tmp_path):
    csv_path = tmp_path / "interactions.csv"
    with InteractionDatasetWriter(csv_path, overwrite=True) as writer:
        writer.write_summary(_summary("C0", 0))
        writer.write_summary(
            _summary("C1", 1, status="failed", message="first line\nsecond line"),
        )
    summary_path = InteractionDatasetWriter.derive_summary_path(csv_path)
    data = summary_path.read_bytes()
    cut = data.index(b"first line\n") + len(b"first line\n")
    summary_path.write_bytes(data[:cut])
    assert summary_path.read_bytes().endswith(b"\n")  # the last byte alone does not give it away
    before = summary_path.read_bytes()

    with pytest.raises(WriterError, match="quoted field|not valid CSV"):
        read_completed_candidates(summary_path)
    with pytest.raises(WriterError, match="quoted field|not valid CSV"):
        InteractionDatasetWriter(csv_path, resume=True)
    assert summary_path.read_bytes() == before


def test_a_complete_multiline_message_still_resumes(tmp_path):
    """A well-formed quoted field with an embedded newline is not a fault."""

    csv_path = tmp_path / "interactions.csv"
    with InteractionDatasetWriter(csv_path, overwrite=True) as writer:
        writer.write_summary(_summary("C0", 0))
        writer.write_summary(_summary("C1", 1, status="failed", message="first line\nsecond line"))

    assert sorted(read_completed_candidates(InteractionDatasetWriter.derive_summary_path(csv_path))) == [0]
    with InteractionDatasetWriter(csv_path, resume=True) as writer:
        writer.write_summary(_summary("C1", 1))


# ---------------------------------------------------------------------------
# 4. A stray carriage return
# ---------------------------------------------------------------------------


def test_a_stray_trailing_carriage_return_is_refused(tmp_path):
    csv_path, summary_path, _ = _dataset(tmp_path)
    summary_path.write_bytes(summary_path.read_bytes()[:-1])  # ends in "\r"
    assert summary_path.read_bytes().endswith(b"\r")
    before = summary_path.read_bytes()

    with pytest.raises(WriterError, match="does not end with a newline"):
        InteractionDatasetWriter(csv_path, resume=True)
    assert summary_path.read_bytes() == before


# ---------------------------------------------------------------------------
# 5. Orphan rows in the coordinates file
# ---------------------------------------------------------------------------


def test_an_orphan_row_in_the_coordinates_file_alone_is_refused(tmp_path):
    csv_path = tmp_path / "interactions.csv"
    with InteractionDatasetWriter(csv_path, overwrite=True) as writer:
        writer.write_records([_record("C0")])
        writer.write_summary(_summary("C0", 0))
        writer.write_records([_record("C1")])  # rows in both files, no summary row for C1
    coordinates_path = InteractionDatasetWriter.derive_coordinates_path(csv_path)
    # Leave the orphan in the coordinates file only: rewrite interactions.csv without C1.
    with csv_path.open(newline="", encoding="utf-8") as handle:
        rows = [row for row in csv.DictReader(handle) if row["identifier"] != "C1"]
    with csv_path.open("w", newline="", encoding="utf-8") as handle:
        writer_ = csv.DictWriter(handle, fieldnames=InteractionRecord.FIELDNAMES)
        writer_.writeheader()
        writer_.writerows(rows)
    paths = [csv_path, InteractionDatasetWriter.derive_summary_path(csv_path), coordinates_path]
    before = _bytes(paths)

    with pytest.raises(WriterError) as excinfo:
        InteractionDatasetWriter(csv_path, resume=True)

    assert coordinates_path.name in str(excinfo.value)
    assert "'C1' (1 row(s))" in str(excinfo.value)
    assert _bytes(paths) == before


# ---------------------------------------------------------------------------
# 6. ranking_state.jsonl
# ---------------------------------------------------------------------------


def _state_file(tmp_path: Path) -> Path:
    path = tmp_path / "state.jsonl"
    with RankingStateWriter(path) as writer:
        writer.append(0, _ranking_row("A"))
        writer.append(1, _ranking_row("B"))
    return path


@pytest.mark.parametrize("damage", ["unterminated", "cut_mid_json", "short_but_terminated"])
def test_a_damaged_ranking_state_is_refused_before_it_is_opened_for_append(tmp_path, monkeypatch, damage):
    path = _state_file(tmp_path)
    data = path.read_bytes()
    if damage == "unterminated":
        path.write_bytes(data[:-1])  # complete JSON, newline lost
    elif damage == "cut_mid_json":
        path.write_bytes(data[: data.rfind(b'{"candidate_index": 1') + 40])
    else:
        with path.open("ab") as handle:
            handle.write(b'{"candidate_index": 2, "compound_id": "C"\n')
    before = path.read_bytes()

    with pytest.raises(WriterError):
        read_ranking_state(path)

    modes = _record_open_modes(monkeypatch)
    with pytest.raises(WriterError):
        RankingStateWriter(path, resume=True)
    assert not any("a" in mode for mode in modes), f"the file was opened for append: {modes}"
    assert path.read_bytes() == before


# ---------------------------------------------------------------------------
# 7. Empty and header-only files are not faults
# ---------------------------------------------------------------------------


def test_a_zero_byte_ranking_state_is_empty_and_resumes_cleanly(tmp_path):
    path = tmp_path / "state.jsonl"
    path.write_bytes(b"")

    assert read_ranking_state(path) == {}
    with RankingStateWriter(path, resume=True) as writer:
        writer.append(0, _ranking_row("A"))
    assert sorted(read_ranking_state(path)) == [0]


def test_header_only_csvs_resume_cleanly(tmp_path):
    csv_path = tmp_path / "interactions.csv"
    InteractionDatasetWriter(csv_path, overwrite=True).close()  # headers, no rows
    summary_path = InteractionDatasetWriter.derive_summary_path(csv_path)

    assert read_completed_candidates(summary_path) == {}
    with InteractionDatasetWriter(csv_path, resume=True) as writer:
        writer.write_records([_record("C0")])
        writer.write_summary(_summary("C0", 0))
    assert sorted(read_completed_candidates(summary_path)) == [0]


def test_a_cleanly_stopped_dataset_resumes_and_extends(tmp_path):
    csv_path, summary_path, _ = _dataset(tmp_path)

    with InteractionDatasetWriter(csv_path, resume=True) as writer:
        writer.write_records([_record("C2")])
        writer.write_summary(_summary("C2", 2))

    assert sorted(read_completed_candidates(summary_path)) == [0, 1, 2]


# ---------------------------------------------------------------------------
# 8. End to end through RunEngine
# ---------------------------------------------------------------------------


def _checkpointed_run(monkeypatch, tmp_path) -> Path:
    """Run two compounds to completion, then turn the outputs into an interrupted run's."""

    _fake_dock_only_pipeline(monkeypatch, tmp_path, {"AAA": -9.0, "BBB": -6.0})
    config = _base_config(
        tmp_path, dock_only=True, keep_raw_docking_output=tmp_path / "poses", score_threshold=0.0,
    )
    RunEngine(config, workflow=_DockOnlyRankingWorkflow(tmp_path)).run()
    _simulate_interruption(tmp_path / "out.csv")
    return tmp_path / "out.csv"


def test_run_engine_refuses_to_resume_a_truncated_summary_and_changes_no_byte(monkeypatch, tmp_path):
    csv_path = _checkpointed_run(monkeypatch, tmp_path)
    summary_path = InteractionDatasetWriter.derive_summary_path(csv_path)
    data = summary_path.read_bytes()
    summary_path.write_bytes(data[: data.rfind(b"BBB,") + 9])  # BBB's row cut mid-field
    # The finished run removed its ranking state; an interrupted one still has it.
    state_path = csv_path.with_name("out.ranking_state.jsonl")
    with RankingStateWriter(state_path) as writer:
        writer.append(0, _ranking_row("AAA"))
    outputs = [
        csv_path, summary_path, InteractionDatasetWriter.derive_coordinates_path(csv_path), state_path,
        csv_path.with_name("out.run_provenance.json"),
    ]
    before = _bytes(outputs)

    resume_config = _base_config(
        tmp_path, dock_only=True, keep_raw_docking_output=tmp_path / "poses", score_threshold=0.0,
        resume="always", overwrite=False,
    )
    with pytest.raises((WriterError, DockingRunnerError), match="newline|truncated|malformed"):
        RunEngine(resume_config, workflow=_DockOnlyRankingWorkflow(tmp_path)).run()

    assert _bytes(outputs) == before


def test_run_engine_refuses_to_resume_an_unterminated_ranking_state_and_changes_no_byte(monkeypatch, tmp_path):
    csv_path = _checkpointed_run(monkeypatch, tmp_path)
    summary_path = InteractionDatasetWriter.derive_summary_path(csv_path)
    state_path = csv_path.with_name("out.ranking_state.jsonl")
    with RankingStateWriter(state_path) as writer:
        writer.append(0, _ranking_row("AAA"))
        writer.append(1, _ranking_row("BBB"))
    state_path.write_bytes(state_path.read_bytes()[:-1])  # complete JSON, newline lost
    outputs = [
        csv_path, summary_path, InteractionDatasetWriter.derive_coordinates_path(csv_path), state_path,
    ]
    before = _bytes(outputs)

    resume_config = _base_config(
        tmp_path, dock_only=True, keep_raw_docking_output=tmp_path / "poses", score_threshold=0.0,
        resume="always", overwrite=False,
    )
    with pytest.raises((WriterError, DockingRunnerError), match="newline"):
        RunEngine(resume_config, workflow=_DockOnlyRankingWorkflow(tmp_path)).run()

    assert _bytes(outputs) == before


def test_missing_csv_returns_empty_without_file_not_found_error(tmp_path):
    assert read_intact_csv_rows(tmp_path / "missing.csv", "summary") == []
    assert read_completed_candidates(tmp_path / "missing.csv") == {}
