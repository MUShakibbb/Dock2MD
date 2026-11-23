"""
test_docking_pose_truncation.py

DD-148: a truncated docking output must be refused, not half-parsed.

The defect these tests pin was found by NEG-007, not by reading the
code: `_parse_pose` breaks its read loop on ENDMDL, so a file that ended
first simply ran the loop out and returned whatever atoms it had
collected as though they were a complete pose -- carrying the full
docking score with them. A half-ligand then proceeded into
reconstruction, topology and MD with a confident affinity attached.

The boundary cases matter as much as the defect. Truncation later in a
multi-pose file must NOT fail a request for an earlier, intact pose, and
an unframed PDBQT carries no end-of-record marker at all, so this check
does not claim to catch truncation there.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.exceptions import Dock2MDError, FileParsingError, PDBQTParseError
from dock2md.parser import DockingPoseParser

ATOM_LINE = "ATOM  {i:>5}  C   LIG A   1       {i}.000   2.000   3.000  1.00  0.00     0.000 C "


def model(number: int, *, atoms: int = 3, closed: bool = True) -> str:
    lines = [f"MODEL {number}", "REMARK VINA RESULT:    -7.4      0.000      0.000"]
    lines += [ATOM_LINE.format(i=i) for i in range(1, atoms + 1)]
    if closed:
        lines.append("ENDMDL")
    return "\n".join(lines) + "\n"


def write(tmp_path: Path, name: str, text: str) -> Path:
    path = tmp_path / f"{name}.pdbqt"
    path.write_text(text)
    return path


# ---------------------------------------------------------------------
# The refusal
# ---------------------------------------------------------------------


def test_truncated_pose_is_refused(tmp_path):
    path = write(tmp_path, "truncated", model(1, atoms=2, closed=False))
    with pytest.raises(PDBQTParseError, match="truncated"):
        DockingPoseParser().parse(path, 1)


def test_truncated_pose_is_never_returned_as_a_complete_one(tmp_path):
    """
    The property, stated independently of the message: no call may
    return a pose built from a block that was never closed.
    """

    path = write(tmp_path, "truncated", model(1, atoms=2, closed=False))
    with pytest.raises(Dock2MDError):
        DockingPoseParser().parse(path, 1)


def test_refusal_names_the_cause_and_a_next_step(tmp_path):
    path = write(tmp_path, "truncated", model(1, atoms=2, closed=False))
    with pytest.raises(PDBQTParseError) as excinfo:
        DockingPoseParser().parse(path, 1)

    error = excinfo.value
    assert "ENDMDL" in error.message
    assert error.fix_suggestion, "a refusal the user cannot act on is a BEHAVIOR defect"
    assert "ENDMDL" in str(error) and "2 atom record(s)" in str(error)


def test_truncation_is_reported_before_emptiness(tmp_path):
    """
    A file cut immediately after its MODEL line satisfies both checks.
    'Pose not found' would send the user looking for a pose that does
    exist in the run that produced the file.
    """

    path = write(tmp_path, "cut_at_header", "MODEL 1\n")
    with pytest.raises(PDBQTParseError, match="truncated"):
        DockingPoseParser().parse(path, 1)


# ---------------------------------------------------------------------
# What must still be accepted
# ---------------------------------------------------------------------


def test_intact_earlier_pose_survives_later_truncation(tmp_path):
    """
    A nine-pose file truncated inside pose 9 still answers pose 1
    correctly. Refusing here would discard good evidence.
    """

    text = model(1) + model(2) + model(3, closed=False)
    path = write(tmp_path, "tail_truncated", text)

    pose = DockingPoseParser().parse(path, 1)
    assert len(pose.atoms) == 3
    assert pose.score is not None and pose.score.value == pytest.approx(-7.4)


def test_requested_pose_truncation_still_refused(tmp_path):
    text = model(1) + model(2, atoms=1, closed=False)
    path = write(tmp_path, "second_truncated", text)
    with pytest.raises(PDBQTParseError, match="truncated"):
        DockingPoseParser().parse(path, 2)


def test_complete_multi_pose_file_is_unaffected(tmp_path):
    path = write(tmp_path, "complete", model(1) + model(2) + model(3))
    for requested in (1, 2, 3):
        assert len(DockingPoseParser().parse(path, requested).atoms) == 3


def test_unframed_pdbqt_is_not_claimed_to_be_checked(tmp_path):
    """
    No MODEL record means no end-of-record marker. Truncation is
    undetectable here, and this test exists so that limitation stays a
    recorded decision rather than becoming an accidental regression.
    """

    path = write(tmp_path, "unframed", ATOM_LINE.format(i=1) + "\n")
    assert len(DockingPoseParser().parse(path, 1).atoms) == 1


def test_absent_pose_still_reports_absence(tmp_path):
    path = write(tmp_path, "two_poses", model(1) + model(2))
    with pytest.raises(FileParsingError, match="Pose 7 not found"):
        DockingPoseParser().parse(path, 7)


# ---------------------------------------------------------------------
# The wrapper no longer flattens diagnoses
# ---------------------------------------------------------------------


def test_missing_file_reports_that_it_is_missing(tmp_path):
    """
    `validate` runs inside the try block, so before DD-148 a missing
    file surfaced as "Unable to parse pose" -- the same message as a
    corrupt one.
    """

    with pytest.raises(Dock2MDError) as excinfo:
        DockingPoseParser().parse(tmp_path / "absent.pdbqt", 1)
    assert "not found" in str(excinfo.value).lower()


def test_foreign_exceptions_are_still_wrapped(tmp_path):
    """
    Only Dock2MD's own errors pass through. A malformed coordinate
    column raises ValueError from `float()`, which must still become a
    parser error rather than escaping as a bare ValueError.
    """

    bad = "MODEL 1\nATOM      1  C   LIG A   1         XXXX   2.000   3.000  1.00  0.00     0.000 C \nENDMDL\n"
    path = write(tmp_path, "bad_column", bad)
    with pytest.raises(FileParsingError, match="Unable to parse pose"):
        DockingPoseParser().parse(path, 1)
