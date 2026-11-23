"""
test_coordinate_field_overflow.py

DD-149: a coordinate too wide for its fixed-width column is refused at
the point of writing, not discovered later as a parse failure.

The defect these tests pin was found by NEG-010 (DD-147). `%8.3f` does
not truncate in Python, it widens, so a coordinate past 9999.999 pushed
every following column one place right -- occupancy, B-factor and the
element symbol all moved with it. The file was written with no error at
all, and the corruption surfaced much later as "Unable to parse
receptor '<path>'", a message that blames the file and never reveals
that Dock2MD produced it.

The boundary tests matter here more than the refusal. A guard that
rejects legitimate coordinates would be worse than the defect, because
every real structure has coordinates and only a pathological one
overflows.
"""

from __future__ import annotations

import pytest

from dock2md.constants import (
    PDB_COORD_MAX,
    PDB_COORD_MIN,
    coordinate_fits_fixed_column,
    require_representable_coordinate,
)
from dock2md.exceptions import CoordinateFieldOverflowError, WriterError
from dock2md.models import Atom
from dock2md.writer import PDBFormatter


def atom(x: float = 1.0, y: float = 2.0, z: float = 3.0) -> Atom:
    return Atom(
        index=1, name="C1", element="C", residue_name="LIG",
        residue_index=7, chain_id="A", x=x, y=y, z=z,
    )


# ---------------------------------------------------------------------
# The property the format actually requires
# ---------------------------------------------------------------------


@pytest.mark.parametrize("value", [0.0, 1.0, -1.0, 12.345, 999.999, -999.999, PDB_COORD_MAX])
def test_representable_values_are_accepted(value):
    assert coordinate_fits_fixed_column(value)
    require_representable_coordinate(value, axis="x", context="test atom")


@pytest.mark.parametrize("value", [10000.0, -1000.0, 123456.789, -99999.5])
def test_unrepresentable_values_are_refused(value):
    assert not coordinate_fits_fixed_column(value)
    with pytest.raises(CoordinateFieldOverflowError):
        require_representable_coordinate(value, axis="x", context="test atom")


@pytest.mark.parametrize(
    "value",
    [0.0, 1.0, -1.0, 12.345, 999.999, -999.999, PDB_COORD_MAX, PDB_COORD_MIN, 9999.9995],
)
def test_accepted_values_really_do_render_into_eight_columns(value):
    """
    The guard's own claim, checked against the formatter rather than
    against the guard's constants -- a literal bound would be a second
    implementation of the rule, free to disagree with the first.
    """

    assert len(f"{value:8.3f}") == 8


# ---------------------------------------------------------------------
# The writer
# ---------------------------------------------------------------------


@pytest.mark.parametrize("axis", ["x", "y", "z"])
def test_overflow_on_any_axis_is_refused(axis):
    coords = {"x": 1.0, "y": 2.0, "z": 3.0}
    coords[axis] = 10000.0
    with pytest.raises(CoordinateFieldOverflowError):
        PDBFormatter.atom_line(atom(**coords), 1)


@pytest.mark.parametrize("value", [9999.999, -999.999, 0.0, -0.0005])
def test_boundary_values_still_produce_an_80_column_line(value):
    line = PDBFormatter.atom_line(atom(x=value), 1)
    assert len(line) == 80
    assert float(line[30:38]) == pytest.approx(value, abs=5e-4)
    assert float(line[38:46]) == pytest.approx(2.0)
    assert line[76:78].strip() == "C"


def test_every_column_after_the_coordinates_survives_a_boundary_value():
    """
    The actual failure mode was column SHIFT, so the regression test
    has to read the columns that moved, not only the coordinate.
    """

    line = PDBFormatter.atom_line(atom(x=PDB_COORD_MAX), 1)
    assert float(line[54:60]) == pytest.approx(1.0)   # occupancy
    assert float(line[60:66]) == pytest.approx(0.0)   # B-factor
    assert line[76:78] == " C"                        # element


def test_non_finite_coordinates_are_still_rejected():
    """The pre-existing guard must survive the new one."""

    with pytest.raises(ValueError):
        PDBFormatter.atom_line(atom(x=float("nan")), 1)


# ---------------------------------------------------------------------
# The message, which is half the fix
# ---------------------------------------------------------------------


def test_message_identifies_dock2md_as_the_writer():
    """
    DD-147's finding was that the corruption surfaced as a parse error
    blaming the input file. The refusal must say who produced it.
    """

    with pytest.raises(CoordinateFieldOverflowError) as excinfo:
        PDBFormatter.atom_line(atom(x=10000.0), 1)
    assert "Dock2MD cannot write" in str(excinfo.value)


def test_message_names_the_atom_the_axis_and_the_limit():
    with pytest.raises(CoordinateFieldOverflowError) as excinfo:
        PDBFormatter.atom_line(atom(y=10000.0), 1)

    text = str(excinfo.value)
    assert "C1" in text and "LIG7" in text
    assert "y" in text
    assert f"{PDB_COORD_MAX:.3f}" in text
    assert excinfo.value.fix_suggestion


def test_error_is_a_writer_error():
    """
    Callers already handling `WriterError` keep working; the specific
    class is an addition, not a reclassification.
    """

    with pytest.raises(WriterError):
        PDBFormatter.atom_line(atom(x=10000.0), 1)
