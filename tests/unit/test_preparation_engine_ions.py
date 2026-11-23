"""
test_preparation_engine_ions.py

Pure-Python coverage for `PreparationEngine._count_ions` -- no GROMACS
binary needed. Real end-to-end ion counting (against actual `gmx
genion` output) is separately covered by
`tests/integration/test_preparation_engine.py`.

Regression context: this method was originally hardcoded to search a
real `.top` file for the literal strings "NA"/"CL" only. Once solvation
configurability let a user declare a different real ion pair (e.g. K/CL),
that hardcoding would have silently reported zero ions added for any
pair other than NA/CL -- these tests pin the fix (parameterized by the
real, declared ion names) down explicitly.
"""

from __future__ import annotations

from dock2md.preparation_engine import PreparationEngine


def _write_top(tmp_path, molecules_block: str):
    top_path = tmp_path / "system.top"
    top_path.write_text(f"""\
[ system ]
Test system

[ molecules ]
Protein             1
SOL               1234
{molecules_block}
""")
    return top_path


def test_counts_default_na_cl_ions():
    import tempfile
    from pathlib import Path

    with tempfile.TemporaryDirectory() as tmp:
        top_path = _write_top(Path(tmp), "NA                   9\nCL                   3\n")
        counts = PreparationEngine._count_ions(top_path, positive="NA", negative="CL")
        assert counts == {"NA": 9, "CL": 3}


def test_counts_a_non_default_ion_pair():
    """The exact regression this fix closes: a real ion pair other than NA/CL."""

    import tempfile
    from pathlib import Path

    with tempfile.TemporaryDirectory() as tmp:
        top_path = _write_top(Path(tmp), "K                    9\nCL                   3\n")
        counts = PreparationEngine._count_ions(top_path, positive="K", negative="CL")
        assert counts == {"K": 9, "CL": 3}


def test_ion_not_present_in_topology_counts_as_zero():
    import tempfile
    from pathlib import Path

    with tempfile.TemporaryDirectory() as tmp:
        top_path = _write_top(Path(tmp), "")
        counts = PreparationEngine._count_ions(top_path, positive="NA", negative="CL")
        assert counts == {"NA": 0, "CL": 0}


def test_does_not_match_a_different_ion_that_happens_to_be_present():
    """A real NA line must not be mistaken for a declared K/CL run (and vice versa)."""

    import tempfile
    from pathlib import Path

    with tempfile.TemporaryDirectory() as tmp:
        top_path = _write_top(Path(tmp), "NA                   9\nCL                   3\n")
        # A run that actually declared K/CL against a topology that (by
        # some inconsistency) still has an NA line -- K must read 0, not
        # accidentally match NA's count.
        counts = PreparationEngine._count_ions(top_path, positive="K", negative="CL")
        assert counts["K"] == 0
        assert counts["CL"] == 3
