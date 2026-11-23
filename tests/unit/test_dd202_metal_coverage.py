"""
test_dd202_metal_coverage.py

DD-202: `constants.METALS` defines the SCOPE of two scientific
behaviours -- which HETATM residues survive receptor derivation
(DD-111) and which the coordination gate can see at all (DD-201). It
was hand-maintained, and it had drifted from both the force field and
its own docstring: `FE2` and `CU1` were documented as covered and were
absent from the code, so a deposit writing its iron as `FE2` had it
silently stripped.

The tests are ordered by what they establish. Test 1 is the one that
matters: it re-derives the set from the FORCE FIELD ITSELF and fails if
they disagree, so the constant is checked against ground truth rather
than against prose. That is what stops this entry recurring -- appending
two strings would not have. Tests 2-4 are the version contract a result
consumer needs. The rest are the specific regressions DD-202 measured.
"""

from __future__ import annotations

import re
from pathlib import Path

import pytest

from dock2md.constants import (
    METAL_COVERAGE_HISTORY,
    METALS,
    METALS_COVERAGE_VERSION,
    NON_METAL_MONATOMIC_IONS,
    metal_coverage,
    metal_was_covered,
)

# Where a real GROMACS install keeps the bundled force field. The test
# skips rather than fails when GROMACS is absent: this asserts agreement
# with ground truth, and with no ground truth present there is nothing to
# assert. It must never pass by finding no file.
FF_CANDIDATES = [
    Path("/usr/local/gromacs/share/gromacs/top/amber14sb.ff"),
    Path("/usr/share/gromacs/top/amber14sb.ff"),
]


def _force_field_dir() -> Path:
    for candidate in FF_CANDIDATES:
        if candidate.is_dir():
            return candidate
    pytest.skip("no bundled amber14sb.ff found; nothing to check against")


def _single_atom_ion_residues(itp: Path) -> set[str]:
    """Every `[ moleculetype ]` in `itp` whose `[ atoms ]` block holds
    exactly one atom -- i.e. a monatomic ion residue."""

    text = itp.read_text()
    found: set[str] = set()

    for block in re.split(r"\[\s*moleculetype\s*\]", text)[1:]:
        meaningful = [l.split(";")[0].strip() for l in block.splitlines()]
        meaningful = [l for l in meaningful if l]
        if not meaningful:
            continue
        name = meaningful[0].split()[0]

        in_atoms, count = False, 0
        for raw in block.splitlines():
            stripped = raw.split(";")[0].strip()
            if stripped.startswith("["):
                in_atoms = "atoms" in stripped
                continue
            if in_atoms and stripped:
                count += 1

        if count == 1:
            found.add(name)

    return found


def _force_field_monatomic_ions() -> set[str]:
    ff = _force_field_dir()
    itps = sorted(ff.glob("ions_*.itp"))
    if not itps:
        pytest.skip(f"no ions_*.itp under {ff}")
    return set().union(*(_single_atom_ion_residues(p) for p in itps))


# ---------------------------------------------------------------------
# 1. The check that keeps this fixed
# ---------------------------------------------------------------------

def test_metals_matches_the_force_field_it_claims_to_match():
    """DD-202's real remedy.

    `METALS` must be exactly the bundled force field's single-atom ion
    residues, minus the ones that are not metals. Derived here from the
    `.itp` files rather than restated, so the constant is validated
    against the thing it has to agree with -- not against a docstring,
    which is what drifted and hid `FE2`/`CU1` for as long as it did.
    """

    ff_ions = _force_field_monatomic_ions()
    expected = ff_ions - NON_METAL_MONATOMIC_IONS

    missing = expected - set(METALS)
    extra = set(METALS) - expected

    assert not missing, (
        f"force field defines {sorted(missing)} but METALS does not cover "
        "them -- a structure depositing one would have it silently stripped, "
        "which is exactly the DD-202 defect"
    )
    assert not extra, (
        f"METALS covers {sorted(extra)} which the force field does not "
        "define -- preserving one would push an unparameterizable residue "
        "into pdb2gmx"
    )


def test_the_excluded_ions_really_are_present_and_really_are_not_metals():
    """The exclusion list must be doing real work against real entries.

    If a name here stopped appearing in the force field, the exclusion
    would be silently vacuous and this test says so.
    """

    ff_ions = _force_field_monatomic_ions()

    for name in NON_METAL_MONATOMIC_IONS:
        assert name in ff_ions, (
            f"{name} is excluded as a non-metal but the force field no "
            "longer defines it -- the exclusion is now vacuous"
        )
        assert name not in METALS


# ---------------------------------------------------------------------
# 2-4. The version contract
# ---------------------------------------------------------------------

def test_the_current_version_is_the_one_metals_exposes():
    assert METALS == METAL_COVERAGE_HISTORY[METALS_COVERAGE_VERSION]
    assert metal_coverage() == METALS


def test_history_is_append_only_and_never_shrinks():
    """Coverage may widen; a name that was in scope at some version must
    never leave it, or a recorded result becomes unreadable."""

    versions = sorted(METAL_COVERAGE_HISTORY, key=int)
    for earlier, later in zip(versions, versions[1:]):
        assert METAL_COVERAGE_HISTORY[earlier] <= METAL_COVERAGE_HISTORY[later], (
            f"version {later} dropped names that {earlier} covered"
        )


def test_was_this_ion_covered_by_the_run_that_produced_this_number():
    """The question a result consumer actually asks. `FE2` is the case
    DD-202 measured: invisible at version 1, covered at version 2, and a
    `pass` on an FE2-bearing system means different things either side of
    that line."""

    assert not metal_was_covered("FE2", "1")
    assert metal_was_covered("FE2", "2")

    assert not metal_was_covered("CU1", "1")
    assert metal_was_covered("CU1", "2")

    # unchanged across the versions -- the DD-201-era systems
    for name in ("ZN", "MG", "CA", "NA"):
        assert metal_was_covered(name, "1")
        assert metal_was_covered(name, "2")


def test_case_and_whitespace_are_normalised():
    assert metal_was_covered(" zn ")
    assert metal_was_covered("Fe2")


def test_an_unknown_version_raises_rather_than_answering():
    """A caller asking about a version this build does not know must not
    be told "covered" on the strength of a newer set."""

    with pytest.raises(KeyError):
        metal_coverage("99")


# ---------------------------------------------------------------------
# 5. The regressions DD-202 measured
# ---------------------------------------------------------------------

def test_the_two_ions_dd202_measured_being_stripped_are_now_covered():
    assert "FE2" in METALS
    assert "CU1" in METALS


def test_the_v1_set_is_frozen_at_the_twelve_it_actually_was():
    """Preserved as the record of what DD-201-era results were scoped by.
    If this ever changes, every number produced under version 1 becomes
    uninterpretable."""

    assert METAL_COVERAGE_HISTORY["1"] == frozenset({
        "ZN", "MG", "MN", "CA", "FE", "CU",
        "CO", "NI", "NA", "K", "CD", "HG",
    })


def test_a_halide_is_not_a_metal():
    """`parser.py`'s two function-local metal sets both include `CL`.
    The canonical set must not, or a chloride would be preserved as a
    coordinating metal and reach DD-201's gate."""

    assert "CL" not in METALS
    assert "BR" not in METALS
