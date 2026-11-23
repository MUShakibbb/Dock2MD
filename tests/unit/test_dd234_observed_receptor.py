"""DD-234 -- the staged receptor must carry OBSERVED histidine protonation.

The defect this pins is silent by construction. Every YAML-level assertion
in `validate_production_configs.py` passed whether or not pre-registration
section 4.2's correction had been applied, because the receptor is an input
*FILE*, not a config key. The production staging path therefore carried the
pre-section-4.2 receptor -- 220 generic `HIS` -- while the qualified 25 ns
gate had run `HID`/`HIE`/`HIP`.

These tests exist in both directions on purpose. A guard that is only ever
shown to pass proves nothing; the project's own record (DD-224 survived
three tests that asserted on source *text*) is why the failing case is
asserted explicitly here rather than assumed.

Author
------
Md Misbah Uddin Shakib
"""
from __future__ import annotations

import hashlib
import importlib.util
from pathlib import Path

import pytest

REPO = Path(__file__).parent.parent.parent
VALIDATOR = REPO / "experiments" / "UOX_4N3M" / "validate_production_configs.py"
CORRECTED = REPO / "experiments" / "UOX_4N3M" / "receptor_observed_protonation"
SUPERSEDED = REPO / "experiments" / "UOX_4N3M" / "charmm_gui_upload"

# The census the qualified gate's receptor carries, and the one section 4.2
# describes: three explicit states plus His104 left generic because it has
# no deuterium on either nitrogen.
EXPECTED_CENSUS = {"HID": 20, "HIE": 140, "HIP": 40, "HIS": 20}

# Pinned so the artifact cannot drift silently. If the receptor ever needs
# to change, add a new directory rather than editing these files -- they are
# the inputs the qualified gate ran with.
EXPECTED_MD5 = {
    "complex_monoanion.pdb": "cc17a94249f10ea239c4bfe8ba06c03c",
    "complex_neutral.pdb": "548592bbdd1e995e81e9f6b10b4aaaff",
}


def _load_validator():
    """Import the experiment validator by path.

    `experiments/` is not a package, and no other test imports code from
    it -- but the guard lives there because the staging script already
    runs that validator as its gate, so the check belongs where it fires.
    """
    spec = importlib.util.spec_from_file_location(
        "uox_validate_production_configs", VALIDATOR
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


vpc = _load_validator()


def _md5(path: Path) -> str:
    return hashlib.md5(path.read_bytes()).hexdigest()


def _pdb(*residues: str) -> str:
    """A minimal PDB carrying the given residue names in columns 18-20."""
    lines = []
    for i, res in enumerate(residues, start=1):
        lines.append(
            f"ATOM  {i:5d}  CA  {res:<3s} A{1:4d}      0.000   0.000   0.000"
            f"  1.00  0.00           C"
        )
    lines.append("END")
    return "\n".join(lines) + "\n"


# --------------------------------------------------------------------------
# The guard fires on the defect
# --------------------------------------------------------------------------


def test_the_superseded_receptor_is_refused():
    """The shipped CHARMM-GUI receptor is the pre-section-4.2 one."""
    pdb = SUPERSEDED / "complex_monoanion.pdb"
    ok, detail = vpc.receptor_protonation_verdict(pdb)
    assert ok is False
    assert "HID/HIE/HIP" in detail
    assert "receptor_observed_protonation" in detail, "the refusal must name the fix"


def test_the_superseded_receptor_really_is_all_generic():
    """Pin the defect's signature, so the test above cannot go stale."""
    counts = vpc.histidine_states(SUPERSEDED / "complex_monoanion.pdb")
    assert counts["HIS"] > 0
    assert counts["HID"] == counts["HIE"] == counts["HIP"] == 0


def test_a_synthetic_all_generic_receptor_is_refused(tmp_path):
    pdb = tmp_path / "complex.pdb"
    pdb.write_text(_pdb("HIS", "HIS", "HIS"), encoding="utf-8")
    ok, _ = vpc.receptor_protonation_verdict(pdb)
    assert ok is False


def test_the_histidine_census_ignores_a_remark(tmp_path):
    """Column-based, not substring-based.

    A REMARK mentioning `HIS` must not be counted as a residue, or a
    receptor could pass on a comment.
    """
    pdb = tmp_path / "complex.pdb"
    pdb.write_text(
        "REMARK   HIS HIS HIS HID HIE HIP\n" + _pdb("HIS", "HIS"), encoding="utf-8"
    )
    counts = vpc.histidine_states(pdb)
    assert counts == {"HIS": 2, "HID": 0, "HIE": 0, "HIP": 0}


# --------------------------------------------------------------------------
# The guard passes the correct artifact
# --------------------------------------------------------------------------


@pytest.mark.parametrize("name", sorted(EXPECTED_MD5))
def test_the_corrected_receptor_is_accepted(name):
    ok, detail = vpc.receptor_protonation_verdict(CORRECTED / name)
    assert ok is True, detail


@pytest.mark.parametrize("name", sorted(EXPECTED_MD5))
def test_the_corrected_receptor_is_byte_identical_to_the_gate_input(name):
    assert _md5(CORRECTED / name) == EXPECTED_MD5[name]


@pytest.mark.parametrize("name", sorted(EXPECTED_MD5))
def test_the_corrected_receptor_census_is_the_documented_one(name):
    assert vpc.histidine_states(CORRECTED / name) == EXPECTED_CENSUS


def test_generic_histidines_are_tolerated_alongside_explicit_ones(tmp_path):
    """The check is `explicit > 0`, deliberately NOT `generic == 0`.

    His104 has no deuterium on either nitrogen: its state is unobserved
    rather than known, and section 4.2 leaves it generic on purpose. A
    receptor with zero generic histidines is not the goal, and asserting
    it would fail a correct file.
    """
    pdb = tmp_path / "complex.pdb"
    pdb.write_text(_pdb("HIS", "HID", "HIE"), encoding="utf-8")
    ok, _ = vpc.receptor_protonation_verdict(pdb)
    assert ok is True


# --------------------------------------------------------------------------
# Arm isolation survives the fix (section 3.1.1)
# --------------------------------------------------------------------------


def test_receptor_atom_records_are_byte_identical_across_arms():
    """The declared section 3.1 exception is the ligand, not the receptor."""
    digests = set()
    for name in EXPECTED_MD5:
        text = (CORRECTED / name).read_text(encoding="utf-8")
        atoms = "\n".join(l for l in text.splitlines() if l.startswith("ATOM"))
        digests.add(hashlib.sha256(atoms.encode()).hexdigest())
    assert len(digests) == 1, "receptor ATOM records differ between arms"


def test_the_arms_differ_only_outside_the_receptor():
    """Whole-file md5s differ, but only in the declared places.

    Two differences and no others: a header `REMARK` naming the arm, and
    the ligand block -- arm 2's neutral form carries exactly one more
    hydrogen than arm 1's monoanion (the section 3.1 declared exception).
    The receptor itself must not move.
    """
    arm1, arm2 = "complex_monoanion.pdb", "complex_neutral.pdb"

    def records(name, prefix):
        return [
            line
            for line in (CORRECTED / name).read_text(encoding="utf-8").splitlines()
            if line.startswith(prefix)
        ]

    def ligand_hydrogens(name):
        return [l for l in records(name, "HETATM") if l[12:16].strip().startswith("H")]

    # The receptor: byte-identical. This is the section 3.1.1 requirement.
    assert records(arm1, "ATOM") == records(arm2, "ATOM")
    assert len(records(arm1, "ATOM")) == 4720

    # The ligand: exactly one hydrogen apart, and no more.
    assert len(records(arm2, "HETATM")) == len(records(arm1, "HETATM")) + 1
    assert len(ligand_hydrogens(arm2)) == len(ligand_hydrogens(arm1)) + 1

    # Everything that is neither receptor nor ligand: the arm REMARK only.
    def other(name):
        return [
            line
            for line in (CORRECTED / name).read_text(encoding="utf-8").splitlines()
            if not line.startswith(("ATOM", "HETATM", "CONECT"))
        ]

    assert len(other(arm1)) == len(other(arm2))
    differing = [(x, y) for x, y in zip(other(arm1), other(arm2)) if x != y]
    assert len(differing) == 1, f"expected one differing header line, got {len(differing)}"
    assert differing[0][0].startswith("REMARK") and differing[0][1].startswith("REMARK")
