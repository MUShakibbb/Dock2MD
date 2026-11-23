"""
DD-201: the metal-coordination gate.

The capability must be proven to FIRE on a real coordination-dependent
system and NOT to fire on ordinary ligand systems. Both halves are real
corpus systems, not synthetic fixtures:

* VAL-005 (1CIL, human carbonic anhydrase II + ETS) -- the catalytic
  Zn2+ holds the ligand's sulfonamide N13 at 1.947 A, the shortest
  contact in its coordination sphere, and the depositors annotated it
  with an explicit `LINK`.
* VAL-011 (1OYT, thrombin) -- Na+ and Ca2+ whose first shells are
  protein backbone carbonyl O and waters, with no ligand atom in either.

VAL-011 is what makes this more than a one-system assertion: it is a
metal-bearing system that must keep working unchanged.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.metal_coordination import (
    MetalCoordinationError,
    POLICY_ACKNOWLEDGE,
    POLICY_REFUSE,
    detect_coordination_sites,
    enforce_coordination_policy,
)

_SYSTEMS = Path(__file__).resolve().parents[2] / "validation" / "systems"
_VAL005 = _SYSTEMS / "VAL-005_1CIL_ETS" / "inputs"
_VAL011 = _SYSTEMS / "VAL-011_1OYT_FSN" / "inputs"

# Both asset forms of each system. The deposited file carries `LINK`
# records and crystallographic waters; `complex_generic.pdb` carries
# neither. A rule that behaved differently across the pair would be
# reading an artifact of the representation rather than the chemistry.
_VAL005_ASSETS = [_VAL005 / "1CIL.pdb", _VAL005 / "complex_generic.pdb"]
_VAL011_ASSETS = [_VAL011 / "1OYT.pdb", _VAL011 / "complex_generic.pdb"]


def _sites(path: Path):
    return detect_coordination_sites(path.read_text(errors="ignore").splitlines(keepends=True))


def _zinc(path: Path):
    sites = _sites(path)
    assert len(sites) == 1, f"expected exactly one metal site in {path.name}, got {len(sites)}"
    return sites[0]


# ----------------------------------------------------------------------
# It fires -- VAL-005
# ----------------------------------------------------------------------


@pytest.mark.parametrize("asset", _VAL005_ASSETS, ids=lambda p: p.name)
def test_val005_zinc_site_is_ligand_coordinating(asset):
    site = _zinc(asset)
    assert site.residue == "ZN"
    assert site.ligand_coordinating


@pytest.mark.parametrize("asset", _VAL005_ASSETS, ids=lambda p: p.name)
def test_val005_first_shell_holds_the_ligand_nitrogen_at_the_crystal_distance(asset):
    """
    The specific contact the whole finding is about. 1.947 A, and the
    SHORTEST in the coordination sphere -- shorter than any of the three
    histidines.
    """

    site = _zinc(asset)
    n13 = [d for d in site.ligand_donors if d.atom_name == "N13"]
    assert n13, f"ETS N13 missing from the first shell in {asset.name}"
    assert n13[0].distance == pytest.approx(1.947, abs=0.005)
    assert n13[0].distance == min(d.distance for d in site.donors)


@pytest.mark.parametrize("asset", _VAL005_ASSETS, ids=lambda p: p.name)
def test_val005_preparation_refuses_under_the_default_policy(asset):
    with pytest.raises(MetalCoordinationError) as excinfo:
        enforce_coordination_policy(_sites(asset))
    message = str(excinfo.value)
    assert "ZN" in message
    assert "N13" in message


def test_val005_refusal_names_site_evidence_model_and_options():
    """
    The refusal must be actionable, not a bare exception -- DD-201 §4.3.
    """

    with pytest.raises(MetalCoordinationError) as excinfo:
        enforce_coordination_policy(_sites(_VAL005 / "1CIL.pdb"))
    error = excinfo.value
    assert "ZN A:262" in error.message                     # the site
    assert "1.947" in error.message                        # the evidence
    assert "nonbonded-point-charge" in error.message       # the model in force
    assert "acknowledge" in (error.fix_suggestion or "")   # the options
    assert error.expected and error.found


def test_val005_three_histidines_are_present_but_are_not_what_fires_the_gate():
    """
    Non-vacuity in the other direction: the site is correctly detected as
    the full His94/96/119 + ligand sphere, and it is specifically the
    LIGAND donor that makes it coordination-dependent. A gate that fired
    on any metal with a first shell would be useless -- VAL-011 proves
    that separately, and this pins the reason here.
    """

    site = _zinc(_VAL005 / "1CIL.pdb")
    histidines = {d.residue + d.resnum for d in site.donors if d.provenance == "protein"}
    assert histidines == {"HIS94", "HIS96", "HIS119"}
    assert {d.atom_name for d in site.ligand_donors} >= {"N13"}


# ----------------------------------------------------------------------
# It does not fire -- VAL-011
# ----------------------------------------------------------------------


@pytest.mark.parametrize("asset", _VAL011_ASSETS, ids=lambda p: p.name)
def test_val011_metals_are_not_ligand_coordinating(asset):
    sites = _sites(asset)
    assert {s.residue for s in sites} == {"NA", "CA"}
    assert not any(s.ligand_coordinating for s in sites)


@pytest.mark.parametrize("asset", _VAL011_ASSETS, ids=lambda p: p.name)
def test_val011_preparation_proceeds(asset):
    assert enforce_coordination_policy(_sites(asset)) == []


def test_val011_classification_is_invariant_to_the_water_difference():
    """
    The property that makes the discriminator safe to GATE on rather than
    merely correct on one file.

    The two asset forms differ in exactly the transformation that would
    break a naive first-shell rule: `1OYT.pdb` carries crystallographic
    waters in both metal shells, `complex_generic.pdb` carries none. The
    water counts genuinely move (4 -> 0 for each metal) while the ligand
    classification does not. A rule that counted donors, or thresholded
    on coordination number, would flip between two representations of the
    same structure.
    """

    def waters(path):
        return {s.residue: sum(1 for d in s.donors if d.provenance == "water") for s in _sites(path)}

    def coordinating(path):
        return {s.residue: s.ligand_coordinating for s in _sites(path)}

    deposited, generic = _VAL011 / "1OYT.pdb", _VAL011 / "complex_generic.pdb"
    assert waters(deposited) == {"NA": 4, "CA": 4}
    assert waters(generic) == {"NA": 0, "CA": 0}
    assert coordinating(deposited) == coordinating(generic) == {"NA": False, "CA": False}


# ----------------------------------------------------------------------
# The specific defects DD-201 exists to fix
# ----------------------------------------------------------------------


def test_first_shell_scan_sees_a_donor_written_as_hetatm():
    """
    THE regression guard. `scan_metal_ions` built its proximity list from
    `ATOM` records only, and Dock2MD writes the docked ligand as
    `HETATM`, so the ligand was excluded BY CONSTRUCTION. This fails
    against that behaviour.
    """

    lines = [
        "ATOM      1  NE2 HIS A  94      10.000  10.000  10.000  1.00 20.00           N\n",
        "HETATM    2 ZN    ZN A 262      12.000  10.000  10.000  1.00 20.00          ZN\n",
        "HETATM    3  N13 LIG A 263      13.900  10.000  10.000  1.00 20.00           N\n",
        "HETATM    4  C1  LIG A 263      15.100  10.000  10.000  1.00 20.00           C\n",
    ]
    site = detect_coordination_sites(lines)[0]
    assert site.ligand_coordinating
    assert [d.atom_name for d in site.ligand_donors] == ["N13"]


def test_metal_to_ligand_link_is_retained_in_either_argument_order():
    """
    The `LINK` half. `_find_covalently_linked_keys` retains only the
    HETATM<->protein-`ATOM` pattern -- correct for its own purpose, but
    it means a metal<->ligand `LINK` reached no consumer at all. Both
    argument orders must work: 1CIL writes the metal first.
    """

    # The donor sits at 4.5 A -- beyond the 3.0 A geometric cutoff, so
    # geometry alone would NOT find it. That isolates the `LINK` path:
    # anything this test detects was detected from the annotation.
    atoms = [
        "HETATM    1 ZN    ZN A 262      12.000  10.000  10.000  1.00 20.00          ZN\n",
        "HETATM    2  N13 LIG A 263      16.500  10.000  10.000  1.00 20.00           N\n",
        "HETATM    3  C1  LIG A 263      17.700  10.000  10.000  1.00 20.00           C\n",
    ]
    metal_first = "LINK        ZN    ZN A 262                 N13 LIG A 263     1555   1555  1.95\n"
    ligand_first = "LINK         N13 LIG A 263                ZN    ZN A 262     1555   1555  1.95\n"

    # Without the annotation the donor is out of geometric reach, so the
    # gate stays silent. This is the control that proves the assertions
    # below are measuring the `LINK` path and nothing else.
    assert not detect_coordination_sites(atoms)[0].ligand_coordinating

    for link in (metal_first, ligand_first):
        site = detect_coordination_sites([link] + atoms)[0]
        assert site.ligand_coordinating, f"LINK not picked up: {link.strip()}"
        assert site.link_declared
        assert [d.evidence for d in site.ligand_donors] == ["link"]


def test_link_to_a_symmetry_image_is_not_a_first_shell_donor():
    """
    Real case, 1OYT: `LINK O PHE H 204A  CA CA H 701  4546 1555`. A
    non-identity symmetry operator means the record describes a contact
    to a symmetry MATE, and the two atoms are 37.4 A apart as deposited.
    Admitting it would report a first shell the structure does not have,
    and refusing to build a system must never rest on a donor the
    coordinates contradict.
    """

    lines = [
        "LINK         O   PHE H 204                CA    CA H 701     4546   1555  2.60\n",
        "HETATM    1 CA    CA H 701      10.000  10.000  10.000  1.00 20.00          CA\n",
        "ATOM      2  O   PHE H 204      47.400  10.000  10.000  1.00 20.00           O\n",
    ]
    site = detect_coordination_sites(lines)[0]
    assert [d.label for d in site.donors] == []


# ----------------------------------------------------------------------
# Policy
# ----------------------------------------------------------------------


def test_acknowledge_proceeds_and_returns_the_sites_for_provenance():
    sites = enforce_coordination_policy(_sites(_VAL005 / "1CIL.pdb"), policy=POLICY_ACKNOWLEDGE)
    assert [s.label for s in sites] == ["ZN A:262"]


def test_unknown_policy_is_refused_rather_than_silently_defaulting():
    """
    A typo in `metal_site.policy` must not quietly fall back to
    permissive behaviour -- probed in isolation so a refusing path
    cannot read as passing.
    """

    with pytest.raises(MetalCoordinationError):
        enforce_coordination_policy(_sites(_VAL005 / "1CIL.pdb"), policy="ignore")


def test_refuse_is_the_default_policy():
    with pytest.raises(MetalCoordinationError):
        enforce_coordination_policy(_sites(_VAL005 / "1CIL.pdb"))
    assert POLICY_REFUSE == "refuse"


def test_a_system_with_no_metal_is_untouched():
    lines = [
        "ATOM      1  CA  ALA A   1      10.000  10.000  10.000  1.00 20.00           C\n",
        "HETATM    2  C1  LIG A 200      12.000  10.000  10.000  1.00 20.00           C\n",
    ]
    assert detect_coordination_sites(lines) == []
    assert enforce_coordination_policy([]) == []
