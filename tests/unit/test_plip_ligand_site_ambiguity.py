"""
`_ligand_own_sites` selects the ligand's PLIP site by residue name. Two sites
that match the name (a four-character ligand `MOL0` read as `MOL` next to a
hetero residue `MOL`) used to be merged into one fingerprint, with no sign of
it. One ligand has one site; more than one match is refused.
"""

import pytest

from dock2md.exceptions import AnalysisError
from dock2md.trajectory_interactions import _ligand_own_sites


def test_two_sites_with_the_ligand_name_are_refused():
    sites = {"MOL:X:164": "ligand", "MOL:A:301": "hetero", "HIE:A:57": "p"}
    with pytest.raises(AnalysisError, match=r"MOL:A:301.*MOL:X:164|MOL:X:164.*MOL:A:301"):
        _ligand_own_sites(sites, "MOL0")


def test_the_message_names_the_residue_name_and_both_forms():
    sites = {"MOL:X:164": 1, "MOL:A:301": 2}
    with pytest.raises(AnalysisError) as err:
        _ligand_own_sites(sites, "MOL0")
    assert "MOL0" in str(err.value) and "'MOL'" in str(err.value)


def test_one_matching_site_is_still_selected():
    sites = {"MOL:X:164": 1, "HIE:A:57": 2}
    assert _ligand_own_sites(sites, "MOL0") == {"MOL:X:164": 1}
