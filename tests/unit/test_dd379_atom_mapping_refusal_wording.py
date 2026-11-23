"""
F-D5: a pose with every heavy atom present but the wrong molecule was refused
as "Missing docking heavy atoms: <every name>", which sends the reader looking
for atoms that are there. The wording now separates the two cases.
"""

from pathlib import Path

import pytest

from dock2md.chemistry import AtomMapper
from dock2md.exceptions import MissingHeavyAtomError
from dock2md.parser import DockingPoseParser, LigandParser

FIXTURES = Path(__file__).resolve().parents[1] / "fixtures" / "dd199_atommapper"


def _pair():
    ligand = LigandParser().parse(FIXTURES / "zinc23172771_ref.sdf")
    pose = DockingPoseParser().parse(FIXTURES / "zinc23172771_pose1.pdbqt", pose=1)
    return ligand, pose


def test_a_graph_mismatch_is_not_called_a_missing_atom():
    ligand, pose = _pair()
    # Same heavy-atom count, one element changed: C-4 swapped for N, as in the
    # qualification's C-04 swap cases.
    carbon = next(a for a in pose.atoms if a.element.upper() == "C")
    carbon.element = "N"
    with pytest.raises(MissingHeavyAtomError) as err:
        AtomMapper(ligand, pose).map()
    message = str(err.value)
    assert "Missing docking heavy atoms" not in message
    assert "31 heavy atoms" in message and "do not match as the same molecule" in message


def test_a_pose_with_atoms_removed_is_still_called_missing():
    ligand, pose = _pair()
    pose.atoms = [a for a in pose.atoms if a.element.upper() != "H"][:-3]
    with pytest.raises(MissingHeavyAtomError, match="Missing docking heavy atoms"):
        AtomMapper(ligand, pose).map()
