import pytest
import sys
from pathlib import Path
from unittest.mock import patch, MagicMock

from dock2md.docking_figure import is_pymol_available, render_pose_overlay_figure
from dock2md.models import Ligand, Protein, Atom

def test_is_pymol_available():
    res = is_pymol_available()
    assert isinstance(res, bool)

def make_dummy_ligand(name="LIG"):
    a1 = Atom(
        index=1, name="C1", element="C", residue_name=name, residue_index=1,
        chain_id="L", x=0.0, y=0.0, z=0.0, occupancy=1.0, bfactor=0.0,
        charge=0.0, record_type="HETATM"
    )
    return Ligand(filename="fake.pdb", name=name, rdkit_mol=None, atoms=[a1], bonds=[])

def make_dummy_protein():
    return Protein(filename="fake_prot.pdb", atoms=[], pdb_lines=[], chain_ids=["A"], segment_count=1)

@pytest.mark.skipif(is_pymol_available(), reason="PyMOL is available, testing the missing case")
def test_render_pose_overlay_figure_raises_import_error():
    prot = make_dummy_protein()
    nat = make_dummy_ligand("NAT")
    pose = make_dummy_ligand("POS")
    with pytest.raises(ImportError):
        render_pose_overlay_figure(prot, nat, pose, 1, Path("out.png"))

def test_render_pose_overlay_figure_mocked():
    mock_pymol2 = MagicMock()
    mock_inst = MagicMock()
    mock_pymol2.PyMOL.return_value = mock_inst
    
    with patch.dict(sys.modules, {"pymol2": mock_pymol2}):
        prot = make_dummy_protein()
        nat = make_dummy_ligand("NAT")
        pose = make_dummy_ligand("POS")
        out = Path("out.png")
        
        with patch("dock2md.docking_figure.PDBWriter") as mock_writer:
            res = render_pose_overlay_figure(prot, nat, pose, 1, out)
        
        assert res == out
        assert mock_inst.cmd.load.call_count == 1
        mock_inst.cmd.png.assert_called_once()
