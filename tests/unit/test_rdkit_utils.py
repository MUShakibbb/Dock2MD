import pytest
from rdkit import Chem

from dock2md.rdkit_utils import RDKitTopologyExtractor
from dock2md.models import Atom, Ligand

def test_validate_environment():
    # Should not raise since RDKit is present in the environment
    RDKitTopologyExtractor.validate_environment()

def test_to_rdkit_and_extract():
    # Create a simple Dock2MD ligand (Ethane)
    a1 = Atom(
        index=1, name="C1", element="C", residue_name="LIG", residue_index=1,
        chain_id="L", x=0.0, y=0.0, z=0.0, occupancy=1.0, bfactor=0.0,
        charge=0.0, record_type="HETATM"
    )
    a2 = Atom(
        index=2, name="C2", element="C", residue_name="LIG", residue_index=1,
        chain_id="L", x=1.54, y=0.0, z=0.0, occupancy=1.0, bfactor=0.0,
        charge=0.0, record_type="HETATM"
    )
    bonds = [(1, 2, 1)] # Single bond
    
    ligand = Ligand(filename="fake.pdb", name="ETH", rdkit_mol=None, atoms=[a1, a2], bonds=bonds)
    
    # Test to_rdkit
    rd_mol = RDKitTopologyExtractor.to_rdkit(ligand)
    assert isinstance(rd_mol, Chem.Mol)
    assert rd_mol.GetNumAtoms() == 2
    assert rd_mol.GetNumBonds() == 1
    
    # Test extract_atoms
    extracted_atoms = RDKitTopologyExtractor.extract_atoms(rd_mol)
    assert len(extracted_atoms) == 2
    assert extracted_atoms[0].element == "C"
    assert extracted_atoms[1].element == "C"
    
    # Test extract_bonds
    extracted_bonds = RDKitTopologyExtractor.extract_bonds(rd_mol)
    assert len(extracted_bonds) == 1
    assert extracted_bonds[0] == (1, 2, 1)

