"""
test_f23_reference_radical_refusal.py

DD-257 (Colab F-23): a reference whose charge contradicts its H count is
refused at load, naming the atom; the topology query ignores radicals and
isotopes. The mol2 below is N-methylpiperidine with its neutral,
3-connected N mistyped `N.4` -- the same defect as the real donepezil
CGenFF `.mol2` (`donapezil_Raw.mol2`, atom N1), minimised.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from dock2md.ligand_chemistry_restoration import (
    LigandDetectionError,
    _strip_hydrogens_for_template_match,
    _topology_query,
    load_reference_chemistry,
    restore_ligand_chemistry_from_complex,
)

N4_NEUTRAL_AMINE_MOL2 = """\
@<TRIPOS>MOLECULE
NMP
20 20 0 0 0
SMALL
USER_CHARGES

@<TRIPOS>ATOM
      1 C1       2.0391     0.0574    -0.4905 C.3      1 LIG    0.0000
      2 N1       1.0675    -0.0493     0.5430 N.4      1 LIG    0.0000
      3 C2       0.2690     1.1162     0.7851 C.3      1 LIG    0.0000
      4 C3      -0.8486     1.2996    -0.2138 C.3      1 LIG    0.0000
      5 C4      -1.7178     0.0732    -0.1316 C.3      1 LIG    0.0000
      6 C5      -0.9287    -1.1889    -0.3375 C.3      1 LIG    0.0000
      7 C6       0.3169    -1.2599     0.4964 C.3      1 LIG    0.0000
      8 H1       2.9688    -0.4389    -0.1115 H        1 LIG    0.0000
      9 H2       2.2858     1.0705    -0.8213 H        1 LIG    0.0000
     10 H3       1.7292    -0.5673    -1.3656 H        1 LIG    0.0000
     11 H4       0.8758     2.0098     0.8738 H        1 LIG    0.0000
     12 H5      -0.2288     0.9611     1.7755 H        1 LIG    0.0000
     13 H6      -1.4512     2.1530     0.1821 H        1 LIG    0.0000
     14 H7      -0.4981     1.5290    -1.2288 H        1 LIG    0.0000
     15 H8      -2.2207     0.0487     0.8430 H        1 LIG    0.0000
     16 H9      -2.4862     0.1410    -0.9126 H        1 LIG    0.0000
     17 H10     -0.6452    -1.2752    -1.4065 H        1 LIG    0.0000
     18 H11     -1.5801    -2.0385    -0.0166 H        1 LIG    0.0000
     19 H12      0.0822    -1.6041     1.5202 H        1 LIG    0.0000
     20 H13      0.9711    -2.0372     0.0171 H        1 LIG    0.0000
@<TRIPOS>BOND
     1     1     2 1
     2     2     3 1
     3     3     4 1
     4     4     5 1
     5     5     6 1
     6     6     7 1
     7     7     2 1
     8     1     8 1
     9     1     9 1
    10     1    10 1
    11     3    11 1
    12     3    12 1
    13     4    13 1
    14     4    14 1
    15     5    15 1
    16     5    16 1
    17     6    17 1
    18     6    18 1
    19     7    19 1
    20     7    20 1
"""

RECEPTOR_LINE = (
    "ATOM      1  CA  ALA A   1      10.000  10.000  10.000  1.00  0.00           C\n"
)


def _write(tmp_path: Path, name: str, text: str) -> Path:
    path = tmp_path / name
    path.write_text(text, encoding="utf-8")
    return path


def _complex_from_mol2(tmp_path: Path) -> Path:
    """Complex PDB whose LIG is the SAME graph and coordinates, from the N.3 (correct) typing."""

    mol = Chem.MolFromMol2Block(N4_NEUTRAL_AMINE_MOL2.replace("N.4", "N.3"), removeHs=False)
    for atom in mol.GetAtoms():
        atom.SetMonomerInfo(Chem.AtomPDBResidueInfo(
            atomName=f" {atom.GetProp('_TriposAtomName'):<3}", residueName="LIG",
            residueNumber=1, chainId="L", isHeteroAtom=True,
        ))
    block = "".join(
        line + "\n" for line in Chem.MolToPDBBlock(mol).splitlines()
        if line.startswith("HETATM")
    )
    return _write(tmp_path, "complex.pdb", RECEPTOR_LINE + block + "END\n")


def _sdf(tmp_path: Path, smiles: str, name: str = "ref.sdf", seed: int = 7) -> Path:
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMolecule(mol, randomSeed=seed)
    path = tmp_path / name
    writer = Chem.SDWriter(str(path))
    writer.write(mol)
    writer.close()
    return path


# --- pins the third-party behaviour the defect rests on -------------------

def test_rdkit_reads_n4_on_three_connected_n_as_radical_cation():
    mol = Chem.MolFromMol2Block(N4_NEUTRAL_AMINE_MOL2, removeHs=False)
    n = mol.GetAtomWithIdx(1)
    assert (n.GetFormalCharge(), n.GetNumRadicalElectrons(), n.GetDegree()) == (1, 1, 3)


# --- the refusal ----------------------------------------------------------

def test_n4_neutral_amine_mol2_is_refused_naming_the_atom(tmp_path):
    ref = _write(tmp_path, "ref.mol2", N4_NEUTRAL_AMINE_MOL2)
    with pytest.raises(LigandDetectionError) as info:
        load_reference_chemistry(ref)
    text = str(info.value)
    assert "N #2 ('N1')" in text
    assert "radical" in text
    assert "N.4" in text


def test_restore_refuses_rather_than_reporting_no_isomorphism(tmp_path):
    """The user-visible F-23 symptom: before, 'No topological isomorphism'."""

    ref = _write(tmp_path, "ref.mol2", N4_NEUTRAL_AMINE_MOL2)
    complex_path = _complex_from_mol2(tmp_path)
    with pytest.raises(LigandDetectionError, match="contradicts its hydrogen count"):
        restore_ligand_chemistry_from_complex(complex_path, ref, "LIG")


def test_sdf_charge_without_its_hydrogen_is_refused(tmp_path):
    """RDKit would otherwise INVENT the H and silently protonate the amine."""

    path = _sdf(tmp_path, "CN1CCCCC1")
    text = path.read_text().replace("M  END", "M  CHG  1   2   1\nM  END")
    path.write_text(text)
    with pytest.raises(LigandDetectionError, match=r"N #2: formal charge \+1 but"):
        load_reference_chemistry(path)


def test_correctly_typed_n3_mol2_restores_neutral(tmp_path):
    ref = _write(tmp_path, "ref.mol2", N4_NEUTRAL_AMINE_MOL2.replace("N.4", "N.3"))
    mol = restore_ligand_chemistry_from_complex(_complex_from_mol2(tmp_path), ref, "LIG")
    assert Chem.GetFormalCharge(mol) == 0
    assert all(a.GetNumRadicalElectrons() == 0 for a in mol.GetAtoms())


# --- legitimate charged chemistry is NOT refused --------------------------

@pytest.mark.parametrize("smiles, charge", [
    ("C[NH+]1CCCCC1", 1),        # protonated amine, explicit H
    ("C[N+](C)(C)C", 1),         # quaternary ammonium
    ("CC(=O)[O-]", -1),          # carboxylate
    ("C[N+](=O)[O-]", 0),        # nitro
    ("C[n+]1ccccc1", 1),         # N-methylpyridinium
    ("[NH3+]CC(=O)[O-]", 0),     # zwitterion
])
def test_consistent_charged_groups_are_accepted(tmp_path, smiles, charge):
    assert Chem.GetFormalCharge(load_reference_chemistry(_sdf(tmp_path, smiles))) == charge


def test_protonated_n4_mol2_with_its_hydrogen_is_accepted(tmp_path):
    """The legitimate use of N.4: four bonds, one of them to H."""

    mol = Chem.AddHs(Chem.MolFromSmiles("C[NH+]1CCCCC1"))
    AllChem.EmbedMolecule(mol, randomSeed=7)
    conf = mol.GetConformer()
    lines = ["@<TRIPOS>MOLECULE", "NMPH", f"{mol.GetNumAtoms()} {mol.GetNumBonds()} 0 0 0",
             "SMALL", "USER_CHARGES", "", "@<TRIPOS>ATOM"]
    for a in mol.GetAtoms():
        p = conf.GetAtomPosition(a.GetIdx())
        t = {"C": "C.3", "N": "N.4", "H": "H"}[a.GetSymbol()]
        lines.append(f"{a.GetIdx()+1:7d} {a.GetSymbol()}{a.GetIdx()+1:<3} "
                     f"{p.x:10.4f} {p.y:10.4f} {p.z:10.4f} {t:<5} 1 LIG 0.0")
    lines.append("@<TRIPOS>BOND")
    for b in mol.GetBonds():
        lines.append(f"{b.GetIdx()+1:6d} {b.GetBeginAtomIdx()+1:5d} {b.GetEndAtomIdx()+1:5d} 1")
    ref = _write(tmp_path, "nh.mol2", "\n".join(lines) + "\n")
    assert Chem.GetFormalCharge(load_reference_chemistry(ref)) == 1


def test_heavy_atom_only_charged_reference_is_accepted(tmp_path):
    """No explicit H in the file -> implicit H on N+ is the file's own convention."""

    mol = Chem.AddHs(Chem.MolFromSmiles("C[NH+]1CCCCC1"))
    AllChem.EmbedMolecule(mol, randomSeed=7)  # 3D: a flat reference is refused (DD-368)
    mol = Chem.RemoveHs(mol)
    path = tmp_path / "heavy.mol"
    Chem.MolToMolFile(mol, str(path))
    assert Chem.GetFormalCharge(load_reference_chemistry(path)) == 1


# --- the query fix --------------------------------------------------------

def test_topology_query_ignores_radicals_and_isotopes():
    template = _strip_hydrogens_for_template_match(
        Chem.MolFromMol2Block(N4_NEUTRAL_AMINE_MOL2, removeHs=False), source="t")
    template.GetAtomWithIdx(0).SetIsotope(13)
    target = _strip_hydrogens_for_template_match(
        Chem.MolFromMol2Block(N4_NEUTRAL_AMINE_MOL2.replace("N.4", "N.3"), removeHs=False),
        source="t")
    query = _topology_query(template)
    assert all(a.GetNumRadicalElectrons() == 0 and a.GetIsotope() == 0 for a in query.GetAtoms())
    assert len(_topology_query(target).GetSubstructMatches(query, uniquify=False)) > 0
    # the input molecule itself is untouched -- the result is built from it
    assert template.GetAtomWithIdx(0).GetIsotope() == 13


def test_isotope_labelled_reference_restores(tmp_path):
    """A 13C-labelled reference against an unlabelled complex, end to end."""

    mol = Chem.MolFromMol2Block(N4_NEUTRAL_AMINE_MOL2.replace("N.4", "N.3"), removeHs=False)
    mol.GetAtomWithIdx(0).SetIsotope(13)
    ref = tmp_path / "ref13c.sdf"
    writer = Chem.SDWriter(str(ref))
    writer.write(mol)
    writer.close()
    out = restore_ligand_chemistry_from_complex(_complex_from_mol2(tmp_path), ref, "LIG")
    assert out.GetNumAtoms() == 7


# --- owner decision: stable radicals are refused outright, and say so -----

def test_stable_nitroxide_radical_is_refused_with_explicit_reason(tmp_path):
    """TEMPO: a genuine stable radical, not a typing error -- still refused (DD-257)."""

    mol = Chem.AddHs(Chem.MolFromSmiles("CC1(C)CCCC(C)(C)N1[O]"))
    AllChem.EmbedMolecule(mol, randomSeed=7)
    path = tmp_path / "tempo.sdf"
    writer = Chem.SDWriter(str(path))
    writer.write(mol)
    writer.close()
    with pytest.raises(LigandDetectionError) as info:
        load_reference_chemistry(path)
    text = str(info.value)
    assert "O #11: formal charge +0, 1 radical electron(s)" in text
    assert "stable radicals" in text and "nitroxide" in text
