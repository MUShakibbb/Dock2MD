"""
test_dd061b_output_compliance.py

DD-061B: implements the three evidence-backed, output-layer-only fixes
DD-061A's scientific audit confirmed (chemistry reconstruction itself is
frozen and untouched):

1. Ligand CONECT records, generated from the already-reconstructed
   RDKit bond graph (`build_ligand_conect_lines`) -- never geometry-
   perceived, never touching the receptor.
2. Receptor element-column correction for PDBQT-derived receptors
   (`_patch_receptor_element_column`) -- a byte-preserving patch of
   exactly the two-character element field, nothing else.
3. Deterministic ligand chain-ID selection (`resolve_ligand_chain_id`)
   -- "L" first, then a fixed, documented fallback order, never a
   silent collision with a receptor chain.

Covers each function directly (unit level) plus `ComplexWriter`/
`PDBWriter` end-to-end (integration level), including a real-file
round trip through RDKit's own PDB reader to confirm the CONECT
convention used here is actually recoverable, not just "written".
"""

from __future__ import annotations

import string

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from dock2md.exceptions import ChainIDExhaustionError
from dock2md.models import Atom, Ligand, Protein
from dock2md.writer import (
    ComplexWriter,
    PDBFormatter,
    _patch_receptor_element_column,
    build_ligand_conect_lines,
    resolve_ligand_chain_id,
)


# ==========================================================
# Fixtures / helpers
# ==========================================================


def _embedded_mol(smiles: str, seed: int = 42):
    mol = Chem.MolFromSmiles(smiles)
    mol = Chem.AddHs(mol)
    AllChem.EmbedMolecule(mol, randomSeed=seed)
    return mol


def _ligand_from_mol(mol, chain_id: str = "L"):
    atoms = []
    conf = mol.GetConformer()
    for i, rd_atom in enumerate(mol.GetAtoms()):
        pos = conf.GetAtomPosition(i)
        atoms.append(
            Atom(
                index=i + 1, name=f"{rd_atom.GetSymbol()}{i + 1}", element=rd_atom.GetSymbol(),
                residue_name="LIG", residue_index=1, chain_id=chain_id,
                x=pos.x, y=pos.y, z=pos.z, record_type="HETATM",
            )
        )
    return Ligand(filename="t.sdf", name="t", rdkit_mol=mol, atoms=atoms, bonds=[])


def _protein(chain_ids, pdb_lines=None, atoms=None):
    return Protein(
        filename="r.pdb",
        atoms=atoms if atoms is not None else [
            Atom(index=1, name="CA", element="C", residue_name="ALA",
                 residue_index=1, chain_id=chain_ids[0] if chain_ids else "A",
                 x=0.0, y=0.0, z=0.0)
        ],
        pdb_lines=pdb_lines if pdb_lines is not None else [],
        chain_ids=list(chain_ids), segment_count=len(chain_ids) or 1,
    )


# ==========================================================
# 1. build_ligand_conect_lines
# ==========================================================


def test_conect_bond_count_matches_rdkit_and_round_trips():
    """
    Benzaldehyde: an aromatic ring plus one explicit C=O double bond.
    Verifies bond count matches RDKit's own count, and that the
    written CONECT convention (repeat a partner per integer bond
    order) is actually recoverable by RDKit's own PDB reader -- not
    just internally self-consistent.
    """

    mol = _embedded_mol("c1ccccc1C=O")
    ligand = _ligand_from_mol(mol)
    serials = list(range(101, 101 + mol.GetNumAtoms()))

    lines = build_ligand_conect_lines(ligand, serials)
    assert all(line.startswith("CONECT") for line in lines)

    # Ground truth: every bond counted from BOTH ends, weighted by its
    # own (Kekulized) integer bond order -- a double bond contributes
    # 2 entries per direction, not 1, exactly mirroring the repeat-per-
    # order convention `build_ligand_conect_lines` itself uses.
    kekulized = Chem.Mol(mol)
    Chem.Kekulize(kekulized, clearAromaticFlags=False)
    expected_edges = 2 * sum(
        round(bond.GetBondTypeAsDouble()) for bond in kekulized.GetBonds()
    )

    edges = 0
    for line in lines:
        tokens = line.split()
        edges += len(tokens) - 2  # exclude "CONECT" and the base serial
    assert edges == expected_edges

    atom_lines = [
        PDBFormatter.atom_line(atom, serial, record="HETATM")
        for atom, serial in zip(ligand.atoms, serials)
    ]
    block = "\n".join(atom_lines + lines) + "\nEND\n"
    back = Chem.MolFromPDBBlock(block, sanitize=True, proximityBonding=False, removeHs=False)

    assert back is not None
    assert back.GetNumBonds() == mol.GetNumBonds()
    assert Chem.rdMolDescriptors.CalcMolFormula(back) == Chem.rdMolDescriptors.CalcMolFormula(mol)
    assert sum(1 for b in back.GetBonds() if b.GetIsAromatic()) == sum(
        1 for b in mol.GetBonds() if b.GetIsAromatic()
    )


def test_conect_fused_aromatic_and_amide_round_trip():
    """Naphthalene + amide: a fused aromatic system plus a second double bond."""

    mol = _embedded_mol("c1ccc2ccccc2c1C(=O)N", seed=7)
    ligand = _ligand_from_mol(mol)
    serials = list(range(1, mol.GetNumAtoms() + 1))

    atom_lines = [
        PDBFormatter.atom_line(atom, serial, record="HETATM")
        for atom, serial in zip(ligand.atoms, serials)
    ]
    lines = build_ligand_conect_lines(ligand, serials)
    block = "\n".join(atom_lines + lines) + "\nEND\n"
    back = Chem.MolFromPDBBlock(block, sanitize=True, proximityBonding=False, removeHs=False)

    assert back is not None
    assert back.GetNumBonds() == mol.GetNumBonds()
    assert Chem.rdMolDescriptors.CalcMolFormula(back) == Chem.rdMolDescriptors.CalcMolFormula(mol)


def test_conect_double_bond_partner_listed_twice():
    mol = _embedded_mol("C=O")  # formaldehyde: one double bond, no ring
    ligand = _ligand_from_mol(mol)
    serials = [10, 11, 12, 13]  # C, O, H, H
    lines = build_ligand_conect_lines(ligand, serials)

    carbon_line = next(l for l in lines if l.split()[1] == "10")
    partners = carbon_line.split()[2:]
    assert partners.count("11") == 2  # the C=O double bond


def test_conect_hypervalent_atom_gets_continuation_no_partner_dropped():
    """
    A phosphorus bonded to 5 substituents needs more than the 4 slots
    one CONECT record provides -- must produce a continuation record
    for the same base atom, not drop the 5th partner.
    """

    import math
    from rdkit.Geometry import Point3D

    rw = Chem.RWMol()
    p_idx = rw.AddAtom(Chem.Atom("P"))
    f_idxs = [rw.AddAtom(Chem.Atom("F")) for _ in range(5)]
    for f in f_idxs:
        rw.AddBond(p_idx, f, Chem.BondType.SINGLE)
    mol = rw.GetMol()
    conf = Chem.Conformer(mol.GetNumAtoms())
    conf.SetAtomPosition(0, Point3D(0, 0, 0))
    for i, f in enumerate(f_idxs):
        angle = i * (2 * math.pi / 5)
        conf.SetAtomPosition(f, Point3D(2 * math.cos(angle), 2 * math.sin(angle), 0.3 * i))
    mol.AddConformer(conf, assignId=True)
    Chem.SanitizeMol(mol, sanitizeOps=Chem.SANITIZE_ALL ^ Chem.SANITIZE_PROPERTIES)

    ligand = _ligand_from_mol(mol)
    serials = [301, 302, 303, 304, 305, 306]
    lines = build_ligand_conect_lines(ligand, serials)

    p_lines = [l for l in lines if l.split()[1] == "301"]
    assert len(p_lines) == 2  # one 4-slot record + one continuation record

    all_partners = set()
    for l in p_lines:
        all_partners.update(l.split()[2:])
    assert all_partners == {"302", "303", "304", "305", "306"}  # nothing dropped


def test_conect_empty_when_no_rdkit_mol():
    """Visualization-mode ligands (rdkit_mol=None, no reconciled bond graph) get no CONECT at all."""

    ligand = Ligand(
        filename="v.pdb", name="viz", rdkit_mol=None,
        atoms=[Atom(index=1, name="C1", element="C", residue_name="LIG",
                    residue_index=1, chain_id="L", x=0.0, y=0.0, z=0.0)],
        bonds=[],
    )
    assert build_ligand_conect_lines(ligand, [500]) == []


def test_conect_skips_on_atom_count_mismatch(caplog):
    mol = _embedded_mol("CO")  # methanol
    ligand = _ligand_from_mol(mol)
    # Deliberately wrong: fewer serials than atoms.
    lines = build_ligand_conect_lines(ligand, [1, 2])
    assert lines == []


# ==========================================================
# 2. _patch_receptor_element_column
# ==========================================================


def test_patch_element_column_fixes_autodock_atom_type():
    # A real PDBQT-shaped line: element column carries "OA" (AutoDock
    # H-bond-acceptor oxygen type), not the true element "O".
    line = (
        "ATOM      4  O   GLU A   7       4.577 -35.599  67.865  1.00 68.26"
        "    -0.271 OA "
    )
    patched = _patch_receptor_element_column(line, {4: "O"})

    assert patched != line
    assert patched.rstrip()[-2:].strip() == "O"
    # Every other byte preserved.
    assert patched[:76] == line[:76]
    assert len(patched) == len(line)


def test_patch_element_column_noop_when_already_correct():
    # A normal .pdb-sourced line: element column already correct.
    line = "ATOM      1  N   GLU A   4       2.535 -35.413  69.734  1.00 63.34           N  "
    patched = _patch_receptor_element_column(line, {1: "N"})
    assert patched == line


def test_patch_element_column_noop_unknown_serial():
    line = "ATOM      4  O   GLU A   7       4.577 -35.599  67.865  1.00 68.26    -0.271 OA "
    patched = _patch_receptor_element_column(line, {})  # no serial 4 known
    assert patched == line


def test_patch_element_column_noop_for_ter_or_short_lines():
    assert _patch_receptor_element_column("TER    4998      ALA A 542", {4998: "N"}) == (
        "TER    4998      ALA A 542"
    )
    assert _patch_receptor_element_column("ATOM", {1: "C"}) == "ATOM"


def test_patch_element_column_two_letter_element_genuine_mismatch():
    # A genuine mismatch (not merely a case variant): the AutoDock
    # aromatic-carbon type "A " where the resolved true element is a
    # two-letter halogen. The correction is written in Dock2MD's own
    # existing all-caps element convention (PDBFormatter.atom_line
    # already uppercases elements for the ligand), for consistency
    # within the same output file.
    line = "HETATM  10  CL1 LIG L   1      1.000   2.000   3.000  1.00  0.00            A "
    patched = _patch_receptor_element_column(line, {10: "Cl"})
    assert patched.rstrip()[-2:].strip() == "CL"
    #
    # DD-180 SUPERSEDES the former `len(patched) == len(line)` assertion.
    # Length preservation is what forced the element to be written wherever
    # the source line happened to end: on this very line the old behaviour
    # placed a two-letter element in columns 76-77, one column short of the
    # field. The record is now padded to the full 80 columns -- which
    # `PDBWriter._append` does to every line anyway -- and the element goes
    # where the format defines it. That is the stronger property, so it is
    # what this test now asserts.
    #
    assert patched[76:78] == "CL"


def test_patch_element_column_case_insensitive_match_is_a_true_noop():
    # A case-only difference (never seen in real AutoDock/PDB files,
    # which are always uppercase, but exercised here for completeness)
    # is treated as already-correct -- bytes are never touched merely
    # to normalize casing, consistent with "preserve every other byte
    # ... only a genuine mismatch is rewritten".
    line = "HETATM  10  CL1 LIG L   1      1.000   2.000   3.000  1.00  0.00           cl "
    patched = _patch_receptor_element_column(line, {10: "Cl"})
    assert patched == line


# ==========================================================
# 3. resolve_ligand_chain_id
# ==========================================================


def test_chain_id_defaults_to_L_when_unoccupied():
    assert resolve_ligand_chain_id([]) == "L"
    assert resolve_ligand_chain_id(["A", "B", "C"]) == "L"


def test_chain_id_skips_to_next_priority_when_L_occupied():
    result = resolve_ligand_chain_id(["A", "L"])
    assert result != "L"
    assert result == "Z"  # first candidate after "L" in the documented priority order


def test_chain_id_is_deterministic():
    occupied = ["A", "B", "L", "Z"]
    first = resolve_ligand_chain_id(occupied)
    second = resolve_ligand_chain_id(list(occupied))  # fresh list, same contents
    assert first == second


def test_chain_id_many_chains_occupied_still_resolves():
    # A receptor using L plus the entire reverse-priority head of the
    # uppercase alphabet -- must fall through correctly, never crash.
    occupied = ["L"] + list(reversed(string.ascii_uppercase))[:10]
    result = resolve_ligand_chain_id(occupied)
    assert result not in occupied
    assert len(result) == 1


def test_chain_id_exhaustion_raises_typed_error():
    all_62 = list(string.ascii_uppercase + string.ascii_lowercase + string.digits)
    with pytest.raises(ChainIDExhaustionError):
        resolve_ligand_chain_id(all_62)


def test_chain_id_ignores_blank_chain_entries():
    # A receptor with an unlabeled (blank) chain must not be treated
    # as if "" were an occupied single-character ID.
    assert resolve_ligand_chain_id(["", "A"]) == "L"


# ==========================================================
# 4. Integration: ComplexWriter end to end
# ==========================================================


def test_complex_writer_emits_conect_for_bonded_ligand(tmp_path):
    mol = _embedded_mol("c1ccccc1O")  # phenol
    ligand = _ligand_from_mol(mol)
    protein = _protein(["A"])

    writer = ComplexWriter(tmp_path, overwrite=True)
    result = writer.write(protein=protein, ligand=ligand, identifier="phenol", pose=1)

    text = result.output_file.read_text()
    conect_lines = [l for l in text.splitlines() if l.startswith("CONECT")]
    assert conect_lines  # non-empty: a real bonded ligand must get CONECT records

    hetatm_serials = {
        int(l[6:11]) for l in text.splitlines() if l.startswith("HETATM")
    }
    for line in conect_lines:
        for token in line.split()[1:]:
            assert int(token) in hetatm_serials  # every referenced serial was actually written


def test_complex_writer_no_conect_for_receptor():
    """No receptor CONECT regeneration -- only the ligand ever gets CONECT records."""

    mol = _embedded_mol("CO")
    ligand = _ligand_from_mol(mol)
    # Receptor supplied via pdb_lines passthrough, itself containing no CONECT.
    protein = _protein(
        ["A"],
        pdb_lines=["ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C  "],
        atoms=[Atom(index=1, name="CA", element="C", residue_name="ALA",
                    residue_index=1, chain_id="A", x=0.0, y=0.0, z=0.0)],
    )

    writer = ComplexWriter(_tmp_dir(), overwrite=True)
    result = writer.write(protein=protein, ligand=ligand, identifier="m", pose=1)
    text = result.output_file.read_text()
    # Only one heavy atom (C) plus 4 H in methanol -> some CONECT expected for the ligand,
    # but the receptor's own single ATOM line must never gain one.
    receptor_line_idx = text.splitlines().index(
        "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C  "
    )
    # No CONECT line immediately references only receptor-only serial 1 as a *base* atom.
    for line in text.splitlines():
        if line.startswith("CONECT"):
            assert line.split()[1] != "1"


def _tmp_dir():
    import tempfile
    return tempfile.mkdtemp()


def test_complex_writer_selects_alternate_chain_when_receptor_uses_L(tmp_path):
    ligand = _ligand_from_mol(_embedded_mol("CO"))
    protein = _protein(["A", "L"])

    writer = ComplexWriter(tmp_path, overwrite=True)
    result = writer.write(protein=protein, ligand=ligand, identifier="m", pose=1)

    text = result.output_file.read_text()
    het_chains = {l[21] for l in text.splitlines() if l.startswith("HETATM")}
    assert het_chains == {"Z"}  # "L" is occupied -> falls to the documented next candidate


def test_complex_writer_keeps_L_when_receptor_does_not_use_it(tmp_path):
    ligand = _ligand_from_mol(_embedded_mol("CO"))
    protein = _protein(["A", "B"])

    writer = ComplexWriter(tmp_path, overwrite=True)
    result = writer.write(protein=protein, ligand=ligand, identifier="m", pose=1)

    text = result.output_file.read_text()
    het_chains = {l[21] for l in text.splitlines() if l.startswith("HETATM")}
    assert het_chains == {"L"}  # unchanged, common-case behavior preserved


def test_complex_writer_exhausted_chain_ids_raises(tmp_path):
    ligand = _ligand_from_mol(_embedded_mol("CO"))
    all_62 = list(string.ascii_uppercase + string.ascii_lowercase + string.digits)
    protein = _protein(all_62)

    writer = ComplexWriter(tmp_path, overwrite=True)
    with pytest.raises(ChainIDExhaustionError):
        writer.write(protein=protein, ligand=ligand, identifier="m", pose=1)
