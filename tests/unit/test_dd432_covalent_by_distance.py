"""
test_dd432_covalent_by_distance.py

DD-432 (found by negative control NEG-004, DD-430): a ligand covalently bound to the protein was
recognised only through LINK/CONECT records, so a docked or modelled adduct without them was
extracted as a free molecule; and `prepare-complex` applied no admissibility check at all. DD-212's
check now also refuses a ligand heavy atom at covalent-bond distance from a protein heavy atom, and
`prepare-complex` runs it.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

from dock2md.complex_preparation import prepare_complex
from dock2md.receptor_ligand_extraction import (
    LigandAdmissibilityError,
    assert_selected_ligand_admissible,
)

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "validation"))
from negative.cases import write_covalent_cases, write_full_selenomethionine_complexes  # noqa: E402


def test_a_covalent_ligand_without_link_is_refused(tmp_path):
    _linked, unlinked, _reference = write_covalent_cases(tmp_path)
    with pytest.raises(LigandAdmissibilityError) as exc:
        assert_selected_ligand_admissible(unlinked, "COV")
    message = str(exc.value)
    assert "SG" in message and "CYS" in message and "1.82" in message
    assert "no LINK/CONECT record" in message


def test_a_covalent_ligand_with_link_is_still_refused_by_its_record(tmp_path):
    linked, _unlinked, _reference = write_covalent_cases(tmp_path)
    with pytest.raises(LigandAdmissibilityError) as exc:
        assert_selected_ligand_admissible(linked, "COV")
    assert "LINK/CONECT to" in str(exc.value)


@pytest.mark.parametrize("gap", [2.6, 3.0, 4.0])
def test_a_close_non_covalent_ligand_is_accepted(tmp_path, gap):
    # The same warhead moved away from SG: an H-bond-range contact is not a bond.
    _linked, unlinked, _reference = write_covalent_cases(tmp_path)
    shift = gap - 1.82
    lines = []
    for line in unlinked.read_text().splitlines(keepends=True):
        if line.startswith("HETATM"):
            x = float(line[30:38]) + shift
            line = line[:30] + f"{x:8.3f}" + line[38:]
        lines.append(line)
    moved = tmp_path / f"moved_{gap}.pdb"
    moved.write_text("".join(lines))
    assert_selected_ligand_admissible(moved, "COV")


def _rewrite_cys(path, out, transform):
    lines = []
    for line in path.read_text().splitlines(keepends=True):
        is_cys_atom = line.startswith(("ATOM", "HETATM")) and line[17:20] == "CYS"
        lines.extend(transform(line) if is_cys_atom else [line])
    out.write_text("".join(lines))
    return out


def test_a_warhead_on_a_protonation_variant_is_refused(tmp_path):
    # DD-432 addendum: CYX (and HID/HIE/... ) are protein too.
    _linked, unlinked, _reference = write_covalent_cases(tmp_path)
    cyx = _rewrite_cys(unlinked, tmp_path / "cyx.pdb", lambda l: [l[:17] + "CYX" + l[20:]])
    with pytest.raises(LigandAdmissibilityError, match="CYX"):
        assert_selected_ligand_admissible(cyx, "COV")


def test_a_warhead_on_a_chain_linked_modified_residue_is_refused(tmp_path):
    # DD-432 addendum: a HETATM residue DD-433 keeps in the chain is protein, by its
    # peptide bonds, whatever its name.
    mid, _nterm = write_full_selenomethionine_complexes(tmp_path)
    text = mid.read_text().replace("MSE", "XSE")
    ligand = "HETATM  902  C2  LIG A 301       3.200   6.400   4.550  1.00  0.00           C\n"
    path = tmp_path / "warhead_on_xse.pdb"
    path.write_text(text.replace("END\n", ligand + "END\n"))
    with pytest.raises(LigandAdmissibilityError, match="XSE A 2 SE"):
        assert_selected_ligand_admissible(path, "LIG")


def _two_conformers(line, first, second, near):
    # Two copies of the atom, `first` listed first; the one coded `near` keeps the
    # original (bonding) position, the other is moved 20 A away.
    shifted = line[:30] + f"{float(line[30:38]) + 20.0:8.3f}" + line[38:]
    copies = []
    for code in (first, second):
        source = line if code == near else shifted
        copies.append(source[:16] + code + source[17:])
    return copies


@pytest.mark.parametrize(
    "first, second, near, refused",
    [
        # Neither builder keeps a B listed after A (pdb2gmx keeps A, OpenMM the first).
        ("A", "B", "B", False),
        ("A", "B", "A", True),
        # pdb2gmx keeps A wherever it is listed; OpenMM keeps the first code.
        ("B", "A", "A", True),
        ("B", "A", "B", True),
        # A residue with no A: both keep the first code. A file-wide choice of "A"
        # (the first addendum) dropped such a residue from the comparison.
        ("B", "C", "B", True),
        ("B", "C", "C", False),
    ],
)
def test_every_protein_conformer_a_builder_may_keep_is_compared(tmp_path, first, second, near, refused):
    _linked, unlinked, _reference = write_covalent_cases(tmp_path)
    path = _rewrite_cys(
        unlinked, tmp_path / f"{first}{second}{near}.pdb",
        lambda l: _two_conformers(l, first, second, near),
    )
    if refused:
        with pytest.raises(LigandAdmissibilityError, match="SG"):
            assert_selected_ligand_admissible(path, "COV")
    else:
        assert_selected_ligand_admissible(path, "COV")


# Peptide-bonded to the fixture's residue 25 (C at -1.33 A from its N).
_ALA24 = (
    "ATOM      0  CA  ALA A  24      -2.000  -1.200   0.000  1.00  0.00           C\n"
    "ATOM      0  C   ALA A  24      -1.330   0.000   0.000  1.00  0.00           C\n"
)


def test_a_chain_linked_residue_is_protein_whatever_its_record_or_name(tmp_path):
    # An ATOM-record cap or a residue name not on the list is polymer when it is
    # peptide-bonded into the chain, ATOM or HETATM alike.
    _linked, unlinked, _reference = write_covalent_cases(tmp_path)
    for name in ("NME", "NLE"):
        for record in ("ATOM  ", "HETATM"):
            path = _rewrite_cys(
                unlinked, tmp_path / f"{name}{record.strip()}.pdb",
                lambda l, n=name, r=record: [r + l[6:17] + n + l[20:]],
            )
            path.write_text(_ALA24 + path.read_text())
            with pytest.raises(LigandAdmissibilityError, match=name):
                assert_selected_ligand_admissible(path, "COV")


@pytest.mark.parametrize("name", ["DG", "G"])
def test_a_warhead_on_a_nucleic_acid_is_refused(tmp_path, name):
    # Nucleotides are polymer though not peptide-bonded.
    _linked, unlinked, _reference = write_covalent_cases(tmp_path)
    path = _rewrite_cys(unlinked, tmp_path / f"{name}.pdb", lambda l: [l[:17] + f"{name:>3}" + l[20:]])
    with pytest.raises(LigandAdmissibilityError, match=f"{name} A 25 SG"):
        assert_selected_ligand_admissible(path, "COV")


def test_an_unlinked_atom_record_cofactor_is_not_protein(tmp_path):
    # CHARMM-GUI writes cofactors as ATOM records. A ligand coordinating a heme's
    # iron is DD-201's metal question, not a covalent bond to the protein: the same
    # geometry is accepted whether the heme is ATOM or HETATM.
    _linked, unlinked, _reference = write_covalent_cases(tmp_path)
    for record in ("ATOM  ", "HETATM"):
        path = _rewrite_cys(
            unlinked, tmp_path / f"hem_{record.strip()}.pdb",
            lambda l, r=record: [r + l[6:17] + "HEM" + l[20:]],
        )
        assert_selected_ligand_admissible(path, "COV")


def test_a_one_atom_hetatm_cap_bonded_into_the_chain_is_protein(tmp_path):
    # An NH2 C-terminal cap has one heavy atom; it is still polymer.
    _linked, unlinked, _reference = write_covalent_cases(tmp_path)
    cys = [l for l in unlinked.read_text().splitlines(keepends=True) if l.startswith("ATOM")]
    # NH2's N 1.33 A from CYS 25's C (2.009, 1.420, 0); the warhead 1.45 A from N.
    nh2 = "HETATM   12  N   NH2 A  26       3.339   1.420   0.000  1.00  0.00           N\n"
    warhead = "HETATM   13  C1  COV A 101       4.789   1.420   0.000  1.00  0.00           C\n"
    path = tmp_path / "nh2.pdb"
    path.write_text("".join(cys) + nh2 + "TER\n" + warhead + "END\n")
    with pytest.raises(LigandAdmissibilityError, match="NH2 A 26 N"):
        assert_selected_ligand_admissible(path, "COV")


def test_a_single_atom_atom_record_ion_is_not_protein(tmp_path):
    # CHARMM-GUI's SOD is an ATOM record; it is not peptide-bonded, so it is not
    # protein, even at a distance that would be a bond to it.
    _linked, unlinked, _reference = write_covalent_cases(tmp_path)
    sg_only = [
        l for l in unlinked.read_text().splitlines(keepends=True)
        if not (l.startswith("ATOM") and l[12:16].strip() != "SG")
    ]
    ion = tmp_path / "sodium.pdb"
    ion.write_text("".join(
        l[:12] + "NA  " + " SOD" + l[20:76] + "NA" + l[78:] if l.startswith("ATOM") else l
        for l in sg_only
    ))
    assert_selected_ligand_admissible(ion, "COV")


def test_prepare_complex_refuses_a_covalent_ligand(tmp_path):
    linked, unlinked, reference = write_covalent_cases(tmp_path)
    for complex_path in (linked, unlinked):
        out = tmp_path / f"out_{complex_path.stem}.pdb"
        with pytest.raises(LigandAdmissibilityError):
            prepare_complex(complex_path, reference, out, "COV")
        assert not out.exists()
