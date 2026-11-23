"""
DD-471: a typed refusal, before `gmx pdb2gmx`, for a receptor residue the force field
cannot build.

The synthetic force field directory mirrors the layout of GROMACS's `amber14sb.ff`
(measured 2026-11-09): `aminoacids.rtp` and `aminoacids.r2b` only, no nucleic-acid
file; `residuetypes.dat` types `DT` as DNA, `HIS`/`HSD`/`CYM` as Protein, `HOH` as
Water, `NA` as Ion, and does not list `SF4`, `MSE`, `NAG` or `GOL`. One test reads the
real GROMACS data and is skipped where it is not installed.
"""

from __future__ import annotations

import shutil
from pathlib import Path

import pytest

from dock2md.exceptions import PreparationError, UnsupportedResidueError
from dock2md.md_residue_scope import (
    find_unsupported_residues,
    force_field_residue_names,
    gromacs_top_dirs,
    load_residuetypes,
    locate_force_field_dir,
    parse_r2b_names,
    parse_residuetypes,
    parse_rtp_residue_names,
    refuse_unsupported_residues,
)

_RTP = """\
[ bondedtypes ]
; Bond Angle Proper Improper All
  1    1     9      4        3
[ ALA ]
 [ atoms ]
  N  N  -0.4157  0
  CA CT  0.0337  1
 [ bonds ]
  N CA
 [ impropers ]
  -C CA N H
; a comment
[ NALA ]
 [ atoms ]
  N N3 0.1414 0
[ HID ]
 [ atoms ]
  N N -0.4157 0
[ ACE ]
 [ atoms ]
  C C 0.5972 0
[ CYM ]
 [ atoms ]
  N N -0.4157 0
[ CASN ]
 [ atoms ]
  N N 0.0 0
"""

_R2B = """\
; rtp residue to rtp building block table
;GMX   Force-field
;      main  N-ter C-ter 2-ter
ALA    ALA   NALA  CALA  -
ARGN   -     -     -     -
HISD   HID   NHID  CHID  -
"""

_RESIDUETYPES = """\
ALA	Protein
ACE	Protein
HIS 	Protein
HSD	Protein
CYM	Protein
DA	DNA
DT	DNA
A	RNA
HOH	Water
SOL	Water
NA	Ion
ZN	Ion
"""


def _atom(serial, name, resname, chain, resnum, record="ATOM  "):
    return (
        f"{record}{serial:>5d} {name:<4} {resname:>3} {chain}{resnum:>4}    "
        f"{1.0:>8.3f}{1.0:>8.3f}{1.0:>8.3f}{1.0:>6.2f}{0.0:>6.2f}          \n"
    )


@pytest.fixture
def force_field(tmp_path):
    ff = tmp_path / "toy.ff"
    ff.mkdir()
    (ff / "aminoacids.rtp").write_text(_RTP)
    (ff / "aminoacids.r2b").write_text(_R2B)
    return ff


@pytest.fixture
def residuetypes():
    return parse_residuetypes(_RESIDUETYPES)


def _atom4(serial, resname, chain="A", resnum=1):
    """A record with a four-character residue name in columns 18-21 (CASN, POPC)."""
    return (
        f"ATOM  {serial:>5d}  CA  {resname:<4}{chain}{resnum:>4}    "
        f"{1.0:>8.3f}{1.0:>8.3f}{1.0:>8.3f}{1.0:>6.2f}{0.0:>6.2f}          \n"
    )


def _receptor(tmp_path, residues):
    """`residues` = [(resname, record)] one atom each, chain A, numbered from 1."""
    lines = [_atom(i + 1, "CA", name, "A", i + 1, record) for i, (name, record) in enumerate(residues)]
    path = tmp_path / "receptor.pdb"
    path.write_text("".join(lines) + "END\n")
    return path


def test_rtp_names_skip_directives_and_comments():
    assert parse_rtp_residue_names(_RTP) == {"ALA", "NALA", "HID", "ACE", "CYM", "CASN"}


def test_r2b_names_cover_both_columns_and_ignore_dashes():
    names = parse_r2b_names(_R2B)
    assert {"ALA", "NALA", "CALA", "HISD", "HID", "NHID", "CHID"} <= names
    assert "-" not in names


def test_r2b_row_with_no_building_block_is_not_an_accepted_name():
    # `ARGN - - - -`: the force field builds nothing for the PDB name ARGN, and real pdb2gmx
    # rejects it (measured on amber14sb, as it does QLN).
    assert "ARGN" not in parse_r2b_names(_R2B)


def test_force_field_names_union_rtp_and_r2b(force_field):
    names = force_field_residue_names(force_field)
    assert {"ALA", "HID", "HISD", "CASN"} <= names
    assert "ARGN" not in names


def test_standard_aliases_water_and_ions_are_not_refused(tmp_path, force_field, residuetypes):
    receptor = _receptor(
        tmp_path,
        [("ALA", "ATOM  "), ("HIS", "ATOM  "), ("HID", "ATOM  "), ("CYM", "ATOM  "),
         ("ACE", "ATOM  "), ("HOH", "HETATM"), ("NA", "HETATM"), ("ZN", "HETATM")],
    )
    assert find_unsupported_residues(receptor, force_field, residuetypes) == []
    refuse_unsupported_residues(receptor, force_field, residuetypes)  # does not raise


def test_protein_typed_name_without_a_building_block_is_refused_as_a_variant(tmp_path, force_field, residuetypes):
    # DD-474: HSD is typed Protein in residuetypes.dat but the toy force field (like amber14sb)
    # has no building block for it, and real pdb2gmx stops with "Residue 'HSD' not found".
    # Plain HIS is the one Protein-typed name pdb2gmx builds without a block of that name.
    receptor = _receptor(tmp_path, [("ALA", "ATOM  "), ("HIS", "ATOM  "), ("HSD", "ATOM  "), ("HSD", "ATOM  ")])
    (found,) = find_unsupported_residues(receptor, force_field, residuetypes)
    assert (found.name, found.kind, found.count, found.first) == ("HSD", "variant name", 2, "A:3")


def test_variant_name_message_says_why_and_how_to_rename(tmp_path, force_field, residuetypes):
    receptor = _receptor(tmp_path, [("ALA", "ATOM  "), ("HSD", "ATOM  ")])
    with pytest.raises(UnsupportedResidueError) as caught:
        refuse_unsupported_residues(receptor, force_field, residuetypes)
    message = str(caught.value)
    assert "HSD (variant name, 1 residue(s), first A:2)" in message
    assert "protonation-state or terminal name written for another force field" in message
    assert "does not guess the state" in message
    # a variant name is not described as a cofactor or lipid
    assert "cofactor, cluster, lipid" not in message


def test_a_force_field_that_defines_the_variant_accepts_it(tmp_path, force_field, residuetypes):
    # The same name is fine where the force field has the building block (HSD in a CHARMM-style
    # directory): the rule reads the force field, not a list of names kept here.
    (force_field / "extra.rtp").write_text("[ HSD ]\n [ atoms ]\n  N N -0.4 0\n")
    receptor = _receptor(tmp_path, [("ALA", "ATOM  "), ("HSD", "ATOM  ")])
    assert find_unsupported_residues(receptor, force_field, residuetypes) == []


def test_plain_his_is_not_refused_even_without_a_building_block(tmp_path, force_field, residuetypes):
    assert "HIS" not in force_field_residue_names(force_field)
    receptor = _receptor(tmp_path, [("ALA", "ATOM  "), ("HIS", "ATOM  ")])
    assert find_unsupported_residues(receptor, force_field, residuetypes) == []


def test_a_charge_signed_variant_is_still_refused(tmp_path, force_field, residuetypes):
    # "HSD+" falls back to "HSD", which is a Protein-typed name with no building block.
    receptor = _receptor(tmp_path, [("ALA", "ATOM  "), ("HSD+", "ATOM  ")])
    assert [r.name for r in find_unsupported_residues(receptor, force_field, residuetypes)] == ["HSD+"]


def test_dna_without_a_building_block_is_refused_as_nucleic_acid(tmp_path, force_field, residuetypes):
    receptor = _receptor(tmp_path, [("ALA", "ATOM  "), ("DT", "ATOM  "), ("DT", "ATOM  ")])
    (found,) = find_unsupported_residues(receptor, force_field, residuetypes)
    assert (found.name, found.kind, found.count, found.first) == ("DT", "nucleic acid", 2, "A:2")


def test_names_the_force_field_lacks_are_refused_even_inside_a_chain(tmp_path, force_field, residuetypes):
    # SF4, MSE, NAG and GOL are not in residuetypes.dat (type Other) and not in the rtp.
    receptor = _receptor(
        tmp_path,
        [("ALA", "ATOM  "), ("MSE", "HETATM"), ("SF4", "HETATM"), ("NAG", "HETATM"), ("GOL", "HETATM")],
    )
    refused = find_unsupported_residues(receptor, force_field, residuetypes)
    assert [r.name for r in refused] == ["MSE", "SF4", "NAG", "GOL"]
    assert {r.kind for r in refused} == {"no entry"}


def test_refusal_is_a_typed_preparation_error_naming_each_residue(tmp_path, force_field, residuetypes):
    receptor = _receptor(tmp_path, [("ALA", "ATOM  "), ("DT", "ATOM  "), ("SF4", "HETATM")])
    with pytest.raises(UnsupportedResidueError) as caught:
        refuse_unsupported_residues(receptor, force_field, residuetypes)
    assert isinstance(caught.value, PreparationError)
    message = str(caught.value)
    assert "DT (nucleic acid, 1 residue(s), first A:2)" in message
    assert "SF4 (no entry, 1 residue(s), first A:3)" in message
    assert "'toy'" in message
    assert "soluble protein with one small-molecule ligand" in message
    assert "remove them from the receptor file yourself" in message


def test_nothing_is_refused_when_residuetypes_is_unavailable(tmp_path, force_field):
    # Without residuetypes.dat a plain HIS (renamed by pdb2gmx itself) would look unknown.
    receptor = _receptor(tmp_path, [("ALA", "ATOM  "), ("HIS", "ATOM  "), ("SF4", "HETATM")])
    assert find_unsupported_residues(receptor, force_field, {}) == []


def test_nothing_is_refused_when_the_force_field_yields_no_names(tmp_path, residuetypes):
    empty_ff = tmp_path / "empty.ff"
    empty_ff.mkdir()
    receptor = _receptor(tmp_path, [("ALA", "ATOM  "), ("SF4", "HETATM")])
    assert find_unsupported_residues(receptor, empty_ff, residuetypes) == []


def test_locate_force_field_dir_prefers_an_explicit_directory(tmp_path, force_field):
    top = tmp_path / "top"
    (top / "amber14sb.ff").mkdir(parents=True)
    assert locate_force_field_dir("amber14sb", None, [top]) == top / "amber14sb.ff"
    assert locate_force_field_dir("amber14sb", force_field, [top]) == force_field
    assert locate_force_field_dir("nope", None, [top]) is None
    assert locate_force_field_dir("x", tmp_path / "missing.ff", [top]) is None


def test_residuetypes_are_read_from_the_top_and_the_force_field_dir(tmp_path, force_field):
    top = tmp_path / "top"
    top.mkdir()
    (top / "residuetypes.dat").write_text("AAA\tProtein\n")
    assert load_residuetypes(force_field, [top]) == {"AAA": "PROTEIN"}
    (force_field / "residuetypes.dat").write_text("BBB\tDNA\n")
    assert load_residuetypes(force_field, [top]) == {"AAA": "PROTEIN", "BBB": "DNA"}
    assert load_residuetypes(tmp_path / "nowhere.ff", [tmp_path / "nowhere"]) == {}


def test_gromacs_top_dirs_derive_from_the_binary_and_env(tmp_path, monkeypatch):
    monkeypatch.delenv("GMXLIB", raising=False)
    monkeypatch.delenv("GMXDATA", raising=False)
    binary = tmp_path / "gromacs" / "bin" / "gmx"
    binary.parent.mkdir(parents=True)
    binary.write_text("")
    assert gromacs_top_dirs(str(binary)) == [tmp_path / "gromacs" / "share" / "gromacs" / "top"]
    monkeypatch.setenv("GMXLIB", str(tmp_path / "lib"))
    assert gromacs_top_dirs(str(binary))[0] == tmp_path / "lib"


def _real_amber14sb():
    candidates = list(gromacs_top_dirs(shutil.which("gmx")))
    candidates.append(Path("/usr/local/gromacs/share/gromacs/top"))
    for top in candidates:
        ff = Path(top) / "amber14sb.ff"
        if ff.is_dir() and (Path(top) / "residuetypes.dat").is_file():
            return ff, load_residuetypes(ff, [top])
    return None


@pytest.mark.skipif(_real_amber14sb() is None, reason="GROMACS amber14sb.ff data not installed")
def test_real_amber14sb_accepts_the_standard_set_and_refuses_the_t8_residues(tmp_path):
    ff, types = _real_amber14sb()
    accepted = [
        "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE", "LEU", "LYS", "MET",
        "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL", "HID", "HIE", "HIP", "HISD", "HISE", "HISH",
        "CYX", "CYM", "CYS2", "ASH", "GLH", "LYN", "LYSN", "HYP", "ACE", "NME", "NHE",
        "HOH", "SOL", "NA", "CL", "ZN", "MG", "CA",
    ]
    receptor = _receptor(tmp_path, [(name, "ATOM  ") for name in accepted])
    assert find_unsupported_residues(receptor, ff, types) == []

    refused_names = ["DT", "SF4", "MSE", "NAG", "GOL"]
    receptor = _receptor(tmp_path, [(name, "HETATM") for name in refused_names])
    refused = {r.name: r.kind for r in find_unsupported_residues(receptor, ff, types)}
    assert refused == {
        "DT": "nucleic acid", "SF4": "no entry", "MSE": "no entry", "NAG": "no entry", "GOL": "no entry",
    }


@pytest.mark.skipif(_real_amber14sb() is None, reason="GROMACS amber14sb.ff data not installed")
def test_real_amber14sb_refuses_the_protein_typed_names_pdb2gmx_rejects(tmp_path):
    # DD-474. Each name is typed Protein in residuetypes.dat and has no building block in
    # amber14sb; real `gmx pdb2gmx` (GROMACS 2026.3) stops on every one of them: "Residue 'HSD'
    # not found in residue topology database" (HSD, HSE, HSP, HISA, HISB, LYSH, CYSH), "no residue
    # type for 'ARGN'" and "Residue type 'NH2' / 'DAB' not found".
    ff, types = _real_amber14sb()
    names = ["HSD", "HSE", "HSP", "HISA", "HISB", "LYSH", "CYSH", "ARGN", "NH2", "DAB", "ABU", "AIB"]
    receptor = _receptor(tmp_path, [(name, "ATOM  ") for name in names])
    refused = {r.name: r.kind for r in find_unsupported_residues(receptor, ff, types)}
    assert refused == {name: "variant name" for name in names}


def test_four_character_names_are_read_whole(tmp_path, force_field, residuetypes):
    # pdb2gmx builds a C-terminal CASN (exit 0, measured); reading three columns gave "CAS".
    receptor = tmp_path / "r.pdb"
    receptor.write_text(_atom4(1, "CASN") + "END\n")
    assert find_unsupported_residues(receptor, force_field, residuetypes) == []

    receptor.write_text(_atom4(1, "POPC", chain="B") + "END\n")
    (refused,) = find_unsupported_residues(receptor, force_field, residuetypes)
    assert refused.name == "POPC"


def test_a_trailing_charge_sign_is_dropped_before_the_second_try(tmp_path, force_field):
    # pdb2gmx: "'K+' not found in residue topology database, trying to use 'K'" (exit 0,
    # measured for K+, LI+, RB+, CS+, BR-, I-, F-).
    types = parse_residuetypes(_RESIDUETYPES + "K\tIon\nLI\tIon\nBR\tIon\n")
    receptor = _receptor(tmp_path, [("ALA", "ATOM  "), ("K+", "HETATM"), ("LI+", "HETATM"), ("BR-", "HETATM")])
    assert find_unsupported_residues(receptor, force_field, types) == []

    receptor = _receptor(tmp_path, [("ALA", "ATOM  "), ("XX+", "HETATM")])
    assert [r.name for r in find_unsupported_residues(receptor, force_field, types)] == ["XX+"]


def test_residuetypes_copies_are_merged_and_a_pass_through_type_wins(tmp_path, force_field):
    top = tmp_path / "top"
    top.mkdir()
    (top / "residuetypes.dat").write_text("AAA\tProtein\nBBB\tDNA\n")
    (force_field / "residuetypes.dat").write_text("AAA\tDNA\nCCC\tWater\n")
    merged = load_residuetypes(force_field, [top])
    assert merged["AAA"] == "PROTEIN"   # one copy types it Protein: keep that, never refuse it
    assert merged["BBB"] == "DNA"
    assert merged["CCC"] == "WATER"
