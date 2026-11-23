"""
DD-351: insertion-coded residues keep their identity through PLIP.

PLIP 3.0.0 rewrites the residue number of an insertion-coded residue to 0
(DD-350). The package now hands PLIP a copy with collision-free numbers and
restores "60D" afterwards, and a residue number may carry an insertion code
everywhere a feature key is built, parsed or typed by a user.
"""

from pathlib import Path

import pytest

from dock2md.exceptions import PLIPError
from dock2md.fingerprint import (
    FingerprintDatasetError,
    canonical_feature_key,
    normalize_residue_number,
    parse_residue_key,
    residue_number_sort_key,
)
from dock2md.plip_runner import PLIPRunner, normalize_interactions, plip_safe_residue_numbers
from dock2md.retention import parse_feature_key

FIXTURE = Path(__file__).resolve().parents[1] / "fixtures" / "dd351_insertion_codes" / "thrombin_pocket_reflig.pdb"


def _atom(serial, name, resname, chain, resnum, icode=" ", x=0.0, record="ATOM"):
    return (f"{record:<6}{serial:>5d} {name:<4} {resname:>3} {chain}{resnum:>4d}{icode}   "
            f"{x:>8.3f}{0.0:>8.3f}{0.0:>8.3f}  1.00  0.00           C")


def _write(tmp_path, lines):
    path = tmp_path / "in.pdb"
    path.write_text("\n".join(lines) + "\nEND\n", encoding="utf-8")
    return path


# ---------------------------------------------------------------- the copy PLIP reads

def test_a_file_without_insertion_codes_is_passed_through_untouched(tmp_path):
    path = _write(tmp_path, [_atom(1, "CA", "ALA", "A", 10), _atom(2, "CA", "GLY", "A", 11, x=1.0)])
    safe, restore = plip_safe_residue_numbers(path, tmp_path)
    assert safe == path and restore == {}
    assert list(tmp_path.iterdir()) == [path]


def test_each_inserted_residue_gets_its_own_unused_number_and_the_way_back(tmp_path):
    path = _write(tmp_path, [
        _atom(1, "CA", "TYR", "H", 60, "A"), _atom(2, "CB", "TYR", "H", 60, "A", x=1.0),
        _atom(3, "CA", "ASP", "H", 60, "E", x=2.0), _atom(4, "CA", "LEU", "H", 61, x=3.0),
        _atom(5, "CA", "TYR", "H", 184, "A", x=4.0), _atom(6, "CA", "ASP", "H", 186, "A", x=5.0),
        _atom(7, "CA", "GLY", "L", 1, "A", x=6.0), _atom(8, "CA", "SER", "L", 1, x=7.0),
    ])
    safe, restore = plip_safe_residue_numbers(path, tmp_path)
    assert safe != path
    assert restore == {("H", 187): "60A", ("H", 188): "60E", ("H", 189): "184A", ("H", 190): "186A", ("L", 2): "1A"}

    before = path.read_text().splitlines()
    after = safe.read_text().splitlines()
    assert len(before) == len(after)
    for old, new in zip(before, after):
        # Only the residue number and insertion code columns may differ.
        assert old[:22] == new[:22] and old[27:] == new[27:]
        if new.startswith("ATOM"):
            assert new[26] == " "
            int(new[22:26])
    # Both atoms of Tyr60A moved together, and the plain residue kept its number.
    assert after[0][22:26] == after[1][22:26] == " 187"
    assert after[3][22:26] == "  61"


def test_ter_anisou_and_link_records_follow_their_residue(tmp_path):
    link = "LINK" + " " * 8 + " SG  CYS H  60A" + " " * 15 + " CB  LIG L   1 " + " " * 21
    path = _write(tmp_path, [
        _atom(1, "SG", "CYS", "H", 60, "A"),
        "ANISOU    1  SG  CYS H  60A    1000   1000   1000      0      0      0",
        "TER       2      CYS H  60A",
        _atom(3, "CB", "LIG", "L", 1, x=2.0, record="HETATM"),
        link,
    ])
    safe, restore = plip_safe_residue_numbers(path, tmp_path)
    assert restore == {("H", 61): "60A"}
    lines = safe.read_text().splitlines()
    assert [line[22:27] for line in lines[:3]] == ["  61 "] * 3
    assert lines[4][22:27] == "  61 " and lines[4][52:57] == "   1 "


def test_substitutes_go_below_when_there_is_no_room_above(tmp_path):
    path = _write(tmp_path, [_atom(1, "CA", "TYR", "A", 9999, "A"), _atom(2, "CA", "GLY", "A", 9999, x=1.0),
                             _atom(3, "CA", "ALA", "A", 5, x=2.0)])
    _, restore = plip_safe_residue_numbers(path, tmp_path)
    assert restore == {("A", 4): "9999A"}


def test_no_room_on_either_side_is_refused(tmp_path):
    path = _write(tmp_path, [_atom(1, "CA", "TYR", "A", 9999, "A"), _atom(2, "CA", "ALA", "A", -999, x=1.0)])
    with pytest.raises(PLIPError, match="insertion code"):
        plip_safe_residue_numbers(path, tmp_path)


# ---------------------------------------------------------------- real PLIP, real pocket

def test_real_plip_reports_inserted_residues_by_name_and_none_at_residue_zero(tmp_path):
    sets = PLIPRunner(tmp_path).analyze(FIXTURE)
    records = normalize_interactions(
        sets, identifier="REFLIG", pose=1, docking_score=None,
        ligand_source="test", chemistry_basis="reference_chemistry")
    numbers = {(r.protein_resname, r.protein_resnum) for r in records}

    assert not any(number == 0 for _, number in numbers)
    # The ligand packs against the 60-loop, and that contact is named.
    assert ("TRP", "60D") in numbers
    inserted = {number for _, number in numbers if isinstance(number, str)}
    assert inserted and all(normalize_residue_number(number) == number for number in inserted)
    # Ordinary residues are still plain integers.
    assert ("TRP", 215) in numbers and ("ILE", 174) in numbers

    keys = {canonical_feature_key(r.protein_chain, r.protein_resname, r.protein_resnum, r.interaction_type)
            for r in records}
    assert "H:TRP60D:hydrophobic" in keys


def test_plip_itself_still_collapses_them_which_is_why_the_copy_exists(tmp_path):
    # Pins the upstream behaviour the fix depends on. If a PLIP release reads
    # insertion codes, this fails and `plip_safe_residue_numbers` can go.
    from plip.structure.preparation import PDBParser

    corrected = PDBParser(str(FIXTURE), as_string=False).corrected_pdb.splitlines()
    trp = [line for line in corrected if line.startswith("ATOM") and line[17:20] == "TRP" and line[12:16].strip() == "CZ3"]
    assert any(int(line[22:26]) == 0 for line in trp)


# ---------------------------------------------------------------- the number, wherever it travels

@pytest.mark.parametrize("value,expected", [(60, 60), ("60", 60), (" 60 ", 60), ("-5", -5), ("60D", "60D"), ("60d", "60D"), ("060A", "60A")])
def test_normalize_residue_number(value, expected):
    assert normalize_residue_number(value) == expected


@pytest.mark.parametrize("value", ["", "D60", "60DD", "6 0", "60.0", None])
def test_normalize_residue_number_rejects(value):
    with pytest.raises(FingerprintDatasetError):
        normalize_residue_number(value)


def test_sort_key_orders_inserted_residues_after_their_number():
    assert sorted([61, "60B", 60, "60A", -1], key=residue_number_sort_key) == [-1, 60, "60A", "60B", 61]


def test_feature_keys_round_trip_with_and_without_an_insertion_code():
    key = canonical_feature_key("h", "trp", "60d", "hydrophobic")
    assert key == "H:TRP60D:hydrophobic"
    identity = parse_feature_key(key)
    assert (identity.chain, identity.resname, identity.resnum) == ("H", "TRP", "60D")
    assert identity.residue_key == "H:TRP60D"

    plain = parse_feature_key(canonical_feature_key("A", "PHE", 295, "hydrogen_bond"))
    assert (plain.resname, plain.resnum, plain.residue_key) == ("PHE", 295, "A:PHE295")
    assert parse_feature_key("A:PHE-5:hydrophobic").resnum == -5


def test_two_inserted_residues_of_one_name_are_two_features():
    assert (canonical_feature_key("H", "TYR", "60A", "hydrophobic")
            != canonical_feature_key("H", "TYR", "184A", "hydrophobic"))


def test_a_user_can_name_an_inserted_residue():
    residue = parse_residue_key("h:trp60d")
    assert (residue.chain, residue.resname, residue.resnum, str(residue)) == ("H", "TRP", "60D", "H:TRP60D")
    assert parse_residue_key("A:PHE295").resnum == 295


def test_workflow_residue_tokens_resolve_against_a_receptor_with_insertion_codes(tmp_path):
    from dock2md.workflow_config.residues import _read_receptor_residue_index, _resolve_residue_key

    receptor = _write(tmp_path, [_atom(1, "CA", "TRP", "H", 60, "D"), _atom(2, "CA", "LEU", "H", 60, x=1.0),
                                 _atom(3, "CA", "ASP", "H", 189, x=2.0)])
    index = _read_receptor_residue_index(receptor)
    assert index[("TRP", "60D")] == {"H"} and index[("LEU", 60)] == {"H"} and index[("ASP", 189)] == {"H"}
    assert _resolve_residue_key("TRP60D", index, "ranking") == "H:TRP60D"
    assert _resolve_residue_key("H:TRP60D", index, "ranking") == "H:TRP60D"
    assert _resolve_residue_key("ASP189", index, "ranking") == "H:ASP189"


def test_curated_profile_residues_accept_an_insertion_code():
    from dock2md.interaction_profile import parse_residue_field

    assert parse_residue_field("H:TRP60D") == ("H", "TRP", "60D")
    assert parse_residue_field("ASP123") == ("", "ASP", 123)
