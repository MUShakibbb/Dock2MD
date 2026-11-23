"""
test_dd274_plip_atom_id_contract.py

DD-274, contract A: a recorded atom id is a serial in the file PLIP was
given. PLIP 3.0.0 does not report those serials for an arbitrary file --
`fix_pdbline` renumbers across serial holes and drops lines ending in a bare
`H`, and `parse_pdb` adds 2 at the first atom after every TER -- so
`complex_directory` ids are mapped back through PLIP's own parser, by
coordinates. These tests drive that map on small synthetic files whose
PLIP-space ids are known from PLIP's source, and pin the refusal when the
map cannot be trusted.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import pytest

from dock2md.exceptions import PLIPAtomIdError
from dock2md.interaction_dataset import InteractionRecord
from dock2md.plip_runner import remap_atom_ids


def _line(record, serial, name, resname, chain, resnum, x, element, *, bare_h=False):
    line = (
        f"{record:<6}{serial:>5d} {name:<4} {resname:>3} {chain}{resnum:>4}    "
        f"{x:8.3f}{0.0:8.3f}{0.0:8.3f}  1.00  0.00          {element:>2}"
    )
    return line if bare_h else line + "  "


def _write(tmp_path, lines):
    path = tmp_path / "complex.pdb"
    path.write_text("\n".join(lines + ["END"]) + "\n")
    return path


def _plip_map(path):
    pytest.importorskip("rdkit.Chem")
    pytest.importorskip("plip")
    from dock2md.plip_runner import plip_id_to_file_serial

    return plip_id_to_file_serial(path)


def test_consecutive_file_maps_to_itself(tmp_path):
    path = _write(tmp_path, [
        _line("ATOM", 1, "N", "GLY", "A", 1, 1.0, "N"),
        _line("ATOM", 2, "CA", "GLY", "A", 1, 2.0, "C"),
        "TER       3      GLY A   1",
        _line("HETATM", 4, "C1", "LIG", "L", 1, 3.0, "C"),
    ])
    assert _plip_map(path) == {1: 1, 2: 2, 4: 4}


def test_serial_hole_maps_back_to_the_files_serials(tmp_path):
    """Serials 3-9 absent: PLIP renumbers 10 -> 3; the map returns 10."""
    path = _write(tmp_path, [
        _line("ATOM", 1, "N", "GLY", "A", 1, 1.0, "N"),
        _line("ATOM", 2, "CA", "GLY", "A", 1, 2.0, "C"),
        _line("ATOM", 10, "C", "GLY", "A", 1, 3.0, "C"),
    ])
    assert _plip_map(path) == {1: 1, 2: 2, 3: 10}


def test_bare_ter_offset_maps_back(tmp_path):
    """F-2a's shape: a bare TER makes PLIP report the ligand one high."""
    path = _write(tmp_path, [
        _line("ATOM", 1, "N", "GLY", "A", 1, 1.0, "N"),
        "TER",
        _line("HETATM", 2, "C1", "LIG", "L", 1, 3.0, "C"),
    ])
    assert _plip_map(path) == {1: 1, 3: 2}


def test_dropped_bare_h_line_does_not_shift_later_atoms(tmp_path):
    """fix_pdbline drops a line ending in a bare 'H'; later atoms still map to their serials."""
    path = _write(tmp_path, [
        _line("ATOM", 1, "N", "GLY", "A", 1, 1.0, "N"),
        _line("ATOM", 2, "H", "GLY", "A", 1, 1.5, "H", bare_h=True),
        _line("ATOM", 3, "CA", "GLY", "A", 1, 2.0, "C"),
    ])
    mapping = _plip_map(path)
    assert 3 in mapping.values() and 2 not in mapping.values()
    assert mapping[max(mapping)] == 3


def test_duplicate_coordinates_are_left_out_of_the_map(tmp_path):
    path = _write(tmp_path, [
        _line("ATOM", 1, "N", "GLY", "A", 1, 1.0, "N"),
        _line("ATOM", 2, "CA", "GLY", "A", 1, 2.0, "C"),
        _line("ATOM", 3, "CB", "GLY", "A", 1, 2.0, "C"),
    ])
    assert _plip_map(path) == {1: 1}


def _record(protein_ids, ligand_ids):
    return InteractionRecord(
        identifier="x", pose=1, docking_engine=None, score_name=None,
        score_value=None, score_direction=None, score_units=None,
        protein_chain="A", protein_resname="GLY", protein_resnum=1,
        ligand_chain="L", ligand_resname="LIG", ligand_resnum=1,
        interaction_type="hydrophobic", protein_atom_ids=protein_ids,
        ligand_atom_ids=ligand_ids, distance=3.5, angle=None, source="PLIP",
        ligand_source="docking_pose", details="", chemistry_basis="heavy_atom",
    )


def test_remap_rewrites_both_sides():
    out = remap_atom_ids([_record("3", "4;5")], {3: 10, 4: 11, 5: 12}, context="t")
    assert (out[0].protein_atom_ids, out[0].ligand_atom_ids) == ("10", "11;12")


def test_remap_refuses_an_unmapped_id_rather_than_guessing():
    with pytest.raises(PLIPAtomIdError, match="cannot be mapped"):
        remap_atom_ids([_record("3", "4")], {3: 10}, context="t")
