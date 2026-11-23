"""
test_receptor_ligand_extraction.py

Unit tests for DD-054D's automatic receptor-embedded ligand
identification/extraction/cleaning. Uses minimal synthetic PDB text
mirroring the exact real-world patterns confirmed during DD-054D's
12-structure real-PDB survey (4EY7, 1ATP, 4HHB, 1CA2, 1IGT, 1BSG, 1D3Z,
193L, 1LDM, 3HTB, 6LU7, 1HVR) -- water, BioLiP-listed artifacts, metal
ions, LINK-based covalent connections (modified residues/glycans),
CONECT-based covalent connections (covalent inhibitors), multi-MODEL,
and alternate locations. The real, full end-to-end pipeline (real
receptor, real Meeko, real Vina) is covered separately in
tests/integration/test_autobox_receptor_execution.py.
"""

from __future__ import annotations

import builtins
import sys

import pytest

from dock2md.exceptions import DockingRunnerError
from dock2md.receptor_ligand_extraction import (
    extract_and_clean_receptor,
    identify_receptor_bound_ligand,
)

_ATOM_TEMPLATE = "ATOM  {serial:>5} {name:<4}{altloc}{resname:>3} {chain}{resnum:>4}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {element:>2}"
_HETATM_TEMPLATE = "HETATM{serial:>5} {name:<4}{altloc}{resname:>3} {chain}{resnum:>4}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {element:>2}"


def _atom(serial, name, resname, chain, resnum, x, y, z, element="C", altloc=" "):
    return _ATOM_TEMPLATE.format(
        serial=serial, name=name, resname=resname, chain=chain, resnum=resnum,
        x=x, y=y, z=z, element=element, altloc=altloc,
    )


def _hetatm(serial, name, resname, chain, resnum, x, y, z, element="C", altloc=" "):
    return _HETATM_TEMPLATE.format(
        serial=serial, name=name, resname=resname, chain=chain, resnum=resnum,
        x=x, y=y, z=z, element=element, altloc=altloc,
    )


def _minimal_protein_lines():
    """A trivial 2-atom 'protein' -- just enough for a real ATOM residue key to exist."""
    return [
        _atom(1, "N", "ALA", "A", 1, 0.0, 0.0, 0.0, "N"),
        _atom(2, "CA", "ALA", "A", 1, 1.5, 0.0, 0.0, "C"),
    ]


def _write_receptor(tmp_path, hetatm_blocks=(), link_lines=(), extra_conect=(), model_wrap=False):
    lines = list(_minimal_protein_lines())
    for block in hetatm_blocks:
        lines.extend(block)
    lines.extend(link_lines)
    lines.extend(extra_conect)
    if model_wrap:
        lines = ["MODEL     1"] + lines + ["ENDMDL", "MODEL     2"] + list(_minimal_protein_lines()) + ["ENDMDL"]
    path = tmp_path / "receptor.pdb"
    path.write_text("\n".join(lines) + "\n")
    return path


def _simple_ligand(resname, chain, resnum, serial_start=100, n_atoms=4):
    """A small, geometrically-connected fragment (chain of atoms 1.5 A apart)."""
    lines = []
    for i in range(n_atoms):
        lines.append(_hetatm(
            serial_start + i, f"C{i+1}", resname, chain, resnum,
            10.0 + i * 1.4, 10.0, 10.0, "C",
        ))
    return lines


# ---------- Clean, unambiguous single candidate ----------


def test_single_clean_candidate_auto_selected(tmp_path):
    path = _write_receptor(tmp_path, hetatm_blocks=[_simple_ligand("ZZZ", "L", 1)])
    candidate, audit = identify_receptor_bound_ligand(path)
    assert candidate.canonical_id == "L:ZZZ:1"
    assert candidate.heavy_atom_count == 4
    assert audit == ()


def test_water_excluded_leaves_single_real_candidate(tmp_path):
    water = [_hetatm(200, "O", "HOH", "A", 500, 20.0, 20.0, 20.0, "O")]
    path = _write_receptor(tmp_path, hetatm_blocks=[_simple_ligand("ZZZ", "L", 1), water])
    candidate, audit = identify_receptor_bound_ligand(path)
    assert candidate.canonical_id == "L:ZZZ:1"
    assert audit == ("1 water molecule(s) excluded",)


def test_biolip_artifact_excluded(tmp_path):
    """GOL (glycerol) is real, confirmed in PLIP's biolip_list -- a common crystallization additive."""
    pytest.importorskip("plip", reason="asserts against PLIP's real biolip_list (DD-054D)")
    artifact = [_hetatm(200, "C1", "GOL", "A", 500, 20.0, 20.0, 20.0, "C")]
    path = _write_receptor(tmp_path, hetatm_blocks=[_simple_ligand("ZZZ", "L", 1), artifact])
    candidate, audit = identify_receptor_bound_ligand(path)
    assert candidate.canonical_id == "L:ZZZ:1"
    assert len(audit) == 1
    assert "A:GOL:500" in audit[0]
    assert "BioLiP" in audit[0]


def test_metal_ion_excluded(tmp_path):
    """ZN is real, confirmed in PLIP's METAL_IONS."""
    pytest.importorskip("plip", reason="asserts against PLIP's real METAL_IONS (DD-054D)")
    metal = [_hetatm(200, "ZN", "ZN", "A", 500, 20.0, 20.0, 20.0, "ZN")]
    path = _write_receptor(tmp_path, hetatm_blocks=[_simple_ligand("ZZZ", "L", 1), metal])
    candidate, audit = identify_receptor_bound_ligand(path)
    assert candidate.canonical_id == "L:ZZZ:1"
    assert "metal ion" in audit[0]


# ---------- Covalent connections (real gap found during DD-054D's survey) ----------


def test_link_connected_residue_excluded_not_water_or_biolip(tmp_path):
    """
    Real finding: modified residues (SEP/TPO/CSO) and glycans (NAG/FUC)
    are HETATM, LINK-bonded to the protein backbone, and NOT in
    biolip_list -- must still be excluded via the LINK check alone.
    """
    modified = [_hetatm(200, "CA", "SEP", "A", 2, 3.0, 0.0, 0.0, "C")]
    link = ["LINK         C   ALA A   1                 N   SEP A   2     1555   1555  1.33"]
    path = _write_receptor(
        tmp_path, hetatm_blocks=[_simple_ligand("ZZZ", "L", 1), modified], link_lines=link,
    )
    candidate, audit = identify_receptor_bound_ligand(path)
    assert candidate.canonical_id == "L:ZZZ:1"
    assert len(audit) == 1
    assert "A:SEP:2" in audit[0]
    assert "covalently connected" in audit[0]


def test_conect_connected_residue_excluded(tmp_path):
    """A covalent bond declared only via CONECT (serial-based), not LINK."""
    covalent = [_hetatm(200, "C1", "COV", "A", 2, 3.0, 0.0, 0.0, "C")]
    conect = ["CONECT    2  200"]  # protein atom serial 2 (CA) bonded to ligand atom serial 200
    path = _write_receptor(
        tmp_path, hetatm_blocks=[_simple_ligand("ZZZ", "L", 1), covalent], extra_conect=conect,
    )
    candidate, audit = identify_receptor_bound_ligand(path)
    assert candidate.canonical_id == "L:ZZZ:1"
    assert "A:COV:2" in audit[0]


def test_explicit_id_rejects_covalently_linked_candidate(tmp_path):
    modified = [_hetatm(200, "CA", "SEP", "A", 2, 3.0, 0.0, 0.0, "C")]
    link = ["LINK         C   ALA A   1                 N   SEP A   2     1555   1555  1.33"]
    path = _write_receptor(tmp_path, hetatm_blocks=[modified], link_lines=link)
    with pytest.raises(DockingRunnerError, match="covalently connected"):
        identify_receptor_bound_ligand(path, explicit_id="A:SEP:2")


# ---------- Ambiguity: zero / multiple candidates ----------


def test_zero_candidates_raises_with_full_audit(tmp_path):
    water = [_hetatm(200, "O", "HOH", "A", 500, 20.0, 20.0, 20.0, "O")]
    path = _write_receptor(tmp_path, hetatm_blocks=[water])
    with pytest.raises(DockingRunnerError, match="No automatic ligand candidate found"):
        identify_receptor_bound_ligand(path)


def test_multiple_candidates_raises_listing_both(tmp_path):
    path = _write_receptor(
        tmp_path,
        hetatm_blocks=[_simple_ligand("ZZZ", "L", 1), _simple_ligand("YYY", "M", 1, serial_start=300)],
    )
    with pytest.raises(DockingRunnerError, match="Multiple possible ligand candidates") as exc:
        identify_receptor_bound_ligand(path)
    assert "L:ZZZ:1" in str(exc.value)
    assert "M:YYY:1" in str(exc.value)


class TestOverrideHint:
    """
    DD-115: `override_hint` lets a caller other than `--autobox-receptor`
    (e.g. `detect_ligand_residue`'s prepare-complex/md run/
    validate-docking callers) substitute a correct "how to fix it"
    sentence -- default (`None`) preserves the original
    autobox-oriented text verbatim, for every pre-existing caller.
    """

    def test_default_zero_candidates_keeps_original_autobox_hint(self, tmp_path):
        water = [_hetatm(200, "O", "HOH", "A", 500, 20.0, 20.0, 20.0, "O")]
        path = _write_receptor(tmp_path, hetatm_blocks=[water])
        with pytest.raises(DockingRunnerError, match="autobox_receptor_ligand"):
            identify_receptor_bound_ligand(path)

    def test_custom_hint_replaces_zero_candidates_message(self, tmp_path):
        water = [_hetatm(200, "O", "HOH", "A", 500, 20.0, 20.0, 20.0, "O")]
        path = _write_receptor(tmp_path, hetatm_blocks=[water])
        with pytest.raises(DockingRunnerError, match="use --my-custom-flag") as exc:
            identify_receptor_bound_ligand(path, override_hint="use --my-custom-flag instead.")
        assert "autobox_receptor_ligand" not in str(exc.value)

    def test_custom_hint_replaces_multiple_candidates_message(self, tmp_path):
        path = _write_receptor(
            tmp_path,
            hetatm_blocks=[_simple_ligand("ZZZ", "L", 1), _simple_ligand("YYY", "M", 1, serial_start=300)],
        )
        with pytest.raises(DockingRunnerError, match="use --my-custom-flag") as exc:
            identify_receptor_bound_ligand(path, override_hint="use --my-custom-flag instead.")
        assert "autobox_receptor_ligand" not in str(exc.value)
        # The candidate listing itself is unaffected by the hint swap.
        assert "L:ZZZ:1" in str(exc.value)
        assert "M:YYY:1" in str(exc.value)


def test_explicit_id_disambiguates_multiple_candidates(tmp_path):
    path = _write_receptor(
        tmp_path,
        hetatm_blocks=[_simple_ligand("ZZZ", "L", 1), _simple_ligand("YYY", "M", 1, serial_start=300)],
    )
    candidate, audit = identify_receptor_bound_ligand(path, explicit_id="M:YYY:1")
    assert candidate.canonical_id == "M:YYY:1"


def test_explicit_id_bypasses_biolip_exclusion(tmp_path):
    """
    Real finding (1LDM): a genuine ligand (oxamate/OXM) can itself be in
    biolip_list -- explicit selection must still be able to recover it.
    """
    artifact = _simple_ligand("GOL", "A", 500, serial_start=200)
    path = _write_receptor(tmp_path, hetatm_blocks=[artifact])
    candidate, audit = identify_receptor_bound_ligand(path, explicit_id="A:GOL:500")
    assert candidate.canonical_id == "A:GOL:500"


def test_explicit_id_no_match_raises(tmp_path):
    path = _write_receptor(tmp_path, hetatm_blocks=[_simple_ligand("ZZZ", "L", 1)])
    with pytest.raises(DockingRunnerError, match="does not match any HETATM residue"):
        identify_receptor_bound_ligand(path, explicit_id="A:NOPE:9")


def test_explicit_id_ambiguous_chain_raises(tmp_path):
    path = _write_receptor(
        tmp_path,
        hetatm_blocks=[_simple_ligand("ZZZ", "L", 1), _simple_ligand("ZZZ", "M", 1, serial_start=300)],
    )
    with pytest.raises(DockingRunnerError, match="is ambiguous"):
        identify_receptor_bound_ligand(path, explicit_id="ZZZ:1")


# ---------- Bare residue name (convenience form, matched against survivors only) ----------


def test_bare_name_selects_unique_survivor(tmp_path):
    path = _write_receptor(
        tmp_path,
        hetatm_blocks=[_simple_ligand("ZZZ", "L", 1), _simple_ligand("YYY", "M", 1, serial_start=300)],
    )
    candidate, audit = identify_receptor_bound_ligand(path, explicit_id="ZZZ")
    assert candidate.canonical_id == "L:ZZZ:1"


def test_bare_name_multiple_survivors_lists_qualified_choices(tmp_path):
    path = _write_receptor(
        tmp_path,
        hetatm_blocks=[_simple_ligand("E20", "A", 604), _simple_ligand("E20", "B", 605)],
    )
    with pytest.raises(DockingRunnerError, match="Multiple receptor ligands named 'E20' found") as exc:
        identify_receptor_bound_ligand(path, explicit_id="E20")
    assert "A:E20:604" in str(exc.value)
    assert "B:E20:605" in str(exc.value)
    assert "CHAIN:RESNAME:RESNUM" in str(exc.value)


def test_bare_name_no_match_raises_not_found(tmp_path):
    path = _write_receptor(tmp_path, hetatm_blocks=[_simple_ligand("ZZZ", "L", 1)])
    with pytest.raises(DockingRunnerError, match="does not match any automatically-detected"):
        identify_receptor_bound_ligand(path, explicit_id="NOPE")


def test_bare_name_does_not_bypass_exclusion_unlike_qualified_form(tmp_path):
    """
    Real finding (1LDM): a genuine ligand can share a HETID with a
    biolip_list artifact. The bare-name form is a convenience over
    already-surviving candidates, NOT a bypass -- an excluded HETID must
    be recovered via the fully-qualified override instead.
    """
    artifact = _simple_ligand("GOL", "A", 500, serial_start=200)
    path = _write_receptor(tmp_path, hetatm_blocks=[artifact])
    with pytest.raises(DockingRunnerError, match="does not match any automatically-detected"):
        identify_receptor_bound_ligand(path, explicit_id="GOL")
    # the fully-qualified override still works for the same residue
    candidate, _ = identify_receptor_bound_ligand(path, explicit_id="A:GOL:500")
    assert candidate.canonical_id == "A:GOL:500"


def test_bare_name_never_selects_covalently_linked_residue(tmp_path):
    """A covalently-linked residue is never in `survivors`, so a bare-name
    lookup for it correctly falls through to the 'not found' error, never
    an unsafe extraction."""
    modified = [_hetatm(200, "CA", "SEP", "A", 2, 3.0, 0.0, 0.0, "C")]
    link = ["LINK         C   ALA A   1                 N   SEP A   2     1555   1555  1.33"]
    path = _write_receptor(tmp_path, hetatm_blocks=[modified], link_lines=link)
    with pytest.raises(DockingRunnerError, match="does not match any automatically-detected"):
        identify_receptor_bound_ligand(path, explicit_id="SEP")


def test_bare_name_empty_string_raises(tmp_path):
    path = _write_receptor(tmp_path, hetatm_blocks=[_simple_ligand("ZZZ", "L", 1)])
    with pytest.raises(DockingRunnerError, match="cannot be empty"):
        identify_receptor_bound_ligand(path, explicit_id="  ")


# ---------- altLoc / multi-MODEL ----------


def test_altloc_candidate_excluded(tmp_path):
    lines = [_hetatm(200, "C1", "ALT", "A", 500, 10.0, 10.0, 10.0, "C", altloc="A")]
    path = _write_receptor(tmp_path, hetatm_blocks=[_simple_ligand("ZZZ", "L", 1), lines])
    candidate, audit = identify_receptor_bound_ligand(path)
    assert candidate.canonical_id == "L:ZZZ:1"
    assert any("alternate location" in line for line in audit)


def test_multi_model_rejected(tmp_path):
    path = _write_receptor(tmp_path, hetatm_blocks=[_simple_ligand("ZZZ", "L", 1)], model_wrap=True)
    with pytest.raises(DockingRunnerError, match="MODEL records"):
        identify_receptor_bound_ligand(path)


# ---------- Disconnected/salt rejection ----------


def test_disconnected_candidate_rejected(tmp_path):
    """Two atoms of the same residue key, far apart -- not a real single structure."""
    lines = [
        _hetatm(200, "C1", "SLT", "A", 500, 10.0, 10.0, 10.0, "C"),
        _hetatm(201, "C2", "SLT", "A", 500, 100.0, 100.0, 100.0, "C"),
    ]
    path = _write_receptor(tmp_path, hetatm_blocks=[lines])
    with pytest.raises(DockingRunnerError, match="geometrically disconnected"):
        identify_receptor_bound_ligand(path)


# ---------- Extraction/cleaning ----------


def test_extract_and_clean_preserves_everything_else(tmp_path):
    water = [_hetatm(200, "O", "HOH", "A", 500, 20.0, 20.0, 20.0, "O")]
    ligand_lines = _simple_ligand("ZZZ", "L", 1)
    path = _write_receptor(tmp_path, hetatm_blocks=[ligand_lines, water])

    candidate, _ = identify_receptor_bound_ligand(path)
    coords, cleaned_text = extract_and_clean_receptor(path, candidate)

    assert len(coords) == 4
    assert "ZZZ" not in cleaned_text
    assert "HOH" in cleaned_text  # water preserved
    assert "ALA" in cleaned_text  # protein preserved


def test_extract_and_clean_never_writes_original_file(tmp_path):
    path = _write_receptor(tmp_path, hetatm_blocks=[_simple_ligand("ZZZ", "L", 1)])
    original_bytes = path.read_bytes()
    candidate, _ = identify_receptor_bound_ligand(path)
    extract_and_clean_receptor(path, candidate)
    assert path.read_bytes() == original_bytes


# ---------- F-D2: explicit hydrogens are not heavy atoms ----------


def test_explicit_hydrogens_are_not_counted_as_heavy_atoms(tmp_path):
    """VAL-012's RAP has 65 non-hydrogen atoms and 3 hydroxyl hydrogens (HO1, HO3, HO6); `box` said 68."""
    block = _simple_ligand("ZZZ", "L", 1, n_atoms=4)
    block += [
        _hetatm(110, "HO1", "ZZZ", "L", 1, 10.0, 11.0, 10.0, "H"),
        _hetatm(111, "HO3", "ZZZ", "L", 1, 11.4, 11.0, 10.0, "H"),
    ]
    path = _write_receptor(tmp_path, hetatm_blocks=[block])
    candidate, _ = identify_receptor_bound_ligand(path)
    assert candidate.heavy_atom_count == 4


def test_hydrogens_are_recognised_from_the_atom_name_without_an_element_column(tmp_path):
    block = _simple_ligand("ZZZ", "L", 1, n_atoms=3)
    line = _hetatm(110, "1HB", "ZZZ", "L", 1, 10.0, 11.0, 10.0, "H")[:76]   # no element column
    path = _write_receptor(tmp_path, hetatm_blocks=[block + [line]])
    candidate, _ = identify_receptor_bound_ligand(path)
    assert candidate.heavy_atom_count == 3


# ---------- PLIP-optional: the fully-qualified selector needs no exclusion data ----------


def _plip_absent(monkeypatch):
    # A `None` entry in sys.modules makes the deferred `from plip.basic
    # import ...` raise ImportError -- the same failure a PLIP-less
    # install produces.
    monkeypatch.setitem(sys.modules, "plip", None)
    monkeypatch.setitem(sys.modules, "plip.basic", None)


def test_qualified_selector_succeeds_without_plip(tmp_path, monkeypatch):
    """
    DD-054D's exclusion data is only needed by the heuristic a qualified
    selector overrides by design, so a PLIP-less install must still be
    able to extract an explicitly named ligand (here GOL, a real
    biolip_list artifact -- exactly the 1LDM case).
    """
    _plip_absent(monkeypatch)
    path = _write_receptor(tmp_path, hetatm_blocks=[_simple_ligand("GOL", "A", 500, serial_start=200)])
    candidate, audit = identify_receptor_bound_ligand(path, explicit_id="A:GOL:500")
    assert candidate.canonical_id == "A:GOL:500"
    assert any(
        "PLIP unavailable" in line and "not assessed" in line
        for line in audit
    )


def test_qualified_selector_does_not_hide_a_broken_plip_import(tmp_path, monkeypatch):
    """A broken PLIP install must not be mistaken for an absent one."""
    real_import = builtins.__import__

    def _broken_plip_import(name, *args, **kwargs):
        if name == "plip" or name.startswith("plip."):
            raise ImportError("broken PLIP dependency")
        return real_import(name, *args, **kwargs)

    monkeypatch.delitem(sys.modules, "plip.basic", raising=False)
    monkeypatch.delitem(sys.modules, "plip", raising=False)
    monkeypatch.setattr(builtins, "__import__", _broken_plip_import)
    path = _write_receptor(tmp_path, hetatm_blocks=[_simple_ligand("GOL", "A", 500)])
    with pytest.raises(ImportError, match="broken PLIP dependency"):
        identify_receptor_bound_ligand(path, explicit_id="A:GOL:500")


def test_auto_detection_without_plip_raises_an_actionable_error(tmp_path, monkeypatch):
    _plip_absent(monkeypatch)
    path = _write_receptor(tmp_path, hetatm_blocks=[_simple_ligand("ZZZ", "L", 1)])
    with pytest.raises(DockingRunnerError, match="PLIP is not installed") as exc:
        identify_receptor_bound_ligand(path)
    assert "conda-forge plip" in str(exc.value)
    assert "fully-qualified" in str(exc.value)


def test_bare_name_selector_without_plip_raises_an_actionable_error(tmp_path, monkeypatch):
    """The bare-name form matches survivors only, so it still needs the exclusion data."""
    _plip_absent(monkeypatch)
    path = _write_receptor(tmp_path, hetatm_blocks=[_simple_ligand("ZZZ", "L", 1)])
    with pytest.raises(DockingRunnerError, match="PLIP is not installed"):
        identify_receptor_bound_ligand(path, explicit_id="ZZZ")
