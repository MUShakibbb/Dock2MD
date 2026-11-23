"""
DD-311: GROMACS preparation refuses a receptor whose chain has a missing-residue
gap, as OpenMM does (DD-303), instead of letting `pdb2gmx` bridge it.

Synthetic PDBs build every edge case; the real corpus inputs are checked against
the distances measured on the archived VAL-010 runs.
"""

from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace

import pytest

from dock2md import preparation_engine
from dock2md.exceptions import PreparationError
from dock2md.preparation_engine import PreparationEngine
from dock2md.receptor_gaps import CHAIN_GAP_REMEDY, PEPTIDE_BOND_MAX_NM, find_chain_gaps, refuse_chain_gaps

_REPO = Path(__file__).resolve().parents[2]


def _atom(serial, name, resname, chain, resseq, x, record="ATOM", altloc=" "):
    label = f" {name:<3}" if len(name) < 4 else name
    return (
        f"{record:<6}{serial:>5} {label}{altloc}{resname:>3} {chain}{resseq:>4}    "
        f"{x:8.3f}{0.0:8.3f}{0.0:8.3f}  1.00  0.00\n"
    )


def _pdb(residues) -> str:
    """residues: (chain, resseq, resname, n_x, c_x[, record]) or the literal 'TER'."""
    lines, serial = [], 1
    for entry in residues:
        if entry == "TER":
            lines.append("TER\n")
            continue
        chain, resseq, resname, n_x, c_x, *rest = entry
        record = rest[0] if rest else "ATOM"
        for name, x in (("N", n_x), ("CA", (n_x + c_x) / 2), ("C", c_x)):
            lines.append(_atom(serial, name, resname, chain, resseq, x, record))
            serial += 1
    return "".join(lines) + "END\n"


def _write(tmp_path, residues, name="receptor.pdb") -> Path:
    path = tmp_path / name
    path.write_text(_pdb(residues))
    return path


def _step(i: int, link_a: float = 1.33) -> tuple:
    """Residue i of a straight chain: N of i sits `link_a` A after C of i-1; each residue 3.8 A long."""
    n_x = i * 5.13
    return n_x, n_x + 3.8


def _chain(numbers, chain="A", record="ATOM", resname="ALA") -> list:
    return [(chain, number, resname, *_step(i), record) for i, number in enumerate(numbers)]


def test_a_continuous_chain_has_no_gap(tmp_path):
    assert find_chain_gaps(_write(tmp_path, _chain([1, 2, 3, 4]))) == []


def test_a_gap_is_found_and_measured(tmp_path):
    residues = _chain([1, 2, 3, 4])
    residues[2] = ("A", 3, "ALA", residues[2][3] + 7.0, residues[2][4] + 7.0, "ATOM")
    residues[3] = ("A", 4, "ALA", residues[3][3] + 7.0, residues[3][4] + 7.0, "ATOM")
    (gap,) = find_chain_gaps(_write(tmp_path, residues))
    assert (gap.chain, gap.from_residue, gap.to_residue) == ("A", "ALA 2", "ALA 3")
    assert gap.distance_nm == pytest.approx(0.833, abs=0.002)
    assert gap.distance_nm > PEPTIDE_BOND_MAX_NM


def test_a_numbering_jump_with_a_real_bond_is_not_a_gap(tmp_path):
    """Numbering schemes jump legitimately; only the geometry decides."""
    assert find_chain_gaps(_write(tmp_path, _chain([1, 2, 50, 51]))) == []


def test_a_ter_record_separates_fragments(tmp_path):
    residues = _chain([1, 2, 3, 4])
    for k in (2, 3):
        residues[k] = ("A", k + 1, "ALA", residues[k][3] + 20.0, residues[k][4] + 20.0, "ATOM")
    residues.insert(2, "TER")
    assert find_chain_gaps(_write(tmp_path, residues)) == []


def test_a_change_of_chain_is_not_a_gap(tmp_path):
    residues = _chain([1, 2]) + [("B", 1, "ALA", 300.0, 303.8, "ATOM"), ("B", 2, "ALA", 305.13, 308.93, "ATOM")]
    assert find_chain_gaps(_write(tmp_path, residues)) == []


def test_a_modified_residue_written_as_hetatm_is_still_a_chain_link(tmp_path):
    """Selenomethionine is HETATM: skipping it would fake a gap between its neighbours."""
    residues = _chain([1, 2, 3, 4])
    residues[1] = (*residues[1][:2], "MSE", *residues[1][3:5], "HETATM")
    assert find_chain_gaps(_write(tmp_path, residues)) == []
    residues[3] = ("A", 4, "ALA", residues[3][3] + 9.0, residues[3][4] + 9.0, "ATOM")
    (gap,) = find_chain_gaps(_write(tmp_path, residues, "gap_after_mse.pdb"))
    assert (gap.from_residue, gap.to_residue) == ("ALA 3", "ALA 4")


def test_waters_ions_and_ligands_neither_create_nor_hide_a_gap(tmp_path):
    residues = _chain([1, 2, 3])
    text = _pdb(residues[:2]) + _atom(90, "O", "HOH", "A", 900, 999.0, "HETATM") \
        + _atom(91, "ZN", " ZN", "A", 901, 888.0, "HETATM") + _pdb(residues[2:])
    path = tmp_path / "with_solvent.pdb"
    path.write_text(text)
    assert find_chain_gaps(path) == []  # no false gap from the solvent between residues 2 and 3

    gapped = _chain([1, 2, 3])
    gapped[2] = ("A", 3, "ALA", gapped[2][3] + 7.0, gapped[2][4] + 7.0, "ATOM")
    text = _pdb(gapped[:2]) + _atom(90, "O", "HOH", "A", 900, 999.0, "HETATM") + _pdb(gapped[2:])
    path.write_text(text)
    assert len(find_chain_gaps(path)) == 1  # ...and a real gap is not hidden by it


def test_the_first_alternate_location_wins(tmp_path):
    base = _chain([1, 2])
    lines = [
        _atom(1, "N", "ALA", "A", 1, base[0][3]), _atom(2, "CA", "ALA", "A", 1, 2.0), _atom(3, "C", "ALA", "A", 1, base[0][4]),
        _atom(4, "N", "ALA", "A", 2, base[1][3], altloc="A"), _atom(5, "N", "ALA", "A", 2, base[1][3] + 50.0, altloc="B"),
        _atom(6, "CA", "ALA", "A", 2, 9.0), _atom(7, "C", "ALA", "A", 2, base[1][4]),
    ]
    path = tmp_path / "altloc.pdb"
    path.write_text("".join(lines) + "END\n")
    assert find_chain_gaps(path) == []


def test_the_refusal_names_every_gap_and_the_decision(tmp_path):
    residues = _chain([1, 2, 3, 4, 5])
    for k in (2, 3, 4):
        residues[k] = ("A", k + 1, "ALA", residues[k][3] + 7.0, residues[k][4] + 7.0, "ATOM")
    residues[4] = ("A", 5, "ALA", residues[4][3] + 8.0, residues[4][4] + 8.0, "ATOM")
    with pytest.raises(PreparationError) as excinfo:
        refuse_chain_gaps(_write(tmp_path, residues))
    message = str(excinfo.value)
    assert "2 gap(s)" in message
    assert "chain A ALA 2 -> ALA 3" in message and "chain A ALA 4 -> ALA 5" in message
    assert "REMARK 465" in message and "DD-154" in message and "TER" in message


def test_the_refusal_offers_both_routes_and_states_what_the_ter_route_costs(tmp_path):
    """
    DD-316: the old wording ("give each fragment as its own chain") invited a new chain letter, which relabels
    the fragment's residues in every interaction table, and said nothing of the charged termini a cut creates.
    """

    residues = _chain([1, 2, 3])
    residues[2] = ("A", 3, "ALA", residues[2][3] + 7.0, residues[2][4] + 7.0, "ATOM")
    with pytest.raises(PreparationError) as excinfo:
        refuse_chain_gaps(_write(tmp_path, residues))
    message = str(excinfo.value)
    assert CHAIN_GAP_REMEDY in message
    assert message.index("modelling tool") < message.index("TER record")      # the chain-keeping route first
    assert "keep the chain identifier" in message and "charged termini" in message
    assert "its own chain" not in message


def test_a_clean_receptor_returns_none(tmp_path):
    assert refuse_chain_gaps(_write(tmp_path, _chain([1, 2, 3]))) is None


# -- the engine ----------------------------------------------------------------------

def _gapped(tmp_path) -> Path:
    residues = _chain([1, 2, 3])
    residues[2] = ("A", 3, "ALA", residues[2][3] + 7.0, residues[2][4] + 7.0, "ATOM")
    return _write(tmp_path, residues, "gapped.pdb")


@pytest.fixture
def no_gromacs(monkeypatch):
    """Any subprocess call is a failure: the refusal must come BEFORE pdb2gmx and its probe."""
    calls = []

    def forbidden(*args, **kwargs):
        calls.append(args)
        raise AssertionError(f"a subprocess ran before the gap refusal: {args}")

    monkeypatch.setattr(preparation_engine.subprocess, "run", forbidden)
    monkeypatch.setattr(preparation_engine, "_resolve_gmx", lambda gmx_bin: "gmx")
    return calls


def test_prepare_apo_refuses_before_pdb2gmx_runs(tmp_path, no_gromacs):
    with pytest.raises(PreparationError, match=r"1 gap\(s\)"):
        PreparationEngine().prepare_apo(_gapped(tmp_path), "GAFF2", tmp_path / "ws")
    assert no_gromacs == []


def test_prepare_refuses_before_pdb2gmx_runs(tmp_path, no_gromacs):
    topology = SimpleNamespace(native_parameters=SimpleNamespace(force_field_family="GAFF2"))
    with pytest.raises(PreparationError, match=r"1 gap\(s\)"):
        PreparationEngine().prepare(_gapped(tmp_path), topology, None, tmp_path / "ws")
    assert no_gromacs == []


# -- the real corpus ------------------------------------------------------------------

_SYSTEMS = _REPO / "validation" / "systems"
_REAL_GAPS = {
    "VAL-010_4EY7_E20": [("A", "PRO 258", "ASN 265", 0.711), ("A", "ASP 494", "PRO 498", 0.405)],
    "VAL-011_1OYT_FSN": [("H", "THR 147", "GLY 150", 0.697)],
}


@pytest.mark.parametrize("system,expected", sorted(_REAL_GAPS.items()))
def test_the_corpus_systems_with_gaps_are_found_at_the_measured_distances(system, expected):
    path = _SYSTEMS / system / "inputs" / "complex_generic.pdb"
    if not path.exists():
        pytest.skip(f"{path} is not in this checkout")
    found = [(g.chain, g.from_residue, g.to_residue, g.distance_nm) for g in find_chain_gaps(path)]
    assert found == expected  # the same distances the archived GROMACS topologies carry (DD-154 addendum)


def _gap_free_inputs() -> list:
    return sorted(
        p for p in _SYSTEMS.glob("*/inputs/*.pdb")
        if not any(p.parts[-3].startswith(system[:7]) for system in _REAL_GAPS)
    )


@pytest.mark.parametrize("path", _gap_free_inputs(), ids=lambda p: f"{p.parts[-3]}/{p.name}")
def test_every_other_corpus_input_is_gap_free(path):
    """No false positive on any real structure the corpus runs, AlphaFold model included."""
    assert find_chain_gaps(path) == []
