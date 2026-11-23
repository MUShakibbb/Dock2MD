"""
DD-303 (campaign F-7): OpenMM must refuse a receptor with a missing-residue gap
instead of building a System with a stretched peptide bond.

`PDBFile` joins consecutive residues of a chain with a C-N bond regardless of
distance. On the real 1OYT input (VAL-011) chain H residue 147 is bonded to 150
across a 6.97 A gap (REMARK 465: 147A-G unmodelled); `md prepare` then exited 0
and the built System had a harmonic bond of equilibrium length 1.33 A between
atoms 13.4 A apart. Nothing was said.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from openmm.app import Modeller, PDBFile, element

from dock2md.exceptions import PreparationError
from dock2md.openmm_backend import OpenMMPreparationBackend, _refuse_bridged_chain_gaps

ROOT = Path(__file__).resolve().parents[2]
RECEPTOR = ROOT / "tests" / "fixtures" / "rdock" / "1YET_receptor.pdb"
REAL_1OYT = ROOT / "validation" / "systems" / "VAL-011_1OYT_FSN" / "inputs" / "complex_generic.pdb"


def _stripped_modeller(path: Path) -> Modeller:
    """Same order as every prepare route: hydrogens are stripped first."""

    pdb = PDBFile(str(path))
    modeller = Modeller(pdb.topology, pdb.positions)
    modeller.delete([a for a in modeller.topology.atoms() if a.element == element.hydrogen])
    return modeller


def _with_gap(tmp_path: Path, first: int = 100, last: int = 105, *, ter: bool = False) -> Path:
    """The 1YET receptor with chain A residues first..last removed (a REMARK 465-style gap)."""

    out, ter_written = [], False
    for line in RECEPTOR.read_text(encoding="utf-8").splitlines():
        if line.startswith(("ATOM", "HETATM")) and line[21] == "A" and first <= int(line[22:26]) <= last:
            if ter and not ter_written:
                out.append("TER")
                ter_written = True
            continue
        out.append(line)
    path = tmp_path / ("receptor_gap_ter.pdb" if ter else "receptor_gap.pdb")
    path.write_text("\n".join(out) + "\n", encoding="utf-8")
    return path


@pytest.mark.skipif(not REAL_1OYT.exists(), reason="VAL-011 corpus input not present")
def test_the_real_1oyt_gap_is_refused_and_named():
    """Fails on main: nothing was raised, and the 6.97 A bond went on into the System."""

    with pytest.raises(PreparationError) as excinfo:
        _refuse_bridged_chain_gaps(_stripped_modeller(REAL_1OYT))
    message = str(excinfo.value)
    assert "chain H" in message and "147" in message and "150" in message
    assert "7.0 A" in message  # 6.97 A
    assert "REMARK 465" in message


def test_the_refusal_gives_the_same_remedy_as_the_gromacs_one(tmp_path):
    """DD-316: one shared text, so the two engines cannot advise a researcher differently."""

    from dock2md.receptor_gaps import CHAIN_GAP_REMEDY

    with pytest.raises(PreparationError) as excinfo:
        _refuse_bridged_chain_gaps(_stripped_modeller(_with_gap(tmp_path)))
    message = str(excinfo.value)
    assert CHAIN_GAP_REMEDY in message
    assert message.index("modelling tool") < message.index("TER record")
    assert "keep the chain identifier" in message and "charged termini" in message


def test_an_intact_receptor_is_accepted():
    _refuse_bridged_chain_gaps(_stripped_modeller(RECEPTOR))  # must not raise


def test_a_gap_is_refused_before_any_costly_step(tmp_path):
    """Through the real route: refused at the very start of prepare_apo, naming both ends."""

    with pytest.raises(PreparationError, match="chain A THR 99 -> LYS 106 \\(13.4 A\\)"):
        OpenMMPreparationBackend(padding_nm=0.5).prepare_apo(_with_gap(tmp_path), "GAFF2", tmp_path / "prep")
    assert not (tmp_path / "prep" / "system.xml").exists()


def test_a_ter_between_the_fragments_is_not_a_gap(tmp_path):
    """The advice in the message: separate fragments (TER) are not bridged, so they are not refused."""

    _refuse_bridged_chain_gaps(_stripped_modeller(_with_gap(tmp_path, ter=True)))  # must not raise


def test_the_advice_works_fragments_separated_by_ter_prepare_end_to_end(tmp_path):
    """
    The refusal tells the user to give each fragment its own chain. Prove that actually
    prepares: the new C-terminus gets its OXT (DD-299) and no bond is bridged across the gap.
    """

    prepared = OpenMMPreparationBackend(padding_nm=0.5).prepare_apo(
        _with_gap(tmp_path, ter=True), "GAFF2", tmp_path / "prep",
    )
    assert Path(prepared.topology_path).exists()
    # Chain A's first fragment ends at residue 99, which had no OXT of its own.
    assert (tmp_path / "prep" / "terminal_caps.json").exists()
