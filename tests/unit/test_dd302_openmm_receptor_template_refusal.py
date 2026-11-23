"""
DD-302 (campaign F-5): an unrepairable receptor must be REFUSED with the
residue named, not crash with OpenMM's raw "No template found" ValueError.

Reproduces VAL-011 (1OYT, REMARK 470): an ARG whose side chain is cut back to
CB matches the ALA template's heavy atoms, and OpenMM fails late with
"The set of heavy atoms matches ALA, but the residue is missing 1 H atom".
`tests/fixtures/rdock/1YET_receptor.pdb` has real arginines, so truncating one
gives that situation on real coordinates.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.exceptions import PreparationError
from dock2md.openmm_backend import OpenMMPreparationBackend, _explain_receptor_template_failures

RECEPTOR = Path(__file__).parent.parent / "fixtures" / "rdock" / "1YET_receptor.pdb"
_KEEP = {"N", "CA", "C", "O", "CB"}


def _receptor_with_truncated_arg(tmp_path: Path, chain: str = "A", resid: str = "36") -> Path:
    kept = []
    for line in RECEPTOR.read_text(encoding="utf-8").splitlines():
        if (line.startswith(("ATOM", "HETATM")) and line[17:20] == "ARG"
                and line[21] == chain and line[22:27].strip() == resid
                and line[12:16].strip() not in _KEEP):
            continue
        kept.append(line)
    out = tmp_path / "receptor_truncated_arg.pdb"
    out.write_text("\n".join(kept) + "\n", encoding="utf-8")
    return out


def test_a_receptor_with_a_truncated_residue_is_refused_and_names_it(tmp_path):
    """Fails on main: an unhandled ValueError ("No template found for residue N (ARG) ...")."""

    receptor = _receptor_with_truncated_arg(tmp_path)
    with pytest.raises(PreparationError) as excinfo:
        OpenMMPreparationBackend(padding_nm=0.5).prepare_apo(receptor, "GAFF2", tmp_path / "prep")

    message = str(excinfo.value)
    assert "ARG 36" in message and "chain A" in message
    assert "REMARK 470" in message and "DD-154" in message
    assert "Modeller.addHydrogens" not in message  # OpenMM's hint would mislead: we already call it
    # The original OpenMM error is kept for anyone debugging.
    assert isinstance(excinfo.value.__cause__, ValueError)
    assert "No template found" in str(excinfo.value.__cause__)


def test_an_unrelated_value_error_is_not_swallowed():
    class _Modeller:
        class topology:
            @staticmethod
            def residues():
                return []

    with pytest.raises(ValueError, match="something else"):
        with _explain_receptor_template_failures(_Modeller()):
            raise ValueError("something else went wrong")


def test_an_intact_receptor_still_prepares(tmp_path):
    prepared = OpenMMPreparationBackend(padding_nm=0.5).prepare_apo(RECEPTOR, "GAFF2", tmp_path / "prep")
    assert Path(prepared.topology_path).exists()
