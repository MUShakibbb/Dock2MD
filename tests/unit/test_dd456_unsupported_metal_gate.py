"""DD-456: a metal ion no shipped force field parameterizes is refused at the structure gate.

The receptor filter drops such an ion (Mo, W, Pt, ...) with a log warning only, so an MD run completed and
looked valid without a metal the structure may depend on (NEG-006). The refusal is at
``metal_coordination.gate_structure``, which both MD orchestrators already call; the shared line filter is
left alone, and ``metal_site.policy: acknowledge`` proceeds with the drop recorded.
"""
from __future__ import annotations

import logging
import sys
from pathlib import Path

import pytest

from dock2md.md_receptor_extraction import filter_out_ligand_lines
from dock2md.metal_coordination import (
    POLICY_ACKNOWLEDGE,
    MetalCoordinationError,
    UnsupportedMetalError,
    enforce_unsupported_metal_policy,
    gate_structure,
)

REPO_ROOT = Path(__file__).resolve().parents[2]
for _entry in (str(REPO_ROOT / "validation" / "phase1"), str(REPO_ROOT / "validation")):
    if _entry not in sys.path:
        sys.path.insert(0, _entry)

from negative.cases import write_unparameterized_metal_complex  # noqa: E402

_CYS = (
    "ATOM      1  N   CYS A  25       0.000   0.000   0.000  1.00  0.00           N\n"
    "ATOM      2  CA  CYS A  25       1.458   0.000   0.000  1.00  0.00           C\n"
    "ATOM      3  C   CYS A  25       2.009   1.420   0.000  1.00  0.00           C\n"
    "ATOM      4  O   CYS A  25       1.251   2.390   0.000  1.00  0.00           O\n"
    "ATOM      5  CB  CYS A  25       1.988  -0.773  -1.199  1.00  0.00           C\n"
    "ATOM      6  SG  CYS A  25       3.788  -0.773  -1.199  1.00  0.00           S\n"
    "TER       7      CYS A  25\n"
)


def _write(tmp_path: Path, hetatm: str, name: str = "complex.pdb") -> Path:
    path = tmp_path / name
    path.write_text(_CYS + hetatm + "END\n")
    return path


def _het(serial: int, atom: str, resname: str, resnum: int, x: float, element: str) -> str:
    return (f"HETATM{serial:5d} {atom:<4s} {resname:>3s} A{resnum:4d}    "
            f"{x:8.3f}{-0.773:8.3f}{-1.199:8.3f}  1.00  0.00          {element:>2s}\n")


def test_neg006_complex_is_refused_under_the_default_policy(tmp_path):
    path = write_unparameterized_metal_complex(tmp_path)
    with pytest.raises(UnsupportedMetalError) as excinfo:
        gate_structure(path)
    message = str(excinfo.value)
    assert "MO A:201" in message and "element MO" in message
    assert "metal_site.policy: acknowledge" in message          # the way forward is named
    assert isinstance(excinfo.value, MetalCoordinationError)    # callers that catch the base class still do


def test_acknowledge_proceeds_and_warns_that_the_ion_is_dropped(tmp_path, caplog):
    path = write_unparameterized_metal_complex(tmp_path)
    with caplog.at_level(logging.WARNING, logger="dock2md.metal_coordination"):
        sites = gate_structure(path, policy=POLICY_ACKNOWLEDGE)
    assert sites == []                                           # no ligand-coordinating sites returned
    assert any("is dropped" in r.message and "MO A:201" in r.message for r in caplog.records)


@pytest.mark.parametrize("resname, element", [("ZN", "ZN"), ("NA", "NA"), ("CA", "CA"), ("MG", "MG")])
def test_supported_metal_ions_do_not_trigger_the_new_refusal(tmp_path, resname, element):
    path = _write(tmp_path, _het(8, resname, resname, 201, 6.188, element))
    gate_structure(path)                                         # protein-only first shell: passes, as before


@pytest.mark.parametrize("resname, element", [("CL", "CL"), ("BR", "BR"), ("IOD", "I")])
def test_monatomic_halide_counter_ions_do_not_trigger_it(tmp_path, resname, element):
    path = _write(tmp_path, _het(8, element, resname, 201, 6.188, element))
    gate_structure(path)


def test_a_multi_atom_residue_containing_an_unsupported_metal_is_not_a_bare_ion(tmp_path):
    hetatm = _het(8, "MO", "MOO", 201, 6.188, "MO") + _het(9, "O1", "MOO", 201, 7.4, "O")
    gate_structure(_write(tmp_path, hetatm))


def test_the_ligand_residue_is_excluded_from_the_scan(tmp_path):
    path = _write(tmp_path, _het(8, "MO", "LIG", 201, 6.188, "MO"))
    gate_structure(path, ligand_resname="LIG")


def test_the_same_ion_under_another_residue_name_is_still_refused(tmp_path):
    path = _write(tmp_path, _het(8, "MO", "XYZ", 201, 6.188, "MO"))
    with pytest.raises(UnsupportedMetalError):
        gate_structure(path, ligand_resname="LIG")


def test_an_unknown_policy_is_refused_even_when_nothing_is_unsupported():
    with pytest.raises(MetalCoordinationError):
        enforce_unsupported_metal_policy([], policy="ignore")


def test_the_shared_receptor_filter_is_unchanged_and_still_only_warns(tmp_path, caplog):
    """DD-201 puts the refusal at the gate, not in the filter ``prepare-complex`` also uses."""
    lines = write_unparameterized_metal_complex(tmp_path).read_text().splitlines(keepends=True)
    kept = filter_out_ligand_lines(lines)
    assert not any(line[17:20].strip() == "MO" for line in kept)


def test_a_missing_file_yields_no_sites_rather_than_masking_the_callers_error(tmp_path):
    assert gate_structure(tmp_path / "does_not_exist.pdb") == []


def test_a_supported_element_under_an_unrecognised_name_gets_a_rename_hint(tmp_path):
    """CHARMM-style `CES` for caesium: the element is parameterized as `CS`; only the residue name is not."""
    path = _write(tmp_path, _het(8, "CS", "CES", 201, 6.188, "CS"))
    with pytest.raises(UnsupportedMetalError) as excinfo:
        gate_structure(path)
    message = str(excinfo.value)
    assert "CES" in message and "rename the residue" in message


def test_a_genuinely_unsupported_element_gets_no_rename_hint(tmp_path):
    path = _write(tmp_path, _het(8, "MO", "MO", 201, 6.188, "MO"))
    with pytest.raises(UnsupportedMetalError) as excinfo:
        gate_structure(path)
    assert "rename the residue" not in str(excinfo.value)


def test_the_message_says_what_happens_without_claiming_the_whole_system_loses_it(tmp_path):
    """With a separately supplied receptor the complex's ion is not what ends up in the system."""
    path = write_unparameterized_metal_complex(tmp_path)
    with pytest.raises(UnsupportedMetalError) as excinfo:
        gate_structure(path)
    assert "when it derives the receptor" in str(excinfo.value)


def test_the_neg006_probe_reports_a_crash_as_a_crash_not_a_refusal(tmp_path, monkeypatch):
    import negative.cases as cases
    import dock2md.metal_coordination as mc

    def boom(*args, **kwargs):
        raise RuntimeError("unrelated failure")

    monkeypatch.setattr(mc, "gate_structure", boom)
    observation = cases._probe_unparameterized_metal(tmp_path)
    assert observation.refused is False
    assert "crashed" in observation.produced and "RuntimeError" in observation.produced
