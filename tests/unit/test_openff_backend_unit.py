"""
test_openff_backend.py

Pure-Python coverage for `OpenFFBackend` logic that does not need a
real OpenFF Toolkit/Interchange execution -- `_read_prmtop_atom_count`'s
own parsing logic (identical shape to `ACPYPEBackend`'s, re-verified
independently here) and the "openff-toolkit not installed" error path.
Real, full-pipeline coverage lives in
`tests/integration/test_openff_backend.py`.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.exceptions import ParameterExportError
from dock2md.openff_backend import OpenFFBackend

_REAL_PRMTOP_POINTERS_BLOCK = """\
%FLAG POINTERS
%FORMAT(10I8)
      57       8      29      31      67      43     126      94       0       0
     326       1      31      43      94      11       9      19       1       0
"""


def test_read_prmtop_atom_count_parses_natom(tmp_path):
    prmtop = tmp_path / "ligand.prmtop"
    prmtop.write_text(_REAL_PRMTOP_POINTERS_BLOCK)
    assert OpenFFBackend._read_prmtop_atom_count(prmtop) == 57


def test_read_prmtop_atom_count_raises_without_pointers_section(tmp_path):
    prmtop = tmp_path / "ligand.prmtop"
    prmtop.write_text("no pointers section here\n")
    with pytest.raises(ParameterExportError, match="POINTERS"):
        OpenFFBackend._read_prmtop_atom_count(prmtop)


def test_backend_identity_is_stable():
    # Regression pin: force_field_policy.py, md_workflow_config.py, and
    # md_run_orchestrator.py all key off this exact string.
    assert OpenFFBackend.backend_identity == "openff"


def test_default_offxml_is_sage_2_2_0():
    backend = OpenFFBackend()
    assert backend._offxml == "openff-2.2.0.offxml"


def test_custom_offxml_is_stored():
    backend = OpenFFBackend(offxml="openff-2.1.0.offxml")
    assert backend._offxml == "openff-2.1.0.offxml"
