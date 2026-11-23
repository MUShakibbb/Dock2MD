"""
test_dd345_dcd_warning_filter.py

DD-345: the MDAnalysis `DCDReader` deprecation notice is dropped, and nothing else is.

An OpenMM `md run` printed two MDAnalysis `warnings`-module warnings on stderr, under `--quiet` too:
the PDB missing-resid warning and this one. The DCD one announces a 3.0 behaviour change Dock2MD
does not depend on. The resid warning is deliberately kept (DN-025, DN-027): it is the only visible
sign that OpenMM's `system.pdb` gives overflowing waters the same resid.
"""

from __future__ import annotations

import subprocess
import sys
import warnings

import pytest

from dock2md.third_party_logging import install_third_party_log_filters

_DCD = (
    "DCDReader currently makes independent timesteps by copying self.ts while other readers update "
    "self.ts inplace. This behavior will be changed in 3.0 to be the same as other readers."
)
_RESID = "PDB file is missing resid information.  Defaulted to '1'"


def _raised_after_install(message: str, category: type[Warning]) -> list[str]:
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        install_third_party_log_filters()
        warnings.warn(message, category)
    return [str(w.message) for w in caught]


def test_the_dcd_deprecation_is_dropped():
    assert _raised_after_install(_DCD, DeprecationWarning) == []


def test_the_pdb_resid_warning_is_deliberately_kept():
    # DN-025 / DN-027: the one visible sign of OpenMM's water-resid collapse. Pinning it here means
    # silencing it is a decision with a failing test, not an accident of a broad filter.
    assert _raised_after_install(_RESID, UserWarning) == [_RESID]


def test_another_deprecation_warning_still_appears():
    assert _raised_after_install("something else is deprecated", DeprecationWarning) == [
        "something else is deprecated"
    ]


def test_the_same_text_in_another_category_still_appears():
    # Matched by category as well as text, so the filter cannot swallow an unrelated UserWarning.
    assert _raised_after_install(_DCD, UserWarning) == [_DCD]


def test_installing_twice_adds_one_filter():
    with warnings.catch_warnings():
        warnings.simplefilter("always")
        install_third_party_log_filters()
        once = list(warnings.filters)
        install_third_party_log_filters()
        assert list(warnings.filters) == once


_PROGRAM = """
import sys, numpy as np, MDAnalysis as mda
if sys.argv[2] == "install":
    from dock2md.third_party_logging import install_third_party_log_filters as i; i()
pdb, dcd = sys.argv[1] + "/t.pdb", sys.argv[1] + "/t.dcd"
open(pdb, "w").write(
    "".join(f"ATOM  {k+1:5d}  CA  ALA A{k+1:4d}    {k:8.3f}   0.000   0.000  1.00  0.00           C\\n" for k in range(3))
    + "END\\n"
)
u = mda.Universe(pdb)
with mda.Writer(dcd, 3) as w:
    w.write(u)
mda.Universe(pdb, dcd).trajectory[0]
"""


def _read_a_real_dcd(tmp_path, mode: str) -> str:
    result = subprocess.run(
        [sys.executable, "-W", "always", "-c", _PROGRAM, str(tmp_path), mode],
        capture_output=True, text=True,
    )
    assert result.returncode == 0, result.stderr
    return result.stderr


def test_a_real_dcd_read_is_silent_once_installed(tmp_path):
    """End to end against the real library, with a control proving there is something to silence."""

    pytest.importorskip("MDAnalysis")
    if "DCDReader currently makes independent timesteps" not in _read_a_real_dcd(tmp_path, "control"):
        pytest.skip("this MDAnalysis version does not emit the DCD notice, so there is nothing to prove")
    assert "DCDReader" not in _read_a_real_dcd(tmp_path, "install")
