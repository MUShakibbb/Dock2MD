"""
DD-419: an `MPLBACKEND` inherited from a notebook kernel is replaced by `Agg` when its module is missing.

Colab finding F-35: `dock2md md run` (engine openmm) started from a notebook cell inherited
`MPLBACKEND=module://matplotlib_inline.backend_inline` and exited 1 after `param/` and `prep/`, in
`openmm_backend.prepare` -> `openff.toolkit` -> `torchmetrics` -> `matplotlib`, because the conda
Python has no `matplotlib_inline` and matplotlib refuses the value at import.
"""

from __future__ import annotations

import importlib.util
import os
import subprocess
import sys
from pathlib import Path

import pytest

import dock2md
from dock2md.matplotlib_environment import replace_unloadable_inherited_mplbackend

_INLINE = "module://matplotlib_inline.backend_inline"
_MISSING = "module://dock2md_dd419_no_such_package.backend"


def test_a_missing_backend_module_is_replaced_by_agg():
    environ = {"MPLBACKEND": _MISSING}
    assert replace_unloadable_inherited_mplbackend(environ) == _MISSING
    assert environ["MPLBACKEND"] == "Agg"


def test_an_importable_backend_module_is_left_alone():
    environ = {"MPLBACKEND": "module://json.backend"}  # `json` is always findable
    assert replace_unloadable_inherited_mplbackend(environ) is None
    assert environ["MPLBACKEND"] == "module://json.backend"


@pytest.mark.parametrize("value", ["Agg", "pdf", "TkAgg", ""])
def test_a_named_backend_is_left_alone(value):
    environ = {"MPLBACKEND": value}
    assert replace_unloadable_inherited_mplbackend(environ) is None
    assert environ["MPLBACKEND"] == value


def test_an_unset_backend_stays_unset():
    environ: dict[str, str] = {}
    assert replace_unloadable_inherited_mplbackend(environ) is None
    assert "MPLBACKEND" not in environ


def test_a_second_call_changes_nothing():
    environ = {"MPLBACKEND": _MISSING}
    replace_unloadable_inherited_mplbackend(environ)
    assert replace_unloadable_inherited_mplbackend(environ) is None
    assert environ["MPLBACKEND"] == "Agg"


def test_main_applies_it_before_running_the_command(tmp_path, monkeypatch):
    from dock2md.cli import main

    monkeypatch.setenv("MPLBACKEND", _MISSING)
    monkeypatch.setattr(sys, "argv", ["dock2md", "md", "progress", str(tmp_path)])  # no sim/: exits 1
    assert main() == 1
    assert os.environ["MPLBACKEND"] == "Agg"


_PROGRAM = """
import sys
if sys.argv[1] == "install":
    from dock2md.matplotlib_environment import replace_unloadable_inherited_mplbackend as r; r()
import matplotlib
print(matplotlib.get_backend())
"""


def _import_matplotlib_under_the_inline_backend(mode: str) -> subprocess.CompletedProcess:
    src = str(Path(dock2md.__file__).resolve().parents[1])  # this tree's own source, not the editable pointer
    env = dict(os.environ, MPLBACKEND=_INLINE, PYTHONPATH=src)
    return subprocess.run([sys.executable, "-c", _PROGRAM, mode], env=env, capture_output=True, text=True)


def test_matplotlib_imports_once_applied_where_the_inline_backend_is_missing():
    """End to end against the real library, with a control proving the failure exists here."""

    pytest.importorskip("matplotlib")
    if importlib.util.find_spec("matplotlib_inline") is not None:
        pytest.skip("matplotlib_inline is installed here, so the inherited value is valid and nothing fails")
    control = _import_matplotlib_under_the_inline_backend("control")
    assert control.returncode != 0
    assert "is not a valid value for backend" in control.stderr
    fixed = _import_matplotlib_under_the_inline_backend("install")
    assert fixed.returncode == 0, fixed.stderr
    assert fixed.stdout.strip().lower() == "agg"
