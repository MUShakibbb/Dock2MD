"""
DD-337: a bad `md batch` config is a message, not a traceback.

`BatchConfigError` derived from `ValueError`, so `main()`'s DD-060B
handler -- which reports a `Dock2MDError` as one clean line and keeps
tracebacks for genuinely unexpected failures -- did not recognize it.
Every ordinary bad batch config exited through the `except Exception`
branch with a full stack: eight frames above an error message that was
already complete and actionable.

That is DD-332's failure mode one level up, and the same command
contradicted itself -- `MDWorkflowConfigError`, which `md_batch_config`
lets through unchanged from a referenced `md_setup`, has been a
`Dock2MDError` all along, so the two halves of one `md batch` invocation
reported the same class of mistake in two different ways.
"""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

import pytest

from dock2md.exceptions import Dock2MDError
from dock2md.md_batch_config import BatchConfigError

_REPO_ROOT = Path(__file__).resolve().parents[2]


def _run(config: Path) -> subprocess.CompletedProcess:
    env = {
        "PYTHONPATH": str(_REPO_ROOT / "src"),
        "PATH": os.environ["PATH"],
        "HOME": os.environ.get("HOME", os.environ.get("USERPROFILE", "/tmp")),
    }
    for key in ("SYSTEMROOT", "WINDIR", "TEMP", "TMP", "USERPROFILE", "CONDA_PREFIX"):
        if key in os.environ:
            env[key] = os.environ[key]
    return subprocess.run(
        [sys.executable, "-m", "dock2md", "md", "batch", str(config)],
        capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=300,
        env=env,
    )


@pytest.fixture
def no_mode_enabled(tmp_path):
    config = tmp_path / "batch.yaml"
    config.write_text(
        "multiple_ligands:\n  enabled: false\nmultiple_simulations:\n  enabled: false\n"
    )
    return config


def test_batch_config_error_is_a_dock2md_error():
    """The one-line cause of the traceback."""

    assert issubclass(BatchConfigError, Dock2MDError)


def test_batch_config_error_is_still_a_value_error():
    """Kept in the bases so anything catching `ValueError` keeps working."""

    assert issubclass(BatchConfigError, ValueError)


def test_a_bad_batch_config_prints_no_traceback(no_mode_enabled):
    """The defect as a user sees it."""

    proc = _run(no_mode_enabled)
    assert proc.returncode == 1
    assert "Traceback" not in proc.stderr, proc.stderr[-2000:]
    assert "md_batch_config.py" not in proc.stderr, "no internal paths"


def test_the_message_survives_intact(no_mode_enabled):
    """Zero information loss: the error was always actionable, it was just
    buried."""

    proc = _run(no_mode_enabled)
    assert "No batch mode is enabled" in proc.stderr
    assert "multiple_ligands" in proc.stderr
    assert "Dock2MD failed:" in proc.stderr, "reported by the DD-060B handler"
