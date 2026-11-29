"""
DD-333: PLIP's own INFO logging must not reach a Dock2MD user.

PLIP logs its internals at INFO -- "PDB structure successfully read",
"analyzing one ligand", "binding site atoms in vicinity (7.5 A max.
dist: 96)", "protonated structure written to <path>" and so on. `main()`
configures `logging.basicConfig(level=logging.INFO)`, so all of it came
through on `interactions`, `screen` and `run`: measured on one compound,
eight PLIP lines against five of Dock2MD's own, which is ~4000 lines of
third-party internals on a 500-compound screen.

`md_run_orchestrator` has suppressed this since DD-068, but scoped it to
the MD workflow on the stated grounds that the verbosity was "specific to
the MD workflow's own real verbosity, not a blanket policy for every
Dock2MD command". That premise was wrong -- the verbosity is PLIP's, and
every PLIP caller leaks it at the same rate -- so the suppression now
lives on the PLIP call boundary instead.

One of the suppressed lines also named a file inside the
`TemporaryDirectory` the run deletes on exit, so Dock2MD reported writing
a file that did not exist by the time anyone could look for it (and whose
random name made two identical runs un-diffable).
"""

from __future__ import annotations

import logging
import subprocess
import sys
from pathlib import Path

import pytest

from dock2md.plip_runner import (
    PLIPRunner, _quiet_plip_logging_once, reset_plip_environment_cache,
)

_REPO_ROOT = Path(__file__).resolve().parents[2]
FIXTURE = _REPO_ROOT / "tests" / "fixtures" / "cid3152"

# The exact strings PLIP emits, traced to plip/structure/preparation.py.
PLIP_INTERNAL_LINES = (
    "PDB structure successfully read",
    "protonated structure written to",
    "analyzing one ligand",
    "binding site atoms in vicinity",
    "ligand interacts with",
)


@pytest.fixture(autouse=True)
def _restore_plip_log_level():
    """This raises a level on a logger shared by the whole process."""

    plip_logger = logging.getLogger("plip")
    previous = plip_logger.level
    reset_plip_environment_cache()
    yield
    plip_logger.setLevel(previous)
    reset_plip_environment_cache()


def test_quieting_raises_plips_logger_to_warning():
    logging.getLogger("plip").setLevel(logging.INFO)
    _quiet_plip_logging_once()
    assert logging.getLogger("plip").level == logging.WARNING


def test_quieting_is_idempotent_and_latched():
    """A screen calls `analyze()` thousands of times; this must not be
    thousands of `setLevel` calls, and a caller that deliberately lowers
    the level afterwards is not fought over on every subsequent call."""

    _quiet_plip_logging_once()
    logging.getLogger("plip").setLevel(logging.INFO)
    _quiet_plip_logging_once()  # latched -- does not re-apply
    assert logging.getLogger("plip").level == logging.INFO


def test_reset_clears_the_latch():
    _quiet_plip_logging_once()
    reset_plip_environment_cache()
    logging.getLogger("plip").setLevel(logging.INFO)
    _quiet_plip_logging_once()
    assert logging.getLogger("plip").level == logging.WARNING


def test_a_real_analyze_quiets_plip(tmp_path):
    """Through the real `PLIPRunner`, not the helper in isolation."""

    logging.getLogger("plip").setLevel(logging.INFO)
    PLIPRunner(tmp_path).analyze(FIXTURE / "receptor_with_ligand.pdb")
    assert logging.getLogger("plip").level == logging.WARNING


def test_real_interactions_run_emits_no_plip_internals(tmp_path):
    """The defect as a user sees it: a real run through the real CLI."""

    in_dir = tmp_path / "in"
    in_dir.mkdir()
    (in_dir / "complex.pdb").write_bytes(
        (FIXTURE / "receptor_with_ligand.pdb").read_bytes()
    )

    env = {
        "PYTHONPATH": str(_REPO_ROOT / "src"),
        "PATH": __import__("os").environ["PATH"],
        "HOME": __import__("os").environ.get("HOME", str(tmp_path)),
    }
    for _k in ("SYSTEMROOT", "WINDIR", "TEMP", "TMP", "USERPROFILE", "CONDA_PREFIX"):
        if _k in __import__("os").environ:
            env[_k] = __import__("os").environ[_k]
    proc = subprocess.run(
        [sys.executable, "-m", "dock2md", "interactions",
         "--complex-dir", str(in_dir),
         "--output", str(tmp_path / "i.csv"), "--overwrite"],
        capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=900,
        env=env,
    )
    assert proc.returncode == 0, proc.stderr[-2000:]

    combined = proc.stdout + proc.stderr
    leaked = [line for line in PLIP_INTERNAL_LINES if line in combined]
    assert leaked == [], f"PLIP internals reached the user: {leaked}"

    # Dock2MD's own reporting is untouched -- this is a noise fix, not a
    # silencing of the result.
    assert "interaction(s) recorded" in combined
