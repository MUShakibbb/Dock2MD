"""
F-P1..F-P3 on the real artifact: build the wheel and read what it carries.

`test_dd386_distribution_contents.py` pins the inputs; this builds the wheel
from a copy of the source (a setuptools build writes into the tree) and checks
the templates, the MDP templates and the licence files are inside it.
"""

from __future__ import annotations

import shutil
import subprocess
import sys
import zipfile
from pathlib import Path

import pytest

_ROOT = Path(__file__).resolve().parents[2]


@pytest.mark.slow
def test_the_built_wheel_carries_templates_mdp_and_licences(tmp_path):
    if not (_ROOT / "pyproject.toml").is_file():
        pytest.skip("no source tree beside the tests")
    pytest.importorskip("setuptools")
    pytest.importorskip("wheel")
    src = tmp_path / "src_copy"
    shutil.copytree(
        _ROOT, src,
        ignore=shutil.ignore_patterns(".git", "tests", "docs", "examples", "validation", "experiments", "colab", "*.pyc", "__pycache__", "*.egg-info", "build", "dist"),
    )
    out = tmp_path / "wheels"
    proc = subprocess.run(
        [sys.executable, "-m", "pip", "wheel", ".", "--no-deps", "--no-build-isolation", "-w", str(out), "-q"],
        cwd=src, capture_output=True, text=True,
    )
    # Isolation is off and nothing is downloaded, so a failed build is a packaging
    # error to report, not an environment limit to skip over.
    assert proc.returncode == 0, proc.stderr[-1500:]
    wheel = next(out.glob("dock2md-*.whl"))
    names = zipfile.ZipFile(wheel).namelist()
    for template in ("md_standard", "md_charmm", "md_apo", "md_batch"):
        assert f"dock2md/templates/{template}.yaml" in names, template
    for stage in ("em", "nvt", "npt", "production"):
        assert f"dock2md/resources/mdp/{stage}.mdp.j2" in names, stage
    assert any(n.endswith("licenses/LICENSE") for n in names)
    assert any(n.endswith("licenses/THIRD_PARTY_LICENSES.md") for n in names)
