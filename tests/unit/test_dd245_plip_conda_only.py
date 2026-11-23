"""
DD-245: PLIP and Open Babel are conda-only -- never declared in pip
metadata.

plip's own metadata requires `openbabel`, and conda-forge's `openbabel`
registers no pip-visible metadata, so ANY extra listing plip made pip
install PyPI's openbabel wheel over the conda one (colab/FINDINGS.md
F-4); PyPI's plip 3.0.0 is sdist-only and its build compiles Open Babel
from source (F-3). These tests keep the pip side free of both and the
conda side pinned exactly, so `pip install -e ".[<profile>]"` on top of
an environment*.yml env can never touch PLIP/Open Babel.
"""

from __future__ import annotations

import re
import tomllib
from pathlib import Path

import pytest
import yaml

REPO = Path(__file__).resolve().parents[2]
_CONDA_ONLY = ("plip", "openbabel")


def _dist_name(requirement: str) -> str:
    return re.split(r"[\s\[<>=!~;]", requirement.strip(), maxsplit=1)[0].lower()


def test_no_pip_metadata_declares_plip_or_openbabel():
    project = tomllib.loads((REPO / "pyproject.toml").read_text(encoding="utf-8"))["project"]
    declared = {"dependencies": project["dependencies"], **project["optional-dependencies"]}
    for group, requirements in declared.items():
        names = {_dist_name(r) for r in requirements}
        assert not names & set(_CONDA_ONLY), f"{group} declares {names & set(_CONDA_ONLY)}"


@pytest.mark.parametrize("env_file", [
    "environment.yml", "environment-docking.yml",
    "environment-md-gromacs.yml", "environment-md-openmm.yml",
])
def test_profile_env_files_pin_plip_and_openbabel_via_conda(env_file):
    doc = yaml.safe_load((REPO / env_file).read_text(encoding="utf-8"))
    conda_deps = [d for d in doc["dependencies"] if isinstance(d, str)]
    pip_deps = next((d["pip"] for d in doc["dependencies"] if isinstance(d, dict)), [])
    assert "plip=3.0.0" in conda_deps
    assert "openbabel=3.1.1" in conda_deps
    assert not {_dist_name(r) for r in pip_deps} & set(_CONDA_ONLY)
