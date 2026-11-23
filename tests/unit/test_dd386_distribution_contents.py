"""
F-P1..F-P3: what the distributions carry.

The qualification built both from a clean export: the sdist held none of
CHANGELOG, CITATION, THIRD_PARTY_LICENSES, `examples/`, the docs or the
environment files, and two of ~380 test files with no conftest or fixtures; the
wheel's dist-info held LICENSE alone. The build itself is measured by hand (a
setuptools build writes into the source tree); these pin the inputs that decide
the contents.
"""

from __future__ import annotations

import re
import tomllib
from pathlib import Path

_ROOT = Path(__file__).resolve().parents[2]


def _manifest_lines() -> list[str]:
    text = (_ROOT / "MANIFEST.in").read_text(encoding="utf-8")
    return [ln.strip() for ln in text.splitlines() if ln.strip() and not ln.lstrip().startswith("#")]


def test_the_wheel_carries_the_third_party_licence_statement():
    project = tomllib.loads((_ROOT / "pyproject.toml").read_text(encoding="utf-8"))["project"]
    assert project["license-files"] == ["LICENSE", "THIRD_PARTY_LICENSES.md"]
    for name in project["license-files"]:
        assert (_ROOT / name).is_file()


def test_the_sdist_includes_the_top_level_documents_and_environments():
    included = " ".join(ln for ln in _manifest_lines() if ln.startswith("include "))
    for name in ("LICENSE", "README.md", "CHANGELOG.md", "CITATION.cff", "THIRD_PARTY_LICENSES.md", "environment*.yml"):
        assert name in included, name
        if "*" not in name:
            assert (_ROOT / name).is_file()
    assert list(_ROOT.glob("environment*.yml"))


def test_the_sdist_includes_the_examples_the_quickstart_runs():
    assert "graft examples" in _manifest_lines()
    assert (_ROOT / "examples" / "protein-ligand-basic" / "amber" / "project.yaml").is_file()


def test_the_sdist_ships_all_of_the_tests_or_none():
    """Two test files with no conftest read as a suite that is not there."""
    assert "graft tests" in _manifest_lines()
    assert (_ROOT / "tests" / "conftest.py").is_file()


def test_the_docs_that_name_examples_say_the_wheel_lacks_them():
    for doc in ("README.md", "docs/QUICKSTART.md"):
        text = re.sub(r"\s+", " ", (_ROOT / doc).read_text(encoding="utf-8"))
        assert "not in the wheel" in text, doc


def test_the_sdist_leaves_out_example_run_output():
    """`graft` follows the filesystem: a checkout where the examples were run would add ~108 MB."""
    lines = _manifest_lines()
    assert "prune examples/protein-ligand-basic/amber/run_output" in lines
    assert any(ln.startswith("recursive-exclude examples") and "*.xtc" in ln for ln in lines)
