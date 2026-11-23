"""DD-399: `dock2md_version` is the version of the source tree that runs.

It was read from the installed distribution's metadata, which names whatever
tree was last `pip install -e`'d. A worktree imported through PYTHONPATH (0.3.0)
then wrote the canonical checkout's version (0.2.0) into every run manifest,
PROVENANCE.md, CITATION.txt and dataset card (EV-BENCH-267).
"""

import tomllib
from pathlib import Path

import pytest

from dock2md import constants
from dock2md.constants import VERSION, _running_tree_version

REPO = Path(__file__).resolve().parents[2]


def _tree(tmp_path, pyproject):
    module = tmp_path / "src" / "dock2md" / "constants.py"
    module.parent.mkdir(parents=True)
    module.write_text("")
    if pyproject is not None:
        (tmp_path / "pyproject.toml").write_text(pyproject)
    return module


def test_version_is_the_running_trees_own():
    imported_from = Path(constants.__file__).resolve()
    if imported_from != REPO / "src" / "dock2md" / "constants.py":
        pytest.skip(f"dock2md imported from {imported_from}, not from this checkout")
    declared = tomllib.loads((REPO / "pyproject.toml").read_text())["project"]["version"]
    assert VERSION == declared


def test_a_src_layout_checkout_supplies_its_pyproject_version(tmp_path):
    module = _tree(tmp_path, '[project]\nname = "dock2md"\nversion = "9.9.9"\n')
    assert _running_tree_version(module) == "9.9.9"


@pytest.mark.parametrize("pyproject", [
    None,                                              # no pyproject.toml (an installed wheel)
    '[project]\nname = "other"\nversion = "1.0"\n',    # someone else's project
    '[project]\nname = "dock2md"\n',                   # no version
    "not = [valid toml",                               # unreadable
])
def test_anything_else_falls_back_to_the_installed_metadata(tmp_path, pyproject):
    assert _running_tree_version(_tree(tmp_path, pyproject)) is None


def test_a_module_outside_a_src_layout_is_not_a_checkout(tmp_path):
    module = tmp_path / "site-packages" / "dock2md" / "constants.py"
    module.parent.mkdir(parents=True)
    module.write_text("")
    (tmp_path / "pyproject.toml").write_text('[project]\nname = "dock2md"\nversion = "9.9.9"\n')
    assert _running_tree_version(module) is None
