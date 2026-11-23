"""
Tests that read files only a git checkout has are not collected, and are counted
in the pytest header, when the source distribution is the tree under test
(review of 2026-11-12, F9).

The list in `tests/conftest.py` was measured by running the fast tier on a built
sdist (172 failures and 89 errors in 51 modules; 41 of the modules read the
folders at import, so a skip marker would come too late). This pins the
mechanism: every listed module exists, the hooks do nothing in a checkout, and in
a tree without the repo-only folders they leave out exactly the listed modules
and say how many.
"""

from __future__ import annotations

import importlib.util
from pathlib import Path

import pytest

_ROOT = Path(__file__).resolve().parents[2]

# `conftest` is not importable by name under pytest's import mode; load the file.
_spec = importlib.util.spec_from_file_location("suite_conftest", _ROOT / "tests" / "conftest.py")
suite_conftest = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(suite_conftest)


def test_every_listed_module_exists():
    missing = sorted(p for p in suite_conftest.REPO_ONLY_TEST_FILES if not (_ROOT / p).is_file())
    assert not missing, f"listed in tests/conftest.py but not on disk: {missing}"


def test_nothing_is_left_out_in_a_checkout(monkeypatch):
    monkeypatch.setattr(suite_conftest, "_in_a_git_checkout", lambda: True)
    assert suite_conftest.pytest_ignore_collect(_ROOT / "tests/unit/test_ci_scope.py", None) is None
    assert suite_conftest.pytest_report_header(None) is None


def test_without_the_repo_only_folders_only_the_listed_modules_are_left_out(monkeypatch):
    monkeypatch.setattr(suite_conftest, "_in_a_git_checkout", lambda: False)
    assert suite_conftest.pytest_ignore_collect(_ROOT / "tests/unit/test_ci_scope.py", None) is True
    assert suite_conftest.pytest_ignore_collect(_ROOT / "tests/unit/test_repo_only_test_skips.py", None) is None
    header = suite_conftest.pytest_report_header(None)
    assert header.startswith("requires a git checkout: ")
    assert str(len(suite_conftest.REPO_ONLY_TEST_FILES)) in header


@pytest.mark.parametrize("folder", ["validation", "benchmark", "experiments", ".github"])
def test_a_checkout_has_every_repo_only_folder(folder):
    """In a git checkout (`.git` exists) every repo-only folder must be there: if one is moved or
    deleted, this fails rather than the 51 modules quietly dropping out of CI. In the source
    distribution (no `.git`) there is nothing to check."""
    if not (_ROOT / ".git").exists():
        pytest.skip("requires a git checkout: this tree has no .git")
    assert (_ROOT / folder).is_dir(), f"{folder}/ is missing from the checkout; tests/conftest.py relies on it"


def test_a_checkout_is_recognised_by_dot_git_not_by_the_folders(monkeypatch, tmp_path):
    """The old definition (all four folders exist) made the check above unable to fail."""
    monkeypatch.setattr(suite_conftest, "REPO_ROOT", tmp_path)
    assert suite_conftest._in_a_git_checkout() is False
    (tmp_path / ".git").write_text("gitdir: elsewhere\n")  # a worktree has a .git FILE
    assert suite_conftest._in_a_git_checkout() is True
