"""
.github/scripts/ci_scope.py decides whether a change may skip the full fast
suite and run only the tests that read docs. A wrong `docs` verdict lets a code
change merge untested, so the cases that matter are pinned here: what counts
as docs-only, that a rename cannot hide a source change, that the doc-reading
test list cannot fall behind the scanner, and that the workflow wires the
verdict the way the script assumes.
"""

from __future__ import annotations

import ast
import importlib.util
import re
import subprocess
from pathlib import Path

import pytest
import yaml

REPO = Path(__file__).resolve().parent.parent.parent


def _load(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


scope = _load("ci_scope", REPO / ".github" / "scripts" / "ci_scope.py")
scanner = _load(
    "docs_read_scanner", REPO / "tests" / "unit" / "test_ci_docs_paths_cover_test_reads.py"
)
WORKFLOW = REPO / ".github" / "workflows" / "tests.yml"


@pytest.mark.parametrize("paths", [
    ["docs/decisions/DESIGN_DECISIONS_part8.md"],
    ["docs/USAGE.md", "docs/DESIGN_DECISIONS.md"],
    ["docs/images/figure.png"],
    ["README.md"],
    ["CHANGELOG.md", "docs/ROADMAP.md"],
    ["colab/dock2md.ipynb", "docs/USAGE.md"],
])
def test_documentation_only_changes_are_docs_scope(paths):
    assert scope.is_docs_only(paths)


@pytest.mark.parametrize("paths", [
    [],                                                  # nothing to classify: run everything
    ["src/dock2md/library_filter.py"],
    ["tests/unit/test_a.py"],
    ["docs/USAGE.md", "src/dock2md/cli/filtering.py"],   # one code file poisons the set
    ["src/dock2md/templates/README.md"],                 # package data, `dock2md init` copies it
    [".github/workflows/tests.yml"],                     # the gate itself
    [".github/scripts/ci_scope.py"],
    ["pyproject.toml"],
    ["environment.yml"],
    ["LICENSE"],
    ["validation/corpus.yaml"],
    ["experiments/VAL-001/notes.md"],
    ["examples/workflow.yaml"],
])
def test_anything_else_is_full_scope(paths):
    assert not scope.is_docs_only(paths)


def _run(cwd: Path, *args: str) -> str:
    import os

    env = {
        "GIT_CONFIG_GLOBAL": os.devnull, "GIT_CONFIG_SYSTEM": os.devnull,
        "GIT_AUTHOR_NAME": "t", "GIT_AUTHOR_EMAIL": "t@t",
        "GIT_COMMITTER_NAME": "t", "GIT_COMMITTER_EMAIL": "t@t",
        "PATH": os.environ["PATH"],
    }
    for key in ("SYSTEMROOT", "WINDIR", "TEMP", "TMP", "USERPROFILE"):
        if key in os.environ:
            env[key] = os.environ[key]
    return subprocess.run(
        ["git", *args], cwd=cwd, check=True, capture_output=True, text=True,
        encoding="utf-8", errors="replace", env=env,
    ).stdout.strip()


def test_a_rename_from_source_into_docs_is_still_a_source_change(tmp_path, monkeypatch):
    _run(tmp_path, "init", "-q", "-b", "main")
    (tmp_path / "src").mkdir()
    (tmp_path / "docs").mkdir()
    (tmp_path / "src" / "a.py").write_text("print('hello world, long enough to rename')\n" * 20)
    _run(tmp_path, "add", ".")
    _run(tmp_path, "commit", "-q", "-m", "base")
    base = _run(tmp_path, "rev-parse", "HEAD")
    _run(tmp_path, "mv", "src/a.py", "docs/a.md")
    _run(tmp_path, "commit", "-q", "-m", "move source into docs")

    monkeypatch.chdir(tmp_path)
    changed = scope.changed_files(base)
    assert "src/a.py" in changed and "docs/a.md" in changed
    assert not scope.is_docs_only(changed)


def test_main_prints_full_when_the_base_cannot_be_resolved(tmp_path, monkeypatch, capsys):
    _run(tmp_path, "init", "-q", "-b", "main")
    monkeypatch.chdir(tmp_path)
    assert scope.main(["ci_scope.py", "0" * 40]) == 0
    assert capsys.readouterr().out.strip() == "full"


def test_doc_tests_option_lists_existing_files(capsys):
    assert scope.main(["ci_scope.py", "--doc-tests"]) == 0
    listed = capsys.readouterr().out.split()
    assert listed == list(scope.DOC_READING_TESTS)
    for name in listed:
        assert (REPO / name).is_file(), name


def test_every_test_that_reads_docs_is_in_the_docs_only_run():
    """The docs-only run exists because only doc-reading tests can be affected.
    A test added later that opens a docs file must be listed, or a docs edit
    could break it and still skip it."""
    readers = {
        path.relative_to(REPO).as_posix()
        for path in (REPO / "tests").rglob("*.py")
        if scanner._test_read_docs_paths(path.read_text(encoding="utf-8"))
    }
    missing = readers - set(scope.DOC_READING_TESTS)
    assert not missing, (
        f"{sorted(missing)} read docs files but are not in DOC_READING_TESTS "
        "(.github/scripts/ci_scope.py)"
    )


# Test modules whose strings name a docs file but do not read it. Each reason
# was checked by reading the test; a new entry needs the same check.
NOT_DOC_READERS = {
    "tests/integration/test_md_cli_contract.py": "negative assertion on stdout",
    "tests/unit/test_dd204_reference_capability.py": "provenance string in a fixture dict",
    "tests/unit/test_interaction_reference.py": "provenance string in a fixture dict",
    "tests/unit/test_project_init.py": "README.md of the packaged project template, not the repo's",
    "tests/unit/test_dd398_built_wheel_contents.py": "slow tier: copies the source and builds a wheel; never in the fast suite",
}
_DOC_NAMES = re.compile(
    r"(^|[\s/\"'])(README\.md|CHANGELOG\.md|THIRD_PARTY_LICENSES\.md|CONTRIBUTING\.md|"
    r"QUICKSTART\.md|Command Reference\.md|AGENTS\.md|ROADMAP\.md|docs/)"
)


def _mentions_a_docs_file(source: str) -> bool:
    """A non-docstring string constant that names a root doc or a docs/ path.
    The AST scanner only follows direct path joins, so a test that builds the
    path in a loop (`for doc in ("README.md", ...)`) is invisible to it."""
    tree = ast.parse(source)
    docstrings = set()
    for node in ast.walk(tree):
        if isinstance(node, (ast.Module, ast.ClassDef, ast.FunctionDef, ast.AsyncFunctionDef)):
            body = node.body
            if body and isinstance(body[0], ast.Expr) and isinstance(body[0].value, ast.Constant):
                docstrings.add(id(body[0].value))
    return any(
        isinstance(node, ast.Constant) and isinstance(node.value, str)
        and id(node) not in docstrings and "\n" not in node.value
        and _DOC_NAMES.search(node.value)
        for node in ast.walk(tree)
    )


def test_a_test_that_names_a_docs_file_is_listed_or_explicitly_not_a_reader():
    unclassified = sorted(
        path.relative_to(REPO).as_posix()
        for path in (REPO / "tests").rglob("*.py")
        if _mentions_a_docs_file(path.read_text(encoding="utf-8"))
        and path.relative_to(REPO).as_posix() not in scope.DOC_READING_TESTS
        and path.relative_to(REPO).as_posix() not in NOT_DOC_READERS
    )
    assert not unclassified, (
        f"{unclassified} name a docs file in a string. If a test reads it, add it to "
        "DOC_READING_TESTS (.github/scripts/ci_scope.py); if not, add it to NOT_DOC_READERS "
        "here with the reason."
    )


def test_the_root_docs_that_tests_read_are_in_the_path_filter():
    patterns = _load("ci_content_key", REPO / ".github" / "scripts" / "ci_content_key.py").load_patterns()
    for name in ("README.md", "CHANGELOG.md", "THIRD_PARTY_LICENSES.md",
                 "docs/INSTALL.md", "docs/QUICKSTART.md", "docs/USAGE.md"):
        assert name in patterns, name


def _steps():
    steps = yaml.safe_load(WORKFLOW.read_text(encoding="utf-8"))["jobs"]["test"]["steps"]
    return {step["name"]: step for step in steps}


def test_workflow_wires_the_scope_verdict():
    steps = _steps()
    scope_step = steps["Decide the test scope"]
    assert scope_step["id"] == "scope"
    assert "ci_scope.py" in scope_step["run"]

    full = steps['Run the fast test suite (excludes "slow")']
    assert full["if"] == "steps.reuse.outputs.hit != 'true' && steps.scope.outputs.scope != 'docs'"
    assert "-m \"not slow\"" in full["run"] and "tests/" in full["run"]

    docs = steps["Run the tests that read docs (docs-only change)"]
    assert docs["if"] == "steps.scope.outputs.scope == 'docs'"
    assert "--doc-tests" in docs["run"]

    # A docs-only run did not run the suite, so it must not leave the marker
    # that stands for "the suite passed on this content".
    record = steps["Record the pass for this content"]
    assert record["if"] == (
        "steps.reuse.outputs.hit != 'true' && steps.reuse.outputs.key != '' "
        "&& steps.scope.outputs.scope != 'docs'"
    )

    # The reuse step is skipped for docs scope and now also runs on a push.
    reuse = steps["Reuse an earlier pass of identical test-relevant content"]
    assert reuse["if"] == "steps.scope.outputs.scope != 'docs'"
    assert "pull_request" not in reuse["if"]
