"""
.github/scripts/ci_content_key.py decides whether CI may reuse an earlier pass.
A key that ignores a file the suite reads would let a broken change merge on a
stale green, so the cases that matter are pinned here.
"""

from __future__ import annotations

import importlib.util
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent.parent
_spec = importlib.util.spec_from_file_location(
    "ci_content_key", REPO / ".github" / "scripts" / "ci_content_key.py"
)
ck = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(ck)

PATTERNS = ck.load_patterns()

BASE = {
    "src/dock2md/a.py": "1",
    "tests/unit/test_a.py": "2",
    "docs/USAGE.md": "3",
    "docs/ROADMAP.md": "4",
    "README.md": "5",
    "CHANGELOG.md": "6",
    "colab/dock2md.ipynb": "7",
    "docs/decisions/DESIGN_DECISIONS_part7.md": "8",
}


def _key(files: dict[str, str]) -> str:
    return ck.content_key([("100644", sha, path) for path, sha in files.items()], PATTERNS)


def test_parser_without_pyyaml_agrees_with_pyyaml():
    """The runner's python3 has no PyYAML, so the script parses the list by
    hand; this is the only place the two are compared."""

    import yaml

    doc = yaml.safe_load((REPO / ".github" / "workflows" / "tests.yml").read_text(encoding="utf-8"))
    on = doc.get("on", doc.get(True))
    assert PATTERNS == list(on["pull_request"]["paths"])


def test_script_imports_nothing_outside_the_standard_library():
    source = (REPO / ".github" / "scripts" / "ci_content_key.py").read_text(encoding="utf-8")
    assert "import yaml" not in source


def test_package_data_markdown_is_keyed_although_md_is_excluded_from_the_trigger():
    """src/dock2md/templates/README.md is shipped and read; `!**.md` alone drops it."""

    files = dict(BASE, **{"src/dock2md/templates/README.md": "a"})
    assert _key(dict(files, **{"src/dock2md/templates/README.md": "b"})) != _key(files)


def test_docs_only_edits_do_not_change_the_key():
    edited = dict(BASE, **{"docs/ROADMAP.md": "x", "colab/dock2md.ipynb": "w"})
    assert _key(edited) == _key(BASE)


def test_source_and_test_edits_change_the_key():
    assert _key(dict(BASE, **{"src/dock2md/a.py": "x"})) != _key(BASE)
    assert _key(dict(BASE, **{"tests/unit/test_a.py": "x"})) != _key(BASE)


def test_docs_that_tests_read_change_the_key():
    assert _key(dict(BASE, **{"docs/USAGE.md": "x"})) != _key(BASE)
    assert _key(dict(BASE, **{"docs/decisions/DESIGN_DECISIONS_part7.md": "x"})) != _key(BASE)
    # tests/unit/test_dd386_distribution_contents.py reads these (DD-467).
    assert _key(dict(BASE, **{"README.md": "x"})) != _key(BASE)
    assert _key(dict(BASE, **{"CHANGELOG.md": "x"})) != _key(BASE)


def test_workflow_and_script_are_inside_the_key():
    files = dict(BASE, **{".github/workflows/tests.yml": "a", ".github/scripts/ci_content_key.py": "b"})
    assert _key(dict(files, **{".github/workflows/tests.yml": "c"})) != _key(files)
    assert _key(dict(files, **{".github/scripts/ci_content_key.py": "c"})) != _key(files)


def test_every_doc_the_suite_reads_is_relevant():
    """Tied to the guard test's own list of files tests open, so the two
    cannot drift: if a test-read doc fell out of the filter, no pass could be
    reused for it, and CI would also stop running for docs-only PRs."""

    spec = importlib.util.spec_from_file_location(
        "guard", REPO / "tests" / "unit" / "test_ci_docs_paths_cover_test_reads.py"
    )
    guard = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(guard)
    for path in guard.KNOWN_TEST_READ_DOCS:
        assert ck.is_relevant(path, PATTERNS), path
