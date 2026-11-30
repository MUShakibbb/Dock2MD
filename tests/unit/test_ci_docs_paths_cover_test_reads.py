"""
test_ci_docs_paths_cover_test_reads.py

CI gate pin: `pull_request` in `.github/workflows/tests.yml` skips the
self-hosted runner for pure-docs PRs (`!docs/**`, `!**.md`) — but several
tests OPEN docs files and assert on their content. A docs-only PR touching
one of those files would skip CI and break `main`.

This test fails if any `tests/**/*.py` module opens a repo file that the
`pull_request` path filter would skip. When it fails, either re-include the
file in the workflow's `paths:` list or stop reading it in tests.

Scanner scope: repo-root `/`-joined path expressions and `Path("docs/...")`
calls whose value flows into `read_text`/`read_bytes`/`open`/`safe_load`.
String mentions in docstrings, comments, assertion messages and YAML
`"source"` fields are NOT reads and are ignored. If a new read idiom
appears (e.g. `os.path.join`), extend the scanner — the known-routes
assertion below fails loudly instead of passing vacuously.
"""

from __future__ import annotations

import ast
import fnmatch
from pathlib import Path

import yaml

REPO = Path(__file__).resolve().parent.parent.parent
WORKFLOW = REPO / ".github" / "workflows" / "tests.yml"

READ_ATTRS = {"read_text", "read_bytes"}
READ_FUNCS = {"open", "safe_load", "load", "loads"}
# Methods whose receiver is a docs DIRECTORY and whose argument is a glob;
# the read is every file that glob matches. The split DD ledger is opened
# this way (`(REPO / "docs" / "decisions").glob("DESIGN_DECISIONS_part*.md")`),
# and a scanner that only understood literal paths would see none of those
# files -- so it would wave through exactly the CI-skipping case this guard
# exists to prevent.
READ_GLOBS = {"glob", "rglob"}
REPO_BASES = {"repo", "REPO", "REPO_ROOT", "ROOT"}

# Files known to be test-read on the day this guard was written. Pins the
# scanner itself: if a refactor changes how tests open these, the scanner
# must be extended, not silently blind.
KNOWN_TEST_READ_DOCS = {
    "docs/USAGE.md",
    "docs/BENCHMARK_DESIGN.md",
    "docs/DESIGN_DECISIONS.md",
    "docs/decisions/DESIGN_DECISIONS_part1.md",
    "docs/decisions/DESIGN_DECISIONS_part6.md",
    "docs/EVIDENCE_LEDGER.md",
    "docs/evidence/EVIDENCE_LEDGER_part1.md",
    "docs/evidence/EVIDENCE_LEDGER_part4.md",
    "docs/examples/workflow_legacy_v1.yaml",
    "Dock2MD Command Reference.md",
}


def _segments(node: ast.AST) -> list[str | None] | None:
    """Flatten a `/`-joined path expression into string segments.

    Returns None if the node is not a `/` chain or `Path(...)` call.
    Non-constant parts become None (e.g. `__file__`, names, calls).
    """
    if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Div):
        left = _segments(node.left)
        right = _segments(node.right)
        if right is None:
            return None
        if left is None:
            # Non-literal root (`repo`, `REPO_ROOT`, `Path(__file__).parent…`):
            # a placeholder — the literal segments still resolve the path.
            left = [None]
        return left + right
    if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == "Path":
        if len(node.args) == 1 and isinstance(node.args[0], ast.Constant):
            value = node.args[0].value
            if isinstance(value, str):
                return [value]
        return None
    if isinstance(node, ast.Constant) and isinstance(node.value, str):
        return [node.value]
    return None


def _docs_path_from_segments(segments: list[str | None]) -> str | None:
    """Resolve a segment list to a repo-relative docs/md path, or None."""
    strs = [s for s in segments if isinstance(s, str)]
    for i, seg in enumerate(strs):
        if "docs/" in seg:
            path = seg[seg.index("docs/"):]
            for part in strs[i + 1:]:
                if "docs/" in part:
                    continue
                path = path.rstrip("/") + "/" + part.lstrip("/")
            return path
    if "docs" in strs:
        idx = strs.index("docs")
        rest = [s for s in strs[idx + 1:] if isinstance(s, str)]
        if rest:
            return "docs/" + "/".join(s.strip("/") for s in rest)
        return None
    # Bare root-level markdown (e.g. `repo / "Dock2MD Command Reference.md"`):
    # only when the chain is rooted at the repo, never tmp_path.
    md_segs = [s for s in strs if s.endswith(".md")]
    if len(md_segs) == 1 and len(strs) == 1:
        return None  # bare literal, resolved by caller context only
    return None


def _chain_root_is_repo(node: ast.AST) -> bool:
    """Root `.md` chains only count when rooted at the repo, never tmp dirs."""
    while isinstance(node, ast.BinOp) and isinstance(node.op, ast.Div):
        node = node.left
    if isinstance(node, ast.Name):
        return node.id in REPO_BASES
    return "__file__" in ast.dump(node)


def _expr_docs_path(node: ast.AST) -> str | None:
    """Return the repo docs/md path an expression builds, or None."""
    if isinstance(node, ast.Constant) and isinstance(node.value, str):
        value = node.value
        if "docs/" in value and "\n" not in value:
            candidate = value[value.index("docs/"):].strip()
            if candidate and " " not in candidate and len(candidate) < 200:
                return candidate
        return None
    segments = _segments(node)
    if segments is None:
        return None
    strs = [s for s in segments if isinstance(s, str)]
    if any("docs/" in s or s == "docs" for s in strs):
        return _docs_path_from_segments(segments)
    md_segs = [s for s in strs if s.endswith(".md")]
    if len(md_segs) == 1 and _chain_root_is_repo(node):
        # tmp_path-rooted chains are excluded by the repo-root check above:
        # `tmp_path` contains "path", so _chain_root_is_repo is False there.
        return md_segs[0]
    return None


def _expr_docs_dir(node: ast.AST) -> str | None:
    """A repo-relative docs DIRECTORY an expression builds, or None.

    The file-shaped `_expr_docs_path` is not reusable here: it resolves a
    leaf filename, and a glob receiver has no leaf. This resolves the
    directory prefix only, so `REPO / "docs" / "decisions"` -> "docs/decisions".
    """
    if isinstance(node, ast.Constant) and isinstance(node.value, str):
        value = node.value
        if value.startswith("docs/") and value.endswith("/"):
            return value.rstrip("/")
        return None
    segments = _segments(node)
    if segments is None:
        return None
    strs = [s for s in segments if isinstance(s, str)]
    return _docs_path_from_segments(strs)


def _receiver_aliases(tree: ast.AST, receiver: ast.AST) -> list[ast.AST]:
    """Values bound to the name a glob receiver refers to, if any."""
    if not isinstance(receiver, ast.Name):
        return []
    out: list[ast.AST] = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Assign) and any(
            isinstance(t, ast.Name) and t.id == receiver.id for t in node.targets
        ):
            out.append(node.value)
        elif isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name):
            if node.target.id == receiver.id and node.value is not None:
                out.append(node.value)
    return out


def _test_read_docs_paths(source: str) -> set[str]:
    """All repo docs/md files a test module actually opens for reading."""
    tree = ast.parse(source)
    docs_vars: set[str] = set()  # names bound to a docs-path expression
    for node in ast.walk(tree):
        if isinstance(node, ast.Assign):
            path = _expr_docs_path(node.value)
            if path is not None:
                for target in node.targets:
                    if isinstance(target, ast.Name):
                        docs_vars.add(target.id)
        elif isinstance(node, ast.AnnAssign) and node.value is not None:
            path = _expr_docs_path(node.value)
            if path is not None and isinstance(node.target, ast.Name):
                docs_vars.add(node.target.id)

    found: set[str] = set()

    for node in ast.walk(tree):
        if not isinstance(node, ast.Call):
            continue
        func = node.func

        if isinstance(func, ast.Attribute) and func.attr in READ_GLOBS:
            # `(REPO / "docs" / "decisions").glob("part*.md")` -- resolve the
            # receiver to a docs DIRECTORY, then expand the glob against the
            # real filesystem so the matches are named individually. A glob
            # that matches nothing is reported by the known-routes assertion
            # rather than silently contributing nothing.
            if node.args and isinstance(node.args[0], ast.Constant):
                pattern = node.args[0].value
                if isinstance(pattern, str):
                    for base in (func.value, *_receiver_aliases(tree, func.value)):
                        directory = _expr_docs_dir(base)
                        if directory is None:
                            continue
                        matches = sorted(
                            REPO.joinpath(directory).glob(pattern)
                            if func.attr == "glob"
                            else REPO.joinpath(directory).rglob(pattern)
                        )
                        if matches:
                            for m in matches:
                                if m.is_file():
                                    found.add(m.relative_to(REPO).as_posix())
                            break

        if isinstance(func, ast.Attribute) and func.attr in READ_ATTRS:
            receiver = func.value
            path = _expr_docs_path(receiver)
            if path is not None:
                found.add(path)
            elif isinstance(receiver, ast.Name) and receiver.id in docs_vars:
                # Recover the literal: re-resolve from the binding site.
                for sub in ast.walk(tree):
                    if isinstance(sub, ast.Assign):
                        if any(isinstance(t, ast.Name) and t.id == receiver.id for t in sub.targets):
                            path = _expr_docs_path(sub.value)
                            if path is not None:
                                found.add(path)
        elif isinstance(func, ast.Name) and func.id in READ_FUNCS:
            for arg in node.args:
                path = _expr_docs_path(arg)
                if path is not None:
                    found.add(path)
                elif isinstance(arg, ast.Name) and arg.id in docs_vars:
                    for sub in ast.walk(tree):
                        if isinstance(sub, ast.Assign):
                            if any(isinstance(t, ast.Name) and t.id == arg.id for t in sub.targets):
                                path = _expr_docs_path(sub.value)
                                if path is not None:
                                    found.add(path)
    return found


def _collect_test_reads() -> dict[str, set[str]]:
    """Map repo-relative docs path -> test modules that open it."""
    readers: dict[str, set[str]] = {}
    for path in sorted((REPO / "tests").rglob("*.py")):
        for doc in _test_read_docs_paths(path.read_text(encoding="utf-8")):
            readers.setdefault(doc, set()).add(path.relative_to(REPO).as_posix())
    return readers


def _workflow_paths() -> tuple[dict, list[str]]:
    config = yaml.safe_load(WORKFLOW.read_text(encoding="utf-8"))
    on = config["on"]
    return on["push"], on["pull_request"]["paths"]


def _is_included(path: str, patterns: list[str]) -> bool:
    """GitHub `paths` last-match-wins evaluation for one changed file."""
    included = False
    for pattern in patterns:
        if pattern.startswith("!"):
            if fnmatch.fnmatchcase(path, pattern[1:]):
                included = False
        elif fnmatch.fnmatchcase(path, pattern):
            included = True
    return included


def test_push_run_has_no_path_filter():
    """The push-to-`main` run is the backstop: it must run unconditionally."""
    push, _ = _workflow_paths()
    assert push.get("paths") is None and push.get("paths-ignore") is None, (
        f"push trigger gained a path filter {push!r}: a docs-only break would "
        "then skip CI on the PR *and* on merge"
    )
    assert push.get("branches") == ["main"]


def test_pull_request_uses_reinclusion_not_blanket_ignore():
    """`pull_request` must not blanket-ignore docs: test-read files re-run CI."""
    config = yaml.safe_load(WORKFLOW.read_text(encoding="utf-8"))
    pr = config["on"]["pull_request"]
    assert "paths-ignore" not in pr, (
        "paths-ignore cannot re-include files; use `paths:` with `!` negations "
        "followed by positive re-includes"
    )
    patterns = pr["paths"]
    assert patterns[0] == "**"
    assert any(p.startswith("!") for p in patterns[1:])


def test_scanner_sees_known_test_read_docs():
    """The scanner must detect today's read idioms, not pass vacuously."""
    readers = _collect_test_reads()
    missing = KNOWN_TEST_READ_DOCS - set(readers)
    assert not missing, (
        f"scanner failed to detect test reads of {sorted(missing)}: extend "
        "_expr_docs_path/_test_read_docs_paths to the new read idiom"
    )


def test_ci_runs_when_a_test_read_docs_file_changes():
    """Every test-opened docs/md file must re-trigger PR CI."""
    _, patterns = _workflow_paths()
    readers = _collect_test_reads()
    uncovered = {
        doc: sorted(mods)
        for doc, mods in readers.items()
        if not _is_included(doc, patterns)
    }
    assert not uncovered, (
        "these test-read files would skip PR CI: "
        + "; ".join(f"{doc} (read by {', '.join(mods)})" for doc, mods in sorted(uncovered.items()))
        + " — re-include them in `.github/workflows/tests.yml` pull_request paths"
    )
