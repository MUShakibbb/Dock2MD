"""
Content key for the fast CI job.

Prints a SHA-256 over every tracked file that the `pull_request` path filter
in `.github/workflows/tests.yml` would run CI for. Two commits with the same
key have byte-identical test-relevant content, so a pass recorded for one is a
pass for the other: a docs-only follow-up push to a PR (or a merge commit whose
relevant content equals the PR head's) does not need the 6-minute suite again.

Why this is not just the workflow's own `paths:` filter: for a `pull_request`
event GitHub evaluates `paths` against the WHOLE PR diff, not the latest push,
so a PR that already changes code re-runs everything on every later docs edit.

The filter is read from the workflow file rather than copied, so there is one
list to maintain (pinned by tests/unit/test_ci_docs_paths_cover_test_reads.py).
GitHub's rule is applied: patterns are evaluated in order and a later match
overrides an earlier one, `!` negates, `**` crosses `/`, `*` does not.

Fails open: any problem computing the key exits non-zero, and the workflow then
runs the suite. The key covers repository content (object ids), not names or
dates. It does NOT cover the environment: conda resolution of an unpinned
environment.yml, or fixtures outside the repository (/mnt/d), can change a
result without changing the key. Markers therefore expire after 7 days.
"""

from __future__ import annotations

import hashlib
import re
import subprocess
import sys
from pathlib import Path

WORKFLOW = Path(__file__).resolve().parent.parent / "workflows" / "tests.yml"


def _glob_to_regex(pattern: str) -> re.Pattern[str]:
    out = []
    i = 0
    while i < len(pattern):
        if pattern.startswith("**", i):
            out.append(".*")
            i += 2
        elif pattern[i] == "*":
            out.append("[^/]*")
            i += 1
        elif pattern[i] == "?":
            out.append("[^/]")
            i += 1
        else:
            out.append(re.escape(pattern[i]))
            i += 1
    return re.compile("^" + "".join(out) + "$")


def load_patterns(workflow: Path = WORKFLOW) -> list[str]:
    """Read the `pull_request` `paths:` list without PyYAML.

    The runner's `python3` is conda base, which has no PyYAML, and with
    PYTHONNOUSERSITE=1 it cannot borrow one; a PyYAML import here made every
    run fail open, so the marker could never hit. The unit test cross-checks
    this parser against yaml.safe_load.
    """
    patterns: list[str] = []
    in_pr = in_paths = False
    paths_indent = 0
    for line in workflow.read_text(encoding="utf-8").splitlines():
        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            continue
        indent = len(line) - len(line.lstrip())
        if stripped == "pull_request:":
            in_pr, in_paths = True, False
            continue
        if in_pr and stripped == "paths:":
            in_paths, paths_indent = True, indent
            continue
        if in_paths:
            if indent <= paths_indent:
                break
            if stripped.startswith("- "):
                value = stripped[2:].strip()
                if value[:1] in ("'", '"') and value[-1:] == value[:1]:
                    value = value[1:-1]
                patterns.append(value)
    if not patterns:
        raise RuntimeError("no pull_request paths found in the workflow")
    return patterns


# Directories whose every tracked file is keyed whatever the trigger filter
# says: `!**.md` would otherwise drop package data such as
# src/dock2md/templates/README.md, which `dock2md init` copies and a test
# reads. The key may be stricter than the trigger, never looser.
ALWAYS_KEYED = ("src/", "tests/", "examples/", "benchmark/", "validation/", "experiments/", ".github/")


def is_relevant(path: str, patterns: list[str]) -> bool:
    if path.startswith(ALWAYS_KEYED):
        return True
    relevant = False
    for pattern in patterns:
        negate = pattern.startswith("!")
        if _glob_to_regex(pattern[1:] if negate else pattern).match(path):
            relevant = not negate
    return relevant


def content_key(entries: list[tuple[str, str, str]], patterns: list[str]) -> str:
    """`entries` are (mode, object-sha, path) as printed by `git ls-files -s`."""
    digest = hashlib.sha256()
    for mode, sha, path in sorted(entries, key=lambda e: e[2]):
        if is_relevant(path, patterns):
            digest.update(f"{mode} {sha} {path}\n".encode("utf-8"))
    return digest.hexdigest()


def tracked_entries() -> list[tuple[str, str, str]]:
    raw = subprocess.run(
        ["git", "ls-files", "-s", "-z"], check=True, capture_output=True
    ).stdout.decode("utf-8")
    entries = []
    for record in filter(None, raw.split("\0")):
        meta, path = record.split("\t", 1)
        mode, sha, _stage = meta.split(" ")
        entries.append((mode, sha, path))
    return entries


def main() -> int:
    patterns = load_patterns()
    entries = tracked_entries()
    if not entries:
        return 1
    print(content_key(entries, patterns))
    return 0


if __name__ == "__main__":
    sys.exit(main())
