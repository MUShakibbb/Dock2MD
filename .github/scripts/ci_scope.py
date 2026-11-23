"""
Test scope for the fast CI job: the whole fast suite, or only the tests that
read documentation.

A change that touches nothing but documentation cannot alter what the package
does. The only thing it can break is a test that opens a docs file (DD heading
format, ledger size limit, every CLI flag named in USAGE). Those tests take
seconds; the full fast suite takes about nine minutes on four cores of the
owner's machine. This script decides which of the two a change needs.

    ci_scope.py <base-sha>     prints `docs` or `full`
    ci_scope.py --doc-tests    prints the doc-reading test files, space-separated

`<base-sha>` is the commit the change is measured from: the pull request's base
for a pull_request event, `github.event.before` for a push to main.

Conservative by construction. `docs` is printed only when EVERY changed path is
documentation and none is under a directory the suite depends on; a rename is
reported under both its names (`--no-renames`), so moving a source file into
docs/ is still a source change. Any error, an empty change set or an unknown
shape prints `full`: the failure mode is a slow run, never a skipped one.

Stdlib only: the runner's `python3` is conda base without PyYAML (see
ci_content_key.py for the failure that taught this).

DOC_READING_TESTS is pinned by tests/unit/test_ci_scope.py against the scanner
in tests/unit/test_ci_docs_paths_cover_test_reads.py, so a test that starts
reading a docs file cannot be left out of the docs-only run.
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ci_content_key import ALWAYS_KEYED  # noqa: E402  (shares the key script's list)

# Every test module that opens a docs file, plus the CI pins themselves. Two
# of them (test_admet_backend, test_dd386_distribution_contents) build the
# path in a loop or parametrised variable, which the AST scanner cannot see:
# tests/unit/test_ci_scope.py sweeps string constants to catch that class.
DOC_READING_TESTS = (
    "tests/unit/test_ci_content_key.py",
    "tests/unit/test_ci_docs_paths_cover_test_reads.py",
    "tests/unit/test_ci_scope.py",
    "tests/unit/test_admet_backend.py",
    "tests/unit/test_dd386_distribution_contents.py",
    "tests/unit/test_review_batch1_typed_refusals_and_messages.py",
    "tests/unit/test_dd205_interaction_profile.py",
    "tests/unit/test_dd387_docs_name_every_command_and_flag.py",
    "tests/unit/test_dd_status_headings.py",
    "tests/unit/test_colab_notebook_forms.py",
    "tests/unit/test_evidence_ledger_split.py",
    "tests/unit/test_val_g_confirmatory_consistency.py",
    "tests/unit/test_val_g_pilot_consistency.py",
    "tests/unit/test_val_g_stage3_consistency.py",
    "tests/unit/test_validation_f_population_b_consistency.py",
    "tests/unit/test_validation_f_stage2_consistency.py",
    "tests/unit/test_workflow_config.py",
)


def is_docs_only(paths: list[str]) -> bool:
    if not paths:
        return False
    for path in paths:
        if path.startswith(ALWAYS_KEYED):
            return False
        if not (path.startswith(("docs/", "colab/")) or path.endswith(".md")):
            return False
    return True


def changed_files(base: str) -> list[str]:
    raw = subprocess.run(
        ["git", "diff", "--name-only", "--no-renames", "-z", base, "HEAD"],
        check=True, capture_output=True,
    ).stdout.decode("utf-8")
    return [path for path in raw.split("\0") if path]


def main(argv: list[str]) -> int:
    if argv[1:] == ["--doc-tests"]:
        print(" ".join(DOC_READING_TESTS))
        return 0
    scope = "full"
    try:
        if len(argv) == 2 and is_docs_only(changed_files(argv[1])):
            scope = "docs"
    except Exception:  # noqa: BLE001 -- fail open: any problem means run everything
        scope = "full"
    print(scope)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
