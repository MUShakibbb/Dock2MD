"""
T-class finding of the 0142946 qualification (P-05): 17 tests failed when the
suite ran from any directory but the repository root, because three files read
`Path("validation/data/...")`, `Path("docs/...")` and `Path("tests/fixtures/...")`
relative to the working directory. A test that depends on where it was started
fails for the wrong reason (and silently skips elsewhere); these read from the
file's own location.
"""

from __future__ import annotations

import re
from pathlib import Path

_TESTS = Path(__file__).resolve().parents[1]

# A path literal that starts at a repository top-level directory and is handed to
# Path()/open() directly, so it resolves against the cwd.
_CWD_RELATIVE = re.compile(
    r"""(?:Path|open)\(\s*['"](?:tests|validation|docs|src|examples|experiments)/"""
)


def test_no_test_reads_a_repository_path_relative_to_the_working_directory():
    offenders = []
    for path in sorted(_TESTS.rglob("*.py")):
        if "fixtures" in path.parts or path == Path(__file__).resolve():
            continue
        for number, line in enumerate(path.read_text(encoding="utf-8").splitlines(), start=1):
            if line.lstrip().startswith("#") or "`" in line:
                continue  # a comment, or prose that quotes the pattern
            if _CWD_RELATIVE.search(line):
                offenders.append(f"{path.relative_to(_TESTS.parent)}:{number}: {line.strip()[:100]}")
    assert not offenders, "cwd-relative repository paths:\n" + "\n".join(offenders)
