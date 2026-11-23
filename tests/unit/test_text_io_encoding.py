"""
Every text-mode read/write in src/dock2md names its encoding (issue #203).

Without encoding=, Python uses the locale's preferred encoding, so the same
chemistry or topology file can be read differently on another machine. This
scans the package's AST for open()/Path.open()/read_text()/write_text() calls
in text mode that omit encoding=.
"""
import ast
from pathlib import Path

import dock2md

PACKAGE = Path(dock2md.__file__).resolve().parent

# MD Protocol v1 is frozen (CLAUDE.md §5): restraint_generation.py may not be
# edited without sign-off, so its six calls are reported by #203, not fixed.
FROZEN = {"restraint_generation.py"}

_BINARY_DEFAULT_MODULES = {"gzip", "bz2", "lzma"}
_NOT_FILE_OPENS = {"tarfile", "zipfile", "webbrowser", "os"}


def _mode(call: ast.Call) -> str | None:
    f = call.func
    args = call.args[1:] if isinstance(f, ast.Name) else call.args[:1]
    mode = next((a.value for a in args if isinstance(a, ast.Constant) and isinstance(a.value, str)), None)
    for k in call.keywords:
        if k.arg == "mode" and isinstance(k.value, ast.Constant):
            mode = k.value.value
    return mode


def _missing_encoding(path: Path) -> list[str]:
    hits = []
    for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
        if not isinstance(node, ast.Call):
            continue
        f = node.func
        name = f.attr if isinstance(f, ast.Attribute) else getattr(f, "id", None)
        if name not in ("open", "read_text", "write_text"):
            continue
        if any(k.arg == "encoding" for k in node.keywords):
            continue
        # A positional read_text() argument is Path.read_text's encoding, or
        # importlib.metadata's Distribution.read_text(filename), which the
        # stdlib always reads as UTF-8 -- locale-independent either way.
        if name == "read_text" and node.args:
            continue
        if name == "open":
            owner = f.value.id if isinstance(f, ast.Attribute) and isinstance(f.value, ast.Name) else None
            if owner in _NOT_FILE_OPENS:
                continue
            mode = _mode(node)
            if mode and "b" in mode:
                continue
            if mode is None and owner in _BINARY_DEFAULT_MODULES:
                continue
        hits.append(f"{path.relative_to(PACKAGE)}:{node.lineno}: {name}()")
    return hits


def test_every_text_io_call_names_its_encoding():
    missing = [
        hit
        for path in sorted(PACKAGE.rglob("*.py"))
        if path.name not in FROZEN
        for hit in _missing_encoding(path)
    ]
    assert not missing, "text I/O without encoding= (#203):\n" + "\n".join(missing)


def test_the_frozen_exemption_is_still_needed():
    # When restraint_generation.py is unfrozen and fixed, drop it from FROZEN.
    assert _missing_encoding(PACKAGE / "restraint_generation.py"), "remove restraint_generation.py from FROZEN"
