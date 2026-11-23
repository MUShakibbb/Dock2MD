"""
F-D1: the documentation drifted from the live `--help`.

The qualification diffed the CLI against the two user-facing references and
found `doctor`, `md prepare` and `md plot` missing from the Command Reference
and `box`, `detect-ligand`, `prepare-complex`, `expand-assembly`,
`reconstruct-ligand`, `md prepare`, `md plot`, `md progress` and `doctor` missing
from USAGE, with about 26 options named nowhere. Between a command's `--help`
and the prose someone wrote months earlier, nothing noticed a new flag.

This is the check: every command the parser has is named, as `dock2md <command>`,
in `docs/USAGE.md` or the Command Reference, and every long option of every
command appears in one of them. It does not check the text is right, only that a
flag a user can type is not absent from all the documentation.
"""

from __future__ import annotations

import argparse
import re
from pathlib import Path

from dock2md.cli import CLI

_ROOT = Path(__file__).resolve().parents[2]
_TEXT = (
    (_ROOT / "docs" / "USAGE.md").read_text(encoding="utf-8")
    + "\n"
    + (_ROOT / "Dock2MD Command Reference.md").read_text(encoding="utf-8")
)


def _leaves(parser: argparse.ArgumentParser, path: tuple[str, ...] = ()):
    subs = [a for a in parser._actions if isinstance(a, argparse._SubParsersAction)]
    if not subs:
        yield path, parser
        return
    for name, sub in subs[0].choices.items():
        yield from _leaves(sub, path + (name,))


def _commands():
    return [(" ".join(path), parser) for path, parser in _leaves(CLI().parser) if path]


def test_every_command_is_named_in_the_documentation():
    missing = [
        name for name, _ in _commands()
        if not re.search(r"dock2md " + re.escape(name) + r"(?![\w-])", _TEXT)
    ]
    assert not missing, f"commands the parser has and no document names: {missing}"


def test_every_long_option_appears_in_the_documentation():
    missing: dict[str, list[str]] = {}
    for name, parser in _commands():
        for action in parser._actions:
            if action.help == argparse.SUPPRESS:
                continue  # deliberately undocumented
            for option in action.option_strings:
                if not option.startswith("--") or option == "--help":
                    continue
                if not re.search(re.escape(option) + r"(?![\w-])", _TEXT):
                    missing.setdefault(name, []).append(option)
    assert not missing, f"options the parser has and no document names: {missing}"


def test_the_readme_names_every_top_level_command_and_not_a_wrong_count():
    """README said 'Twelve top-level subcommands' when there were 22 (23 now)."""
    readme = (_ROOT / "README.md").read_text(encoding="utf-8")
    top = [name for name, _ in _commands() if " " not in name]
    top += ["md", "chembl"]
    missing = [name for name in sorted(set(top)) if f"`{name}`" not in readme and f"- `{name} " not in readme]
    assert not missing, f"commands the README list leaves out: {missing}"
    parser = CLI().parser
    count = len(next(a for a in parser._actions if isinstance(a, argparse._SubParsersAction)).choices)
    assert f"lists {count} top-level commands" in readme
    assert "Twelve top-level" not in readme and "Version 0.1.0" not in readme
