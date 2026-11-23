"""
test_exceptions_structured.py

DD-069: pure-Python validation of `Dock2MDError`'s new, optional
`expected`/`found` structured-rendering fields -- confirms the
addition is fully backward compatible with every pre-existing
`message`/`fix_suggestion`-only call site.
"""

from __future__ import annotations

from dock2md.exceptions import Dock2MDError


def test_plain_message_unchanged():
    err = Dock2MDError("plain message")
    assert str(err) == "plain message"
    assert err.expected is None
    assert err.found is None


def test_message_with_fix_suggestion_unchanged():
    err = Dock2MDError("something went wrong", "try this instead")
    assert str(err) == "something went wrong\nSuggested fix: try this instead"


def test_structured_expected_found_rendering():
    err = Dock2MDError(
        "Protein structure not found.",
        "Check the protein.path entry in project.yaml.",
        expected="protein/receptor.pdb",
        found="none",
    )
    rendered = str(err)
    assert rendered.startswith("Protein structure not found.\n\n")
    assert "Expected:\n  protein/receptor.pdb" in rendered
    assert "Found:\n  none" in rendered
    assert "Suggestion:\n  Check the protein.path entry in project.yaml." in rendered


def test_structured_rendering_without_fix_suggestion():
    err = Dock2MDError("bad value", expected="a number", found="'abc'")
    rendered = str(err)
    assert "Expected:\n  a number" in rendered
    assert "Found:\n  'abc'" in rendered
    assert "Suggestion:" not in rendered


def test_structured_rendering_expected_only():
    err = Dock2MDError("missing", expected="one of ['a', 'b']")
    rendered = str(err)
    assert "Expected:\n  one of ['a', 'b']" in rendered
    assert "Found:" not in rendered


def test_fields_stored_on_instance():
    err = Dock2MDError("m", "fix", expected="e", found="f")
    assert err.message == "m"
    assert err.fix_suggestion == "fix"
    assert err.expected == "e"
    assert err.found == "f"


def test_subclass_inherits_structured_rendering():
    class SubError(Dock2MDError):
        pass

    err = SubError("sub failed", expected="X", found="Y")
    assert "Expected:\n  X" in str(err)
    assert "Found:\n  Y" in str(err)
