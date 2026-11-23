"""
DD-132: the shared validation module is the single owner of rules that
more than one layer checks.

The point is not that these functions work -- they are a few lines. It
is that both layers now DELEGATE, so the rule cannot drift between them.
The last two tests assert that property directly.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import pytest

from dock2md.validation import require_non_empty_str, require_positive_int


@pytest.mark.parametrize("value", [1, 2, 9999])
def test_positive_int_accepted_and_returned_unchanged(value):
    assert require_positive_int("x", value) == value


@pytest.mark.parametrize("value", [0, -1, -100])
def test_non_positive_rejected(value):
    with pytest.raises(ValueError, match="must be a positive integer"):
        require_positive_int("x", value)


@pytest.mark.parametrize("value", ["3", 1.5, [], object()])
def test_non_integer_rejected(value):
    with pytest.raises(ValueError, match="must be a positive integer"):
        require_positive_int("x", value)


def test_bool_is_rejected_despite_being_an_int_subclass():
    """`True == 1` in Python, so a bare boolean would otherwise pass."""

    with pytest.raises(ValueError, match="must be a positive integer"):
        require_positive_int("x", True)


def test_none_policy_is_explicit_in_both_directions():
    """
    The axis exists because the two former `top_n` sites disagreed about
    None while carrying byte-identical messages: score_selection required
    a value, RunConfig treated None as "not requested". Collapsing them
    onto one default would have silently changed one caller.
    """

    assert require_positive_int("x", None, allow_none=True) is None
    with pytest.raises(ValueError, match="is required"):
        require_positive_int("x", None, allow_none=False)


def test_label_appears_in_the_message():
    """Each caller names the value in its own vocabulary; the rule is shared."""

    with pytest.raises(ValueError, match=r"--top-n"):
        require_positive_int("--top-n", 0)
    with pytest.raises(ValueError, match=r"execution\.workers"):
        require_positive_int("execution.workers", 0)


def test_non_empty_str_strips_and_rejects_blank():
    assert require_non_empty_str("x", "  hi  ") == "hi"
    for bad in ("", "   ", None, 5):
        with pytest.raises(ValueError):
            require_non_empty_str("x", bad)


# ---------- the property that actually matters ----------


def test_both_layers_delegate_rather_than_reimplement_workers():
    """
    Parser and dataclass must reject the same value. Before DD-132 each
    had its own `if x < 1`, with different messages -- nothing kept them
    in step, which is exactly how the box-mode duplication (I4) drifted.
    """

    from dock2md.utils import RunConfig
    from pathlib import Path

    with pytest.raises(ValueError, match="must be a positive integer"):
        RunConfig(
            receptor=Path("r.pdb"), ligands="l.sdf",
            csv_output=Path("o.csv"), score_threshold=-7.0, workers=0,
        )


def test_source_files_no_longer_carry_their_own_copy_of_the_rule():
    """
    A regression guard on the consolidation itself: if someone reinstates
    an inline `< 1` / `<= 0` check beside a delegating call, the rule has
    two owners again and this catches it at the source level.
    """

    from pathlib import Path

    root = Path(__file__).parent.parent.parent / "src" / "dock2md"
    offenders = []
    for name, needle in (
        ("score_selection.py", "top_n <= 0"),
        ("utils.py", "self.workers < 1"),
    ):
        if needle in (root / name).read_text():
            offenders.append(f"{name}: inline `{needle}` reintroduced")

    workflow_config_needle = "workers < 1"
    for path in sorted((root / "workflow_config").glob("*.py")):
        if workflow_config_needle in path.read_text():
            offenders.append(
                f"workflow_config/{path.name}: inline `{workflow_config_needle}` reintroduced"
            )

    assert not offenders, "\n".join(offenders)


# ---------- box modes (DD-132 part 2) ----------


def test_box_mode_set_is_defined_once_and_matches_the_schema():
    """
    The point of part 2: the SET of box modes lives in one place. If a
    fifth mode is added to the YAML schema without adding it here, both
    layers silently stop enforcing exclusivity for it -- so pin the two
    together.
    """

    from dock2md.validation import BOX_MODE_NAMES
    from dock2md.workflow_config import _BOX_KEYS

    # Every declared mode must be a real box key.
    assert set(BOX_MODE_NAMES) <= set(_BOX_KEYS)
    # And the modes that exist today are exactly these four.
    assert set(BOX_MODE_NAMES) == {
        "center", "autobox_ligand", "autobox_receptor", "autobox_residues",
    }


def test_single_box_mode_is_accepted_and_named():
    from dock2md.validation import validate_exclusive_box_modes

    chosen = validate_exclusive_box_modes(
        {"center": True, "autobox_ligand": False}
    )
    assert chosen == "center"
    assert validate_exclusive_box_modes({}) is None


def test_two_box_modes_rejected_naming_both():
    from dock2md.validation import validate_exclusive_box_modes

    with pytest.raises(ValueError, match="mutually exclusive") as excinfo:
        validate_exclusive_box_modes(
            {"center": True, "autobox_residues": True}
        )
    assert "center" in str(excinfo.value)
    assert "autobox_residues" in str(excinfo.value)


def test_aliases_let_each_layer_speak_its_own_vocabulary():
    """RunConfig calls it box_center; the YAML calls it center."""

    from dock2md.validation import validate_exclusive_box_modes

    with pytest.raises(ValueError, match="box_center"):
        validate_exclusive_box_modes(
            {"center": True, "autobox_ligand": True},
            aliases={"center": "box_center"},
        )


def test_unknown_mode_fails_loudly_rather_than_being_ignored():
    """
    A future `autobox_complex` passed before it is added to
    BOX_MODE_NAMES must raise, not be silently dropped from the check --
    silent omission is exactly the failure this function prevents.
    """

    from dock2md.validation import validate_exclusive_box_modes

    with pytest.raises(ValueError, match="BOX_MODE_NAMES"):
        validate_exclusive_box_modes({"autobox_complex": True})


def test_box_exclusivity_is_enforced_identically_at_both_layers():
    from pathlib import Path

    from dock2md.utils import RunConfig

    with pytest.raises(ValueError, match="mutually exclusive"):
        RunConfig(
            receptor=Path("r.pdb"), ligands="l.sdf",
            csv_output=Path("o.csv"), score_threshold=-7.0,
            box_center=(1.0, 2.0, 3.0), autobox_residues=("A:41",),
        )


def test_no_layer_reimplements_box_exclusivity():
    """Source-level guard, same rationale as the scalar one above."""

    from pathlib import Path

    root = Path(__file__).parent.parent.parent / "src" / "dock2md"
    offenders = []
    for path in sorted((root / "workflow_config").glob("*.py")):
        if "modes_given" in path.read_text():
            offenders.append(
                f"workflow_config/{path.name}: inline modes_given count reintroduced"
            )
    utils_src = (root / "utils.py").read_text()
    if "--autobox-ligand and --box-center are mutually exclusive" in utils_src:
        offenders.append("utils.py: inline pairwise box check reintroduced")

    assert not offenders, "\n".join(offenders)
