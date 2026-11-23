"""
Unit tests for the MD-only reconstruction policy on InteractionsConfig
and ScreenConfig: authoritative interaction/fingerprint/retention
analysis accepts `mode="md"` only. Both `"auto"` and `"visualization"`
are rejected with an explanatory `ValueError`, never silently coerced.

`auto` is rejected deliberately, not just `visualization`: today's
ligand-resolution architecture happens to make `auto` always resolve
to MD for these two commands (a reference ligand is always required
before reconstruction), but that is an indirect architectural
guarantee, not a validated contract -- future docking-input/reader
work could change resolution behavior without this check noticing.
The authoritative workflow requires an explicit `md`.

Pure config-construction tests -- no receptor/docking/ligand files are
read at this layer (`__post_init__` only normalizes/validates fields),
so paths here are placeholders, never touched.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.utils import BuildMode, InteractionsConfig, ScreenConfig


# ==========================================================
# InteractionsConfig
# ==========================================================


def test_interactions_config_accepts_md_mode():
    config = InteractionsConfig(
        receptor=Path("receptor.pdbqt"), docking=Path("docking.pdbqt"),
        csv_output=Path("out.csv"), mode="md",
    )
    assert config.mode == BuildMode.MD


def test_interactions_config_accepts_md_mode_buildmode_enum():
    config = InteractionsConfig(
        receptor=Path("receptor.pdbqt"), docking=Path("docking.pdbqt"),
        csv_output=Path("out.csv"), mode=BuildMode.MD,
    )
    assert config.mode == BuildMode.MD


def test_interactions_config_rejects_auto_mode():
    with pytest.raises(ValueError, match="requires mode='md'"):
        InteractionsConfig(
            receptor=Path("receptor.pdbqt"), docking=Path("docking.pdbqt"),
            csv_output=Path("out.csv"), mode="auto",
        )


def test_interactions_config_rejects_auto_buildmode_enum():
    with pytest.raises(ValueError, match="requires mode='md'"):
        InteractionsConfig(
            receptor=Path("receptor.pdbqt"), docking=Path("docking.pdbqt"),
            csv_output=Path("out.csv"), mode=BuildMode.AUTO,
        )


def test_interactions_config_rejects_visualization_mode():
    with pytest.raises(ValueError, match="requires mode='md'"):
        InteractionsConfig(
            receptor=Path("receptor.pdbqt"), docking=Path("docking.pdbqt"),
            csv_output=Path("out.csv"), mode="visualization",
        )


def test_interactions_config_rejects_visualization_buildmode_enum():
    #
    # The rejection must trigger regardless of whether `mode` arrived
    # as a string (CLI path) or the BuildMode enum member directly
    # (library/programmatic use).
    #
    with pytest.raises(ValueError, match="requires mode='md'"):
        InteractionsConfig(
            receptor=Path("receptor.pdbqt"), docking=Path("docking.pdbqt"),
            csv_output=Path("out.csv"), mode=BuildMode.VISUALIZATION,
        )


# ==========================================================
# ScreenConfig
# ==========================================================


def test_screen_config_accepts_md_mode():
    config = ScreenConfig(
        receptor=Path("receptor.pdbqt"), docking=Path("docking.pdbqt"),
        output_directory=Path("out"), reference_id="1", reference_pose=1,
        mode="md",
    )
    assert config.mode == BuildMode.MD


def test_screen_config_accepts_md_mode_buildmode_enum():
    config = ScreenConfig(
        receptor=Path("receptor.pdbqt"), docking=Path("docking.pdbqt"),
        output_directory=Path("out"), reference_id="1", reference_pose=1,
        mode=BuildMode.MD,
    )
    assert config.mode == BuildMode.MD


def test_screen_config_rejects_auto_mode():
    with pytest.raises(ValueError, match="requires mode='md'"):
        ScreenConfig(
            receptor=Path("receptor.pdbqt"), docking=Path("docking.pdbqt"),
            output_directory=Path("out"), reference_id="1", reference_pose=1,
            mode="auto",
        )


def test_screen_config_rejects_auto_buildmode_enum():
    with pytest.raises(ValueError, match="requires mode='md'"):
        ScreenConfig(
            receptor=Path("receptor.pdbqt"), docking=Path("docking.pdbqt"),
            output_directory=Path("out"), reference_id="1", reference_pose=1,
            mode=BuildMode.AUTO,
        )


def test_screen_config_rejects_visualization_mode():
    with pytest.raises(ValueError, match="requires mode='md'"):
        ScreenConfig(
            receptor=Path("receptor.pdbqt"), docking=Path("docking.pdbqt"),
            output_directory=Path("out"), reference_id="1", reference_pose=1,
            mode="visualization",
        )


def test_screen_config_rejects_visualization_buildmode_enum():
    with pytest.raises(ValueError, match="requires mode='md'"):
        ScreenConfig(
            receptor=Path("receptor.pdbqt"), docking=Path("docking.pdbqt"),
            output_directory=Path("out"), reference_id="1", reference_pose=1,
            mode=BuildMode.VISUALIZATION,
        )
