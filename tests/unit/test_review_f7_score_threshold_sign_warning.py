"""
Review of 2026-11-12, finding F7: a score threshold whose sign contradicts the engine's score
direction (a positive threshold for a lower-is-better engine, a negative one for a higher-is-better
CNN score) is accepted and gates nothing, with no message. It is now warned about when the config is
read: through the same warnings the loader already prints for `run`, `dock` and `validate-config`.

Warned, not refused: positive Vina scores exist (a clash), so the sign alone cannot make a threshold
invalid. Only the sign is judged, never the magnitude (DD-289's non-goal).

Pattern: `test_template_engine_shape.py` (a table over engine and sign).
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.workflow_config.loader import load_workflow_config, score_threshold_sign_warning


@pytest.mark.parametrize("engine, gnina_score, threshold, warned", [
    ("vina", "cnnscore", -7.0, False),
    ("vina", "cnnscore", 0.0, False),
    ("vina", "cnnscore", 7.0, True),
    ("smina", "cnnscore", 5.0, True),
    ("smina", "cnnscore", -4.0, False),
    ("autodock4", "cnnscore", 3.0, True),
    ("rdock", "cnnscore", -10.0, False),
    ("gnina", "cnnscore", 0.5, False),
    ("gnina", "cnnscore", -0.5, True),
    ("gnina", "cnnaffinity", -2.0, True),
    ("gnina", "cnnaffinity", 6.0, False),
    # minimizedaffinity is a Vina-style kcal/mol score: lower is better
    ("gnina", "minimizedaffinity", -7.0, False),
    ("gnina", "minimizedaffinity", 7.0, True),
])
def test_sign_warning_follows_the_engines_score_direction(engine, gnina_score, threshold, warned):
    text = score_threshold_sign_warning(engine, gnina_score, threshold)
    assert (text is not None) is warned
    if warned:
        assert f"{threshold:g}" in text and engine in text


def test_the_warning_suggests_the_flipped_sign_for_a_lower_is_better_engine():
    assert "Did you mean -7?" in score_threshold_sign_warning("vina", "cnnscore", 7.0)


def test_magnitude_is_never_judged():
    for threshold in (-0.001, -1.0, -50.0, -1000.0):
        assert score_threshold_sign_warning("vina", "cnnscore", threshold) is None


RECEPTOR = Path(__file__).parent.parent / "fixtures" / "rdock" / "1YET_receptor.pdb"


def _workflow(tmp_path: Path, engine: str, threshold_line: str) -> Path:
    (tmp_path / "receptor.pdb").write_bytes(RECEPTOR.read_bytes())
    (tmp_path / "l.csv").write_text("name,smiles\nbz,c1ccccc1\n")
    path = tmp_path / "w.yaml"
    path.write_text(
        "receptor: receptor.pdb\nligands: l.csv\n"
        f"docking:\n  engine: {engine}\n  box:\n    center: [0, 0, 0]\n    size: [10, 10, 10]\n"
        f"{threshold_line}"
        "output:\n  interactions_csv: out.csv\n"
    )
    return path


def test_a_wrong_sign_gate_in_the_workflow_file_is_warned_about(tmp_path):
    workflow = load_workflow_config(_workflow(tmp_path, "vina", "score_gate:\n  threshold: 7.0\n"))
    assert any("score threshold 7 is positive for vina" in w for w in workflow.deprecation_warnings)


def test_a_correct_sign_gate_and_no_gate_are_silent(tmp_path):
    assert load_workflow_config(
        _workflow(tmp_path, "vina", "score_gate:\n  threshold: -7.0\n")
    ).deprecation_warnings == ()
    assert load_workflow_config(_workflow(tmp_path, "vina", "")).deprecation_warnings == ()


def test_a_wrong_sign_command_line_threshold_is_warned_about(tmp_path):
    workflow = load_workflow_config(
        _workflow(tmp_path, "vina", ""), cli_overrides={"score_threshold": 5.0},
    )
    assert any("positive for vina" in w for w in workflow.deprecation_warnings)


def test_a_wrong_sign_gate_does_not_change_what_loads(tmp_path):
    workflow = load_workflow_config(_workflow(tmp_path, "vina", "score_gate:\n  threshold: 7.0\n"))
    assert workflow.run_config.score_threshold == 7.0


@pytest.mark.parametrize("command", ["run", "dock"])
@pytest.mark.parametrize("threshold, warned", [("5", True), ("-5", False)])
def test_the_flag_only_commands_warn_too(tmp_path, command, threshold, warned):
    """No workflow file: the threshold comes from `--score-threshold`. The run itself stops at the
    box/receptor overlap check on this one-atom receptor; the warning is printed before that."""
    import subprocess
    import sys

    (tmp_path / "r.pdb").write_text(
        "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C\n"
    )
    (tmp_path / "l.csv").write_text("name,smiles\nbz,c1ccccc1\n")
    result = subprocess.run(
        [sys.executable, "-u", "-m", "dock2md", command, "-r", "r.pdb", "--ligands", "l.csv",
         "--box-center", "0", "0", "0", "--box-size", "10", "10", "10",
         "--score-threshold", threshold, "-o", str(tmp_path / ("o.csv" if command == "run" else "poses"))],
        capture_output=True, text=True, cwd=tmp_path, timeout=120,
    )
    printed = "Warning: score threshold" in (result.stdout + result.stderr)
    assert printed is warned
