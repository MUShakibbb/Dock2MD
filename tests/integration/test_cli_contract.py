"""
CLI contract tests: --help exit codes across every currently-
implemented subcommand (discovered dynamically, never hardcoded),
conflicting/invalid `screen` score-selector argument combinations, and
one real successful smoke path. Every invocation here goes through a
real `python -m dock2md ...` subprocess -- these are exit-code/stderr
contract tests, not unit tests of argparse internals.
"""

from __future__ import annotations

import subprocess
import sys

from dock2md.cli import CLI


def _discover_subcommands() -> list[str]:
    """
    The authoritative subcommand list, read directly from the live
    argparse subparsers action -- never a hardcoded/stale list.
    """

    parser = CLI().parser
    for action in parser._actions:
        if getattr(action, "choices", None):
            return sorted(action.choices.keys())
    raise AssertionError("No subparsers action found on the Dock2MD CLI parser.")


def _run_cli(repo_root, args: list[str]) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, "-m", "dock2md", *args],
        cwd=repo_root, capture_output=True, text=True,
    )


# ==========================================================
# 4. CLI help smoke tests
# ==========================================================


def test_top_level_help_exits_zero(repo_root):
    result = _run_cli(repo_root, ["--help"])
    assert result.returncode == 0


def test_every_discovered_subcommand_help_exits_zero(repo_root):
    subcommands = _discover_subcommands()
    assert subcommands  # sanity: discovery actually found something

    for name in subcommands:
        result = _run_cli(repo_root, [name, "--help"])
        assert result.returncode == 0, f"'{name} --help' failed:\n{result.stderr}"


# ==========================================================
# 5. CLI argument-contract tests (screen score-selector combinations)
# ==========================================================


def test_screen_score_cutoff_and_top_n_conflict_rejected(repo_root, tmp_path):
    result = _run_cli(repo_root, [
        "screen", "-r", "unused_receptor.pdbqt", "-d", "unused_docking.pdbqt",
        "--reference-id", "1", "--reference-pose", "1", "-o", str(tmp_path / "out"),
        "--score-cutoff", "-5.0", "--top-n", "3",
    ])
    assert result.returncode != 0
    assert "mutually exclusive" in result.stderr


def test_screen_top_n_and_top_percent_conflict_rejected(repo_root, tmp_path):
    result = _run_cli(repo_root, [
        "screen", "-r", "unused_receptor.pdbqt", "-d", "unused_docking.pdbqt",
        "--reference-id", "1", "--reference-pose", "1", "-o", str(tmp_path / "out"),
        "--top-n", "3", "--top-percent", "20",
    ])
    assert result.returncode != 0
    assert "mutually exclusive" in result.stderr


def test_screen_invalid_selection_unit_rejected(repo_root, tmp_path):
    result = _run_cli(repo_root, [
        "screen", "-r", "unused_receptor.pdbqt", "-d", "unused_docking.pdbqt",
        "--reference-id", "1", "--reference-pose", "1", "-o", str(tmp_path / "out"),
        "--selection-unit", "bogus",
    ])
    assert result.returncode != 0
    assert "invalid choice" in result.stderr
    assert "bogus" in result.stderr


def test_screen_reversed_pose_range_rejected(repo_root, tmp_path):
    result = _run_cli(repo_root, [
        "screen", "-r", "unused_receptor.pdbqt", "-d", "unused_docking.pdbqt",
        "--reference-id", "1", "--reference-pose", "1", "-o", str(tmp_path / "out"),
        "--pose", "5-1",
    ])
    assert result.returncode != 0
    assert "start" in result.stderr and "greater than end" in result.stderr


# ==========================================================
# 6. MD-only reconstruction policy (interactions/screen)
#
# argparse itself still syntactically accepts `--mode auto` and
# `--mode visualization` on both commands (kept for API/CLI
# compatibility) -- rejection happens one layer down, at
# InteractionsConfig/ScreenConfig construction, so these are real
# subprocess/config-validation checks, not argparse "invalid choice"
# checks. `auto` is rejected just as explicitly as `visualization`,
# not silently coerced to md.
# ==========================================================


def test_interactions_mode_visualization_rejected_with_explanatory_error(repo_root):
    result = _run_cli(repo_root, [
        "interactions", "-r", "unused_receptor.pdbqt", "-d", "unused_docking.pdbqt",
        "-l", "unused_ligand.sdf", "-o", "unused_out.csv", "--mode", "visualization",
    ])
    assert result.returncode != 0
    assert "requires mode='md'" in result.stderr
    assert "chemistry-sensitive" in result.stderr


def test_interactions_mode_auto_rejected_with_explanatory_error(repo_root):
    result = _run_cli(repo_root, [
        "interactions", "-r", "unused_receptor.pdbqt", "-d", "unused_docking.pdbqt",
        "-l", "unused_ligand.sdf", "-o", "unused_out.csv", "--mode", "auto",
    ])
    assert result.returncode != 0
    assert "requires mode='md'" in result.stderr


def test_screen_mode_visualization_rejected_with_explanatory_error(repo_root, tmp_path):
    result = _run_cli(repo_root, [
        "screen", "-r", "unused_receptor.pdbqt", "-d", "unused_docking.pdbqt",
        "--reference-id", "1", "--reference-pose", "1", "-o", str(tmp_path / "out"),
        "--mode", "visualization",
    ])
    assert result.returncode != 0
    assert "requires mode='md'" in result.stderr


def test_screen_mode_auto_rejected_with_explanatory_error(repo_root, tmp_path):
    result = _run_cli(repo_root, [
        "screen", "-r", "unused_receptor.pdbqt", "-d", "unused_docking.pdbqt",
        "--reference-id", "1", "--reference-pose", "1", "-o", str(tmp_path / "out"),
        "--mode", "auto",
    ])
    assert result.returncode != 0
    assert "requires mode='md'" in result.stderr
    assert "chemistry-sensitive" in result.stderr


# ==========================================================
# 6. Exit-code behavior
# ==========================================================


def test_help_exit_code_is_zero(repo_root):
    assert _run_cli(repo_root, ["--help"]).returncode == 0


def test_invalid_arguments_exit_nonzero(repo_root, tmp_path):
    result = _run_cli(repo_root, [
        "screen", "-r", "unused_receptor.pdbqt", "-d", "unused_docking.pdbqt",
        "--reference-id", "1", "--reference-pose", "1", "-o", str(tmp_path / "out"),
        "--top-n", "3", "--top-percent", "20",
    ])
    assert result.returncode != 0


def test_normal_successful_smoke_path_exits_zero(
    repo_root, cid3152_receptor, cid3152_docking, cid3152_ligand, tmp_path,
):
    #
    # A real, successful `build` invocation (fastest real success path
    # -- no PLIP needed) through the actual subprocess entry point.
    #
    result = _run_cli(repo_root, [
        "build", "-r", str(cid3152_receptor), "-d", str(cid3152_docking),
        "-l", str(cid3152_ligand), "--mode", "md", "--pose", "1",
        "-o", str(tmp_path / "out"),
    ])
    assert result.returncode == 0, result.stderr
    assert (tmp_path / "out" / "3152_pose1_complex.pdb").exists()


# ==========================================================
# 7. Help-text accuracy regression
#
# Guards the specific stale/false strings found and fixed in the
# pre-release hardening checkpoint: `interactions --help` used to
# claim PubChem retrieval "is not implemented in this version of
# Dock2MD", even though it is real, working, tested behavior
# (--fetch-pubchem / --identifier-source pubchem). Never again.
# ==========================================================


def test_interactions_help_does_not_claim_pubchem_unimplemented(repo_root):
    result = _run_cli(repo_root, ["interactions", "--help"])
    assert result.returncode == 0

    lowered = result.stdout.lower()
    assert "not implemented" not in lowered
    assert "is implemented" not in lowered  # the old --identifier-source phrasing


def test_no_subcommand_help_contains_stale_or_false_wording(repo_root):
    #
    # Broad regression net across every subcommand, not just
    # `interactions`: none of these terms should ever appear in
    # user-facing --help output again.
    #
    subcommands = _discover_subcommands()
    flagged_terms = ("not implemented", "future release", "stub", "scripts")

    for name in subcommands:
        result = _run_cli(repo_root, [name, "--help"])
        lowered = result.stdout.lower()
        for term in flagged_terms:
            assert term not in lowered, f"'{term}' found in '{name} --help' output"


def test_docking_input_help_references_engine_flag(repo_root):
    #
    # Dock2MD now supports more than one docking-output format
    # (Vina/PDBQT, rDock/rxDock SD/SDF) -- `-d/--docking`'s help text
    # must point to `--engine` for which format is expected, not a
    # bare "PDBQT"/"Vina-compatible" claim that would misrepresent
    # the other supported engine.
    #
    for name in ("interactions", "screen"):
        result = _run_cli(repo_root, [name, "--help"])
        assert "--engine" in result.stdout


def test_engine_flag_lists_supported_engines(repo_root):
    #
    # DD-102 froze `--engine generic` as valid for `build`/`batch`
    # only, not `interactions`/`screen` (a generic pose has no score to
    # rank or gate on) -- so `build`/`batch` list one more engine than
    # the other two, by design, not an oversight. Asserting the same
    # literal substring for all four (pre-DD-102) was stale and broke
    # the moment `build`/`batch` legitimately gained `generic`.
    #
    for name in ("build", "batch"):
        result = _run_cli(repo_root, [name, "--help"])
        assert "{vina,rdock,smina,gnina,glide,autodock4,gold,generic}" in result.stdout
    for name in ("interactions", "screen"):
        result = _run_cli(repo_root, [name, "--help"])
        assert "{vina,rdock,smina,gnina,glide,autodock4,gold}" in result.stdout
