"""CLI parsing tests for `dock2md validate-docking` (DD-097, DD-113)."""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.cli import CLI
from dock2md.exceptions import ValidationError


@pytest.fixture
def cli() -> CLI:
    return CLI()


class TestValidateDockingParsing:
    def test_bare_invocation_parses_but_config_construction_fails(self, cli):
        """
        DD-113: `--receptor` is no longer `required=True` at the
        argparse level (it's optional whenever `--complex` will supply
        it automatically) -- bare `validate-docking` now parses
        successfully. The "some real input is required" rule has moved
        to `ValidationConfig.__post_init__`, raised as a `ValidationError`
        (a plain exception) once `_run_validate_docking` actually
        constructs it, NOT a `SystemExit` at parse time.
        """

        args = cli.parser.parse_args(["validate-docking"])
        assert args.receptor is None
        assert args.complex is None

        with pytest.raises(ValidationError, match="Either --complex"):
            cli._run_validate_docking(args)

    def test_complex_only_is_a_valid_minimal_invocation(self, cli):
        """DD-113 mode 1: `--complex` alone parses with no other input required."""

        args = cli.parser.parse_args(["validate-docking", "--complex", "c.pdb"])
        assert args.complex == Path("c.pdb")
        assert args.receptor is None
        assert args.crystal_ligand is None
        assert args.dock_ligand is None
        assert args.reference_ligand is None

    def test_expert_form_without_receptor_fails_at_config_construction(self, cli):
        """
        `--crystal-ligand`/`--dock-ligand` without `--complex` still
        requires `--receptor` -- just enforced one layer later than
        before (DD-113), same as the bare-invocation case above.
        """

        args = cli.parser.parse_args([
            "validate-docking", "--crystal-ligand", "c.sdf", "--dock-ligand", "d.sdf",
        ])
        assert args.receptor is None

        with pytest.raises(ValidationError, match="--receptor is required"):
            cli._run_validate_docking(args)

    def test_minimal_valid_invocation_uses_defaults(self, cli):
        args = cli.parser.parse_args([
            "validate-docking",
            "--receptor", "r.pdb",
            "--crystal-ligand", "c.sdf",
            "--dock-ligand", "d.sdf",
        ])
        assert args.receptor == Path("r.pdb")
        assert args.crystal_ligand == Path("c.sdf")
        assert args.dock_ligand == Path("d.sdf")
        assert args.engine == "vina"
        assert args.exhaustiveness is None
        assert args.num_modes is None
        assert args.seed is None
        assert args.cpu is None
        assert args.output is None
        assert args.keep_pose_complexes is False
        assert args.no_figure is False  # DD-118: figures on by default
        assert args.overwrite is False
        assert args.quiet is False

    def test_engine_restricted_to_executable_engines(self, cli):
        with pytest.raises(SystemExit):
            cli.parser.parse_args([
                "validate-docking",
                "--receptor", "r.pdb", "--crystal-ligand", "c.sdf", "--dock-ligand", "d.sdf",
                "--engine", "glide",
            ])

    def test_all_optional_flags_parse(self, cli):
        args = cli.parser.parse_args([
            "validate-docking",
            "--receptor", "r.pdb", "--crystal-ligand", "c.sdf", "--dock-ligand", "d.sdf",
            "--engine", "smina", "--exhaustiveness", "16", "--num-modes", "20",
            "--seed", "42", "--cpu", "4", "-o", "out_dir",
            "--keep-pose-complexes", "--no-figure", "--overwrite", "--quiet",
        ])
        assert args.engine == "smina"
        assert args.exhaustiveness == 16
        assert args.num_modes == 20
        assert args.seed == 42
        assert args.cpu == 4
        assert args.output == Path("out_dir")
        assert args.keep_pose_complexes is True
        assert args.no_figure is True
        assert args.overwrite is True
        assert args.quiet is True

    def test_command_registered_in_dispatch(self, cli):
        assert "validate-docking" in cli.parser._subparsers._group_actions[0].choices


class TestValidateDockingScoringFlagGating:
    def test_scoring_flags_rejected_for_non_scoring_engine(self, cli, tmp_path):
        args = cli.parser.parse_args([
            "validate-docking",
            "--receptor", "r.pdb", "--crystal-ligand", "c.sdf", "--dock-ligand", "d.sdf",
            "--engine", "autodock4", "--exhaustiveness", "16",
        ])
        with pytest.raises(SystemExit):
            cli._run_validate_docking(args)
