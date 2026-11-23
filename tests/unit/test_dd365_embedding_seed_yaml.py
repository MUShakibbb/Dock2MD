"""
test_dd365_embedding_seed_yaml.py

DD-365 (finding F-Y4 of the 0142946 qualification): `--embedding-seed` had argparse default 42, so
under `dock --config`/`run --config` the parsed value was never None and always overrode the YAML's
`ligand_preparation.embedding_seed` (`embedding_seed: 7` ran with 42, and the manifest recorded 42).
The flag now defaults to None; the flags-only path applies RunConfig's own default.
"""

from __future__ import annotations

import dataclasses
from pathlib import Path

import pytest
import yaml

from dock2md.cli import CLI
from dock2md.utils import RunConfig
from dock2md.workflow_config import load_workflow_config



def _config(tmp_path: Path, seed=None) -> Path:
    (tmp_path / "r.pdb").write_text("ATOM\n", encoding="utf-8")
    (tmp_path / "l.smi").write_text("CCO ethanol\n", encoding="utf-8")
    document = {
        "meta": {"schema_version": 2},
        "receptor": str(tmp_path / "r.pdb"),
        "ligands": str(tmp_path / "l.smi"),
        "docking": {"engine": "vina", "box": {"center": [0, 0, 0], "size": [20, 20, 20]}},
        "output": {"interactions_csv": str(tmp_path / "i.csv")},
    }
    if seed is not None:
        document["ligand_preparation"] = {"embedding_seed": seed}
    path = tmp_path / "wf.yaml"
    path.write_text(yaml.safe_dump(document), encoding="utf-8")
    return path


def _effective_seed(tmp_path, command, seed_in_yaml, *flags):
    cli = CLI()
    args = cli.parser.parse_args([command, "--config", str(_config(tmp_path, seed_in_yaml)), *flags])
    overrides = cli._collect_workflow_overrides(args)
    return load_workflow_config(Path(args.config), cli_overrides=overrides).run_config.embedding_seed


@pytest.mark.parametrize("command", ["dock", "run"])
def test_the_yaml_seed_is_used_when_the_flag_is_absent(tmp_path, command):
    assert _effective_seed(tmp_path, command, 7) == 7


@pytest.mark.parametrize("command", ["dock", "run"])
def test_the_default_applies_when_neither_the_flag_nor_the_yaml_names_one(tmp_path, command):
    assert _effective_seed(tmp_path, command, None) == 42


@pytest.mark.parametrize("command", ["dock", "run"])
def test_an_explicit_flag_still_wins_over_the_yaml(tmp_path, command):
    assert _effective_seed(tmp_path, command, 7, "--embedding-seed", "3") == 3


def test_the_flag_defaults_to_none_so_it_cannot_shadow_the_yaml():
    args = CLI().parser.parse_args(["dock", "--config", "wf.yaml"])
    assert args.embedding_seed is None


def test_the_flags_only_default_is_runconfigs_own():
    default = {f.name: f.default for f in dataclasses.fields(RunConfig)}["embedding_seed"]
    assert CLI()._cli_embedding_seed(type("A", (), {"embedding_seed": None})()) == default
    assert CLI()._cli_embedding_seed(type("A", (), {"embedding_seed": 5})()) == 5
