"""
Unit tests for `dock2md run --config` CLI-override completeness
(DD-051 §2): --engine, --gnina-score, --box-padding, --box-size,
--n-conformers.

Exercises the REAL argparse parser (`CLI().parser`) and the REAL
`_run_run`/`_run_run_workflow` methods -- catches both argparse-default
mistakes and override-forwarding mistakes -- without invoking a real
docking engine: `load_workflow_config` and `RunEngine` are monkeypatched
to capture their inputs instead of running anything.
"""

from __future__ import annotations

from pathlib import Path

import pytest

import dock2md.cli as cli_module
import dock2md.workflow_config as workflow_config_module
from dock2md.cli import CLI
from dock2md.utils import RunConfig


class _FakeWorkflowConfig:
    """Minimal stand-in with just enough surface for _run_run_workflow to complete."""

    def __init__(self, run_config, flexible_docking_enabled=False):
        self.run_config = run_config
        self.flexible_docking_enabled = flexible_docking_enabled
        # DD-074A: _run_run_workflow prints one `Warning: ...` line per
        # entry here (docs/RANKING_REDESIGN_PROPOSAL.md §8) -- empty for
        # every fixture in this file, none of which use the deprecated
        # vocabulary.
        self.deprecation_warnings: tuple = ()


class _FakeRunEngine:
    """Captures the config it would have run, never actually runs."""

    captured: list = []

    def __init__(self, config, workflow=None):
        self.config = config
        self.workflow = workflow
        _FakeRunEngine.captured.append((config, workflow))

    def run(self):
        pass


def _patch_run_engine(monkeypatch):
    _FakeRunEngine.captured = []
    monkeypatch.setattr(cli_module, "RunEngine", _FakeRunEngine)
    return _FakeRunEngine


def _patch_workflow_loader(monkeypatch):
    """Capture cli_overrides passed to load_workflow_config; return a real RunConfig."""
    captured: dict = {}

    def fake_load(config_path, cli_overrides=None, filter_config=None):
        captured["cli_overrides"] = dict(cli_overrides or {})
        captured["filter_config"] = filter_config
        run_config_kwargs = dict(
            receptor=Path("dummy_receptor.pdb"), ligands="dummy.sdf",
            csv_output=Path("out.csv"), score_threshold=-7.0,
        )
        for key in (
            "engine", "gnina_score", "box_padding", "box_size", "n_conformers", "keep_complexes",
            "autobox_receptor", "autobox_receptor_ligand",
        ):
            if key in captured["cli_overrides"]:
                run_config_kwargs[key] = captured["cli_overrides"][key]
        # DD-464: a run needs one box mode; an autobox override supplies it.
        if not run_config_kwargs.get("autobox_receptor"):
            run_config_kwargs["box_center"] = (0.0, 0.0, 0.0)
        return _FakeWorkflowConfig(RunConfig(**run_config_kwargs))

    monkeypatch.setattr(workflow_config_module, "load_workflow_config", fake_load)
    return captured


def _parse_run(args):
    return CLI().parser.parse_args(["run"] + args)


# ---------- --config: explicit CLI overrides YAML ----------


def test_engine_explicit_cli_override_reaches_workflow_config(monkeypatch, tmp_path):
    captured = _patch_workflow_loader(monkeypatch)
    fake_engine = _patch_run_engine(monkeypatch)
    args = _parse_run(["--config", str(tmp_path / "wf.yaml"), "--engine", "gnina"])
    CLI()._run_run_workflow(args)
    assert captured["cli_overrides"]["engine"] == "gnina"
    assert fake_engine.captured[0][0].engine == "gnina"


def test_gnina_score_explicit_cli_override_reaches_workflow_config(monkeypatch, tmp_path):
    captured = _patch_workflow_loader(monkeypatch)
    fake_engine = _patch_run_engine(monkeypatch)
    args = _parse_run([
        "--config", str(tmp_path / "wf.yaml"), "--engine", "gnina", "--gnina-score", "cnnaffinity",
    ])
    CLI()._run_run_workflow(args)
    assert captured["cli_overrides"]["gnina_score"] == "cnnaffinity"
    assert fake_engine.captured[0][0].gnina_score == "CNNaffinity"


def test_box_padding_explicit_cli_override_reaches_workflow_config(monkeypatch, tmp_path):
    captured = _patch_workflow_loader(monkeypatch)
    fake_engine = _patch_run_engine(monkeypatch)
    args = _parse_run(["--config", str(tmp_path / "wf.yaml"), "--box-padding", "6.5"])
    CLI()._run_run_workflow(args)
    assert captured["cli_overrides"]["box_padding"] == 6.5
    assert fake_engine.captured[0][0].box_padding == 6.5


def test_box_size_explicit_cli_override_reaches_workflow_config_as_tuple(monkeypatch, tmp_path):
    """--box-size has nargs=3 (a list); must be forwarded/consumed as a 3-tuple."""
    captured = _patch_workflow_loader(monkeypatch)
    fake_engine = _patch_run_engine(monkeypatch)
    args = _parse_run(["--config", str(tmp_path / "wf.yaml"), "--box-size", "25", "25", "25"])
    CLI()._run_run_workflow(args)
    assert captured["cli_overrides"]["box_size"] == (25.0, 25.0, 25.0)
    assert fake_engine.captured[0][0].box_size == (25.0, 25.0, 25.0)


def test_n_conformers_explicit_cli_override_reaches_workflow_config(monkeypatch, tmp_path):
    captured = _patch_workflow_loader(monkeypatch)
    fake_engine = _patch_run_engine(monkeypatch)
    args = _parse_run(["--config", str(tmp_path / "wf.yaml"), "--n-conformers", "30"])
    CLI()._run_run_workflow(args)
    assert captured["cli_overrides"]["n_conformers"] == 30
    assert fake_engine.captured[0][0].n_conformers == 30


# ---------- DD-054D: --autobox-receptor / --autobox-receptor-ligand ----------


def test_autobox_receptor_explicit_cli_flag_reaches_workflow_config(monkeypatch, tmp_path):
    captured = _patch_workflow_loader(monkeypatch)
    fake_engine = _patch_run_engine(monkeypatch)
    args = _parse_run(["--config", str(tmp_path / "wf.yaml"), "--autobox-receptor"])
    CLI()._run_run_workflow(args)
    assert captured["cli_overrides"]["autobox_receptor"] is True
    assert fake_engine.captured[0][0].autobox_receptor is True


def test_autobox_receptor_ligand_explicit_cli_override_reaches_workflow_config(monkeypatch, tmp_path):
    captured = _patch_workflow_loader(monkeypatch)
    fake_engine = _patch_run_engine(monkeypatch)
    args = _parse_run([
        "--config", str(tmp_path / "wf.yaml"),
        "--autobox-receptor", "--autobox-receptor-ligand", "A:E20:604",
    ])
    CLI()._run_run_workflow(args)
    assert captured["cli_overrides"]["autobox_receptor_ligand"] == "A:E20:604"
    assert fake_engine.captured[0][0].autobox_receptor_ligand == "A:E20:604"


def test_autobox_receptor_omitted_is_absent_from_overrides(monkeypatch, tmp_path):
    """A bare, omitted --autobox-receptor (store_true, default False) must never override YAML."""
    captured = _patch_workflow_loader(monkeypatch)
    _patch_run_engine(monkeypatch)
    args = _parse_run(["--config", str(tmp_path / "wf.yaml")])
    CLI()._run_run_workflow(args)
    assert "autobox_receptor" not in captured["cli_overrides"]
    assert "autobox_receptor_ligand" not in captured["cli_overrides"]


# ---------- --config: omission preserves YAML (never in overrides dict) ----------


def test_all_five_flags_omitted_are_absent_from_overrides(monkeypatch, tmp_path):
    captured = _patch_workflow_loader(monkeypatch)
    _patch_run_engine(monkeypatch)
    args = _parse_run(["--config", str(tmp_path / "wf.yaml")])
    CLI()._run_run_workflow(args)
    for key in ("engine", "gnina_score", "box_padding", "box_size", "n_conformers"):
        assert key not in captured["cli_overrides"], (
            f"{key} must be absent (not merely None) when omitted -- an omitted "
            "CLI flag must never override YAML."
        )


def test_keep_complexes_reaches_run_config_via_config_and_flag(monkeypatch, tmp_path):
    """
    F (second configuration form, CLI/config-construction boundary):
    `dock2md run --config workflow.yaml --keep-complexes DIR` must reach
    the same `RunConfig.keep_complexes` the legacy no-config path uses --
    proven here without any real docking (cheap complement to the real
    end-to-end workflow test in test_workflow_pipeline.py).
    """
    captured = _patch_workflow_loader(monkeypatch)
    fake_engine = _patch_run_engine(monkeypatch)
    keep_dir = tmp_path / "complexes"
    args = _parse_run(["--config", str(tmp_path / "wf.yaml"), "--keep-complexes", str(keep_dir)])
    CLI()._run_run_workflow(args)
    assert captured["cli_overrides"]["keep_complexes"] == keep_dir
    assert fake_engine.captured[0][0].keep_complexes == keep_dir


def test_gnina_score_omitted_but_engine_overridden_to_gnina_not_forwarded(monkeypatch, tmp_path):
    """--engine gnina alone (no --gnina-score) must not fabricate a gnina_score override."""
    captured = _patch_workflow_loader(monkeypatch)
    _patch_run_engine(monkeypatch)
    args = _parse_run(["--config", str(tmp_path / "wf.yaml"), "--engine", "gnina"])
    CLI()._run_run_workflow(args)
    assert "gnina_score" not in captured["cli_overrides"]


# ---------- no-config legacy path: prior effective defaults preserved ----------


def test_no_config_omitted_flags_preserve_prior_effective_defaults(monkeypatch, tmp_path):
    """Legacy `dock2md run` (no --config) with all 5 flags omitted must match pre-DD-051 defaults exactly."""
    fake_engine = _patch_run_engine(monkeypatch)
    receptor = tmp_path / "r.pdb"
    receptor.write_text("END\n")
    args = _parse_run([
        "--receptor", str(receptor), "--ligands", "dummy.sdf",
        "--output", str(tmp_path / "out.csv"), "--score-threshold", "-7.0",
        "--box-center", "0", "0", "0",  # DD-464: a box is required
    ])
    CLI()._run_run(args)
    config = fake_engine.captured[0][0]
    assert config.engine == "vina"
    assert config.gnina_score == "CNNscore"
    assert config.box_padding == 4.0
    assert config.box_size == (20.0, 20.0, 20.0)
    assert config.n_conformers == 15


def test_no_config_explicit_flags_still_work(monkeypatch, tmp_path):
    """Legacy path: an explicitly-given flag still takes effect (sentinel change must not break this)."""
    fake_engine = _patch_run_engine(monkeypatch)
    receptor = tmp_path / "r.pdb"
    receptor.write_text("END\n")
    args = _parse_run([
        "--receptor", str(receptor), "--ligands", "dummy.sdf",
        "--output", str(tmp_path / "out.csv"), "--score-threshold", "-7.0",
        "--box-center", "0", "0", "0",  # DD-464: a box is required
        "--engine", "smina", "--box-size", "30", "30", "30", "--n-conformers", "8",
    ])
    CLI()._run_run(args)
    config = fake_engine.captured[0][0]
    assert config.engine == "smina"
    assert config.box_size == (30.0, 30.0, 30.0)
    assert config.n_conformers == 8


# ---------- RunManifest effective-value provenance ----------


def test_effective_configuration_reflects_resolved_not_sentinel(tmp_path):
    """
    load_workflow_config's effective_configuration must be sourced from
    the CONSTRUCTED RunConfig, never a parser sentinel -- exercised via
    the REAL loader (not the fake) against a minimal real YAML.
    """
    receptor = tmp_path / "r.pdb"
    receptor.write_text("END\n")
    doc = {
        "receptor": str(receptor),
        "ligands": str(tmp_path / "ligs.sdf"),
        "output": {"interactions_csv": str(tmp_path / "out.csv")},
        "score_gate": {"threshold": -7.0},
        "docking": {"box": {"center": [0.0, 0.0, 0.0]}},  # DD-464: a box is required
    }
    import yaml
    path = tmp_path / "wf.yaml"
    path.write_text(yaml.safe_dump(doc))

    from dock2md.workflow_config import load_workflow_config
    workflow = load_workflow_config(path, cli_overrides={"engine": "smina", "n_conformers": 22})
    assert workflow.effective_configuration["engine"] == "smina"
    assert workflow.effective_configuration["n_conformers"] == 22
    assert workflow.run_config.engine == "smina"
    assert workflow.run_config.n_conformers == 22


def test_effective_configuration_engine_override_enables_gnina_validation(tmp_path):
    """
    Audit checklist item 7: an explicit --engine override must cause
    engine-specific validation (GNINA-only ranking metric legality) to
    use the EFFECTIVE overridden engine, not the YAML's declared engine.
    """
    receptor = tmp_path / "r.pdb"
    receptor.write_text("END\n")
    doc = {
        "receptor": str(receptor),
        "ligands": str(tmp_path / "ligs.sdf"),
        "output": {
            "interactions_csv": str(tmp_path / "out.csv"),
            "final_ranking_csv": str(tmp_path / "final.csv"),
        },
        "docking": {"engine": "vina", "box": {"center": [0.0, 0.0, 0.0]}},  # YAML says vina; DD-464: a box is required
        "score_gate": {"threshold": -7.0},
        "ranking": {"strategy": "single", "metrics": ["cnn_score"], "primary_metric": "cnn_score"},
    }
    import yaml
    path = tmp_path / "wf.yaml"
    path.write_text(yaml.safe_dump(doc))

    from dock2md.workflow_config import WorkflowConfigError, load_workflow_config

    # Without the override, a GNINA-only metric under YAML's vina is rejected.
    try:
        load_workflow_config(path)
        raise AssertionError("expected WorkflowConfigError for GNINA-only metric under vina")
    except WorkflowConfigError:
        pass

    # With --engine gnina overriding the YAML's vina, the same metric is legal.
    workflow = load_workflow_config(path, cli_overrides={"engine": "gnina"})
    assert workflow.run_config.engine == "gnina"
    assert workflow.ranking_spec.metrics == ("cnn_score",)


# ---------- DD-054B: flexible_docking now executes (no CLI-level refusal) ----------


def test_flexible_docking_enabled_reaches_run_engine_with_residues(monkeypatch, tmp_path):
    """
    DD-054B: flexible_docking.enabled: true is no longer refused at the
    CLI layer -- the DD-054A refusal is gone. RunConfig.flexible_residues
    (already resolved by load_workflow_config) reaches RunEngine
    unchanged; per-engine support/rejection now happens inside
    DockingRunner.prepare_receptor (see test_flexible_receptor_prep.py).
    """
    fake_engine = _patch_run_engine(monkeypatch)

    def fake_load(config_path, cli_overrides=None, filter_config=None):
        run_config = RunConfig(
            receptor=Path("dummy_receptor.pdb"), ligands="dummy.sdf",
            csv_output=Path("out.csv"), score_threshold=-7.0,
            flexible_residues=("A:ARG132",), box_center=(0.0, 0.0, 0.0),
        )
        return _FakeWorkflowConfig(run_config, flexible_docking_enabled=True)

    monkeypatch.setattr(workflow_config_module, "load_workflow_config", fake_load)

    args = _parse_run(["--config", str(tmp_path / "wf.yaml")])
    CLI()._run_run_workflow(args)

    assert len(fake_engine.captured) == 1
    assert fake_engine.captured[0][0].flexible_residues == ("A:ARG132",)


def test_flexible_docking_disabled_reaches_run_engine(monkeypatch, tmp_path):
    """The default (flexible_docking_enabled=False fake) reaches RunEngine -- no regression."""
    captured = _patch_workflow_loader(monkeypatch)
    fake_engine = _patch_run_engine(monkeypatch)
    args = _parse_run(["--config", str(tmp_path / "wf.yaml")])
    CLI()._run_run_workflow(args)
    assert len(fake_engine.captured) == 1


# ---------- --resume (DD-058E, three-valued since DD-133) ----------


def test_bare_resume_flag_means_always(monkeypatch, tmp_path):
    """
    DD-133: `--resume` with no value is `always`, not the `auto` default.
    A user who typed the flag is asserting there is something to resume,
    so silently doing a fresh run would hide their mistake.
    """
    captured = _patch_workflow_loader(monkeypatch)
    _patch_run_engine(monkeypatch)
    args = _parse_run(["--config", str(tmp_path / "wf.yaml"), "--resume"])
    CLI()._run_run_workflow(args)
    assert captured["cli_overrides"]["resume"] == "always"
    assert captured["cli_overrides"]["overwrite"] is False


@pytest.mark.parametrize("mode", ["auto", "always", "never"])
def test_explicit_resume_mode_reaches_workflow_config_overrides(monkeypatch, tmp_path, mode):
    captured = _patch_workflow_loader(monkeypatch)
    _patch_run_engine(monkeypatch)
    args = _parse_run(["--config", str(tmp_path / "wf.yaml"), "--resume", mode])
    CLI()._run_run_workflow(args)
    assert captured["cli_overrides"]["resume"] == mode


def test_resume_omitted_is_none_not_a_mode(monkeypatch, tmp_path):
    """
    DD-133: an omitted flag must be distinguishable from an explicit
    one, or `--resume never` could not override a YAML `always`. `None`
    is what makes CLI-beats-YAML precedence expressible at all -- the
    old `False` default could not, which is why DD-058E decision 11
    merged the two sides with `or` instead.
    """
    captured = _patch_workflow_loader(monkeypatch)
    _patch_run_engine(monkeypatch)
    args = _parse_run(["--config", str(tmp_path / "wf.yaml")])
    CLI()._run_run_workflow(args)
    #
    # DD-142: asserted through `.get()` rather than by requiring the key
    # to be present-and-None. The shared collector omits unset scalars
    # entirely, which the parser reads identically
    # (`cli_overrides.get("resume") or yaml_resume or "auto"`). What must
    # hold is that an omitted flag never NAMES a mode -- not which of the
    # two equivalent spellings of "not given" the collector uses.
    #
    assert captured["cli_overrides"].get("resume") is None

    explicit = _parse_run(["--config", str(tmp_path / "wf.yaml"), "--resume", "never"])
    CLI()._run_run_workflow(explicit)
    assert captured["cli_overrides"]["resume"] == "never"


def test_resume_rejects_an_unknown_mode_at_the_parser():
    with pytest.raises(SystemExit):
        _parse_run(["--config", "wf.yaml", "--resume", "sometimes"])


def test_resume_always_and_overwrite_together_reach_the_policy_owner(tmp_path):
    """
    DD-133: argparse still allows both flags together -- reconciling them
    is `validation.resolve_resume_decision`'s job, and only `always`
    genuinely conflicts (see tests/unit/test_checkpoint_policy.py). This
    exercises the real CLI-parsing boundary to confirm both flags reach
    the config together rather than argparse silently rejecting one, and
    that RunConfig no longer refuses the combination on its own.
    """
    args = _parse_run(["--config", str(tmp_path / "wf.yaml"), "--resume", "--overwrite"])
    assert args.resume == "always"
    assert args.overwrite is True

    # No longer a construction-time error: the mode alone cannot decide.
    config = RunConfig(
        receptor=Path("r.pdb"), ligands="l.sdf", csv_output=Path("o.csv"),
        score_threshold=-7.0, resume="always", overwrite=True, box_center=(0.0, 0.0, 0.0),
    )
    assert config.resume == "always"


# ---------- DD-130: manifest completeness for result-affecting parameters ----------
#
# Rule 1 (manifest completeness): if a parameter can change the scientific
# result of a run, it must be recorded in the run manifest's effective
# configuration. These five were CLI-only AND absent from the manifest, so
# nothing could answer "was this run desalted?" after the fact -- strictly
# worse than a parameter that is merely unspecifiable in YAML, because no
# artifact preserved the choice at all.
#
# Rule 2 (workflow expressibility -- whether any of these should ALSO become
# YAML keys) is deliberately NOT exercised here: manifest completeness comes
# first, and coupling the two would make the reproducibility record wait on a
# schema decision.

_RESULT_AFFECTING_KEYS = (
    "allow_salts",            # which chemical entity is docked
    "optimize_existing_3d",   # what geometry is docked
    "include_hetatm",         # which interactions are detectable
    "ligand_reference",       # which chemistry drives interaction typing
    "validate",               # which complexes survive to be analyzed
)


def _minimal_workflow(tmp_path, **extra):
    import yaml
    receptor = tmp_path / "r.pdb"
    receptor.write_text("END\n")
    doc = {
        "receptor": str(receptor),
        "ligands": str(tmp_path / "ligs.sdf"),
        "output": {"interactions_csv": str(tmp_path / "out.csv")},
    }
    doc.update(extra)
    # DD-464: a run with no docking box is refused.
    doc.setdefault("docking", {"box": {"center": [0.0, 0.0, 0.0]}})
    path = tmp_path / "wf.yaml"
    path.write_text(yaml.safe_dump(doc))
    return path


@pytest.mark.parametrize("key", _RESULT_AFFECTING_KEYS)
def test_result_affecting_parameter_is_recorded_in_effective_configuration(tmp_path, key):
    from dock2md.workflow_config import load_workflow_config

    workflow = load_workflow_config(_minimal_workflow(tmp_path))
    assert key in workflow.effective_configuration, (
        f"'{key}' can change the scientific result of a run but is absent from "
        "the manifest's effective configuration -- a run would leave no record "
        "of the choice (DD-130 Rule 1)."
    )


def test_result_affecting_defaults_are_recorded_not_omitted(tmp_path):
    """
    Recording only non-default values would be worse than useless: a reader
    could not distinguish 'defaulted' from 'this Dock2MD version did not
    record it', which is exactly the ambiguity DD-130 exists to remove.
    """

    from dock2md.workflow_config import load_workflow_config

    eff = load_workflow_config(_minimal_workflow(tmp_path)).effective_configuration
    assert eff["allow_salts"] is False
    assert eff["optimize_existing_3d"] is False
    assert eff["include_hetatm"] is False
    assert eff["ligand_reference"] is None
    assert eff["validate"] is True


def test_result_affecting_overrides_reach_effective_configuration(tmp_path):
    """The recorded value must be the RESOLVED one, not the parser default."""

    from dock2md.workflow_config import load_workflow_config

    workflow = load_workflow_config(
        _minimal_workflow(tmp_path),
        cli_overrides={
            "allow_salts": True,
            "optimize_existing_3d": True,
            "include_hetatm": True,
            "validate": False,
        },
    )
    eff = workflow.effective_configuration
    assert eff["allow_salts"] is True
    assert eff["optimize_existing_3d"] is True
    assert eff["include_hetatm"] is True
    assert eff["validate"] is False
    # And must agree with what RunEngine will actually use.
    assert eff["allow_salts"] == workflow.run_config.allow_salts
    assert eff["include_hetatm"] == workflow.run_config.include_hetatm
    assert eff["validate"] == workflow.run_config.validate


def test_ligand_reference_recorded_as_string_not_path_object(tmp_path):
    """
    The manifest is serialized to JSON, so a Path would not survive. Recording
    it as a string is what makes the entry actually readable from the file.
    """

    import json
    from dock2md.workflow_config import load_workflow_config

    ref = tmp_path / "chem.sdf"
    ref.write_text("")
    workflow = load_workflow_config(
        _minimal_workflow(tmp_path, ligand_reference=str(ref))
    )
    recorded = workflow.effective_configuration["ligand_reference"]
    assert isinstance(recorded, str)
    assert recorded.endswith("chem.sdf")
    json.dumps(workflow.effective_configuration)


def test_result_affecting_flags_are_not_silently_dropped_under_config(monkeypatch, tmp_path):
    """
    Regression, DD-130. These flags were accepted by argparse but absent
    from `_run_run`'s override list, so under `--config` they were parsed
    and then discarded without warning: `run --config wf.yaml
    --include-hetatm` produced a run with NO water/metal atoms, silently
    changing which interactions PLIP could detect.

    Exercised through the real CLI, because the defect lived in the
    override list rather than in the loader -- a loader-level test with
    hand-built overrides passes either way and would not have caught it.
    """

    fake_engine = _patch_run_engine(monkeypatch)
    receptor = tmp_path / "r.pdb"
    receptor.write_text("END\n")
    path = _minimal_workflow(tmp_path)

    args = _parse_run([
        "--config", str(path),
        "--receptor", str(receptor),
        "--include-hetatm", "--allow-salts", "--optimize-existing-3d",
        "--no-validate", "--embedding-seed", "7",
    ])
    CLI()._run_run(args)

    config = fake_engine.captured[0][0]
    assert config.include_hetatm is True
    assert config.allow_salts is True
    assert config.optimize_existing_3d is True
    assert config.validate is False
    assert config.embedding_seed == 7


def test_omitted_result_affecting_flags_keep_their_defaults_under_config(monkeypatch, tmp_path):
    """
    The other half of the contract: a store_true flag left off must never
    be forwarded as an explicit False, mirroring --autobox-receptor.
    """

    fake_engine = _patch_run_engine(monkeypatch)
    receptor = tmp_path / "r.pdb"
    receptor.write_text("END\n")
    args = _parse_run(["--config", str(_minimal_workflow(tmp_path)),
                       "--receptor", str(receptor)])
    CLI()._run_run(args)

    config = fake_engine.captured[0][0]
    assert config.include_hetatm is False
    assert config.allow_salts is False
    assert config.optimize_existing_3d is False
    assert config.validate is True
    assert config.embedding_seed == 42


# ---------------------------------------------------------------------------
# DD-227: `ligand_chemistry` is an alias for `ligand_reference`.
# ---------------------------------------------------------------------------


def test_ligand_chemistry_resolves_to_the_same_chemistry_authority(tmp_path):
    """
    `ligand_chemistry` names what the file supplies rather than the fact
    that it is a reference. It must resolve exactly as `ligand_reference`
    does -- one authority, two spellings.
    """

    from dock2md.workflow_config import load_workflow_config

    ref = tmp_path / "chem.sdf"
    ref.write_text("")
    workflow = load_workflow_config(_minimal_workflow(tmp_path, ligand_chemistry=str(ref)))
    assert workflow.run_config.ligand_reference == ref
    assert workflow.effective_configuration["ligand_reference"].endswith("chem.sdf")


def test_ligand_chemistry_is_recorded_in_the_manifest_like_ligand_reference(tmp_path):
    """
    Provenance must not depend on which spelling the user chose: the
    resolved path is recorded under the existing `ligand_reference`
    field either way.
    """

    import json
    from dock2md.workflow_config import load_workflow_config

    ref = tmp_path / "chem.sdf"
    ref.write_text("")
    aliased = load_workflow_config(_minimal_workflow(tmp_path, ligand_chemistry=str(ref)))
    canonical = load_workflow_config(_minimal_workflow(tmp_path, ligand_reference=str(ref)))
    assert aliased.effective_configuration["ligand_reference"] == (
        canonical.effective_configuration["ligand_reference"]
    )
    json.dumps(aliased.effective_configuration)


def test_ligand_chemistry_and_ligand_reference_together_is_refused(tmp_path):
    """
    Two names for one authority in a single document is a refusal, not a
    precedence rule: whichever the loader picked would be a guess, and a
    silently ignored second declaration of the chemistry source is the
    exact class of silent decision this project refuses elsewhere.
    """

    import pytest
    from dock2md.workflow_config.types import WorkflowConfigError
    from dock2md.workflow_config import load_workflow_config

    with pytest.raises(WorkflowConfigError, match="not both"):
        load_workflow_config(
            _minimal_workflow(
                tmp_path,
                ligand_chemistry="a.sdf",
                ligand_reference="b.sdf",
            )
        )


def test_cli_ligand_reference_still_overrides_either_yaml_spelling(tmp_path):
    """
    DD-142's CLI > YAML precedence is unchanged by the alias; the alias
    adds a spelling, not a new precedence tier.
    """

    from dock2md.workflow_config import load_workflow_config

    cli_ref = tmp_path / "from_cli.sdf"
    cli_ref.write_text("")
    workflow = load_workflow_config(
        _minimal_workflow(tmp_path, ligand_chemistry="from_yaml.sdf"),
        cli_overrides={"ligand_reference": str(cli_ref)},
    )
    assert workflow.run_config.ligand_reference == cli_ref
