"""
DD-141 (DD-130 Rule 2): every scientific-policy parameter is expressible
in the workflow YAML.

Six parameters were recorded in the run manifest *because they change the
scientific result*, classified as "Scientific policy" in the Interface
Consistency Audit's Part B, and reachable only from the command line. A
user could commit a workflow file, re-run it exactly, and get different
chemistry -- audit finding R1.

Also covers the `dock_only` semantic collision: `interactions.enabled`
was documented as "disable PLIP" and had no runtime effect whatsoever.
"""

from __future__ import annotations

import pytest

from dock2md.exceptions import WriterError
from dock2md.resume import RunProvenance
from dock2md.run_manifest import build_effective_configuration
from dock2md.utils import RunConfig
from dock2md.workflow_config import WorkflowConfigError, load_workflow_config

# The six DD-130 Part B "Scientific policy" parameters.
SCIENTIFIC_POLICY = (
    "allow_salts", "optimize_existing_3d", "include_hetatm",
    "n_conformers", "embedding_seed", "validate",
)


def _write(tmp_path, body: str, *, output_extra: str = "") -> str:
    """
    `output_extra` adds lines INSIDE the single `output:` mapping. Tests
    must not append a second top-level `output:` in `body` -- PyYAML
    silently keeps the last duplicate, so such a document would still
    parse and the test would rest on shadowing rather than on intent.
    """
    receptor = tmp_path / "receptor.pdb"
    receptor.write_text("ATOM\n", encoding="utf-8")
    ligands = tmp_path / "library.smi"
    ligands.write_text("CCO ethanol\n", encoding="utf-8")
    document = f"""
meta:
  schema_version: 2
receptor: {receptor}
ligands: {ligands}
docking:
  engine: vina
  box:
    center: [0.0, 0.0, 0.0]
    size: [20.0, 20.0, 20.0]
output:
  interactions_csv: {tmp_path / "interactions.csv"}
{output_extra}
{body}
"""
    path = tmp_path / "workflow.yaml"
    path.write_text(document, encoding="utf-8")
    return str(path)


_ALL_KEYS_YAML = """
ligand_preparation:
  smiles_column: SMILES
  id_column: NAME
  sheet: Sheet2
  allow_salts: true
  optimize_existing_3d: true
  n_conformers: 33
  embedding_seed: 4242
complex_reconstruction:
  include_hetatm: true
  validate: false
"""


# ---------- R1: every scientific-policy parameter is YAML-expressible ----------


def test_every_scientific_policy_parameter_reaches_run_config(tmp_path):
    """
    The claim R1 makes, asserted over the whole set rather than key by
    key: a workflow file can state every parameter that changes the
    scientific result.
    """
    rc = load_workflow_config(_write(tmp_path, _ALL_KEYS_YAML)).run_config

    assert rc.allow_salts is True
    assert rc.optimize_existing_3d is True
    assert rc.include_hetatm is True
    assert rc.validate is False
    assert rc.n_conformers == 33
    assert rc.embedding_seed == 4242
    assert rc.smiles_column == "SMILES"
    assert rc.id_column == "NAME"
    assert rc.sheet == "Sheet2"


def test_no_scientific_policy_parameter_is_still_cli_only(tmp_path):
    """
    The completeness property. Every parameter the manifest records as
    scientific policy must be settable from YAML -- stated as a set
    operation so a seventh such parameter cannot be added without either
    a YAML key or a deliberate change here.
    """
    import dock2md.workflow_config as wc

    yaml_keys = set()
    for name in dir(wc):
        value = getattr(wc, name)
        if name.endswith("_KEYS") and isinstance(value, (set, frozenset)):
            yaml_keys |= set(value)

    missing = [p for p in SCIENTIFIC_POLICY if p not in yaml_keys]
    assert not missing, f"scientific-policy parameter(s) still CLI-only: {missing}"


def test_defaults_are_unchanged_when_the_sections_are_absent(tmp_path):
    """A workflow that says nothing new behaves exactly as it did before DD-141."""
    rc = load_workflow_config(_write(tmp_path, "")).run_config

    assert rc.allow_salts is False
    assert rc.optimize_existing_3d is False
    assert rc.include_hetatm is False
    assert rc.validate is True
    assert rc.n_conformers == 15
    assert rc.embedding_seed == 42
    assert rc.dock_only is False


def test_cli_overrides_yaml(tmp_path):
    """CLI > YAML > default, the existing precedence -- no new merge rule."""
    path = _write(tmp_path, _ALL_KEYS_YAML)
    cfg = load_workflow_config(path, cli_overrides={"n_conformers": 7, "embedding_seed": 1})

    assert cfg.run_config.n_conformers == 7
    assert cfg.run_config.embedding_seed == 1
    # Untouched by the override.
    assert cfg.run_config.sheet == "Sheet2"


def test_embedding_seed_accepts_zero_and_negative(tmp_path):
    """
    Any integer is a legal seed. It is deliberately not run through
    require_positive_int -- its only job is to make a stochastic
    embedding repeatable.
    """
    for seed in (0, -7):
        rc = load_workflow_config(
            _write(tmp_path, f"ligand_preparation:\n  embedding_seed: {seed}\n")
        ).run_config
        assert rc.embedding_seed == seed


def test_n_conformers_must_be_positive(tmp_path):
    with pytest.raises(WorkflowConfigError, match="n_conformers"):
        load_workflow_config(_write(tmp_path, "ligand_preparation:\n  n_conformers: 0\n"))


# ---------- DD-165: ligand_preparation.enabled -- real, not decorative ----------


def test_ligand_preparation_enabled_false_ignores_custom_values(tmp_path):
    """
    Same "enabled: false == as if the section were absent" idiom
    score_gate/interactions/flexible_docking already use -- lets a user
    who has already written out custom values turn the whole section
    off with one flag instead of deleting every line.
    """
    rc = load_workflow_config(_write(
        tmp_path,
        "ligand_preparation:\n"
        "  enabled: false\n"
        "  smiles_column: Compound_SMILES\n"
        "  n_conformers: 99\n"
        "  embedding_seed: 7\n",
    )).run_config
    assert rc.n_conformers == 15
    assert rc.embedding_seed == 42
    assert rc.smiles_column is None


def test_ligand_preparation_enabled_true_applies_custom_values(tmp_path):
    rc = load_workflow_config(_write(
        tmp_path, "ligand_preparation:\n  enabled: true\n  n_conformers: 99\n",
    )).run_config
    assert rc.n_conformers == 99


def test_ligand_preparation_absent_section_uses_defaults(tmp_path):
    rc = load_workflow_config(_write(tmp_path, "")).run_config
    assert rc.n_conformers == 15


def test_ligand_preparation_no_enabled_key_is_backward_compatible(tmp_path):
    """A pre-DD-165 workflow file with no `enabled` key keeps parsing exactly as before."""
    rc = load_workflow_config(_write(
        tmp_path, "ligand_preparation:\n  n_conformers: 42\n",
    )).run_config
    assert rc.n_conformers == 42


def test_ligand_preparation_enabled_wrong_type_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="boolean"):
        load_workflow_config(_write(
            tmp_path, "ligand_preparation:\n  enabled: yes please\n",
        ))


def test_unknown_keys_are_rejected_in_both_new_sections(tmp_path):
    with pytest.raises(WorkflowConfigError, match="Unknown key"):
        load_workflow_config(_write(tmp_path, "ligand_preparation:\n  nonesuch: 1\n"))
    with pytest.raises(WorkflowConfigError, match="Unknown key"):
        load_workflow_config(_write(tmp_path, "complex_reconstruction:\n  nonesuch: true\n"))


def test_wrong_types_are_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError):
        load_workflow_config(_write(tmp_path, "ligand_preparation:\n  allow_salts: yes please\n"))
    with pytest.raises(WorkflowConfigError, match="non-empty string"):
        load_workflow_config(_write(tmp_path, "ligand_preparation:\n  smiles_column: ''\n"))


# ---------- invocation independence, re-checked under the new keys ----------


def test_yaml_and_flags_produce_identical_effective_configuration(tmp_path):
    """
    DD-135's property, re-asserted now that YAML can set more. The two
    entry points must remain indistinguishable in what they record.
    """
    cfg = load_workflow_config(_write(tmp_path, _ALL_KEYS_YAML))
    equivalent = RunConfig(
        receptor=cfg.run_config.receptor, ligands=cfg.run_config.ligands,
        csv_output=cfg.run_config.csv_output, score_threshold=cfg.run_config.score_threshold,
        box_center=(0.0, 0.0, 0.0), box_size=(20.0, 20.0, 20.0), engine="vina",
        allow_salts=True, optimize_existing_3d=True, include_hetatm=True, validate=False,
        n_conformers=33, embedding_seed=4242,
        smiles_column="SMILES", id_column="NAME", sheet="Sheet2",
    )
    assert build_effective_configuration(equivalent) == cfg.effective_configuration


def test_resume_fingerprint_is_invocation_independent(tmp_path):
    """
    A run configured by YAML and the same run configured by flags must
    resume against each other, in both directions -- otherwise the
    fingerprint would encode HOW the run was launched rather than what
    it computes.
    """
    cfg = load_workflow_config(_write(tmp_path, _ALL_KEYS_YAML))
    equivalent = RunConfig(
        receptor=cfg.run_config.receptor, ligands=cfg.run_config.ligands,
        csv_output=cfg.run_config.csv_output, score_threshold=cfg.run_config.score_threshold,
        box_center=(0.0, 0.0, 0.0), box_size=(20.0, 20.0, 20.0), engine="vina",
        allow_salts=True, optimize_existing_3d=True, include_hetatm=True, validate=False,
        n_conformers=33, embedding_seed=4242,
        smiles_column="SMILES", id_column="NAME", sheet="Sheet2",
    )
    RunProvenance.capture(cfg.run_config, "1.0.0").check_compatible(equivalent, "1.0.0")
    RunProvenance.capture(equivalent, "1.0.0").check_compatible(cfg.run_config, "1.0.0")


def test_pre_dd141_checkpoints_remain_compatible(tmp_path):
    """
    The claim the execution brief expected to fail, and the reason this
    DD does not carry a migration note.

    All six parameters were ALREADY keys in the resume fingerprint before
    DD-141 -- exposing them in YAML added no key. A fingerprint captured
    from a defaults-only config (which is what any pre-DD-141 checkpoint
    is) therefore still validates against a workflow that sets none of
    them. Adding a KEY breaks checkpoints; adding a way to SET an
    existing key does not.
    """
    before = RunProvenance.capture(
        RunConfig(
            receptor=tmp_path / "receptor.pdb", ligands=str(tmp_path / "library.smi"),
            csv_output=tmp_path / "interactions.csv", score_threshold=float("inf"),
            box_center=(0.0, 0.0, 0.0), box_size=(20.0, 20.0, 20.0), engine="vina",
        ),
        "1.0.0",
    )
    after = load_workflow_config(_write(tmp_path, "")).run_config
    before.check_compatible(after, "1.0.0")  # must not raise


def test_setting_a_scientific_policy_key_does_refuse_resume(tmp_path):
    """The other half: the fingerprint still does its job across a real change."""
    before = RunProvenance.capture(load_workflow_config(_write(tmp_path, "")).run_config, "1.0.0")
    after = load_workflow_config(
        _write(tmp_path, "ligand_preparation:\n  allow_salts: true\n")
    ).run_config

    with pytest.raises(WriterError, match="allow_salts"):
        before.check_compatible(after, "1.0.0")


def test_input_binding_is_recorded_but_not_compared(tmp_path):
    """
    DD-141's split for smiles_column/id_column/sheet: the manifest
    records them (a manifest omitting which column held the SMILES cannot
    reproduce the run), the resume fingerprint does not (the library's
    contents are pinned by candidate_index ordering, and `ligands` itself
    is excluded on the same grounds).
    """
    from dock2md.resume import _snapshot_effective_config

    rc = load_workflow_config(_write(tmp_path, _ALL_KEYS_YAML)).run_config
    recorded = build_effective_configuration(rc)
    compared = _snapshot_effective_config(rc)

    for key in ("smiles_column", "id_column", "sheet"):
        assert key in recorded, f"{key} must be recorded in the manifest"
        assert key not in compared, f"{key} must not be compared on resume"


# ---------- dock_only: exactly one way to say it ----------


def test_interactions_disabled_is_dock_only(tmp_path):
    """
    The collision resolved. `interactions.enabled: false` was documented
    as "disable PLIP" and had NO runtime effect -- RunEngine never read
    it. It now sets the capability that really does skip reconstruction,
    PLIP and ranking.
    """
    cfg = load_workflow_config(_write(
        tmp_path, "interactions:\n  enabled: false\n",
        output_extra="  keep_raw_docking_output: true",
    ))
    assert cfg.run_config.dock_only is True
    assert cfg.interactions_enabled is False


def test_dock_only_requires_somewhere_to_put_the_poses(tmp_path):
    """
    Refused in the parser's own vocabulary rather than letting
    RunConfig's message surface naming a field no YAML user has seen.
    """
    with pytest.raises(WorkflowConfigError, match="keep_raw_docking_output"):
        load_workflow_config(_write(tmp_path, "interactions:\n  enabled: false\n"))


def test_dock_only_allows_ranking_on_docking_derived_metrics(tmp_path):
    """
    DD-468 supersedes the DD-141 refusal of a `ranking:` section in a
    dock-only run: a ranking on the docking score needs no interaction
    records. What still needs them is refused by name (next test, and the
    interaction-derived-metric test below).
    """
    cfg = load_workflow_config(_write(
        tmp_path,
        "interactions:\n  enabled: false\n"
        "ranking:\n  strategy: single\n  primary_metric: docking_score\n"
        "  metrics: [docking_score]\n",
        output_extra=(
            "  keep_raw_docking_output: true\n"
            f"  final_ranking_csv: {tmp_path / 'ranked.csv'}"
        ),
    ))
    assert cfg.run_config.dock_only is True
    assert cfg.ranking_spec is not None


def test_dock_only_refuses_ranking_on_heavy_atom_normalised_score(tmp_path):
    with pytest.raises(WorkflowConfigError, match="docking_score_per_heavy_atom"):
        load_workflow_config(_write(
            tmp_path,
            "interactions:\n  enabled: false\n"
            "ranking:\n  strategy: single\n  primary_metric: docking_score\n"
            "  metrics: [docking_score_per_heavy_atom]\n",
            output_extra=(
                "  keep_raw_docking_output: true\n"
                f"  final_ranking_csv: {tmp_path / 'ranked.csv'}"
            ),
        ))


def test_interaction_derived_metric_error_still_wins(tmp_path):
    """
    Ordering. A document with an interaction-derived metric AND
    interactions disabled has several problems; the user must be shown
    the specific one that names the metric, not the coarser dock-only
    conflicts introduced by DD-141.
    """
    with pytest.raises(WorkflowConfigError, match="interactions.enabled is false"):
        load_workflow_config(_write(
            tmp_path,
            "interactions:\n  enabled: false\n"
            "ranking:\n  strategy: single\n  primary_metric: hydrogen_bonds\n"
            "  metrics: [hydrogen_bonds]\n",
            output_extra=(
                "  keep_raw_docking_output: true\n"
                f"  final_ranking_csv: {tmp_path / 'ranked.csv'}"
            ),
        ))
