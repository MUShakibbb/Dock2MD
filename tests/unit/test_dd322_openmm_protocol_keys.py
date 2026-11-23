"""
test_dd322_openmm_protocol_keys.py

DD-322 (campaign F-16): `engine: openmm` accepted eight protocol keys in GROMACS vocabulary and never
read them, carried most into the plan, and the provenance called `tcoupl` and `pcoupl` "preserved as
declared" for a run that used a Langevin thermostat and a Monte Carlo barostat.

Now: a non-default value of those keys is refused when the config is read (the shipped defaults still
load), the plan of an OpenMM run produces no outcome for the coupling keys it does not read, and what
OpenMM did use is recorded with the run and stated in `PROVENANCE.md`.

What must not change: `engine: gromacs` accepts and honours every one of these keys, and its plan has
the outcomes it always had.
"""

from __future__ import annotations

import shutil
from pathlib import Path
from types import SimpleNamespace

import pytest
import yaml

from dock2md.exceptions import Dock2MDError
from dock2md.execution_policy import ExecutionPolicy, ScientificValidator
from dock2md.force_field_policy import get_receptor_policy
from dock2md.md_workflow_config import (
    _OPENMM_UNUSED_ADVANCED_KEYS, _OPENMM_UNUSED_FLAT_KEYS, _refuse_unused_openmm_protocol_keys,
    load_md_workflow_config,
)
from dock2md.md_run_orchestrator import _openmm_execution_record
from dock2md.publication_provenance import write_provenance_markdown
from dock2md.run_manifest import MDStageDetail, RunManifest
from tests.unit.test_execution_policy import _fake_prepared_system

RECEPTOR = Path(__file__).parent.parent / "fixtures" / "rdock" / "1YET_receptor.pdb"
REPO = Path(__file__).resolve().parents[2]


def _yaml(tmp_path: Path, protocol_block: str, engine: str = "openmm") -> Path:
    shutil.copy(RECEPTOR, tmp_path / "receptor.pdb")
    path = tmp_path / "md.yaml"
    path.write_text(
        f"engine: {engine}\n"
        "force_field:\n  gaff2:\n    enabled: true\n"
        "input:\n  apo:\n    file: receptor.pdb\n"
        f"protocol:\n{protocol_block}"
        "output:\n  workspace: run_output\n",
        encoding="utf-8",
    )
    return path


# ---- the table of defaults must be ExecutionPolicy's own ------------------------------------


def test_the_defaults_in_the_table_are_the_ones_execution_policy_uses():
    """A drift guard: if a default changes in one place, the refusal would refuse the new default or accept the old."""

    policy = get_receptor_policy("GAFF2", require_ff_dir=False)
    settings = {stage: ExecutionPolicy()._stage_settings(stage, {}, policy) for stage in ("em", "nvt", "npt", "production")}
    seen = {**settings["em"], **settings["nvt"], **settings["npt"]}
    for key, (default, _) in _OPENMM_UNUSED_FLAT_KEYS.items():
        assert seen[key] == default, key
    assert seen["tau_t_ps"] == _OPENMM_UNUSED_ADVANCED_KEYS["tau_t_ps"][0]
    assert seen["tau_p_ps"] == _OPENMM_UNUSED_ADVANCED_KEYS["tau_p_ps"][0]
    assert seen["compressibility_bar"] == _OPENMM_UNUSED_ADVANCED_KEYS["compressibility_bar"][0]
    assert seen["emtol"] == _OPENMM_UNUSED_ADVANCED_KEYS["emtol_kj_mol_nm"][0]
    assert "energy_output_interval_ps" not in seen  # no default: `None` in the table


# ---- the refusal -----------------------------------------------------------------------------


@pytest.mark.parametrize("block", [
    "  tcoupl: nose-hoover\n",
    "  pcoupl: parrinello-rahman\n",
    "  pcoupltype: semiisotropic\n",
    "  advanced:\n    tau_t_ps: 5.0\n",
    "  advanced:\n    tau_p_ps: 20.0\n",
    "  advanced:\n    compressibility_bar: 1.0e-6\n",
    "  advanced:\n    emtol_kj_mol_nm: 10.0\n",
    "  advanced:\n    energy_output_interval_ps: 0.5\n",
], ids=["tcoupl", "pcoupl", "pcoupltype", "tau_t", "tau_p", "compressibility", "emtol", "energy-interval"])
def test_a_non_default_gromacs_only_key_is_refused_for_openmm(tmp_path, block):
    with pytest.raises(Dock2MDError) as caught:
        load_md_workflow_config(_yaml(tmp_path, block))
    error = caught.value
    text = " | ".join(str(p) for p in (error, getattr(error, "expected", ""), getattr(error, "found", ""), getattr(error, "fix_suggestion", "")))
    assert "engine: openmm does not read" in text
    key = block.split(":")[0].split()[-1] if "advanced" not in block else block.splitlines()[1].split(":")[0].strip()
    assert key in text
    assert "engine: gromacs" in text  # the fix names the engine that honours it


@pytest.mark.parametrize("block", [
    "  tcoupl: v-rescale\n  pcoupl: c-rescale\n  pcoupltype: isotropic\n",
    "  advanced:\n    tau_t_ps: 0.1\n    tau_p_ps: 2.0\n    compressibility_bar: 4.5e-5\n    emtol_kj_mol_nm: 1000.0\n",
    "  temperature_k: 310.0\n  advanced:\n    cutoff_nm: 1.2\n",
    "  temperature_k: 300.0\n",
], ids=["flat-defaults", "advanced-defaults", "keys-openmm-reads", "no-gromacs-only-key"])
def test_the_defaults_and_the_keys_openmm_reads_still_load(tmp_path, block):
    assert load_md_workflow_config(_yaml(tmp_path, block)).engine == "openmm"


@pytest.mark.parametrize("block", [
    "  tcoupl: V-rescale\n",
    "  tcoupl: ' v-rescale '\n",
    "  pcoupl: C-rescale\n",
    "  pcoupltype: Isotropic\n",
], ids=["manual-spelling", "padded", "pcoupl-case", "pcoupltype-case"])
def test_the_default_in_another_case_or_with_padding_is_still_the_default(tmp_path, block):
    """GROMACS and `_validate_thermostat_barostat` read these names case-insensitively; a spelling that loaded before still loads."""

    assert load_md_workflow_config(_yaml(tmp_path, block)).engine == "openmm"


def test_a_null_coupling_key_is_reported_by_the_type_check_not_as_an_unread_key(tmp_path):
    with pytest.raises(Dock2MDError) as caught:
        load_md_workflow_config(_yaml(tmp_path, "  tcoupl: null\n"))
    assert "does not read" not in str(caught.value) and "unsupported type" in str(caught.value)


def test_an_empty_advanced_block_still_loads_for_openmm(tmp_path):
    assert load_md_workflow_config(_yaml(tmp_path, "  advanced: null\n")).engine == "openmm"


@pytest.mark.parametrize("block", [
    "  tcoupl: nose-hoover\n  pcoupl: parrinello-rahman\n  advanced:\n    tau_t_ps: 5.0\n    energy_output_interval_ps: 0.5\n",
])
def test_gromacs_still_accepts_and_honours_every_one_of_them(tmp_path, block):
    config = load_md_workflow_config(_yaml(tmp_path, block, engine="gromacs"))
    assert config.protocol["tcoupl"] == "nose-hoover" and config.protocol["advanced"]["tau_t_ps"] == 5.0


def test_the_cli_engine_override_is_checked_too(tmp_path):
    """`--engine openmm` over a YAML that says gromacs reaches the same refusal."""

    path = _yaml(tmp_path, "  tcoupl: nose-hoover\n", engine="gromacs")
    with pytest.raises(Dock2MDError):
        load_md_workflow_config(path, cli_overrides={"engine": "openmm"})


def test_every_refused_key_is_named_at_once(tmp_path):
    with pytest.raises(Dock2MDError) as caught:
        load_md_workflow_config(_yaml(tmp_path, "  tcoupl: berendsen\n  advanced:\n    tau_t_ps: 5.0\n"))
    assert "protocol.tcoupl" in str(caught.value) and "protocol.advanced.tau_t_ps" in str(caught.value)


def test_no_shipped_template_or_corpus_openmm_config_is_refused():
    """The visible defaults of the templates (v-rescale, c-rescale, isotropic) must keep loading."""

    paths = sorted((REPO / "src" / "dock2md" / "templates").glob("md_*.yaml")) + sorted(REPO.glob("experiments/*/md_*openmm*.yaml"))
    assert len(paths) >= 5
    for path in paths:
        document = yaml.safe_load(path.read_text(encoding="utf-8"))
        _refuse_unused_openmm_protocol_keys(document.get("protocol") or {})  # must not raise


# ---- the plan --------------------------------------------------------------------------------


_COUPLING = {"tcoupl", "pcoupl", "pcoupltype"}


def _fields(outcomes):
    return {o.field_name for o in outcomes}


def test_an_openmm_plan_has_no_outcome_for_the_coupling_keys_it_does_not_read():
    prepared = _fake_prepared_system("GAFF2")
    plan = ExecutionPolicy().build_plan(prepared, {"tcoupl": "v-rescale", "pcoupl": "c-rescale"}, engine="openmm")
    fields = _fields(plan.validation_outcomes)
    assert not fields & _COUPLING
    assert {"temperature_k", "pressure_bar", "seed"} <= fields  # what OpenMM reads is still validated and recorded


def test_the_gromacs_plan_is_exactly_what_it_was():
    prepared = _fake_prepared_system("GAFF2")
    protocol = {"tcoupl": "v-rescale", "pcoupl": "c-rescale", "pcoupltype": "isotropic"}
    default = ExecutionPolicy().build_plan(prepared, protocol)
    explicit = ExecutionPolicy().build_plan(prepared, protocol, engine="gromacs")
    assert default.validation_outcomes == explicit.validation_outcomes
    assert _COUPLING <= _fields(default.validation_outcomes)
    assert any("preserved as declared" in o.message for o in default.validation_outcomes if o.field_name in _COUPLING)


def test_the_openmm_plan_differs_from_the_gromacs_plan_only_by_the_coupling_outcomes():
    prepared = _fake_prepared_system("GAFF2")
    protocol = {"tcoupl": "v-rescale", "pcoupl": "c-rescale", "pcoupltype": "isotropic"}
    gromacs = ExecutionPolicy().build_plan(prepared, protocol).validation_outcomes
    openmm = ExecutionPolicy().build_plan(prepared, protocol, engine="openmm").validation_outcomes
    assert tuple(o for o in gromacs if o.field_name not in _COUPLING) == tuple(openmm)


@pytest.mark.parametrize("engine", ["gromacs", "openmm"])
def test_the_membrane_refusal_holds_for_either_engine_at_plan_time(engine):
    """A config that did not come through the loader must still meet the Type D refusal."""

    from dock2md.exceptions import ExecutionPolicyError

    with pytest.raises(ExecutionPolicyError, match="membrane"):
        ScientificValidator().validate_stage("npt", {"pcoupltype": "semiisotropic"}, engine)


def test_the_validator_default_engine_is_gromacs():
    outcomes = ScientificValidator().validate_stage("nvt", {"tcoupl": "v-rescale", "temperature_k": 300.0})
    assert "tcoupl" in _fields(outcomes)


# ---- what OpenMM did use is recorded and stated --------------------------------------------------


def _execution():
    from dock2md.execution_preferences import DevicePreference, OpenMMResolvedExecution

    return OpenMMResolvedExecution(
        device_preference=DevicePreference.CPU, platform_name="CPU", platform_source="device",
        available_platforms=("Reference", "CPU"),
    )


def test_the_execution_record_names_the_integrator_the_barostat_and_the_friction_that_ran():
    pytest.importorskip("openmm")
    record = _openmm_execution_record(_execution(), SimpleNamespace(friction_per_ps=2.5))
    assert record["platform"] == "CPU"  # the DD-261 content is untouched
    assert record["realization"] == {
        "thermostat": "LangevinMiddleIntegrator", "friction_per_ps": 2.5,
        "barostat": "MonteCarloBarostat (isotropic)", "barostat_frequency_steps": 25,
        "minimizer": "OpenMM LocalEnergyMinimizer, default tolerance",
    }


def test_the_barostat_frequency_is_openmms_own_default_not_a_copy_of_it():
    pytest.importorskip("openmm")
    from openmm import MonteCarloBarostat, unit

    record = _openmm_execution_record(_execution(), SimpleNamespace(friction_per_ps=1.0))
    assert record["realization"]["barostat_frequency_steps"] == MonteCarloBarostat(
        1.0 * unit.bar, 300.0 * unit.kelvin,
    ).getFrequency()


def test_no_execution_gives_no_record_and_no_backend_gives_no_realization():
    assert _openmm_execution_record(None, SimpleNamespace(friction_per_ps=1.0)) is None
    assert "realization" not in _openmm_execution_record(_execution(), None)


def _provenance(tmp_path, stage) -> str:
    path = tmp_path / "PROVENANCE.md"
    manifest = RunManifest()
    manifest.dock2md_version = "0.3.0rc2"
    manifest.md_stage = stage
    write_provenance_markdown(
        path, manifest, run_manifest_path=tmp_path / "run_manifest.json", citation_path=tmp_path / "CITATION.txt",
    )
    return path.read_text()


def _openmm_stage(with_realization: bool) -> MDStageDetail:
    execution = _openmm_execution_for_stage(with_realization)
    return MDStageDetail(force_field_family="GAFF2", gromacs_version="openmm 8.5.2", execution=execution)


def _openmm_execution_for_stage(with_realization: bool) -> dict:
    pytest.importorskip("openmm")
    record = _openmm_execution_record(_execution(), SimpleNamespace(friction_per_ps=2.5) if with_realization else None)
    return record


def test_the_provenance_states_the_coupling_openmm_used_and_that_the_gromacs_keys_are_not_used(tmp_path):
    text = _provenance(tmp_path, _openmm_stage(True))
    assert "- Coupling (OpenMM): LangevinMiddleIntegrator, friction 2.5 /ps; MonteCarloBarostat (isotropic), a move every 25 steps" in text
    assert "energy minimisation with OpenMM LocalEnergyMinimizer, default tolerance" in text
    assert "are not used by this engine" in text


def test_an_openmm_manifest_without_the_record_renders_no_coupling_line(tmp_path):
    assert "Coupling (OpenMM)" not in _provenance(tmp_path, _openmm_stage(False))


def test_a_gromacs_run_gets_no_coupling_line(tmp_path):
    assert "Coupling (OpenMM)" not in _provenance(tmp_path, MDStageDetail(force_field_family="GAFF2", gromacs_version="2026.3"))
