"""
DD-301 (campaign F-3/F-4): engine: openmm must honour `protocol.constraints`
and `protocol.advanced.cutoff_nm`, not accept and ignore them.

Before the fix every createSystem site hard-coded `HBonds` and a 1.0 nm cutoff,
so a config of `constraints: all-bonds` with `timestep_fs: 4.0` (which the
validator REQUIRES for a 4 fs step) ran a 4 fs simulation with X-H constraints
only. The check here is on the serialized System, not on a recorded setting.
"""

from __future__ import annotations

import shutil
from pathlib import Path

import pytest
from openmm import NonbondedForce, XmlSerializer, unit

from dock2md.exceptions import PreparationError
from dock2md.md_run_orchestrator import _build_preparation_backend
from dock2md.md_workflow_config import load_md_workflow_config
from dock2md.openmm_backend import OpenMMPreparationBackend

RECEPTOR = Path(__file__).parent.parent / "fixtures" / "rdock" / "1YET_receptor.pdb"


def _system(prepared):
    return XmlSerializer.deserialize(Path(prepared.topology_path).read_text(encoding="utf-8"))


def _cutoff_nm(system) -> float:
    force = next(f for f in system.getForces() if isinstance(f, NonbondedForce))
    return force.getCutoffDistance().value_in_unit(unit.nanometer)


def _heavy_constraints(system) -> int:
    """
    Constraints between two heavy atoms. Total constraint counts are NOT
    comparable across separately prepared systems: `Modeller.addSolvent` is
    non-deterministic (DD-306), so each preparation has its own number of
    waters, and each rigid water adds three constraints. A constraint with a
    hydrogen end (X-H bonds, and water's O-H and H-H) is excluded, which leaves
    exactly what `all-bonds` adds over `h-bonds`, independent of the water count.
    """

    def heavy(i: int) -> bool:
        return system.getParticleMass(i).value_in_unit(unit.dalton) > 3.0

    return sum(
        1 for k in range(system.getNumConstraints())
        if all(heavy(i) for i in system.getConstraintParameters(k)[:2])
    )


@pytest.fixture(scope="module")
def prepared_systems(tmp_path_factory):
    """One small real apo preparation per setting (padding kept small for speed)."""

    out = {}
    for name, kwargs in {
        "default": {},
        "all_bonds": {"constraints": "all-bonds"},
        "cutoff12": {"cutoff_nm": 1.2},
    }.items():
        ws = tmp_path_factory.mktemp(name)
        backend = OpenMMPreparationBackend(padding_nm=0.5, **kwargs)
        out[name] = _system(backend.prepare_apo(RECEPTOR, "GAFF2", ws))
    return out


def test_default_is_unchanged_h_bonds_and_one_nm(prepared_systems):
    assert _cutoff_nm(prepared_systems["default"]) == pytest.approx(1.0)


def test_all_bonds_adds_heavy_atom_constraints(prepared_systems):
    """Fails on main: all-bonds produced the SAME constraint count as h-bonds."""

    assert _heavy_constraints(prepared_systems["default"]) == 0
    assert _heavy_constraints(prepared_systems["all_bonds"]) > 500


def test_explicit_cutoff_reaches_the_nonbonded_force(prepared_systems):
    """Fails on main: cutoff_nm 1.2 produced a 1.0 nm force."""

    assert _cutoff_nm(prepared_systems["cutoff12"]) == pytest.approx(1.2)
    # ...and the constraint mode did not change with it (all-bonds adds >500).
    assert _heavy_constraints(prepared_systems["cutoff12"]) == 0


@pytest.mark.parametrize("bad", ["bonds", "all_bonds", "", "H-BONDS"])
def test_unknown_constraints_value_is_refused(bad):
    with pytest.raises(PreparationError, match="protocol.constraints"):
        OpenMMPreparationBackend(constraints=bad)


@pytest.mark.parametrize("bad", [0, -1.0])
def test_non_positive_cutoff_is_refused(bad):
    with pytest.raises(PreparationError, match="cutoff_nm"):
        OpenMMPreparationBackend(cutoff_nm=bad)


def _apo_yaml(tmp_path: Path, protocol_block: str) -> Path:
    shutil.copy(RECEPTOR, tmp_path / "receptor.pdb")
    path = tmp_path / "md.yaml"
    path.write_text(
        "engine: openmm\n"
        "force_field:\n  gaff2:\n    enabled: true\n"
        "input:\n  apo:\n    file: receptor.pdb\n"
        f"protocol:\n{protocol_block}"
        "output:\n  workspace: run_output\n",
        encoding="utf-8",
    )
    return path


def test_the_yaml_reaches_the_backend_through_the_real_loader(tmp_path):
    """The caller's exact path: YAML -> load_md_workflow_config -> _build_preparation_backend."""

    config = load_md_workflow_config(_apo_yaml(
        tmp_path,
        "  timestep_fs: 4.0\n  constraints: all-bonds\n  advanced:\n    cutoff_nm: 1.2\n",
    ))
    backend = _build_preparation_backend(config, None)
    assert backend.constraints_name == "all-bonds"
    assert backend.cutoff_nm == pytest.approx(1.2)


def test_an_unset_protocol_keeps_the_defaults_through_the_real_loader(tmp_path):
    backend = _build_preparation_backend(
        load_md_workflow_config(_apo_yaml(tmp_path, "  temperature_k: 300.0\n")), None,
    )
    assert backend.constraints_name == "h-bonds"
    # DD-330: through `md run` the unset cutoff is the force field's own (GAFF2 1.2 nm), no longer the
    # backend's 1.0 nm fallback, which `test_default_is_unchanged_h_bonds_and_one_nm` still pins for a
    # backend built directly. This assertion pinned the decision DD-330 supersedes.
    assert backend.cutoff_nm == pytest.approx(1.2)
