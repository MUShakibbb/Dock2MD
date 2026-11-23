"""
test_dd324_gromacs_prepared_system_reuse.py

DD-324 (campaign F-18): `gmx genion` places the neutralising ion at a random water, and
`md run --resume` repeats preparation, so the prepared system on disk stopped being the one
that was simulated. `GROMACSPreparationBackend` now reuses the prepared system of an earlier
preparation of IDENTICAL inputs, as DD-306 does for OpenMM, and regenerates otherwise.

The engine is a fake that writes a different `system_ions.gro` on every call, which is the
property of `genion` that matters here.
"""

from __future__ import annotations

import itertools
from pathlib import Path
from types import SimpleNamespace

import pytest

import dock2md.gromacs_backend as gb
from dock2md.preparation_engine import PreparationProvenance, PreparedSystem
from dock2md.solvation import resolve_solvation_config


class _Pose:
    """The two RDKit calls the fingerprint makes."""

    def __init__(self, xyz):
        self._xyz = xyz

    def GetConformer(self):
        return SimpleNamespace(GetAtomPosition=lambda i: self._xyz[i])

    def GetAtoms(self):
        return [SimpleNamespace(GetSymbol=lambda: "C", GetIdx=lambda i=i: i) for i in range(len(self._xyz))]


class _FakeEngine:
    ff_dir_overrides: dict = {}
    gmx_bin = None
    timeout = None

    def __init__(self):
        self.calls = 0
        self._counter = itertools.count(1)
        self.record_present_at_call: list[bool] = []

    def _write(self, workspace: Path, with_ligand: bool) -> PreparedSystem:
        workspace = Path(workspace)
        self.calls += 1
        self.record_present_at_call.append((workspace / "prepared.json").exists())
        workspace.mkdir(parents=True, exist_ok=True)
        top, gro = workspace / "receptor.top", workspace / "system_ions.gro"
        top.write_text("[ system ]\nfake\n", encoding="utf-8")
        gro.write_text(f"ion placed at water {next(self._counter)}\n", encoding="utf-8")  # differs per call
        (workspace / "#receptor.top.1#").write_text("gmx backup\n", encoding="utf-8")
        provenance = PreparationProvenance(
            ligand_topology=None, receptor_source_path=Path("r.pdb"), receptor_force_field="amber14sb",
            ions_added={"NA": 0, "CL": 1}, gmx_version="GROMACS 2026.3", resolved_solvation={"box_type": "cubic"},
        )
        return PreparedSystem(
            topology_path=top, coordinate_path=gro, force_field_family="GAFF2", water_model="tip3p",
            declared_net_charge=1.0, actual_net_charge=0.0, provenance=provenance,
        )

    def prepare_apo(self, receptor_path, force_field_family, workspace, *, solvation_config=None):
        return self._write(workspace, False)

    def prepare(self, receptor_path, ligand_topology, docked_ligand_mol, workspace, *, solvation_config=None):
        return self._write(workspace, True)


@pytest.fixture
def backend(monkeypatch):
    monkeypatch.setattr(gb, "_resolve_gmx", lambda gmx_bin: "/usr/bin/gmx")
    monkeypatch.setattr(gb, "gmx_version", lambda gmx, timeout: "GROMACS 2026.3")
    instance = gb.GROMACSPreparationBackend()
    instance._engine = _FakeEngine()
    return instance


@pytest.fixture
def receptor(tmp_path):
    path = tmp_path / "receptor.pdb"
    path.write_text("ATOM      1  N   ALA A   1\n", encoding="utf-8")
    return path


def _apo(backend, tmp_path, receptor, **kwargs):
    kwargs.setdefault("solvation_config", resolve_solvation_config(None))
    return backend.prepare_apo(receptor, "GAFF2", tmp_path / "prep", **kwargs)


# ---- apo --------------------------------------------------------------------


def test_a_fresh_workspace_prepares_once_and_records_the_system(backend, tmp_path, receptor):
    prepared = _apo(backend, tmp_path, receptor)
    assert backend._engine.calls == 1
    record = (tmp_path / "prep" / "prepared.json").read_text(encoding="utf-8")
    assert "dd324-v2" in record and "system_ions.gro" in record
    assert "#receptor" not in record  # gmx's own backup files are not part of the system
    assert prepared.coordinate_path.name == "system_ions.gro"


def test_identical_inputs_reuse_the_system_and_do_not_rerun_the_engine(backend, tmp_path, receptor):
    first = _apo(backend, tmp_path, receptor)
    before = first.coordinate_path.read_bytes()
    second = _apo(backend, tmp_path, receptor)
    assert backend._engine.calls == 1
    assert second.coordinate_path.read_bytes() == before  # the ion was not placed again
    assert second.topology_path == first.topology_path and second.coordinate_path == first.coordinate_path
    assert second.provenance.ions_added == {"NA": 0, "CL": 1}
    assert second.actual_net_charge == 0.0 and second.declared_net_charge == 1.0
    assert second.provenance.gmx_version == "GROMACS 2026.3"
    assert second.provenance.resolved_solvation == {"box_type": "cubic"}
    assert second.provenance.ligand_topology is None


def test_a_changed_receptor_byte_prepares_again(backend, tmp_path, receptor):
    _apo(backend, tmp_path, receptor)
    receptor.write_text("ATOM      1  N   ALA A   2\n", encoding="utf-8")
    _apo(backend, tmp_path, receptor)
    assert backend._engine.calls == 2


def test_a_changed_solvation_value_prepares_again(backend, tmp_path, receptor):
    _apo(backend, tmp_path, receptor)
    _apo(backend, tmp_path, receptor, solvation_config=resolve_solvation_config({"box": {"distance_nm": 1.5}}))
    assert backend._engine.calls == 2


def test_a_changed_force_field_family_prepares_again(backend, tmp_path, receptor):
    _apo(backend, tmp_path, receptor)
    backend.prepare_apo(receptor, "CGenFF", tmp_path / "prep", solvation_config=resolve_solvation_config(None))
    assert backend._engine.calls == 2


def test_a_changed_gromacs_version_prepares_again(backend, tmp_path, receptor, monkeypatch):
    _apo(backend, tmp_path, receptor)
    monkeypatch.setattr(gb, "gmx_version", lambda gmx, timeout: "GROMACS 2027.1")
    _apo(backend, tmp_path, receptor)
    assert backend._engine.calls == 2


@pytest.mark.parametrize("damage", ["edit", "delete"])
def test_a_prepared_file_that_changed_or_vanished_prepares_again(backend, tmp_path, receptor, damage):
    _apo(backend, tmp_path, receptor)
    target = tmp_path / "prep" / "receptor.top"
    if damage == "edit":
        target.write_text("[ system ]\nedited\n", encoding="utf-8")
    else:
        target.unlink()
    _apo(backend, tmp_path, receptor)
    assert backend._engine.calls == 2


def test_the_old_record_is_removed_before_the_engine_regenerates(backend, tmp_path, receptor):
    """A half-written new system must never be vouched for by the old record."""

    _apo(backend, tmp_path, receptor)
    receptor.write_text("ATOM      1  N   ALA A   2\n", encoding="utf-8")
    _apo(backend, tmp_path, receptor)
    assert backend._engine.record_present_at_call == [False, False]


def test_a_record_of_another_schema_is_not_reused(backend, tmp_path, receptor):
    _apo(backend, tmp_path, receptor)
    record = tmp_path / "prep" / "prepared.json"
    record.write_text(record.read_text(encoding="utf-8").replace("dd324-v2", "dd324-v1"), encoding="utf-8")
    _apo(backend, tmp_path, receptor)
    assert backend._engine.calls == 2


def test_an_unreadable_record_prepares_again_instead_of_failing(backend, tmp_path, receptor):
    _apo(backend, tmp_path, receptor)
    (tmp_path / "prep" / "prepared.json").write_text("{not json", encoding="utf-8")
    _apo(backend, tmp_path, receptor)
    assert backend._engine.calls == 2


def test_a_workspace_with_files_but_no_record_prepares(backend, tmp_path, receptor):
    (tmp_path / "prep").mkdir()
    (tmp_path / "prep" / "system_ions.gro").write_text("stale\n", encoding="utf-8")
    _apo(backend, tmp_path, receptor)
    assert backend._engine.calls == 1


def test_files_the_engine_did_not_write_are_not_part_of_the_record(backend, tmp_path, receptor):
    """The orchestrator writes `derived_receptor.pdb` into `prep/` before preparing; rewriting it must not defeat reuse."""

    (tmp_path / "prep").mkdir()
    derived = tmp_path / "prep" / "derived_receptor.pdb"
    derived.write_text("derived\n", encoding="utf-8")
    _apo(backend, tmp_path, receptor)
    assert "derived_receptor.pdb" not in (tmp_path / "prep" / "prepared.json").read_text(encoding="utf-8")
    derived.write_text("derived, rewritten\n", encoding="utf-8")
    _apo(backend, tmp_path, receptor)
    assert backend._engine.calls == 1


def test_failing_to_write_the_record_does_not_fail_the_preparation(backend, tmp_path, receptor, monkeypatch):
    def boom(path, payload):
        raise OSError("disk full")

    monkeypatch.setattr(gb, "_atomic_write_json", boom)
    prepared = _apo(backend, tmp_path, receptor)
    assert prepared.coordinate_path.exists()
    assert not (tmp_path / "prep" / "prepared.json").exists()


def test_a_fingerprint_that_cannot_be_built_prepares_without_reuse(backend, tmp_path, receptor, monkeypatch):
    def boom(gmx_bin):
        raise RuntimeError("no gmx")

    monkeypatch.setattr(gb, "_resolve_gmx", boom)
    _apo(backend, tmp_path, receptor)
    _apo(backend, tmp_path, receptor)
    assert backend._engine.calls == 2
    assert not (tmp_path / "prep" / "prepared.json").exists()


# ---- complex ----------------------------------------------------------------


def _ligand(
    tmp_path, itp_text="[ moleculetype ]\nJZ4\n", header="created by acpype on Mon Oct  5 21:51:12 2026",
    directory="lig", prm_text=None, net_charge=0.0,
):
    itp = tmp_path / directory / "lig.itp"
    itp.parent.mkdir(exist_ok=True)
    itp.write_text(f"; lig.itp {header}\n{itp_text}", encoding="utf-8")
    if prm_text is not None:
        itp.with_suffix(".prm").write_text(prm_text, encoding="utf-8")
    coords = tmp_path / directory / "lig.gro"
    coords.write_text(f"lig.gro {header}\n1\n", encoding="utf-8")
    return SimpleNamespace(
        itp_path=itp, coordinate_path=coords,
        native_parameters=SimpleNamespace(net_charge=net_charge, force_field_family="GAFF2"),
    )


def _complex(backend, tmp_path, receptor, topology, pose):
    return backend.prepare(
        receptor, topology, pose, tmp_path / "prep", solvation_config=resolve_solvation_config(None),
    )


def test_a_complex_with_identical_inputs_is_reused_and_carries_the_current_ligand_topology(backend, tmp_path, receptor):
    topology, pose = _ligand(tmp_path), _Pose([(0.0, 0.0, 0.0), (1.5, 0.0, 0.0)])
    first = _complex(backend, tmp_path, receptor, topology, pose)
    again_topology = _ligand(tmp_path)  # a re-parameterisation: a new object, same content
    second = _complex(backend, tmp_path, receptor, again_topology, _Pose([(0.0, 0.0, 0.0), (1.5, 0.0, 0.0)]))
    assert backend._engine.calls == 1
    assert second.coordinate_path.read_bytes() == first.coordinate_path.read_bytes()
    assert second.provenance.ligand_topology is again_topology
    assert second.has_ligand


@pytest.mark.parametrize("what", ["itp", "pose"])
def test_a_changed_ligand_topology_or_pose_prepares_again(backend, tmp_path, receptor, what):
    topology, pose = _ligand(tmp_path), _Pose([(0.0, 0.0, 0.0), (1.5, 0.0, 0.0)])
    _complex(backend, tmp_path, receptor, topology, pose)
    if what == "itp":
        topology = _ligand(tmp_path, itp_text="[ moleculetype ]\nJZ4\n[ atoms ]\nchanged\n")
    else:
        pose = _Pose([(0.0, 0.0, 0.0), (1.6, 0.0, 0.0)])
    _complex(backend, tmp_path, receptor, topology, pose)
    assert backend._engine.calls == 2


def test_a_complex_and_an_apo_preparation_never_reuse_each_other(backend, tmp_path, receptor):
    _apo(backend, tmp_path, receptor)
    _complex(backend, tmp_path, receptor, _ligand(tmp_path), _Pose([(0.0, 0.0, 0.0)]))
    assert backend._engine.calls == 2


def test_a_pose_that_cannot_be_read_prepares_without_reuse(backend, tmp_path, receptor):
    topology = _ligand(tmp_path)
    _complex(backend, tmp_path, receptor, topology, object())
    _complex(backend, tmp_path, receptor, topology, object())
    assert backend._engine.calls == 2


def test_a_reparameterisation_that_differs_only_in_acpypes_creation_line_is_reused(backend, tmp_path, receptor):
    """The orchestrator re-parameterises on every invocation and ACPYPE stamps the time on line one (found on VAL-004)."""

    pose = _Pose([(0.0, 0.0, 0.0)])
    _complex(backend, tmp_path, receptor, _ligand(tmp_path, header="created by acpype on Mon Oct  5 21:51:12 2026"), pose)
    _complex(backend, tmp_path, receptor, _ligand(tmp_path, header="created by acpype on Mon Oct  5 22:30:01 2026"), pose)
    assert backend._engine.calls == 1


def test_a_change_beyond_acpypes_creation_line_still_prepares_again(backend, tmp_path, receptor):
    pose = _Pose([(0.0, 0.0, 0.0)])
    _complex(backend, tmp_path, receptor, _ligand(tmp_path), pose)
    _complex(backend, tmp_path, receptor, _ligand(tmp_path, itp_text="[ moleculetype ]\nJZ4\n[ atoms ]\nq=0.1\n"), pose)
    assert backend._engine.calls == 2


def test_a_header_that_is_not_acpypes_is_part_of_the_digest(backend, tmp_path, receptor):
    pose = _Pose([(0.0, 0.0, 0.0)])
    _complex(backend, tmp_path, receptor, _ligand(tmp_path, header="written by another tool on day 1"), pose)
    _complex(backend, tmp_path, receptor, _ligand(tmp_path, header="written by another tool on day 2"), pose)
    assert backend._engine.calls == 2


# ---- what else decides the system: review findings of 2026-10-05 -------------


def _second_call_prepares_again(backend, tmp_path, receptor, first, second):
    """`first` and `second` build the ligand lazily: both write into one directory, so they must not overlap."""

    pose = _Pose([(0.0, 0.0, 0.0)])
    _complex(backend, tmp_path, receptor, first(), pose)
    _complex(backend, tmp_path, receptor, second(), pose)
    return backend._engine.calls == 2


def test_a_changed_ligand_parameter_file_prepares_again(backend, tmp_path, receptor):
    assert _second_call_prepares_again(
        backend, tmp_path, receptor, lambda: _ligand(tmp_path, prm_text="[ bondtypes ]\n1\n"),
        lambda: _ligand(tmp_path, prm_text="[ bondtypes ]\n2\n"),
    )


def test_a_ligand_parameter_file_appearing_prepares_again(backend, tmp_path, receptor):
    """The merged topology includes the `.prm` only when it exists."""

    assert _second_call_prepares_again(
        backend, tmp_path, receptor, lambda: _ligand(tmp_path), lambda: _ligand(tmp_path, prm_text="[ bondtypes ]\n1\n"),
    )


def test_a_changed_net_charge_prepares_again(backend, tmp_path, receptor):
    assert _second_call_prepares_again(
        backend, tmp_path, receptor, lambda: _ligand(tmp_path, net_charge=0.0), lambda: _ligand(tmp_path, net_charge=-1.0),
    )


def test_a_ligand_topology_at_another_path_prepares_again(backend, tmp_path, receptor):
    """`system.top` includes the ligand `.itp` by the path it was given; a copied workspace must not reuse it."""

    assert _second_call_prepares_again(
        backend, tmp_path, receptor, lambda: _ligand(tmp_path, directory="lig"), lambda: _ligand(tmp_path, directory="lig_copy"),
    )


def test_a_changed_force_field_directory_override_prepares_again(backend, tmp_path, receptor):
    _apo(backend, tmp_path, receptor)
    backend._engine.ff_dir_overrides = {"CGenFF": Path("/ff/charmm36.ff")}
    _apo(backend, tmp_path, receptor)
    assert backend._engine.calls == 2


def test_another_dock2md_version_prepares_again(backend, tmp_path, receptor, monkeypatch):
    """Only `--resume` checks the version; `md prepare` and a fresh run into an old workspace do not."""

    _apo(backend, tmp_path, receptor)
    monkeypatch.setattr(gb, "__version__", "9.9.9")
    _apo(backend, tmp_path, receptor)
    assert backend._engine.calls == 2


def test_changed_preparation_source_prepares_again(backend, tmp_path, receptor, monkeypatch):
    """`__version__` is fixed across development commits; the code that builds the system is what matters."""

    _apo(backend, tmp_path, receptor)
    monkeypatch.setattr(gb, "_preparation_source_digest", lambda: "another-build-of-the-preparation-code")
    _apo(backend, tmp_path, receptor)
    assert backend._engine.calls == 2


def test_the_source_digest_covers_the_modules_that_build_the_system():
    for name in ("preparation_engine", "solvation", "topology_merge", "force_field_policy", "receptor_gaps"):
        assert name in gb._PREPARATION_SOURCE_MODULES
    assert len(gb._preparation_source_digest()) == 64


def test_a_digest_that_cannot_be_read_means_a_normal_preparation_not_a_raw_error(backend, tmp_path, receptor, monkeypatch):
    def boom(path):
        raise PermissionError("unreadable")

    monkeypatch.setattr(gb, "_file_digest_or_none", boom)
    prepared = _apo(backend, tmp_path, receptor)
    assert prepared.coordinate_path.exists() and backend._engine.calls == 1
    assert not (tmp_path / "prep" / "prepared.json").exists()


def test_a_reused_system_lists_its_ions_in_the_order_the_fresh_preparation_did(backend, tmp_path, receptor):
    """The record was written with sorted keys, so a reuse read "1 CL, 0 NA" where the fresh run read "0 NA, 1 CL"."""

    fresh = _apo(backend, tmp_path, receptor)
    reused = _apo(backend, tmp_path, receptor)
    assert backend._engine.calls == 1
    assert list(fresh.provenance.ions_added) == ["NA", "CL"] == list(reused.provenance.ions_added)
