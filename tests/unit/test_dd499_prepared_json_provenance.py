"""
Unit tests for DD-499 (A4): enriched `prepared.json` (`dd324-v2`) provenance
record (`dock2md_version`, `python_version`, `created_at_utc`, parameterizer
versions, explicit input SHA-256 digests, and `md prepare` source context).
"""

from __future__ import annotations

import hashlib
import json
import platform
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest
from rdkit import Chem
from rdkit.Geometry import Point3D

import dock2md.gromacs_backend as gb
import dock2md.md_run_orchestrator as run_orch
from dock2md import __version__
from dock2md.md_prepare_orchestrator import run_md_prepare
from dock2md.md_workflow_config import MDWorkflowConfig
from dock2md.parameterization_backend import (
    GromacsLigandTopology,
    NativeLigandParameters,
    ParameterSource,
)
from dock2md.preparation_engine import PreparationProvenance, PreparedSystem
from dock2md.solvation import resolve_solvation_config


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _pose(xyz=(0.0, 0.0, 0.0)):
    mol = Chem.AddHs(Chem.MolFromSmiles("C"))
    conf = Chem.Conformer(mol.GetNumAtoms())
    offsets = [(0.0, 0.0, 0.0), (1.09, 0.0, 0.0), (-0.36, 1.03, 0.0), (-0.36, -0.51, 0.89), (-0.36, -0.51, -0.89)]
    for i, (dx, dy, dz) in enumerate(offsets):
        conf.SetAtomPosition(i, Point3D(xyz[0] + dx, xyz[1] + dy, xyz[2] + dz))
    mol.AddConformer(conf, assignId=True)
    return mol


def _make_full_topology(tmp_path: Path) -> GromacsLigandTopology:
    lig_dir = tmp_path / "param"
    lig_dir.mkdir(parents=True, exist_ok=True)
    prmtop = lig_dir / "lig.prmtop"
    inpcrd = lig_dir / "lig.inpcrd"
    itp = lig_dir / "lig_GMX.itp"
    prm = lig_dir / "lig_GMX.prm"
    gro = lig_dir / "lig_GMX.gro"
    prmtop.write_text("prmtop\n", encoding="utf-8")
    inpcrd.write_text("inpcrd\n", encoding="utf-8")
    itp.write_text("; lig_GMX.itp created by acpype\n[ moleculetype ]\nLIG 3\n", encoding="utf-8")
    prm.write_text("[ atomtypes ]\n", encoding="utf-8")
    gro.write_text("lig_GMX.gro created by acpype\n1\n", encoding="utf-8")
    native = NativeLigandParameters(
        backend_identity="acpype_ambertools",
        backend_tool_version="2023.10.27 (AmberTools 24.8)",
        force_field_family="GAFF2",
        force_field_version="Version 2.2.20",
        charge_method="bcc",
        atom_typing_method="gaff2",
        source=ParameterSource.GENERATED,
        topology_path=prmtop,
        coordinate_path=inpcrd,
        parameter_quality_notes=(),
        backend_run_diagnostics="Errors=0; Warnings=0; Notes=0",
        net_charge=-1.0,
    )
    return GromacsLigandTopology(
        itp_path=itp,
        coordinate_path=gro,
        exporter_identity="acpype",
        exporter_tool_identity="acpype",
        exporter_tool_version="2023.10.27",
        native_parameters=native,
    )


class _StubEngine:
    ff_dir_overrides: dict = {}
    gmx_bin = None
    timeout = None

    def __init__(self) -> None:
        self.calls = 0

    def _finish(self, receptor_path: Path, ligand_topology, workspace: Path) -> PreparedSystem:
        self.calls += 1
        workspace = Path(workspace)
        workspace.mkdir(parents=True, exist_ok=True)
        top = workspace / "system.top"
        gro = workspace / "system_ions.gro"
        top.write_text("[ system ]\nfake\n", encoding="utf-8")
        gro.write_text("fake gro\n", encoding="utf-8")
        prov = PreparationProvenance(
            ligand_topology=ligand_topology,
            receptor_source_path=receptor_path,
            receptor_force_field="amber14sb",
            ions_added={"NA": 1, "CL": 0},
            gmx_version="GROMACS 2026.3",
            resolved_solvation={"box_type": "cubic"},
        )
        return PreparedSystem(
            topology_path=top, coordinate_path=gro, force_field_family="GAFF2",
            water_model="tip3p", declared_net_charge=-1.0, actual_net_charge=0.0,
            provenance=prov,
        )

    def prepare(self, receptor_path, ligand_topology, docked_ligand_mol, workspace, *, solvation_config=None):
        return self._finish(receptor_path, ligand_topology, workspace)

    def prepare_apo(self, receptor_path, force_field_family, workspace, *, solvation_config=None):
        return self._finish(receptor_path, None, workspace)


@pytest.fixture
def backend(monkeypatch):
    monkeypatch.setattr(gb, "_resolve_gmx", lambda gmx_bin: "/usr/bin/gmx")
    monkeypatch.setattr(gb, "gmx_version", lambda gmx, timeout: "GROMACS 2026.3")
    instance = gb.GROMACSPreparationBackend()
    instance._engine = _StubEngine()
    return instance


def test_prepared_json_records_versions_parameterizer_and_input_checksums(backend, tmp_path: Path):
    receptor = tmp_path / "receptor.pdb"
    receptor.write_text("ATOM      1  N   ALA A   1      0.000   0.000   0.000  1.00 20.00           N  \nEND\n", encoding="utf-8")
    topo = _make_full_topology(tmp_path)
    pose = _pose()
    prep_ws = tmp_path / "ws" / "prep"

    backend.prepare(
        receptor, topo, pose, prep_ws,
        solvation_config=resolve_solvation_config(None),
        provenance_context={
            "command_line": ["dock2md", "md", "prepare", "md_standard.yaml"],
            "source_inputs": {"docked_complex": {"path": "c.pdb", "sha256": "abc"}},
        },
    )

    record = json.loads((prep_ws / "prepared.json").read_text(encoding="utf-8"))
    assert record["schema"] == "dd324-v2"
    assert record["dock2md_version"] == __version__
    assert record["python_version"] == platform.python_version()
    assert record["created_at_utc"].endswith("+00:00")
    assert record["gmx_version"] == "GROMACS 2026.3"
    assert record["command_line"] == ["dock2md", "md", "prepare", "md_standard.yaml"]
    assert record["source_inputs"] == {"docked_complex": {"path": "c.pdb", "sha256": "abc"}}

    lp = record["ligand_parameterization"]
    assert lp["backend_identity"] == "acpype_ambertools"
    assert lp["backend_tool_version"] == "2023.10.27 (AmberTools 24.8)"
    assert lp["exporter_tool_version"] == "2023.10.27"
    assert lp["force_field_version"] == "Version 2.2.20"
    assert lp["charge_method"] == "bcc"
    assert lp["source"] == "generated"
    assert lp["net_charge"] == -1.0

    inputs = record["inputs"]
    assert inputs["receptor_sha256"] == _sha256(receptor)
    assert inputs["ligand_itp_sha256"] == _sha256(topo.itp_path)
    assert inputs["ligand_prm_sha256"] == _sha256(topo.itp_path.with_suffix(".prm"))
    assert inputs["ligand_coord_sha256"] == _sha256(topo.coordinate_path)

    # A different CLI invocation context must NOT defeat reuse of identical system inputs.
    backend.prepare(
        receptor, topo, pose, prep_ws,
        solvation_config=resolve_solvation_config(None),
        provenance_context={"command_line": ["dock2md", "md", "prepare", "./md_standard.yaml"]},
    )
    assert backend._engine.calls == 1


def test_prepared_json_apo_sets_ligand_parameterization_to_none(backend, tmp_path: Path):
    receptor = tmp_path / "apo.pdb"
    receptor.write_text("ATOM      1  N   ALA A   1      0.000   0.000   0.000  1.00 20.00           N  \nEND\n", encoding="utf-8")
    prep_ws = tmp_path / "ws" / "prep"

    backend.prepare_apo(receptor, "GAFF2", prep_ws, solvation_config=resolve_solvation_config(None))
    record = json.loads((prep_ws / "prepared.json").read_text(encoding="utf-8"))
    assert record["schema"] == "dd324-v2"
    assert record["ligand_parameterization"] is None
    assert record["inputs"]["receptor_sha256"] == _sha256(receptor)
    assert "ligand_itp_sha256" not in record["inputs"]
    assert "source_inputs" not in record
    assert "command_line" not in record


def test_run_md_prepare_populates_source_inputs_and_never_writes_run_manifest(tmp_path: Path, monkeypatch):
    cpath = tmp_path / "complex.pdb"
    cpath.write_text(
        "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 20.00           C  \n"
        "TER\n"
        "HETATM    2  C1  LIG Z   1       5.000   0.000   0.000  1.00 20.00           C  \n"
        "END\n",
        encoding="utf-8",
    )
    ref = tmp_path / "ref.sdf"
    writer = Chem.SDWriter(str(ref))
    writer.write(_pose((5.0, 0.0, 0.0)))
    writer.close()

    topo = _make_full_topology(tmp_path)
    gromacs_backend = gb.GROMACSPreparationBackend()
    gromacs_backend._engine = _StubEngine()
    monkeypatch.setattr(gb, "_resolve_gmx", lambda gmx_bin: "/usr/bin/gmx")
    monkeypatch.setattr(gb, "gmx_version", lambda gmx, timeout: "GROMACS 2026.3")
    monkeypatch.setattr(gromacs_backend, "_refuse_unsupported_residues", lambda *a: None)
    monkeypatch.setattr(run_orch, "_build_preparation_backend", lambda cfg, ff: gromacs_backend)
    monkeypatch.setattr(
        run_orch,
        "_build_backend",
        lambda cfg: SimpleNamespace(
            parameterize=lambda mol, ws: topo.native_parameters,
            to_gromacs_topology=lambda n: topo,
        ),
    )

    ws = tmp_path / "md_ws"
    cfg = MDWorkflowConfig(
        engine="gromacs", mode="complex", receptor_path=None, identifier="LIG",
        docked_complex_path=cpath, reference_ligand_path=ref, chemistry_basis="reference_chemistry",
        ligand_source="docked", force_field_family="GAFF2", acpype_bin=None,
        cgenff_str_path=None, cgenff_mol2_path=None, cgenff_resname=None, cgenff_ff_dir=None,
        cgenff_charmm2gmx_script=None, cgenff_err_path=None, openff_offxml=None,
        protocol={}, solvation={}, analysis_capabilities=frozenset({"rmsd"}),
        workspace=ws, resume=False, gmx_bin=None, nt=None,
    )
    run_md_prepare(cfg)

    assert not (ws / "run_manifest.json").exists()
    record = json.loads((ws / "prep" / "prepared.json").read_text(encoding="utf-8"))
    assert record["schema"] == "dd324-v2"
    assert record["dock2md_version"] == __version__
    assert record["source_inputs"]["docked_complex"]["sha256"] == _sha256(cpath)
    assert record["source_inputs"]["reference_ligand"]["sha256"] == _sha256(ref)
    assert record["command_line"] == list(sys.argv)
