"""
Unit tests for DD-498 (A1): non-covalent ligand-protein heavy-atom steric
overlap gate (`steric_clash.py`, `md_workflow_config.py`, and both MD
orchestrators).
"""

from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace
import json

import pytest
from rdkit import Chem
from rdkit.Geometry import Point3D

import dock2md.md_run_orchestrator as run_orch
from dock2md.exceptions import PreparationError, StericClashError
from dock2md.receptor_ligand_extraction import LigandAdmissibilityError
from dock2md.md_prepare_orchestrator import run_md_prepare
from dock2md.md_workflow_config import MDWorkflowConfig, MDWorkflowConfigError, load_md_workflow_config
from dock2md.parameterization_backend import (
    GromacsLigandTopology,
    NativeLigandParameters,
    ParameterSource,
)
from dock2md.preparation_engine import PreparationProvenance, PreparedSystem
from dock2md.steric_clash import STERIC_CLASH_VDW_RATIO, StericClash, gate_steric_clash


def _mol_at(xyz: tuple[float, float, float], *, symbol: str = "O", atom_name: str = "O1") -> Chem.Mol:
    rw = Chem.RWMol()
    idx = rw.AddAtom(Chem.Atom(symbol))
    mol = rw.GetMol()
    Chem.SanitizeMol(mol)
    info = Chem.AtomPDBResidueInfo()
    info.SetName(f" {atom_name:<3}")
    info.SetResidueName("LIG")
    info.SetResidueNumber(1)
    info.SetChainId("Z")
    mol.GetAtomWithIdx(idx).SetPDBResidueInfo(info)
    conf = Chem.Conformer(1)
    conf.SetAtomPosition(0, Point3D(*xyz))
    mol.AddConformer(conf, assignId=True)
    return mol


def _complex_pdb_text(
    *,
    prot_xyz: tuple[float, float, float] = (0.0, 0.0, 0.0),
    lig_xyz: tuple[float, float, float] = (2.0, 0.0, 0.0),
    lig_record: str = "HETATM",
) -> str:
    px, py, pz = prot_xyz
    lx, ly, lz = lig_xyz
    return (
        f"ATOM      1  OH  TYR A 215    {px:8.3f}{py:8.3f}{pz:8.3f}  1.00 20.00           O  \n"
        f"TER\n"
        f"{lig_record:<6}    2  O1  LIG Z   1    {lx:8.3f}{ly:8.3f}{lz:8.3f}  1.00 20.00           O  \n"
        f"END\n"
    )


def _reference_sdf(path: Path, xyz: tuple[float, float, float] = (0.0, 0.0, 0.0)) -> Path:
    mol = Chem.MolFromSmiles("C")
    mol = Chem.AddHs(mol)
    conf = Chem.Conformer(mol.GetNumAtoms())
    cx, cy, cz = xyz
    offsets = [(0.0, 0.0, 0.0), (1.09, 0.0, 0.0), (-0.36, 1.03, 0.0), (-0.36, -0.51, 0.89), (-0.36, -0.51, -0.89)]
    for i, (dx, dy, dz) in enumerate(offsets):
        conf.SetAtomPosition(i, Point3D(cx + dx, cy + dy, cz + dz))
    mol.AddConformer(conf, assignId=True)
    writer = Chem.SDWriter(str(path))
    writer.write(mol)
    writer.close()
    return path


def test_threshold_constant_and_exception_hierarchy():
    assert STERIC_CLASH_VDW_RATIO == 0.75
    assert issubclass(StericClashError, PreparationError)


def test_refuses_two_angstrom_clash_in_complex_and_separate_receptor(tmp_path: Path):
    cpath = tmp_path / "complex.pdb"
    cpath.write_text(_complex_pdb_text(lig_xyz=(2.0, 0.0, 0.0)), encoding="utf-8")
    rpath = tmp_path / "receptor.pdb"
    rpath.write_text(
        "ATOM      1  OH  TYR A 215       0.000   0.000   0.000  1.00 20.00           O  \nEND\n",
        encoding="utf-8",
    )
    mol = _mol_at((2.0, 0.0, 0.0), symbol="O", atom_name="O13")

    for path, is_complex in ((cpath, True), (rpath, False)):
        with pytest.raises(StericClashError) as caught:
            gate_steric_clash(path, mol, is_complex=is_complex, ligand_resname="LIG")
        msg = str(caught.value)
        assert "steric clash" in msg.lower()
        assert "atomic overlap" in msg.lower()
        assert "O13" in msg
        assert "TYR A:215 OH" in msg
        assert "2.00 A" in msg
        assert caught.value.fix_suggestion and "steric_clash" in caught.value.fix_suggestion


def test_valid_tight_hbond_passes_without_false_refusal(tmp_path: Path):
    rpath = tmp_path / "receptor.pdb"
    rpath.write_text(
        "ATOM      1  OH  TYR A 215       0.000   0.000   0.000  1.00 20.00           O  \nEND\n",
        encoding="utf-8",
    )
    # Tight 2.45 A N-O H-bond (sum r_vdW = 3.15 -> ratio 0.778 >= 0.75) passes cleanly.
    mol = _mol_at((2.45, 0.0, 0.0), symbol="N", atom_name="N23")
    assert gate_steric_clash(rpath, mol, is_complex=False) == []


def test_atom_recorded_ligand_is_excluded_from_self_comparison(tmp_path: Path):
    cpath = tmp_path / "charmm_like_complex.pdb"
    cpath.write_text(_complex_pdb_text(lig_xyz=(3.5, 0.0, 0.0), lig_record="ATOM  "), encoding="utf-8")
    mol = _mol_at((3.5, 0.0, 0.0), symbol="O", atom_name="O1")

    assert gate_steric_clash(cpath, mol, is_complex=True, ligand_resname="LIG") == []
    assert gate_steric_clash(cpath, mol, is_complex=True, ligand_resname="Z:LIG:1") == []

    chain_a_path = tmp_path / "a_lig_604.pdb"
    chain_a_path.write_text(
        "ATOM      1  OH  TYR A 215       0.000   0.000   0.000  1.00 20.00           O  \n"
        "ATOM      2  O1  LIG A 604       3.500   0.000   0.000  1.00 20.00           O  \n"
        "END\n",
        encoding="utf-8",
    )
    assert gate_steric_clash(chain_a_path, mol, is_complex=True, ligand_resname="A:LIG:604") == []


def test_hetatm_cofactor_near_ligand_is_not_scanned_by_atom_only_clash_gate(tmp_path: Path):
    """Documents intentional ATOM-only protein scan (DD-498 L2): crystallographic HETATM cofactors do not trigger."""
    cpath = tmp_path / "cofactor_complex.pdb"
    cpath.write_text(
        "ATOM      1  OH  TYR A 215       8.000   0.000   0.000  1.00 20.00           O  \n"
        "HETATM    2  O1A NAP Y   1       0.000   0.000   0.000  1.00 20.00           O  \n"
        "HETATM    3  O1  LIG Z   1       2.000   0.000   0.000  1.00 20.00           O  \n"
        "END\n",
        encoding="utf-8",
    )
    mol = _mol_at((2.0, 0.0, 0.0), symbol="O", atom_name="O1")
    assert gate_steric_clash(cpath, mol, is_complex=True, ligand_resname="LIG") == []


def test_altloc_reduction_uses_kept_conformer_matching_pdb2gmx(tmp_path: Path):
    rpath = tmp_path / "altloc_rec.pdb"
    rpath.write_text(
        "ATOM      1  OH ATYR A 215       0.000   0.000   0.000  0.50 20.00           O  \n"
        "ATOM      2  OH BTYR A 215       1.900   0.000   0.000  0.50 20.00           O  \n"
        "END\n",
        encoding="utf-8",
    )
    # Ligand sits 3.0 A from conformer A (kept per DD-436) and only 1.1 A from dropped B -> no clash.
    mol = _mol_at((3.0, 0.0, 0.0), symbol="O", atom_name="O1")
    assert gate_steric_clash(rpath, mol, is_complex=False) == []


def test_acknowledge_policy_returns_clashes_and_logs_warning(tmp_path: Path, caplog):
    cpath = tmp_path / "complex.pdb"
    cpath.write_text(_complex_pdb_text(lig_xyz=(2.0, 0.0, 0.0)), encoding="utf-8")
    mol = _mol_at((2.0, 0.0, 0.0), symbol="O", atom_name="O1")

    with caplog.at_level("WARNING"):
        clashes = gate_steric_clash(
            cpath, mol, is_complex=True, ligand_resname="LIG", policy="acknowledge",
        )
    assert len(clashes) == 1
    assert isinstance(clashes[0], StericClash)
    assert any("steric_clash.policy=acknowledge" in r.getMessage() for r in caplog.records)

    with pytest.raises(ValueError, match="steric_clash.policy"):
        gate_steric_clash(cpath, mol, is_complex=True, policy="ignore")


def test_md_workflow_config_parses_steric_clash_policy(tmp_path: Path):
    cpath = tmp_path / "complex.pdb"
    cpath.write_text(_complex_pdb_text(), encoding="utf-8")
    rpath = _reference_sdf(tmp_path / "ref.sdf")

    def write_yaml(extra: str) -> Path:
        yml = tmp_path / "md.yaml"
        yml.write_text(
            f"complex: {cpath}\n"
            f"ligand:\n"
            f"  identifier: LIG\n"
            f"  reference: {rpath}\n"
            f"force_field:\n"
            f"  family: GAFF2\n"
            f"output:\n"
            f"  workspace: {tmp_path / 'ws'}\n"
            f"{extra}",
            encoding="utf-8",
        )
        return yml

    assert load_md_workflow_config(write_yaml("")).steric_clash_policy == "refuse"
    assert load_md_workflow_config(write_yaml("steric_clash:\n  policy: acknowledge\n")).steric_clash_policy == "acknowledge"

    with pytest.raises(MDWorkflowConfigError, match="steric_clash.policy"):
        load_md_workflow_config(write_yaml("steric_clash:\n  policy: strip\n"))


def test_md_prepare_refuses_clash_before_parameterization_and_preserves_dd432_covalent_order(tmp_path: Path, monkeypatch):
    # 2.0 A O-O clash stops at Stage 1 before ACPYPE runs.
    rpath = _reference_sdf(tmp_path / "ref.sdf", xyz=(2.0, 0.0, 0.0))
    cpath = tmp_path / "clash_complex.pdb"
    cpath.write_text(
        "ATOM      1  OH  TYR A 215       0.000   0.000   0.000  1.00 20.00           O  \n"
        "TER\n"
        "HETATM    2  C1  LIG Z   1       2.000   0.000   0.000  1.00 20.00           C  \n"
        "END\n",
        encoding="utf-8",
    )
    called: list[str] = []
    monkeypatch.setattr(run_orch, "_build_backend", lambda cfg: called.append("param"))

    cfg = MDWorkflowConfig(
        engine="gromacs", mode="complex", receptor_path=None, identifier="LIG",
        docked_complex_path=cpath, reference_ligand_path=rpath, chemistry_basis="reference_chemistry",
        ligand_source="docked", force_field_family="GAFF2", acpype_bin=None,
        cgenff_str_path=None, cgenff_mol2_path=None, cgenff_resname=None, cgenff_ff_dir=None,
        cgenff_charmm2gmx_script=None, cgenff_err_path=None, openff_offxml=None,
        protocol={}, solvation={}, analysis_capabilities=frozenset({"rmsd"}),
        workspace=tmp_path / "ws_clash", resume=False, gmx_bin=None, nt=None,
    )
    with pytest.raises(StericClashError, match="steric clash"):
        run_md_prepare(cfg)
    assert called == []

    # Covalent contact (1.82 A Cys SG -- C) still hits DD-432 LigandAdmissibilityError first.
    cov_path = tmp_path / "cov_complex.pdb"
    cov_path.write_text(
        "ATOM      1  SG  CYS A  10       0.000   0.000   0.000  1.00 20.00           S  \n"
        "TER\n"
        "HETATM    2  C1  LIG Z   1       1.820   0.000   0.000  1.00 20.00           C  \n"
        "END\n",
        encoding="utf-8",
    )
    cfg_cov = MDWorkflowConfig(
        engine="gromacs", mode="complex", receptor_path=None, identifier="LIG",
        docked_complex_path=cov_path, reference_ligand_path=_reference_sdf(tmp_path / "ref_cov.sdf", xyz=(1.82, 0.0, 0.0)),
        chemistry_basis="reference_chemistry", ligand_source="docked", force_field_family="GAFF2",
        acpype_bin=None, cgenff_str_path=None, cgenff_mol2_path=None, cgenff_resname=None,
        cgenff_ff_dir=None, cgenff_charmm2gmx_script=None, cgenff_err_path=None, openff_offxml=None,
        protocol={}, solvation={}, analysis_capabilities=frozenset({"rmsd"}),
        workspace=tmp_path / "ws_cov", resume=False, gmx_bin=None, nt=None,
    )
    with pytest.raises(LigandAdmissibilityError, match="covalent-bond distance"):
        run_md_prepare(cfg_cov)


def test_md_prepare_proceeds_when_clash_acknowledged(tmp_path: Path, monkeypatch, caplog):
    cpath = tmp_path / "clash_complex.pdb"
    cpath.write_text(
        "ATOM      1  OH  TYR A 215       0.000   0.000   0.000  1.00 20.00           O  \n"
        "TER\n"
        "HETATM    2  C1  LIG Z   1       2.000   0.000   0.000  1.00 20.00           C  \n"
        "END\n",
        encoding="utf-8",
    )
    rpath = _reference_sdf(tmp_path / "ref.sdf", xyz=(2.0, 0.0, 0.0))

    native = NativeLigandParameters(
        backend_identity="fake", backend_tool_version="1.0", force_field_family="GAFF2",
        force_field_version="1.0", charge_method="fake", atom_typing_method="fake",
        source=ParameterSource.GENERATED, topology_path=Path("/tmp/x.top"),
        coordinate_path=Path("/tmp/x.gro"), parameter_quality_notes=(),
        backend_run_diagnostics="ok", net_charge=0.0,
    )
    topo = GromacsLigandTopology(
        itp_path=Path("/tmp/x.itp"), coordinate_path=Path("/tmp/x.gro"),
        exporter_identity="fake", exporter_tool_identity="fake", exporter_tool_version="1.0",
        native_parameters=native,
    )
    prov = PreparationProvenance(
        ligand_topology=topo, receptor_source_path=Path("/tmp/r.pdb"),
        receptor_force_field="amber14sb", ions_added={}, gmx_version="2026.3",
    )
    fake_prepared = PreparedSystem(
        topology_path=tmp_path / "system.top", coordinate_path=tmp_path / "system.gro",
        force_field_family="GAFF2", water_model="tip3p", declared_net_charge=0.0,
        actual_net_charge=0.0, provenance=prov,
    )

    monkeypatch.setattr(run_orch, "_build_backend", lambda cfg: SimpleNamespace(
        parameterize=lambda mol, ws: native,
        to_gromacs_topology=lambda n: topo,
    ))
    monkeypatch.setattr(run_orch, "_build_preparation_backend", lambda cfg, ff: SimpleNamespace(
        prepare=lambda *a, **kw: fake_prepared,
    ))

    cfg = MDWorkflowConfig(
        engine="gromacs", mode="complex", receptor_path=None, identifier="LIG",
        docked_complex_path=cpath, reference_ligand_path=rpath, chemistry_basis="reference_chemistry",
        ligand_source="docked", steric_clash_policy="acknowledge", force_field_family="GAFF2",
        acpype_bin=None, cgenff_str_path=None, cgenff_mol2_path=None, cgenff_resname=None,
        cgenff_ff_dir=None, cgenff_charmm2gmx_script=None, cgenff_err_path=None, openff_offxml=None,
        protocol={}, solvation={}, analysis_capabilities=frozenset({"rmsd"}),
        workspace=tmp_path / "ws_ack", resume=False, gmx_bin=None, nt=None,
    )
    with caplog.at_level("WARNING"):
        res = run_md_prepare(cfg)
    assert res.prepared is fake_prepared
    assert any("acknowledged ligand-protein steric clash" in r.getMessage() for r in caplog.records)


def test_md_run_refuses_clash_and_records_acknowledged_clashes_in_structure_triage(
    tmp_path: Path, monkeypatch,
):
    from dataclasses import replace
    import tests.unit.test_md_run_orchestrator_dispatch as run_dispatch

    cpath = tmp_path / "clash_complex.pdb"
    cpath.write_text(
        "ATOM      1  OH  TYR A 215       0.000   0.000   0.000  1.00 20.00           O  \n"
        "TER\n"
        "HETATM    2  O1  LIG Z   1       2.000   0.000   0.000  1.00 20.00           O  \n"
        "END\n",
        encoding="utf-8",
    )

    recorder = run_dispatch._Recorder()
    run_dispatch._patch_engines(monkeypatch, recorder)
    monkeypatch.setattr(run_orch, "_select_ligand_resname", lambda config: "LIG")
    monkeypatch.setattr(
        run_orch, "_load_docked_mol", lambda config, resname=None: _mol_at((2.0, 0.0, 0.0), symbol="O", atom_name="O1"),
    )
    monkeypatch.setattr(
        run_orch,
        "derive_protein_only_receptor",
        lambda complex_path, out_path, **kw: out_path,
    )

    cfg_refuse = replace(
        run_dispatch._make_config(tmp_path / "r1", mode="complex"),
        receptor_path=None,
        docked_complex_path=cpath,
        steric_clash_policy="refuse",
    )
    with pytest.raises(StericClashError, match="steric clash"):
        run_orch.run_md_workflow(cfg_refuse)
    assert "Backend.parameterize" not in recorder.calls

    recorder2 = run_dispatch._Recorder()
    run_dispatch._patch_engines(monkeypatch, recorder2)
    monkeypatch.setattr(run_orch, "_select_ligand_resname", lambda config: "LIG")
    monkeypatch.setattr(
        run_orch, "_load_docked_mol", lambda config, resname=None: _mol_at((2.0, 0.0, 0.0), symbol="O", atom_name="O1"),
    )
    monkeypatch.setattr(
        run_orch,
        "derive_protein_only_receptor",
        lambda complex_path, out_path, **kw: out_path,
    )
    ws_ack = tmp_path / "ws_run_ack"
    cfg_ack = replace(
        run_dispatch._make_config(ws_ack, mode="complex"),
        receptor_path=None,
        docked_complex_path=cpath,
        steric_clash_policy="acknowledge",
    )
    run_orch.run_md_workflow(cfg_ack)
    manifest = json.loads((cfg_ack.workspace / "run_manifest.json").read_text(encoding="utf-8"))
    triage = manifest["md_stage"]["structure_triage"]
    assert triage["steric_clash_policy"] == "acknowledge"
    assert len(triage["steric_clashes_acknowledged"]) == 1
    assert triage["steric_clashes_acknowledged"][0]["ligand_atom"] == "O1"
    assert triage["steric_clashes_acknowledged"][0]["protein_atom"] == "TYR A:215 OH"

