"""
test_charmm_gui_gromacs.py

DD-099: real, non-mocked validation of the CHARMM-GUI -> GROMACS
extension -- normalization, ligand-record selection, parameterization
(real `cgenff_charmm2gmx.py` subprocess), receptor extraction, and
system preparation (real `pdb2gmx`/`editconf`/`solvate`/`genion`),
against the real `charmm-gui-8471736604/` job directory (ligand
PubChem CID 3152). Every real dependency (the CHARMM-GUI fixture, the
local CHARMM36/CGenFF GROMACS port, `cgenff_charmm2gmx.py`, `gmx`
itself) is skipped gracefully if unavailable, mirroring
`test_cgenff_backend.py`'s own established discipline -- nothing
mocked at any subprocess boundary.

Deliberately stops after `PreparationEngine.prepare`/
`ExecutionPolicy.build_gromacs_plan` succeed -- DD-099's own real
finding: everything past that point (`grompp`/`mdrun`'s own
integrators/thermostats/barostats) is identical regardless of how the
input arrived, and is not re-validated by anything this entry changed.
A full `mdrun` (EM/NVT/NPT/production) is deferred to release
validation, not treated as an architectural-correctness gate.
"""

from __future__ import annotations

import dataclasses
import re
from pathlib import Path

import pytest
from rdkit import Chem

from dock2md.charmm_gui_project import resolve_charmm_gui_project, resolve_charmm_gui_split_project
from dock2md.exceptions import PreparationError
from dock2md.md_receptor_extraction import derive_protein_only_receptor
from dock2md.receptor_gaps import find_chain_gaps
from dock2md.md_run_orchestrator import (
    _build_backend,
    _build_preparation_backend,
    _load_docked_mol,
    normalize_charmm_gui_for_gromacs,
)
from dock2md.md_workflow_config import MDWorkflowConfig
from dock2md.execution_policy import ExecutionPolicy
from dock2md.solvation import resolve_solvation_config

# DD-086: real-binary-gated (cgenff_charmm2gmx.py, pdb2gmx, editconf,
# solvate, genion), significant real wall time (~80s) -- excluded from
# the fast, every-push CI job, same tier as test_preparation_engine.py/
# test_openmm_backend.py.
pytestmark = pytest.mark.slow


def _skip_if_missing(real_charmm_gui_project_dir, real_cgenff_ff_dir, real_cgenff_charmm2gmx_script, real_gmx_bin):
    if real_charmm_gui_project_dir is None:
        pytest.skip("real charmm-gui-8471736604/ fixture directory not available")
    if real_cgenff_ff_dir is None:
        pytest.skip("real charmm36-feb2026_cgenff-5.0.ff force-field port not available")
    if real_cgenff_charmm2gmx_script is None:
        pytest.skip("real cgenff_charmm2gmx.py not available")
    if real_gmx_bin is None:
        pytest.skip("real gmx binary not available")


def _build_config(tmp_path, real_charmm_gui_project_dir, real_cgenff_ff_dir, real_cgenff_charmm2gmx_script):
    project = resolve_charmm_gui_project(real_charmm_gui_project_dir)
    return MDWorkflowConfig(
        engine="gromacs", mode="complex", receptor_path=None, identifier="cid3152_charmm_gui_gromacs",
        docked_complex_path=None, reference_ligand_path=None, chemistry_basis=None, ligand_source=None,
        force_field_family="CHARMM", acpype_bin=None,
        cgenff_str_path=None, cgenff_mol2_path=None, cgenff_resname=None,
        cgenff_ff_dir=real_cgenff_ff_dir,
        cgenff_charmm2gmx_script=str(real_cgenff_charmm2gmx_script),
        cgenff_err_path=None, openff_offxml=None,
        protocol={}, solvation={}, analysis_capabilities=frozenset(),
        workspace=tmp_path / "workspace",
        resume=False, gmx_bin=None, nt=None, charmm_gui_project=project,
    )


def test_normalize_charmm_gui_for_gromacs_populates_manual_shaped_fields(
    tmp_path, real_charmm_gui_project_dir, real_cgenff_ff_dir, real_cgenff_charmm2gmx_script, real_gmx_bin,
):
    _skip_if_missing(real_charmm_gui_project_dir, real_cgenff_ff_dir, real_cgenff_charmm2gmx_script, real_gmx_bin)
    config = _build_config(tmp_path, real_charmm_gui_project_dir, real_cgenff_ff_dir, real_cgenff_charmm2gmx_script)
    config.workspace.mkdir(parents=True, exist_ok=True)

    normalized = normalize_charmm_gui_for_gromacs(config)

    assert normalized.docked_complex_path == config.charmm_gui_project.complex_pdb
    assert normalized.reference_ligand_path == config.charmm_gui_project.ligand_sdf
    assert normalized.cgenff_mol2_path == config.charmm_gui_project.ligand_mol2
    assert normalized.cgenff_resname == "LIG"
    assert normalized.charmm_gui_ligand_resname == "LIG"
    assert normalized.cgenff_str_path.exists()
    assert "read param card flex append" in normalized.cgenff_str_path.read_text()


def test_normalize_charmm_gui_for_gromacs_is_a_noop_for_openmm(
    tmp_path, real_charmm_gui_project_dir, real_cgenff_ff_dir, real_cgenff_charmm2gmx_script, real_gmx_bin,
):
    """The whole point of DD-099's dispatch fix: engine == "openmm" must reach DD-090's own branch, untouched."""

    _skip_if_missing(real_charmm_gui_project_dir, real_cgenff_ff_dir, real_cgenff_charmm2gmx_script, real_gmx_bin)
    config = _build_config(tmp_path, real_charmm_gui_project_dir, real_cgenff_ff_dir, real_cgenff_charmm2gmx_script)
    config.workspace.mkdir(parents=True, exist_ok=True)
    openmm_config = dataclasses.replace(config, engine="openmm")

    assert normalize_charmm_gui_for_gromacs(openmm_config) is openmm_config


def _prepare_inputs(tmp_path, real_charmm_gui_project_dir, real_cgenff_ff_dir, real_cgenff_charmm2gmx_script):
    """Everything `prepare` needs, built with the real tools: the normalized config, the ligand topology, the
    protein-only receptor derived from the CHARMM-GUI complex, and the preparation backend."""

    config = _build_config(tmp_path, real_charmm_gui_project_dir, real_cgenff_ff_dir, real_cgenff_charmm2gmx_script)
    config.workspace.mkdir(parents=True, exist_ok=True)

    normalized = normalize_charmm_gui_for_gromacs(config)

    docked_mol = _load_docked_mol(normalized)
    docked_mol = Chem.AddHs(docked_mol, addCoords=True)
    assert docked_mol.GetNumAtoms() == 57  # 28 heavy + 29 H -- matches lig.rtf's own real ATOM-line count

    backend = _build_backend(normalized)
    native = backend.parameterize(docked_mol, normalized.workspace / "param")
    assert native.force_field_family == "CGenFF"
    ligand_topology = backend.to_gromacs_topology(native)
    assert ligand_topology.itp_path.exists()
    assert ligand_topology.coordinate_path.exists()

    ff_dir_overrides = {"CGenFF": normalized.cgenff_ff_dir}
    prep_backend = _build_preparation_backend(normalized, ff_dir_overrides)
    receptor_path = derive_protein_only_receptor(
        normalized.docked_complex_path, normalized.workspace / "prep" / "derived_receptor.pdb",
        ligand_resname=normalized.charmm_gui_ligand_resname,
    )
    assert sum(1 for line in receptor_path.read_text().splitlines() if line.startswith("ATOM")) == 8150
    assert "LIG" not in receptor_path.read_text()
    return normalized, docked_mol, ligand_topology, prep_backend, receptor_path


def _split_receptor_at_gaps(receptor_path: Path, out_path: Path) -> int:
    """
    The receptor with a `TER` after the last atom of the residue before each gap, chain identifier kept: the route
    DD-311's refusal tells a researcher to take. The gaps are found with the package's own `find_chain_gaps`, so
    no residue number is written here. Returns the number of gaps split.
    """

    gaps = find_chain_gaps(receptor_path)
    ends = {(gap.chain, int(re.search(r"-?\d+", gap.from_residue).group())) for gap in gaps}
    lines = receptor_path.read_text().splitlines()
    last_atom = {}
    for index, line in enumerate(lines):
        if line.startswith("ATOM"):
            key = (line[21], int(line[22:26]))
            if key in ends:
                last_atom[key] = index
    assert set(last_atom) == ends, "every gap's preceding residue must be found in the receptor"
    split = []
    for index, line in enumerate(lines):
        split.append(line)
        if index in last_atom.values():
            split.append("TER")
    out_path.write_text("\n".join(split) + "\n")
    return len(ends)


def test_real_charmm_gui_receptor_with_gaps_is_refused_by_gromacs(
    tmp_path, real_charmm_gui_project_dir, real_cgenff_ff_dir, real_cgenff_charmm2gmx_script, real_gmx_bin,
):
    """
    DD-311. The real CHARMM-GUI job (acetylcholinesterase and donepezil, chain P) carries the two `REMARK 465`
    gaps of 4EY7 (PRO 258 to ASN 265, ASP 494 to PRO 498). `pdb2gmx` would bridge them and exit 0, so GROMACS
    refuses before it runs. This test used to prepare this receptor successfully, from before DD-311, and failed
    quietly afterwards because it is data-gated and so never ran in CI.
    """

    _skip_if_missing(real_charmm_gui_project_dir, real_cgenff_ff_dir, real_cgenff_charmm2gmx_script, real_gmx_bin)
    normalized, docked_mol, ligand_topology, prep_backend, receptor_path = _prepare_inputs(
        tmp_path, real_charmm_gui_project_dir, real_cgenff_ff_dir, real_cgenff_charmm2gmx_script,
    )

    with pytest.raises(PreparationError, match=r"2 gap\(s\)"):
        prep_backend.prepare(
            receptor_path, ligand_topology, docked_mol, normalized.workspace / "prep",
            solvation_config=resolve_solvation_config(normalized.solvation),
        )


def test_real_charmm_gui_directory_prepares_successfully_through_gromacs(
    tmp_path, real_charmm_gui_project_dir, real_cgenff_ff_dir, real_cgenff_charmm2gmx_script, real_gmx_bin,
):
    """
    The real end-to-end proof: a CHARMM-GUI project directory, run
    through `engine: gromacs`, produces a real, solvated, neutralized
    GROMACS system and a validated execution plan -- using
    `cgenff_charmm2gmx.py`, `pdb2gmx`, `editconf`, `solvate`, `genion`
    for real, nothing mocked.

    DD-311 refuses this job's receptor as it stands (see the test above), so it is prepared the way the refusal
    says to: with a `TER` at each gap, chain identifier kept (DD-316). That is the first real CHARMM36/CGenFF
    evidence for that route: three fragments, each with its own termini, from a receptor of one chain.
    """

    _skip_if_missing(real_charmm_gui_project_dir, real_cgenff_ff_dir, real_cgenff_charmm2gmx_script, real_gmx_bin)
    normalized, docked_mol, ligand_topology, prep_backend, receptor_path = _prepare_inputs(
        tmp_path, real_charmm_gui_project_dir, real_cgenff_ff_dir, real_cgenff_charmm2gmx_script,
    )

    split_receptor = normalized.workspace / "prep" / "derived_receptor_ter_split.pdb"
    assert _split_receptor_at_gaps(receptor_path, split_receptor) == 2
    assert find_chain_gaps(split_receptor) == []

    prepared = prep_backend.prepare(
        split_receptor, ligand_topology, docked_mol, normalized.workspace / "prep",
        solvation_config=resolve_solvation_config(normalized.solvation),
    )
    assert prepared.actual_net_charge == pytest.approx(0.0, abs=1e-6)

    molecules = Path(prepared.topology_path).read_text().split("[ molecules ]")[1]
    protein_types = [ln.split()[0] for ln in molecules.splitlines() if ln.strip().startswith("Protein_chain_")]
    assert len(protein_types) == 3, f"a receptor split at two gaps is three fragments, got {protein_types}"

    plan = ExecutionPolicy().build_gromacs_plan(prepared, normalized.protocol)
    assert plan.plan.force_field_family == "CGenFF"


# =========================================================================
# DD-174: charmm_gui_split with a raw docking-engine .pdbqt as `pose`.
# Real, non-mocked fixtures the same as the module docstring's own
# discipline -- skipped entirely when any real dependency (including the
# two split job directories and the real multi-pose PDBQT, none of them
# committed to the repo) is unavailable.
# =========================================================================

_REAL_RECEPTOR_ONLY_DIR = Path(
    r"/mnt/c/Users/DELL/Downloads/charmm-gui(Receptor)/charmm-gui-8688884414"
)
_REAL_LIGAND_ONLY_DIR = Path(
    r"/mnt/c/Users/DELL/Downloads/charmm-gui(ligand)/charmm-gui-8689351325"
)
_REAL_MULTI_POSE_PDBQT = Path(
    r"/mnt/d/My files/ABCD/Docking/Output_docking/Macromolecules/Final/Conformer3D_CID_3152_out.pdbqt"
)
_REAL_REFERENCE_SDF = Path(__file__).parent.parent / "fixtures" / "cid3152" / "cid3152_ligand.sdf"


def test_charmm_gui_split_pdbqt_pose_merges_via_build_engine(
    tmp_path, real_cgenff_ff_dir, real_cgenff_charmm2gmx_script, real_gmx_bin,
):
    """
    The real, confirmed DD-174 finding: `charmm_gui_split.pose` accepts
    a raw multi-pose Vina PDBQT directly (here, a real 9-model file) --
    `normalize_charmm_gui_for_gromacs` merges it with the receptor
    directory's own `step1_pdbreader.pdb` via `BuildEngine` (identical
    to `dock2md build --pose 1`), and the resulting `docked_complex_path`
    is a real PDB with populated elements (DD-174's `BuildEngine`
    element-normalization fix), ready for `pdb2gmx`.
    """

    if real_cgenff_ff_dir is None:
        pytest.skip("real charmm36-feb2026_cgenff-5.0.ff force-field port not available")
    if real_cgenff_charmm2gmx_script is None:
        pytest.skip("real cgenff_charmm2gmx.py not available")
    if real_gmx_bin is None:
        pytest.skip("real gmx binary not available")
    if not _REAL_RECEPTOR_ONLY_DIR.is_dir() or not _REAL_LIGAND_ONLY_DIR.is_dir():
        pytest.skip("real split CHARMM-GUI fixture directories not available")
    if not _REAL_MULTI_POSE_PDBQT.is_file():
        pytest.skip("real multi-pose docking PDBQT fixture not available")

    project = resolve_charmm_gui_split_project(
        _REAL_RECEPTOR_ONLY_DIR, _REAL_LIGAND_ONLY_DIR, _REAL_MULTI_POSE_PDBQT,
        _REAL_REFERENCE_SDF, _REAL_LIGAND_ONLY_DIR / "dock2md_build_pose+ligand.mol2",
    )
    config = MDWorkflowConfig(
        engine="gromacs", mode="complex", receptor_path=None, identifier="dd174_split_pdbqt",
        docked_complex_path=None, reference_ligand_path=None, chemistry_basis=None, ligand_source=None,
        force_field_family="CHARMM", acpype_bin=None,
        cgenff_str_path=None, cgenff_mol2_path=None, cgenff_resname=None,
        cgenff_ff_dir=real_cgenff_ff_dir,
        cgenff_charmm2gmx_script=str(real_cgenff_charmm2gmx_script),
        cgenff_err_path=None, openff_offxml=None,
        protocol={}, solvation={}, analysis_capabilities=frozenset(),
        workspace=tmp_path / "workspace",
        resume=False, gmx_bin=None, nt=None, charmm_gui_project=project,
    )
    config.workspace.mkdir(parents=True, exist_ok=True)

    normalized = normalize_charmm_gui_for_gromacs(config)

    assert normalized.docked_complex_path.suffix == ".pdb"
    assert normalized.docked_complex_path.exists()
    complex_lines = normalized.docked_complex_path.read_text().splitlines()
    receptor_lines = [ln for ln in complex_lines if ln.startswith("ATOM") and " LIG " not in ln]
    assert receptor_lines, "receptor atoms missing from the merged complex"
    assert all(ln[76:78].strip() for ln in receptor_lines), "every receptor atom must carry a real element"
    ligand_lines = [ln for ln in complex_lines if "LIG" in ln]
    assert ligand_lines, "ligand pose missing from the merged complex"
