"""
test_openmm_backend.py

Real, end-to-end proof that `OpenMMPreparationBackend`/
`OpenMMSimulationBackend` actually run -- real receptor, real
solvation, real EM/NVT/NPT/production stages, real checkpoint file
written. Uses the smallest possible protocol -- proves the code path
is correct, not scientific meaningfulness (this project's own
established real-tool pytest discipline). Real wall time is genuinely
unavoidable here: OpenFF/GAFF2 charge assignment alone (AM1-BCC) is a
real, multi-minute computation regardless of protocol size -- same
"slow" tier as `test_execution_policy_grompp.py`.

Deliberately uses `tests/fixtures/rdock/1YET_receptor.pdb`, not
`tests/fixtures/cid3152/receptor.pdb` -- CID3152's receptor has two real,
unresolved chain gaps (residues 259-264, 495-497), a real
`PDBFixer`-class problem (not implemented this checkpoint) that
GROMACS's own `pdb2gmx` tolerates but OpenMM's stricter
residue-template matching does not. 1YET's receptor has no such defect.
Dock2MD's own bundled `examples/protein-ligand-basic/receptor.pdb` was
originally avoided for the same reason (it lacked its C-terminal `OXT`,
residue 162); DD-283 (Colab finding F-16) repaired the example, and
`test_dd283_example_receptor_termini_real.py` now proves OpenMM
preparation accepts it. This file keeps 1YET for continuity with its
recorded runs. Complex-mode tests below therefore use 1YET's receptor
paired with a real, tracked, chemically-valid ligand (CID3152's own
SDF) -- not a scientifically meaningful docked pose (wrong receptor for
that ligand), purely a real mechanics/code-correctness proof, matching
this project's own established smoke-test discipline.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from rdkit import Chem

from dock2md.execution_policy import ExecutionPolicy
from dock2md.openmm_backend import OpenMMPreparationBackend, OpenMMSimulationBackend

pytestmark = pytest.mark.slow

FIXTURES_DIR = Path(__file__).parent.parent / "fixtures"
_CLEAN_RECEPTOR = FIXTURES_DIR / "rdock" / "1YET_receptor.pdb"
_REAL_LIGAND_SDF = FIXTURES_DIR / "cid3152" / "cid3152_ligand.sdf"


def _real_ligand_mol():
    mol = next(iter(Chem.SDMolSupplier(str(_REAL_LIGAND_SDF), removeHs=False)))
    mol = Chem.AddHs(mol, addCoords=True)
    Chem.SanitizeMol(mol)
    return mol


def test_real_apo_prep_and_full_simulation_all_four_stages(tmp_path):
    if not _CLEAN_RECEPTOR.exists():
        pytest.skip(f"fixture receptor not found: {_CLEAN_RECEPTOR}")

    prep = OpenMMPreparationBackend(padding_nm=0.6, ionic_strength_m=0.15)
    prepared = prep.prepare_apo(_CLEAN_RECEPTOR, "GAFF2", tmp_path / "prep")

    assert prepared.topology_path.exists()
    assert prepared.coordinate_path.exists()
    assert prepared.provenance.ligand_topology is None
    assert not prepared.has_ligand
    assert "openmm" in prepared.provenance.gmx_version

    plan = ExecutionPolicy().build_plan(prepared, {
        "em_nsteps": 20, "timestep_fs": 2.0, "constraints": "h-bonds",
        "temperature_k": 300.0, "pressure_bar": 1.0,
        "nvt_length_ps": 0.02, "npt_length_ps": 0.02,
        "production_length_ns": 0.00002, "trajectory_interval_ps": 0.002, "seed": 42,
    })

    sim = OpenMMSimulationBackend(platform_name="CPU")
    sim_dir = tmp_path / "sim"
    run = sim.run_all_stages(prepared, plan, sim_dir)

    assert run.stage_status == {
        "em": "completed", "nvt": "completed", "npt": "completed", "production": "completed",
    }
    assert [r.stage for r in run.commands_executed] == ["em", "nvt", "npt", "production"]
    # EM produces no checkpoint -- matches GROMACS's own real, confirmed behavior (DD-063C item 4).
    assert run.authoritative_state is not None
    assert run.authoritative_state.checkpoint_path is not None
    assert run.authoritative_state.checkpoint_path.exists()
    assert run.authoritative_state.coordinate_path.exists()

    # D.5: a real trajectory is written for production -- confirmed
    # readable by MDAnalysis (not just "a file exists"), matching how
    # AnalysisEngine's own analyzers would eventually consume it.
    dcd_path = sim_dir / "production.dcd"
    assert dcd_path.exists()
    import MDAnalysis as mda
    universe = mda.Universe(str(prepared.coordinate_path), str(dcd_path))
    assert universe.trajectory.n_frames >= 1
    assert universe.atoms.n_atoms > 0


_RESUME_PROTOCOL = {
    "em_nsteps": 10, "timestep_fs": 2.0, "constraints": "h-bonds",
    "temperature_k": 300.0, "pressure_bar": 1.0,
    "nvt_length_ps": 0.2, "npt_length_ps": 0.02, "production_length_ns": 0.00002, "seed": 42,
}


def test_resume_from_real_ledger_skips_completed_stages(tmp_path):
    """Mirrors test_simulation_engine_resume_real.py's own GROMACS precedent exactly, for OpenMM."""

    if not _CLEAN_RECEPTOR.exists():
        pytest.skip(f"fixture receptor not found: {_CLEAN_RECEPTOR}")

    from dock2md.md_ledger import MDLedgerWriter
    from dock2md.md_resume import build_resume_point

    prep = OpenMMPreparationBackend(padding_nm=0.6, ionic_strength_m=0.15)
    prepared = prep.prepare_apo(_CLEAN_RECEPTOR, "GAFF2", tmp_path / "prep")
    plan = ExecutionPolicy().build_plan(prepared, _RESUME_PROTOCOL)

    sim_dir = tmp_path / "sim"
    ledger_path = tmp_path / "md.ledger.csv"

    sim = OpenMMSimulationBackend(platform_name="CPU", checkpoint_interval_steps=20)
    with MDLedgerWriter(ledger_path) as ledger:
        first_run = sim.run_all_stages(prepared, plan, sim_dir, compound_id="1YET_resume", ledger=ledger)
    assert first_run.stage_status == {
        "em": "completed", "nvt": "completed", "npt": "completed", "production": "completed",
    }

    resume_point = build_resume_point(ledger_path, "1YET_resume")
    assert resume_point.completed_stages == {"em", "nvt", "npt", "production"}

    second_run = sim.run_all_stages(
        prepared, plan, sim_dir, compound_id="1YET_resume", resume_from=resume_point,
    )
    assert second_run.stage_status == {
        "em": "completed", "nvt": "completed", "npt": "completed", "production": "completed",
    }
    assert second_run.commands_executed == []
    assert second_run.authoritative_state.coordinate_path == resume_point.authoritative_state.coordinate_path


def test_interrupted_nvt_resumes_from_real_partial_checkpoint(tmp_path):
    """
    The real, load-bearing case: a genuinely partial checkpoint (not a
    fully-completed one relabeled), left behind by a real, simulated
    crash mid-`nvt`. Confirms `run_all_stages(resume_from=...)` finds
    and continues from it (`Simulation.currentStep`/`loadCheckpoint`,
    D.5), rather than restarting `nvt` from `em`'s own final state.
    """

    if not _CLEAN_RECEPTOR.exists():
        pytest.skip(f"fixture receptor not found: {_CLEAN_RECEPTOR}")

    from datetime import datetime, timezone

    from dock2md.md_ledger import MDLedgerWriter
    from dock2md.md_resume import build_resume_point
    from dock2md.simulation_engine import SimulationRun
    from openmm import XmlSerializer
    from openmm.app import PDBFile

    prep = OpenMMPreparationBackend(padding_nm=0.6, ionic_strength_m=0.15)
    prepared = prep.prepare_apo(_CLEAN_RECEPTOR, "GAFF2", tmp_path / "prep")
    full_plan = ExecutionPolicy().build_plan(prepared, _RESUME_PROTOCOL)

    sim_dir = tmp_path / "sim"
    sim_dir.mkdir(parents=True, exist_ok=True)
    ledger_path = tmp_path / "md.ledger.csv"

    sim = OpenMMSimulationBackend(platform_name="CPU", checkpoint_interval_steps=20)
    run = SimulationRun()
    system = XmlSerializer.deserialize(Path(prepared.topology_path).read_text())
    topology = PDBFile(str(prepared.coordinate_path)).topology
    pdb = PDBFile(str(prepared.coordinate_path))
    positions, velocities, box_vectors = pdb.positions, None, topology.getPeriodicBoxVectors()

    with MDLedgerWriter(ledger_path) as ledger:
        # em: real, complete, real ledger rows.
        positions, velocities, box_vectors = sim._run_stage(
            "em", full_plan, system, topology, positions, velocities, box_vectors, sim_dir, run,
            compound_id="1YET_partial", ledger=ledger,
        )
        assert run.stage_status == {"em": "completed"}

        # nvt: a real "running" row (exactly what a real interruption
        # leaves as the LAST row for this stage), then a genuinely
        # partial real run (fewer steps than the real protocol
        # declares) -- a real, partial `nvt.chk` this "crash" leaves on
        # disk, not a fully-completed one.
        ledger.write_row(
            compound_id="1YET_partial", stage="nvt", status="running",
            coordinate_path=None, checkpoint_path=None, wall_seconds=0.0, exit_code=-1,
            timestamp_utc=datetime.now(timezone.utc).isoformat(),
        )
        truncated_plan = ExecutionPolicy().build_plan(prepared, {**_RESUME_PROTOCOL, "nvt_length_ps": 0.04})
        sim._run_stage_unguarded(
            "nvt", truncated_plan, system, topology, positions, velocities, box_vectors, sim_dir, run,
        )
        assert (sim_dir / "nvt.chk").exists()
        # Deliberately no "completed" row for nvt -- this IS the crash.

    resume_point = build_resume_point(ledger_path, "1YET_partial")
    assert resume_point.interrupted_stage == "nvt"
    assert resume_point.completed_stages == frozenset({"em"})

    sim2 = OpenMMSimulationBackend(platform_name="CPU", checkpoint_interval_steps=20)
    resumed_run = sim2.run_all_stages(
        prepared, full_plan, sim_dir, compound_id="1YET_partial",
        resume_from=resume_point,
    )
    assert resumed_run.stage_status == {
        "em": "completed", "nvt": "completed", "npt": "completed", "production": "completed",
    }
    # em was skipped entirely -- only nvt/npt/production ran real commands this time.
    stages_with_commands = {record.stage for record in resumed_run.commands_executed}
    assert stages_with_commands == {"nvt", "npt", "production"}


# ==========================================================
# DD-088: real complex-mode (protein+ligand) preparation via
# SystemGenerator -- GAFF2 and OpenFF, both real, both real-tested,
# neither treated as the lesser-verified path (DD-088's own principle).
# ==========================================================


@pytest.mark.parametrize("force_field_family", ["OpenFF", "GAFF2"])
def test_real_complex_prep_and_full_simulation_all_four_stages(force_field_family, tmp_path):
    if not _CLEAN_RECEPTOR.exists():
        pytest.skip(f"fixture receptor not found: {_CLEAN_RECEPTOR}")
    if not _REAL_LIGAND_SDF.exists():
        pytest.skip(f"fixture ligand not found: {_REAL_LIGAND_SDF}")

    docked_mol = _real_ligand_mol()

    if force_field_family == "GAFF2":
        from dock2md.acpype_backend import ACPYPEBackend
        backend = ACPYPEBackend()
    else:
        from dock2md.openff_backend import OpenFFBackend
        backend = OpenFFBackend()
    native = backend.parameterize(docked_mol, tmp_path / "param")
    assert native.force_field_family == force_field_family

    prep = OpenMMPreparationBackend(padding_nm=0.8, ionic_strength_m=0.15)
    prepared = prep.prepare(_CLEAN_RECEPTOR, native, docked_mol, tmp_path / "prep")

    assert prepared.has_ligand
    assert prepared.provenance.ligand_topology is native
    # Real, computed directly from the built System's NonbondedForce --
    # not hardcoded. A real, neutralized solvated system should be ~0.
    assert abs(prepared.actual_net_charge) < 1e-3

    plan = ExecutionPolicy().build_plan(prepared, {
        "em_nsteps": 20, "timestep_fs": 2.0, "constraints": "h-bonds",
        "temperature_k": 300.0, "pressure_bar": 1.0,
        "nvt_length_ps": 0.02, "npt_length_ps": 0.02,
        "production_length_ns": 0.00002, "seed": 42,
    })
    sim = OpenMMSimulationBackend(platform_name="CPU")
    run = sim.run_all_stages(prepared, plan, tmp_path / "sim")

    assert run.stage_status == {
        "em": "completed", "nvt": "completed", "npt": "completed", "production": "completed",
    }
    assert run.authoritative_state.checkpoint_path.exists()


def test_real_complex_prep_refuses_cgenff(tmp_path):
    """CGenFF's real backend produces CHARMM .str/.mol2 -- OpenMMPreparationBackend must refuse it, not guess."""

    from dock2md.exceptions import PreparationError

    if not _REAL_LIGAND_SDF.exists():
        pytest.skip(f"fixture ligand not found: {_REAL_LIGAND_SDF}")

    from dock2md.parameterization_backend import NativeLigandParameters, ParameterSource

    fake_cgenff_native = NativeLigandParameters(
        backend_identity="cgenff", backend_tool_version="1.0",
        force_field_family="CGenFF", force_field_version="1.0",
        charge_method="cgenff", atom_typing_method="cgenff",
        source=ParameterSource.PROVIDED,
        topology_path=Path("/nonexistent.str"), coordinate_path=Path("/nonexistent.mol2"),
        parameter_quality_notes=(), backend_run_diagnostics="fake", net_charge=0.0,
    )

    prep = OpenMMPreparationBackend()
    with pytest.raises(PreparationError, match="does not yet support"):
        prep.prepare(_CLEAN_RECEPTOR, fake_cgenff_native, _real_ligand_mol(), tmp_path / "prep")


# ==========================================================
# DD-090: real CHARMM/CGenFF preparation via a CHARMM-GUI project
# directory -- a second, independent mechanism from DD-088's
# SystemGenerator-based prepare() above, not a replacement for it.
#
# Deliberately NOT a `tests/fixtures/` entry: `lig.rtf`/`lig.prm` (and
# the base CHARMM36/CGenFF `toppar/` library files) are real CGenFF/
# ParamChem-derived content, the same licensing category as the
# `.str`/`.mol2` fixtures this project already never commits (DD-064C's
# own "obtain yourself, Dock2MD never submits on your behalf" boundary)
# -- and the base `toppar/top_all36_cgenff.rtf`/`par_all36_cgenff.prm`
# pair alone is ~10 MB, disproportionate to this project's existing
# ~3 MB `tests/fixtures/` directory for two generic, non-ligand-
# specific library files. Points at real, local CHARMM-GUI "PDB Reader
# + Ligand Reader" jobs instead; skips cleanly wherever a directory is
# not present, exactly like `_CLEAN_RECEPTOR`/`_REAL_LIGAND_SDF` above.
# Neither job runs in CI, which does not have them (DN-033).
#
# Two jobs, two roles (DN-033):
#
# - `charmm-gui-8471736604` (2026-07-22, acetylcholinesterase + donepezil,
#   4EY7 / VAL-010) carries 4EY7's two REMARK 465 gaps, and CHARMM-GUI's
#   own PSF bonds across both. DD-303 refuses it on OpenMM, correctly, so
#   it is the refusal fixture.
# - `charmm-gui-8539542692` (2026-07-30, T4 lysozyme L99A + JZ4, 3HTB /
#   VAL-002/VAL-007) has no gap. It is the job whose real OpenMM run
#   surfaced DD-125 (ligand at the coordinate origin), so it carries the
#   full four-stage DD-090 path and the DD-125 regression.
# ==========================================================

_REPO_ROOT = Path(__file__).parent.parent.parent
_CHARMM_GUI_DIR = _REPO_ROOT / "3HTB_charmm-gui" / "charmm-gui-8539542692"
_CHARMM_GUI_GAPPED_DIR = _REPO_ROOT / "charmm-gui" / "charmm-gui-8471736604"


def test_real_charmm_prep_refuses_val010_job_with_chain_gaps(tmp_path):
    """
    DD-303 on the CHARMM-GUI route, on the real job that used to carry the four-stage test (DN-033).

    The refusal is not a false positive: CHARMM-GUI's own PSF for this job bonds PRO 258 C to ASN 265 N and
    ASP 494 C to PRO 498 N (the user did not model the missing residues), so the stretched bonds are in
    CHARMM-GUI's topology, not an artefact of OpenMM's PDB reader.
    """

    if not _CHARMM_GUI_GAPPED_DIR.exists():
        pytest.skip(f"real CHARMM-GUI fixture directory not found: {_CHARMM_GUI_GAPPED_DIR}")

    import numpy as np
    from openmm.app import CharmmPsfFile, PDBFile

    from dock2md.charmm_gui_project import resolve_charmm_gui_project
    from dock2md.exceptions import PreparationError

    psf = CharmmPsfFile(str(_CHARMM_GUI_GAPPED_DIR / "step1_pdbreader.psf"))
    by_key = {(atom.residue.id, atom.residue.name, atom.name): atom.index for atom in psf.topology.atoms()}
    psf_bonds = {frozenset((bond.atom1.index, bond.atom2.index)) for bond in psf.topology.bonds()}
    positions = np.array(
        [[p.x, p.y, p.z] for p in PDBFile(str(_CHARMM_GUI_GAPPED_DIR / "step1_pdbreader.pdb")).positions]
    )  # nm; same atom order as the PSF (both written by the same CHARMM-GUI step)
    for carbon, nitrogen, expected_angstrom in (
        (("258", "PRO", "C"), ("265", "ASN", "N"), 7.1),
        (("494", "ASP", "C"), ("498", "PRO", "N"), 4.1),
    ):
        pair = frozenset((by_key[carbon], by_key[nitrogen]))
        assert pair in psf_bonds, f"CHARMM-GUI's PSF no longer bonds {carbon} to {nitrogen}"
        length = 10.0 * float(np.linalg.norm(positions[by_key[carbon]] - positions[by_key[nitrogen]]))
        assert length == pytest.approx(expected_angstrom, abs=0.1)

    project = resolve_charmm_gui_project(_CHARMM_GUI_GAPPED_DIR)
    prep = OpenMMPreparationBackend(padding_nm=0.8, ionic_strength_m=0.15)
    with pytest.raises(PreparationError) as excinfo:
        prep.prepare_charmm(project, tmp_path / "prep")

    message = str(excinfo.value)
    assert "2 gap(s)" in message
    assert "chain P PRO 258 -> ASN 265 (7.1 A)" in message
    assert "chain P ASP 494 -> PRO 498 (4.1 A)" in message
    # Refused before solvation or System construction (DD-303: "before any costly step").
    assert not (tmp_path / "prep" / "system.xml").exists()


def test_real_charmm_prep_of_the_val010_job_split_at_its_gaps_with_ter(tmp_path):
    """
    DD-360: the remedy DD-303's refusal gives works on the CHARMM-GUI route. A copy of the 4EY7 job with a `TER`
    after PRO 258 and ASP 494 (chain identifier kept) prepares; before DD-360 it failed in `addHydrogens` on
    PRO 258, "missing 1 C atom" (DN-033 finding 1). The job itself is only read: every entry is linked into
    `tmp_path` except `step1_pdbreader.pdb`, which is written there with the two `TER` records.
    """

    if not _CHARMM_GUI_GAPPED_DIR.exists():
        pytest.skip(f"real CHARMM-GUI fixture directory not found: {_CHARMM_GUI_GAPPED_DIR}")

    import json

    from openmm import NonbondedForce, XmlSerializer

    from dock2md.charmm_gui_project import resolve_charmm_gui_project

    job = tmp_path / "job"
    job.mkdir()
    for entry in _CHARMM_GUI_GAPPED_DIR.iterdir():
        if entry.name != "step1_pdbreader.pdb":
            (job / entry.name).symlink_to(entry.resolve())
    split, previous = [], None
    for line in (_CHARMM_GUI_GAPPED_DIR / "step1_pdbreader.pdb").read_text().splitlines():
        if line.startswith(("ATOM", "HETATM")):
            key = (line[21], line[22:26].strip())
            if previous in {("P", "258"), ("P", "494")} and key != previous:
                split.append("TER")
            previous = key
        split.append(line)
    (job / "step1_pdbreader.pdb").write_text("\n".join(split) + "\n")

    prep = OpenMMPreparationBackend(padding_nm=0.8, ionic_strength_m=0.15)
    prepared = prep.prepare_charmm(resolve_charmm_gui_project(job), tmp_path / "prep")

    assert abs(prepared.actual_net_charge) < 1e-3
    caps = json.loads((tmp_path / "prep" / "terminal_caps.json").read_text())["added_oxt"]
    assert [(c["chain"], c["resname"], c["resid"]) for c in caps] == [("P", "PRO", "258"), ("P", "ASP", "494")]

    from openmm.app import PDBFile

    system = XmlSerializer.deserialize(Path(prepared.topology_path).read_text())
    nonbonded = next(f for f in system.getForces() if isinstance(f, NonbondedForce))
    charge = {}
    for atom in PDBFile(str(prepared.coordinate_path)).topology.atoms():
        if atom.residue.chain.id == "P" and atom.residue.id in {"258", "265", "494", "498"}:
            key = f"{atom.residue.name}{atom.residue.id}"
            charge[key] = charge.get(key, 0.0) + nonbonded.getParticleParameters(atom.index)[0]._value
    # Charged termini at each cut (CTER at 258 and 494, NTER at 265, PROP at 498), as the remedy text says.
    assert charge == pytest.approx({"PRO258": -1.0, "ASN265": 1.0, "ASP494": -2.0, "PRO498": 1.0}, abs=1e-6)


def test_real_charmm_prep_and_full_simulation_all_four_stages(tmp_path):
    """
    DD-090 four-stage CHARMM-GUI route and the DD-125 ligand-position regression, on the gap-free 3HTB job.

    Until 2026-10-10 this ran on the 4EY7 job, which DD-303 refuses; it failed at preparation from DD-303
    onward without anyone seeing it, because CI does not have the fixture (DN-033).
    """

    if not _CHARMM_GUI_DIR.exists():
        pytest.skip(f"real CHARMM-GUI fixture directory not found: {_CHARMM_GUI_DIR}")

    from openmm.app import PDBFile

    from dock2md.charmm_gui_project import resolve_charmm_gui_project

    charmm_gui_project = resolve_charmm_gui_project(_CHARMM_GUI_DIR)

    # DD-125 regression: independently compute the ligand's real,
    # protein-bound position and center-of-mass distance from the complex
    # PDB itself (never from `prepare_charmm`'s own internals) -- this is
    # the exact real bug VAL-007's OpenMM comparison run surfaced: the
    # ligand ended up at the coordinate origin, ~30 A from the protein,
    # because `prepare_charmm` used to take BOTH chemistry and positions
    # from the standalone `ligand_sdf` (whose own conformer has nothing to
    # do with the complex's real coordinate frame) instead of taking
    # chemistry from the SDF and positions from the complex PDB.
    reference_pdb = PDBFile(str(charmm_gui_project.complex_pdb))
    reference_ligand_atom_indices = [
        atom.index for atom in reference_pdb.topology.atoms()
        if atom.residue.name == charmm_gui_project.ligand_resname
    ]
    assert reference_ligand_atom_indices, "fixture's own complex PDB has no ligand residue -- fixture problem, not this test's"
    reference_ligand_positions = [reference_pdb.positions[i] for i in reference_ligand_atom_indices]
    reference_protein_atom_indices = [
        atom.index for atom in reference_pdb.topology.atoms() if atom.residue.name != charmm_gui_project.ligand_resname
        and atom.residue.name not in ("HOH", "SOD", "CLA", "NA", "CL")
    ]
    reference_protein_positions = [reference_pdb.positions[i] for i in reference_protein_atom_indices]

    def _center_of_geometry(positions):
        import openmm.unit as unit
        xs = [p.x for p in positions]
        ys = [p.y for p in positions]
        zs = [p.z for p in positions]
        n = len(positions)
        return unit.Quantity(
            (sum(xs) / n, sum(ys) / n, sum(zs) / n), unit=positions[0].unit,
        )

    reference_ligand_com = _center_of_geometry(reference_ligand_positions)
    reference_protein_com = _center_of_geometry(reference_protein_positions)
    import openmm.unit as unit
    reference_distance_nm = (
        ((reference_ligand_com[0] - reference_protein_com[0]) ** 2
         + (reference_ligand_com[1] - reference_protein_com[1]) ** 2
         + (reference_ligand_com[2] - reference_protein_com[2]) ** 2) ** 0.5
    ).value_in_unit(unit.nanometer)
    # A real protein-bound ligand's COM sits within the protein's own
    # size scale -- definitely not at the coordinate origin, tens of nm
    # away from a protein whose own atoms span only a few nm.
    assert reference_distance_nm < 10.0

    prep = OpenMMPreparationBackend(padding_nm=0.8, ionic_strength_m=0.15)
    prepared = prep.prepare_charmm(charmm_gui_project, tmp_path / "prep")

    assert prepared.force_field_family == "CHARMM"
    assert prepared.has_ligand
    assert prepared.provenance.ligand_topology.force_field_family == "CHARMM"
    assert prepared.provenance.ligand_topology.backend_identity == "charmm-gui"
    # Real, computed directly from the built System's own NonbondedForce
    # -- a real, neutralized solvated system should be ~0, same real
    # assertion the GAFF2/OpenFF complex-mode test above already makes.
    assert abs(prepared.actual_net_charge) < 1e-3

    # DD-125 regression, test 1: the ligand's own resname survives the
    # SDF-chemistry/complex-PDB-geometry merge (previously lost to a
    # cosmetic `UNK` default).
    prepared_pdb = PDBFile(str(prepared.coordinate_path))
    ligand_atoms_in_output = [
        atom for atom in prepared_pdb.topology.atoms()
        if atom.residue.name == charmm_gui_project.ligand_resname
    ]
    assert len(ligand_atoms_in_output) == len(reference_ligand_atom_indices)

    # DD-125 regression, test 2: ligand-protein COM distance in the
    # PREPARED (solvated, not-yet-minimized) system is still close to the
    # real crystal/CHARMM-GUI value -- not near zero or tens of nm off.
    protein_atoms_in_output = [
        atom for atom in prepared_pdb.topology.atoms()
        if atom.residue.name not in (charmm_gui_project.ligand_resname, "HOH", "SOD", "CLA", "NA", "CL")
    ]
    output_ligand_com = _center_of_geometry([prepared_pdb.positions[a.index] for a in ligand_atoms_in_output])
    output_protein_com = _center_of_geometry([prepared_pdb.positions[a.index] for a in protein_atoms_in_output])
    output_distance_nm = (
        ((output_ligand_com[0] - output_protein_com[0]) ** 2
         + (output_ligand_com[1] - output_protein_com[1]) ** 2
         + (output_ligand_com[2] - output_protein_com[2]) ** 2) ** 0.5
    ).value_in_unit(unit.nanometer)
    assert output_distance_nm < 10.0
    # Should match the reference distance closely (addHydrogens/addSolvent
    # do not translate existing heavy atoms) -- a real, direct check that
    # the SAME real position was carried through, not just "some" small
    # distance.
    assert abs(output_distance_nm - reference_distance_nm) < 1.0

    # Not a minimal protocol -- an empirically cautious one (DD-090
    # implementation addendum). `Modeller.addSolvent()`'s water/ion
    # placement isn't seeded, so per-run steric strain varies; multiple
    # shorter candidates (em_nsteps=20/nvt=0.02 ps; em_nsteps=300/
    # nvt=0.5 ps) each intermittently failed with a NaN in npt or nvt
    # across repeated real runs (2/2 and 2/3 fail rates respectively) --
    # this is the only protocol that has held up across every real run
    # attempted so far. Still just one data point at this exact size;
    # tightening it further is real, open follow-up work, not settled.
    # Those NaN runs were all on the 4EY7 job, whose two bridged chain
    # gaps (DD-303) start the System with a stretched bond; whether that
    # caused them was never tested (DN-033). The protocol is kept as is on
    # the 3HTB job: em is about 20 of the ~31 minutes on the CPU platform
    # (EV-BENCH-255).
    plan = ExecutionPolicy().build_plan(prepared, {
        "em_nsteps": 2000, "timestep_fs": 2.0, "constraints": "h-bonds",
        "temperature_k": 300.0, "pressure_bar": 1.0,
        "nvt_length_ps": 2.0, "npt_length_ps": 2.0,
        "production_length_ns": 0.002, "seed": 42,
    })
    sim = OpenMMSimulationBackend(platform_name="CPU")
    run = sim.run_all_stages(prepared, plan, tmp_path / "sim")

    assert run.stage_status == {
        "em": "completed", "nvt": "completed", "npt": "completed", "production": "completed",
    }
    assert run.authoritative_state.checkpoint_path.exists()
