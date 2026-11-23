import pytest
from pathlib import Path
from unittest.mock import MagicMock

from dock2md.exceptions import AnalysisError
from dock2md.ligand_chemistry_restoration import LigandDetectionError, detect_ligand_residue
from dock2md.openmm_trajectory_preparation import prepare_openmm_trajectory
from dock2md.preparation_engine import PreparedSystem
from dock2md.simulation_engine import SimulationRun


def _pdb(*residues: tuple[str, str]) -> str:
    """A minimal system.pdb: a protein residue plus the given (record, resname) residues."""

    lines = ["CRYST1   60.000   60.000   60.000  90.00  90.00  90.00 P 1           1",
             "ATOM      1  N   ALA A   1      11.104  13.727  15.654  1.00  0.00           N  "]
    for number, (record, resname) in enumerate(residues, start=2):
        lines.append(
            f"{record:<6}{number:>5}  C1  {resname:>3} B{number:>4}      {10 + number:6.3f}  13.727  15.654  1.00  0.00           C  "
        )
    return "\n".join(lines) + "\nEND\n"


def _run(tmp_path, pdb_text):
    prep_sys = MagicMock(spec=PreparedSystem)
    prep_sys.coordinate_path = str(tmp_path / "complex.pdb")
    prep_sys.has_ligand = True
    Path(prep_sys.coordinate_path).write_text(pdb_text, encoding="utf-8")

    sim_run = MagicMock(spec=SimulationRun)
    sim_run.stage_status = {"production": "completed"}
    sim_run.authoritative_state = MagicMock()
    sim_run.authoritative_state.coordinate_path = tmp_path / "system.pdb"
    # A real two-frame DCD: a system with a ligand is re-imaged (DD-315), so the trajectory is read.
    # Two, not one: DD-356 refuses a production trajectory with fewer than two frames.
    import MDAnalysis as mda
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        universe = mda.Universe(prep_sys.coordinate_path)
        universe.dimensions = [60.0, 60.0, 60.0, 90.0, 90.0, 90.0]
        with mda.Writer(str(tmp_path / "production.dcd"), universe.atoms.n_atoms) as writer:
            writer.write(universe.atoms)
            writer.write(universe.atoms)
    return prep_sys, prepare_openmm_trajectory(prep_sys, sim_run)


def test_prepare_openmm_trajectory(tmp_path):
    prep_sys, traj = _run(tmp_path, _pdb(("HETATM", "LIG"), ("HETATM", "HOH"), ("HETATM", "NA")))

    assert traj.structure_path == Path(prep_sys.coordinate_path)
    assert traj.trajectory_path == tmp_path / "production_chains_whole.xtc"   # DD-315: a ligand is always re-imaged
    assert traj.ligand_residue_name == "LIG"
    assert traj.ligand_selection == "resname LIG"


def test_a_ligand_the_input_detector_excludes_is_still_found(tmp_path):
    """
    Campaign F-8. FOL (VAL-004) is on the BioLiP exclusion list, which is why that system needs
    `ligand.resname`. The run completed and then the analysis died with "No automatic ligand
    candidate found ... Every HETATM residue considered was excluded". Fails on main.
    """

    system = _pdb(("HETATM", "FOL"), ("HETATM", "HOH"), ("HETATM", "NA"), ("HETATM", "CL"))
    # The reproducer is real: the detector the analysis used refuses this very file.
    detect_path = tmp_path / "detect.pdb"
    detect_path.write_text(system, encoding="utf-8")
    with pytest.raises(LigandDetectionError):
        detect_ligand_residue(detect_path)

    _, traj = _run(tmp_path, system)
    assert traj.ligand_residue_name == "FOL"


@pytest.mark.parametrize("residues, expected", [
    ((("HETATM", "RIT"), ("HETATM", "HOH"), ("HETATM", "K")), "RIT"),
    ((("HETATM", "STR"), ("HETATM", "CL")), "STR"),
])
def test_other_ligands_and_ion_species_are_handled(tmp_path, residues, expected):
    assert _run(tmp_path, _pdb(*residues))[1].ligand_residue_name == expected


def test_no_ligand_residue_is_refused_not_guessed(tmp_path):
    with pytest.raises(AnalysisError, match="exactly one ligand residue.*found: none"):
        _run(tmp_path, _pdb(("HETATM", "HOH"), ("HETATM", "NA")))


def test_two_candidates_are_refused_and_listed(tmp_path):
    with pytest.raises(AnalysisError, match="found: ABC, XYZ"):
        _run(tmp_path, _pdb(("HETATM", "ABC"), ("HETATM", "XYZ"), ("HETATM", "HOH")))


def test_a_complex_with_no_protein_atoms_is_left_alone(tmp_path):
    """
    DD-315 follow-up: `_write_chains_whole` anchors the ligand on a protein chain, so a system in which
    MDAnalysis selects no protein (a nucleic-acid receptor, or only non-standard residues) used to raise a bare
    `IndexError` AFTER the simulation had finished, once re-imaging was extended to every complex. It must
    fall back to the raw trajectory, as it did before DD-315, rather than lose a finished run.
    """

    def atom(record, serial, name, resname, chain, resid, xyz, element):
        return (f"{record:<6}{serial:>5} {name:<4} {resname:>3} {chain}{resid:>4}    "
                f"{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}  1.00  0.00          {element:>2}")

    text = "\n".join([
        "CRYST1   60.000   60.000   60.000  90.00  90.00  90.00 P 1           1",
        atom("ATOM", 1, "P", "ZZZ", "A", 1, (11.1, 13.7, 15.6), "P"),
        atom("HETATM", 2, "C1", "LIG", "B", 2, (21.1, 13.7, 15.6), "C"),
        "END",
    ]) + "\n"
    _, traj = _run(tmp_path, text)

    assert traj.trajectory_path == tmp_path / "production.dcd"
    assert not (tmp_path / "production_chains_whole.xtc").exists()
    assert traj.ligand_selection == "resname LIG"
