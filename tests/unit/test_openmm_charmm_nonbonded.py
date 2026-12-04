"""Unit tests verifying CHARMM36 nonbonded switching and dispersion policy in OpenMMPreparationBackend."""

from __future__ import annotations

from pathlib import Path

import pytest

pytest.importorskip("openmm")
pytest.importorskip("openmmforcefields")
pytest.importorskip("parmed")

from openmm import CustomNonbondedForce, NonbondedForce, XmlSerializer, unit  # noqa: E402
from openmm.app import ForceField as RealForceField  # noqa: E402
from rdkit import Chem  # noqa: E402
from rdkit.Chem import AllChem  # noqa: E402

from dock2md import openmm_backend as omm_mod  # noqa: E402
from dock2md.charmm_gui_project import CharmmGuiProject  # noqa: E402
from dock2md.openmm_backend import (  # noqa: E402
    OpenMMPreparationBackend,
    _apply_charmm_dispersion_correction,
    _resolve_charmm_nonbonded_policy,
)
from dock2md.solvation import SolvationConfig  # noqa: E402


_MINI_CHARMM_COMPLEX_PDB = """\
ATOM      1  N   SER P   1      -3.901 -34.586   2.698  1.00  0.00           N
ATOM      2  CA  SER P   1      -3.426 -33.321   2.095  1.00  0.00           C
ATOM      3  CB  SER P   1      -1.914 -33.179   2.277  1.00  0.00           C
ATOM      4  OG  SER P   1      -1.582 -33.242   3.667  1.00  0.00           O
ATOM      5  C   SER P   1      -3.766 -33.162   0.603  1.00  0.00           C
ATOM      6  O   SER P   1      -3.444 -32.145  -0.010  1.00  0.00           O
ATOM      7  N   ALA P   2      -4.357 -34.198   0.015  1.00  0.00           N
ATOM      8  CA  ALA P   2      -4.792 -34.176  -1.392  1.00  0.00           C
ATOM      9  CB  ALA P   2      -3.903 -35.151  -2.179  1.00  0.00           C
ATOM     10  C   ALA P   2      -6.299 -34.473  -1.526  1.00  0.00           C
ATOM     11  OT1 ALA P   2      -6.955 -34.690  -0.472  1.00  0.00           O
ATOM     12  OT2 ALA P   2      -6.799 -34.484  -2.682  1.00  0.00           O
TER
ATOM     13  C1  JZT L   3       4.000 -34.000   0.000  1.00  0.00           C
ATOM     14  H1  JZT L   3       4.630 -33.110   0.000  1.00  0.00           H
ATOM     15  H2  JZT L   3       3.370 -34.000   0.890  1.00  0.00           H
ATOM     16  H3  JZT L   3       3.370 -34.000  -0.890  1.00  0.00           H
ATOM     17  H4  JZT L   3       4.630 -34.890   0.000  1.00  0.00           H
TER
END
"""


def _build_minimal_charmm_project(base: Path) -> CharmmGuiProject:
    base.mkdir(parents=True, exist_ok=True)
    toppar = base / "toppar"
    toppar.mkdir(exist_ok=True)
    lig_dir = base / "jzt"
    lig_dir.mkdir(exist_ok=True)

    cgenff_rtf = toppar / "top_all36_cgenff.rtf"
    cgenff_rtf.write_text(
        "* Minimal CGenFF RTF\n36 1\nMASS -1 CT3 12.01100 C\nMASS -1 HA3 1.00800 H\nEND\n",
        encoding="utf-8",
    )
    cgenff_prm = toppar / "par_all36_cgenff.prm"
    cgenff_prm.write_text(
        "* Minimal CGenFF PRM\nBONDS\nCT3 HA3 322.0 1.111\nANGLES\nHA3 CT3 HA3 35.5 108.40\n"
        "NONBONDED nbxmod 5 atom cdiel fshift vatom vdistance vfswitch -\n"
        "cutnb 14.0 ctofnb 12.0 ctonnb 10.0 eps 1.0 e14fac 1.0 wmin 1.5\n"
        "CT3 0.0 -0.0780 2.0400\nHA3 0.0 -0.0240 1.3400\nEND\n",
        encoding="utf-8",
    )
    lig_rtf = lig_dir / "jzt.rtf"
    lig_rtf.write_text(
        "* Minimal JZT ligand RTF\n36 1\nRESI JZT 0.000\nGROUP\n"
        "ATOM C1 CT3 -0.270\nATOM H1 HA3 0.0675\nATOM H2 HA3 0.0675\nATOM H3 HA3 0.0675\nATOM H4 HA3 0.0675\n"
        "BOND C1 H1 C1 H2 C1 H3 C1 H4\nEND\n",
        encoding="utf-8",
    )
    lig_prm = lig_dir / "jzt.prm"
    lig_prm.write_text("* Minimal JZT PRM\nBONDS\nANGLES\nDIHEDRALS\nIMPROPERS\nEND\n", encoding="utf-8")

    mol = Chem.AddHs(Chem.MolFromSmiles("C"))
    assert AllChem.EmbedMolecule(mol, randomSeed=42) == 0
    lig_sdf = lig_dir / "jzt.sdf"
    with Chem.SDWriter(str(lig_sdf)) as writer:
        writer.write(mol)

    complex_pdb = base / "step1_pdbreader.pdb"
    complex_pdb.write_text(_MINI_CHARMM_COMPLEX_PDB, encoding="utf-8")

    return CharmmGuiProject(
        directory=base,
        complex_pdb=complex_pdb,
        ligand_sdf=lig_sdf,
        ligand_mol2=lig_sdf,
        ligand_rtf=lig_rtf,
        ligand_prm=lig_prm,
        cgenff_rtf=cgenff_rtf,
        cgenff_prm=cgenff_prm,
    )


def test_resolve_charmm_nonbonded_policy_matches_force_field_policy():
    assert _resolve_charmm_nonbonded_policy(1.2) == (1.0, False)
    assert _resolve_charmm_nonbonded_policy(1.0) == (None, False)
    assert _resolve_charmm_nonbonded_policy(0.9) == (None, False)


@pytest.mark.parametrize(
    ("cutoff_nm", "expect_switch", "expect_switch_dist"),
    [
        (1.2, True, 1.0),
        (1.0, False, None),
    ],
)
def test_prepare_charmm_applies_lj_switching_and_disables_dispersion_correction(
    tmp_path, monkeypatch, cutoff_nm, expect_switch, expect_switch_dist,
):
    proj = _build_minimal_charmm_project(tmp_path / "cg")

    # Use charmm36_protein + waters_ions_default instead of monolithic charmm36.xml (2s vs 98s in CI)
    def _fast_charmm_forcefield(*files):
        mapped = []
        for f in files:
            if f == "charmm/charmm36.xml":
                mapped.extend(("charmm/charmm36_protein.xml", "charmm/waters_ions_default.xml"))
            else:
                mapped.append(f)
        return RealForceField(*mapped)

    monkeypatch.setattr(omm_mod, "ForceField", _fast_charmm_forcefield)

    solv = SolvationConfig(
        box_type="cubic",
        box_distance_nm=0.6,
        ion_concentration_m=0.0,
        ion_positive="NA",
        ion_negative="CL",
    )
    backend = OpenMMPreparationBackend(cutoff_nm=cutoff_nm, constraints="h-bonds")
    prepared = backend.prepare_charmm(proj, tmp_path / "prep", solvation_config=solv)

    system = XmlSerializer.deserialize(prepared.topology_path.read_text(encoding="utf-8"))
    nb_forces = [f for f in system.getForces() if isinstance(f, NonbondedForce)]
    cnb_forces = [f for f in system.getForces() if isinstance(f, CustomNonbondedForce)]
    assert len(nb_forces) == 1
    assert len(cnb_forces) >= 1

    nb = nb_forces[0]
    assert nb.getCutoffDistance().value_in_unit(unit.nanometer) == pytest.approx(cutoff_nm)
    assert nb.getUseSwitchingFunction() is expect_switch
    assert nb.getUseDispersionCorrection() is False
    if expect_switch_dist is not None:
        assert nb.getSwitchingDistance().value_in_unit(unit.nanometer) == pytest.approx(expect_switch_dist)

    for cnb in cnb_forces:
        assert cnb.getCutoffDistance().value_in_unit(unit.nanometer) == pytest.approx(cutoff_nm)
        assert cnb.getUseSwitchingFunction() is expect_switch
        assert cnb.getUseLongRangeCorrection() is False
        if expect_switch_dist is not None:
            assert cnb.getSwitchingDistance().value_in_unit(unit.nanometer) == pytest.approx(expect_switch_dist)


def test_apply_charmm_dispersion_correction_toggles_both_forces():
    nb = NonbondedForce()
    cnb = CustomNonbondedForce("a/r^12 - b/r^6")
    from openmm import System
    sys_obj = System()
    sys_obj.addForce(nb)
    sys_obj.addForce(cnb)
    _apply_charmm_dispersion_correction(sys_obj, use_dispersion_correction=False)
    assert nb.getUseDispersionCorrection() is False
    assert cnb.getUseLongRangeCorrection() is False


def test_prepare_charmm_fingerprint_distinguishes_cutoff_and_switching_policy():
    b10 = OpenMMPreparationBackend(cutoff_nm=1.0)
    b12 = OpenMMPreparationBackend(cutoff_nm=1.2)
    fp10 = b10._input_fingerprint("charmm", *_resolve_charmm_nonbonded_policy(1.0))
    fp12 = b12._input_fingerprint("charmm", *_resolve_charmm_nonbonded_policy(1.2))
    assert fp10 != fp12
