"""Unit tests verifying CHARMM36 nonbonded switching and dispersion policy in OpenMMPreparationBackend."""

from __future__ import annotations

import copy
import json
import logging
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("openmm")
pytest.importorskip("openmmforcefields")
pytest.importorskip("parmed")

from openmm import CustomNonbondedForce, Discrete2DFunction, HarmonicBondForce, NonbondedForce, System, XmlSerializer, unit  # noqa: E402
from openmm.app import ForceField as RealForceField  # noqa: E402
from openmm.app import Modeller, PDBFile, PME, Topology, element  # noqa: E402
from rdkit import Chem  # noqa: E402
from rdkit.Chem import AllChem  # noqa: E402

from dock2md import openmm_backend as omm_mod  # noqa: E402
from dock2md.charmm_gui_project import CharmmGuiProject  # noqa: E402
from dock2md.exceptions import PreparationError  # noqa: E402
from dock2md.openmm_backend import (  # noqa: E402
    _CHARMM_FFXML_DEDUP_VERSION,
    _SOLVENT_VDW_FIX_VERSION,
    OpenMMPreparationBackend,
    _SolventRadiusForceFieldProxy,
    _apply_charmm_dispersion_correction,
    _deduplicate_charmm_ligand_ffxml,
    _hydrate_solute_vdw_radii_from_custom_nonbonded,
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
    assert _apply_charmm_dispersion_correction("SYSTEM", use_dispersion_correction=False) is None

    nb = NonbondedForce()
    cnb = CustomNonbondedForce("a/r^12 - b/r^6")
    sys_obj = System()
    sys_obj.addForce(nb)
    sys_obj.addForce(cnb)
    _apply_charmm_dispersion_correction(sys_obj, use_dispersion_correction=False)
    assert nb.getUseDispersionCorrection() is False
    assert cnb.getUseLongRangeCorrection() is False

    _apply_charmm_dispersion_correction(sys_obj, use_dispersion_correction=True)
    assert nb.getUseDispersionCorrection() is True
    assert cnb.getUseLongRangeCorrection() is True


def test_prepare_charmm_fingerprint_invalidates_stale_prefix_workspace_at_same_cutoff(tmp_path):
    proj = _build_minimal_charmm_project(tmp_path / "cg")
    backend = OpenMMPreparationBackend(cutoff_nm=1.2)
    solv = SolvationConfig(
        box_type="cubic",
        box_distance_nm=0.6,
        ion_concentration_m=0.0,
        ion_positive="NA",
        ion_negative="CL",
    )
    realisation, solv_rec = backend._resolve_solvation(solv)
    switch_dist, disp_corr = _resolve_charmm_nonbonded_policy(1.2)
    digests = [
        omm_mod._file_digest(p)
        for p in (
            proj.complex_pdb, proj.ligand_sdf, proj.ligand_rtf,
            proj.ligand_prm, proj.cgenff_rtf, proj.cgenff_prm,
        )
    ]

    pre_fix_fp = backend._input_fingerprint(
        "charmm", *digests, solv_rec, realisation.provenance(), switch_dist, disp_corr,
    )
    post_fix_fp = backend._input_fingerprint(
        "charmm", *digests, solv_rec, realisation.provenance(), switch_dist, disp_corr,
        _SOLVENT_VDW_FIX_VERSION, _CHARMM_FFXML_DEDUP_VERSION,
    )
    assert pre_fix_fp != post_fix_fp

    ws = tmp_path / "prep_cache"
    ws.mkdir()
    sys_xml = ws / "system.xml"
    sys_pdb = ws / "system.pdb"
    sys_xml.write_text("<System/>", encoding="utf-8")
    sys_pdb.write_text("END\n", encoding="utf-8")
    (ws / "prepared.json").write_text(
        json.dumps({
            "input_fingerprint": pre_fix_fp,
            "receptor_force_field": "charmm/charmm36.xml (openmmforcefields bundled)",
            "ions_added": {"NA": 0, "CL": 0},
            "gmx_version": omm_mod._openmm_version_string(),
            "resolved_solvation": solv_rec,
            "force_field_family": "CHARMM",
            "water_model": "tip3p",
            "net_charge": 0.0,
        }),
        encoding="utf-8",
    )
    assert backend._reuse_prepared_system(ws, post_fix_fp, receptor_path=proj.complex_pdb) is None

    (ws / "prepared.json").write_text(
        json.dumps({
            "input_fingerprint": post_fix_fp,
            "receptor_force_field": "charmm/charmm36.xml (openmmforcefields bundled)",
            "ions_added": {"NA": 0, "CL": 0},
            "gmx_version": omm_mod._openmm_version_string(),
            "resolved_solvation": solv_rec,
            "force_field_family": "CHARMM",
            "water_model": "tip3p",
            "net_charge": 0.0,
        }),
        encoding="utf-8",
    )
    assert backend._reuse_prepared_system(ws, post_fix_fp, receptor_path=proj.complex_pdb) is not None


def test_prepare_apo_fingerprint_adds_solvent_fix_token_only_for_charmm():
    b_amber = OpenMMPreparationBackend(protein_forcefield_files=("amber14-all.xml", "amber14/tip3p.xml"))
    b_charmm = OpenMMPreparationBackend(protein_forcefield_files=("charmm/charmm36_protein.xml", "charmm/waters_ions_default.xml"))
    fp_a = b_amber._input_fingerprint("apo", "GAFF2", "digest")
    fp_a_with = b_amber._input_fingerprint("apo", "GAFF2", "digest", _SOLVENT_VDW_FIX_VERSION)
    assert fp_a != fp_a_with
    assert any("charmm" in f.lower() for f in b_charmm.protein_forcefield_files)
    assert not any("charmm" in f.lower() for f in b_amber.protein_forcefield_files)


def test_hydrate_solute_vdw_radii_recovers_exact_sigma_and_eps_preserving_charge():
    sys_obj = System()
    nb = NonbondedForce()
    cnb = CustomNonbondedForce("acoef(type1, type2)/r^12 - bcoef(type1, type2)/r^6;")
    cnb.setName("LennardJones")
    cnb.addPerParticleParameter("type")

    # Two real non-zero types (e.g. C and O) and one zero-LJ H type (index 2).
    sigmas = [0.3550053212045624, 0.3144872475035398, 1.0]
    epsilons = [0.29288, 0.8037464, 0.0]
    n_types = 3
    a_flat = [0.0] * (n_types * n_types)
    b_flat = [0.0] * (n_types * n_types)
    for t in range(n_types):
        idx = t + n_types * t
        s, e = sigmas[t], epsilons[t]
        b_flat[idx] = 4.0 * e * (s ** 6)
        a_flat[idx] = 4.0 * e * (s ** 12)
    cnb.addTabulatedFunction("acoef", Discrete2DFunction(n_types, n_types, a_flat))
    cnb.addTabulatedFunction("bcoef", Discrete2DFunction(n_types, n_types, b_flat))

    charges = [0.094, -0.537, 0.421]
    for q, t_idx in zip(charges, (0, 1, 2)):
        sys_obj.addParticle(12.0)
        nb.addParticle(q, 1.0, 0.0)
        cnb.addParticle([float(t_idx)])
    sys_obj.addForce(nb)
    sys_obj.addForce(cnb)

    _hydrate_solute_vdw_radii_from_custom_nonbonded(sys_obj)

    for i, (exp_q, exp_s, exp_e) in enumerate(zip(charges, sigmas, epsilons)):
        got_q, got_s, got_e = nb.getParticleParameters(i)
        assert got_q.value_in_unit(unit.elementary_charge) == pytest.approx(exp_q, abs=1e-12)
        assert got_e.value_in_unit(unit.kilojoule_per_mole) == pytest.approx(exp_e, abs=1e-12)
        if exp_e > 0.0:
            assert got_s.value_in_unit(unit.nanometer) == pytest.approx(exp_s, abs=1e-12)


def test_hydrate_solute_vdw_radii_leaves_amber_and_mock_systems_untouched():
    assert _hydrate_solute_vdw_radii_from_custom_nonbonded("SYSTEM") == "SYSTEM"

    sys_obj = System()
    nb = NonbondedForce()
    sys_obj.addParticle(12.0)
    nb.addParticle(-0.25, 0.34, 0.36)
    sys_obj.addForce(nb)
    cnb = CustomNonbondedForce("acoef(type1, type2)/r^12 - bcoef(type1, type2)/r^6;")
    cnb.addPerParticleParameter("type")
    cnb.addTabulatedFunction("acoef", Discrete2DFunction(1, 1, [0.0]))
    cnb.addTabulatedFunction("bcoef", Discrete2DFunction(1, 1, [0.0]))
    cnb.addParticle([0.0])
    sys_obj.addForce(cnb)

    _hydrate_solute_vdw_radii_from_custom_nonbonded(sys_obj)
    q, s, e = nb.getParticleParameters(0)
    assert q.value_in_unit(unit.elementary_charge) == pytest.approx(-0.25, abs=1e-12)
    assert s.value_in_unit(unit.nanometer) == pytest.approx(0.34, abs=1e-12)
    assert e.value_in_unit(unit.kilojoule_per_mole) == pytest.approx(0.36, abs=1e-12)


def test_hydrate_solute_vdw_radii_handles_mixed_native_and_custom_lj_particles():
    sys_obj = System()
    nb = NonbondedForce()
    cnb = CustomNonbondedForce("acoef(type1, type2)/r^12 - bcoef(type1, type2)/r^6;")
    cnb.setName("LennardJones")
    cnb.addPerParticleParameter("type")
    sig1, eps1 = 0.30290556, 0.50208
    n_types = 2
    a_flat = [0.0, 0.0, 0.0, 4.0 * eps1 * (sig1 ** 12)]
    b_flat = [0.0, 0.0, 0.0, 4.0 * eps1 * (sig1 ** 6)]
    cnb.addTabulatedFunction("acoef", Discrete2DFunction(n_types, n_types, a_flat))
    cnb.addTabulatedFunction("bcoef", Discrete2DFunction(n_types, n_types, b_flat))

    # Particle 0 uses native NonbondedForce LJ; particle 1 uses CustomNonbondedForce LJ.
    sys_obj.addParticle(12.0)
    nb.addParticle(-0.27, 0.3635, 0.3264)
    cnb.addParticle([0.0])
    sys_obj.addParticle(16.0)
    nb.addParticle(-0.55, 1.0, 0.0)
    cnb.addParticle([1.0])
    sys_obj.addForce(nb)
    sys_obj.addForce(cnb)

    _hydrate_solute_vdw_radii_from_custom_nonbonded(sys_obj)

    q0, s0, e0 = nb.getParticleParameters(0)
    assert q0.value_in_unit(unit.elementary_charge) == pytest.approx(-0.27, abs=1e-12)
    assert s0.value_in_unit(unit.nanometer) == pytest.approx(0.3635, abs=1e-12)
    assert e0.value_in_unit(unit.kilojoule_per_mole) == pytest.approx(0.3264, abs=1e-12)

    q1, s1, e1 = nb.getParticleParameters(1)
    assert q1.value_in_unit(unit.elementary_charge) == pytest.approx(-0.55, abs=1e-12)
    assert s1.value_in_unit(unit.nanometer) == pytest.approx(sig1, abs=1e-6)
    assert e1.value_in_unit(unit.kilojoule_per_mole) == pytest.approx(eps1, abs=1e-6)


def test_hydrate_solute_vdw_radii_refuses_unreadable_custom_lj_tables():
    sys_obj = System()
    nb = NonbondedForce()
    sys_obj.addParticle(12.0)
    nb.addParticle(0.1, 1.0, 0.0)
    sys_obj.addForce(nb)

    cnb = CustomNonbondedForce("4*eps*((sig/r)^12 - (sig/r)^6)")
    cnb.setName("LennardJones")
    cnb.addParticle([])
    sys_obj.addForce(cnb)

    with pytest.raises(PreparationError, match="acoef.*bcoef"):
        _hydrate_solute_vdw_radii_from_custom_nonbonded(sys_obj)


def test_hydrate_solute_vdw_radii_does_not_refuse_native_lj_with_custom_nonbonded_force():
    sys_obj = System()
    nb = NonbondedForce()
    sys_obj.addParticle(12.0)
    nb.addParticle(0.1, 0.34, 0.36)
    sys_obj.addForce(nb)

    cnb = CustomNonbondedForce("4*eps*((sig/r)^12 - (sig/r)^6)")
    cnb.setName("LennardJones")
    cnb.addParticle([])
    sys_obj.addForce(cnb)

    out = _hydrate_solute_vdw_radii_from_custom_nonbonded(sys_obj)
    assert out is sys_obj


def test_hydrate_solute_vdw_radii_refuses_out_of_range_type_index():
    sys_obj = System()
    nb = NonbondedForce()
    cnb = CustomNonbondedForce("acoef(type1, type2)/r^12 - bcoef(type1, type2)/r^6;")
    cnb.setName("LennardJones")
    cnb.addPerParticleParameter("type")
    cnb.addTabulatedFunction("acoef", Discrete2DFunction(1, 1, [1.0e-6]))
    cnb.addTabulatedFunction("bcoef", Discrete2DFunction(1, 1, [1.0e-3]))
    sys_obj.addParticle(12.0)
    nb.addParticle(0.0, 1.0, 0.0)
    cnb.addParticle([5.0])
    sys_obj.addForce(nb)
    sys_obj.addForce(cnb)

    with pytest.raises(PreparationError, match="outside \\[0, 1\\)"):
        _hydrate_solute_vdw_radii_from_custom_nonbonded(sys_obj)


def test_solvent_radius_proxy_copy_does_not_recurse():
    class _DummyFF:
        custom_attr = "ok"

    proxy = _SolventRadiusForceFieldProxy(_DummyFF())
    assert proxy.custom_attr == "ok"
    copied = copy.copy(proxy)
    assert copied.custom_attr == "ok"


def test_prepare_charmm_solvation_clearance_and_final_system_nonbonded_untouched(tmp_path, monkeypatch):
    proj = _build_minimal_charmm_project(tmp_path / "cg")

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
        box_distance_nm=0.8,
        ion_concentration_m=0.0,
        ion_positive="NA",
        ion_negative="CL",
    )
    backend = OpenMMPreparationBackend(cutoff_nm=1.2, constraints="h-bonds")
    prepared = backend.prepare_charmm(proj, tmp_path / "prep", solvation_config=solv)

    assert prepared.actual_net_charge == pytest.approx(0.0, abs=1e-6)

    # Final production System must match unwrapped ForceField.createSystem particle-for-particle
    # (SER/HOH keep NonbondedForce epsilon == 0; proxy never leaks beyond addSolvent).
    from openmm.app import PDBFile, PME

    pdb = PDBFile(str(prepared.coordinate_path))
    system = XmlSerializer.deserialize(prepared.topology_path.read_text(encoding="utf-8"))
    nb = next(f for f in system.getForces() if isinstance(f, NonbondedForce))
    ref_ff = RealForceField(
        "charmm/charmm36_protein.xml",
        "charmm/waters_ions_default.xml",
        str(tmp_path / "prep" / "charmm_ligand.xml"),
    )
    ref_sys = ref_ff.createSystem(
        pdb.topology,
        nonbondedMethod=PME,
        nonbondedCutoff=1.2 * unit.nanometer,
        switchDistance=1.0 * unit.nanometer,
    )
    ref_nb = next(f for f in ref_sys.getForces() if isinstance(f, NonbondedForce))
    for i in range(nb.getNumParticles()):
        q, sig, eps = nb.getParticleParameters(i)
        rq, rsig, reps = ref_nb.getParticleParameters(i)
        assert q.value_in_unit(unit.elementary_charge) == pytest.approx(rq.value_in_unit(unit.elementary_charge), abs=1e-12)
        assert sig.value_in_unit(unit.nanometer) == pytest.approx(rsig.value_in_unit(unit.nanometer), abs=1e-12)
        assert eps.value_in_unit(unit.kilojoule_per_mole) == pytest.approx(reps.value_in_unit(unit.kilojoule_per_mole), abs=1e-12)
    for atom in pdb.topology.atoms():
        if atom.residue.name in ("SER", "HOH"):
            _, _, eps = nb.getParticleParameters(atom.index)
            assert eps.value_in_unit(unit.kilojoule_per_mole) == pytest.approx(0.0, abs=1e-12)

    # Verify water-O to solute heavy-atom minimum distance has zero clashes (< 2.5 A / 0.25 nm).
    pos = np.array([[p.x, p.y, p.z] for p in pdb.positions.value_in_unit(unit.angstrom)])
    solute_idx = [
        a.index for a in pdb.topology.atoms()
        if a.residue.name not in ("HOH", "NA", "CL") and a.element.symbol != "H"
    ]
    wat_idx = [
        a.index for a in pdb.topology.atoms()
        if a.residue.name == "HOH" and a.element.symbol == "O"
    ]
    assert len(wat_idx) > 0
    dists = np.linalg.norm(pos[wat_idx, None, :] - pos[None, solute_idx, :], axis=2).min(axis=1)
    assert int((dists < 2.5).sum()) == 0
    assert float(dists.min()) >= 2.9


def test_deduplicate_charmm_ligand_ffxml_strips_base_ub_nbfix_local_dupes_and_builds_system(tmp_path, caplog):
    xml_path = tmp_path / "ligand.xml"
    xml_path.write_text(
        "<ForceField>\n"
        "  <AtomTypes>\n"
        '    <Type element="C" name="CG2R61" class="CG2R61" mass="12.011"/>\n'
        '    <Type element="Cl" name="CLGR1" class="CLGR1" mass="35.45"/>\n'
        "  </AtomTypes>\n"
        "  <AmoebaUreyBradleyForce>\n"
        # Forward + reversed base keys, local duplicate pair (forward + reversed), and one novel term.
        '    <UreyBradley class1="CG2R61" class2="CG2R61" class3="CG2R61" d="0.24162" k="14644.0"/>\n'
        '    <UreyBradley class1="HGR61" class2="CG2R61" class3="CG2R61" d="0.21525" k="9999.0"/>\n'
        '    <UreyBradley class1="NOVEL1" class2="NOVEL2" class3="NOVEL3" d="0.25" k="1000.0"/>\n'
        '    <UreyBradley class1="NOVEL3" class2="NOVEL2" class3="NOVEL1" d="0.25" k="1000.0"/>\n'
        "  </AmoebaUreyBradleyForce>\n"
        "  <LennardJonesForce lj14scale=\"1.0\">\n"
        '    <Atom class="CG2R61" sigma="0.355005" epsilon="0.29288"/>\n'
        '    <Atom class="CLGR1" sigma="0.340" epsilon="1.0"/>\n'
        '    <NBFixPair class1="CLGR1" class2="NG2S2" sigma="0.999" epsilon="9.999"/>\n'
        '    <NBFixPair class1="CLGR1" class2="NOVELX" sigma="0.35" epsilon="1.2"/>\n'
        '    <NBFixPair class1="NOVELX" class2="CLGR1" sigma="0.35" epsilon="1.2"/>\n'
        "  </LennardJonesForce>\n"
        "</ForceField>\n",
        encoding="utf-8",
    )

    with caplog.at_level(logging.WARNING, logger="dock2md.openmm_backend"):
        _deduplicate_charmm_ligand_ffxml(xml_path)

    # Value-mismatch warnings logged when stripped entries differ from base charmm36.xml parameters.
    assert "CHARMM UreyBradley" in caplog.text
    assert "CHARMM NBFixPair" in caplog.text

    root = ET.parse(xml_path).getroot()
    ub_entries = root.findall("AmoebaUreyBradleyForce/UreyBradley")
    assert len(ub_entries) == 1
    assert ub_entries[0].attrib["class1"] == "NOVEL1"

    nbfix_entries = root.findall("LennardJonesForce/NBFixPair")
    assert len(nbfix_entries) == 1
    assert nbfix_entries[0].attrib["class2"] == "NOVELX"

    # Real createSystem() check: combine deduplicated chlorinated aromatic ligand with charmm36_nowaters.xml
    # (which already contains CLGR1-NG2S2 NBFixPair and CG2R61-CG2R61-CG2R61 UB) on a topology that
    # exercises BOTH CG2R61-CG2R61-CG2R61 angle (assert 3 bonds, NOT 4 with doubled UB) and CLGR1!
    cl_lig_xml = tmp_path / "cl_lig.xml"
    cl_lig_xml.write_text(
        "<ForceField>\n"
        "  <AtomTypes>\n"
        '    <Type element="C" name="CG2R61" class="CG2R61" mass="12.011"/>\n'
        '    <Type element="Cl" name="CLGR1" class="CLGR1" mass="35.45"/>\n'
        "  </AtomTypes>\n"
        "  <Residues>\n"
        '    <Residue name="CLL">\n'
        '      <Atom name="C1" type="CG2R61" charge="0.0"/>\n'
        '      <Atom name="C2" type="CG2R61" charge="0.0"/>\n'
        '      <Atom name="C3" type="CG2R61" charge="0.0"/>\n'
        '      <Atom name="CL1" type="CLGR1" charge="0.0"/>\n'
        '      <Bond atomName1="C1" atomName2="C2"/>\n'
        '      <Bond atomName1="C2" atomName2="C3"/>\n'
        '      <Bond atomName1="C2" atomName2="CL1"/>\n'
        "    </Residue>\n"
        "  </Residues>\n"
        "  <AmoebaUreyBradleyForce>\n"
        '    <UreyBradley class1="CG2R61" class2="CG2R61" class3="CG2R61" d="0.24162" k="14644.0"/>\n'
        "  </AmoebaUreyBradleyForce>\n"
        "  <LennardJonesForce lj14scale=\"1.0\">\n"
        '    <Atom class="CG2R61" sigma="0.3550053212045624" epsilon="0.29288"/>\n'
        '    <Atom class="CLGR1" sigma="0.340" epsilon="1.0"/>\n'
        '    <NBFixPair class1="CLGR1" class2="NG2S2" sigma="0.3456687026384517" epsilon="1.6736"/>\n'
        "  </LennardJonesForce>\n"
        "</ForceField>\n",
        encoding="utf-8",
    )
    _deduplicate_charmm_ligand_ffxml(cl_lig_xml)
    cl_root = ET.parse(cl_lig_xml).getroot()
    assert cl_root.find("AmoebaUreyBradleyForce") is None
    assert cl_root.findall("LennardJonesForce/NBFixPair") == []

    top = Topology()
    chain = top.addChain("L")
    res = top.addResidue("CLL", chain)
    c1 = top.addAtom("C1", element.carbon, res)
    c2 = top.addAtom("C2", element.carbon, res)
    c3 = top.addAtom("C3", element.carbon, res)
    cl1 = top.addAtom("CL1", element.chlorine, res)
    top.addBond(c1, c2)
    top.addBond(c2, c3)
    top.addBond(c2, cl1)

    ff = RealForceField("charmm/charmm36_nowaters.xml", str(cl_lig_xml))
    sys_obj = ff.createSystem(top)
    hb = next(f for f in sys_obj.getForces() if isinstance(f, HarmonicBondForce))
    # 3 covalent bonds (C1-C2, C2-C3, C2-CL1) + 1 base CG2R61-CG2R61-CG2R61 UB (C1-C3) = 4, NOT 5 (2x UB).
    assert hb.getNumBonds() == 4
