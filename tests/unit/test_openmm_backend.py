"""
test_openmm_backend.py

`OpenMMPreparationBackend`/`OpenMMSimulationBackend` pure-Python
coverage -- no real OpenMM execution, no GROMACS binary needed. The
real, end-to-end apo AND complex-mode prep + full four-stage
simulation runs live separately, in
`tests/integration/test_openmm_backend.py` (matching this project's
established real-binary-test placement convention) -- reaching
`prepare()`'s own real `SystemGenerator` work (DD-088, Phase D
milestone 4) honestly requires a real receptor and a real,
chemistry-validated ligand, not fakeable here.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.exceptions import PreparationError
from dock2md.openmm_backend import (
    OpenMMPreparationBackend, OpenMMSimulationBackend, _ensure_ligand_atoms_have_residue_info,
)
from dock2md.parameterization_backend import NativeLigandParameters, ParameterSource


def _fake_native_params(force_field_family: str) -> NativeLigandParameters:
    return NativeLigandParameters(
        backend_identity="fake", backend_tool_version="1.0",
        force_field_family=force_field_family, force_field_version="1.0",
        charge_method="fake", atom_typing_method="fake",
        source=ParameterSource.GENERATED,
        topology_path=Path("/nonexistent.prmtop"), coordinate_path=Path("/nonexistent.inpcrd"),
        parameter_quality_notes=(), backend_run_diagnostics="fake", net_charge=0.0,
    )


# ==========================================================
# Pure-Python: scope boundary (CGenFF refusal), no real OpenMM run
# ==========================================================


def test_backend_identity_is_openmm():
    assert OpenMMPreparationBackend().backend_identity == "openmm"
    assert OpenMMSimulationBackend().backend_identity == "openmm"


# ==========================================================
# DD-124: ligand explicit-hydrogen residue-info propagation (real bug,
# found while wiring up OpenMM trajectory analysis -- see
# `_ensure_ligand_atoms_have_residue_info`'s own docstring)
# ==========================================================


def _mol_with_heavy_atoms_labeled_but_hydrogens_not(resname="JZ4", resnum=167, chain="A"):
    """
    Reproduces the real bug directly: heavy atoms carry real
    `AtomPDBResidueInfo` (as a docked pose's own HETATM records would
    give them); explicit hydrogens, added afterward, do not -- the
    exact real shape `docked_ligand_mol` has been confirmed to arrive
    in.
    """

    from rdkit import Chem
    from rdkit.Chem import AllChem

    mol = Chem.MolFromSmiles("c1ccccc1O")
    for i, atom in enumerate(mol.GetAtoms()):
        info = Chem.AtomPDBResidueInfo()
        info.SetName(f" {atom.GetSymbol()}{i:<2}")
        info.SetResidueName(resname)
        info.SetResidueNumber(resnum)
        info.SetChainId(chain)
        atom.SetMonomerInfo(info)
    mol = Chem.AddHs(mol, addCoords=False)
    AllChem.EmbedMolecule(mol, randomSeed=42)
    return mol


def test_ensure_ligand_atoms_have_residue_info_fixes_real_bug_shape():
    mol = _mol_with_heavy_atoms_labeled_but_hydrogens_not()
    missing_before = sum(1 for atom in mol.GetAtoms() if atom.GetPDBResidueInfo() is None)
    assert missing_before > 0  # confirms the fixture reproduces the real bug

    fixed = _ensure_ligand_atoms_have_residue_info(mol)
    assert all(atom.GetPDBResidueInfo() is not None for atom in fixed.GetAtoms())
    assert {atom.GetPDBResidueInfo().GetResidueName() for atom in fixed.GetAtoms()} == {"JZ4"}
    assert {atom.GetPDBResidueInfo().GetResidueNumber() for atom in fixed.GetAtoms()} == {167}
    assert {atom.GetPDBResidueInfo().GetChainId() for atom in fixed.GetAtoms()} == {"A"}


def test_ensure_ligand_atoms_have_residue_info_does_not_mutate_the_original():
    mol = _mol_with_heavy_atoms_labeled_but_hydrogens_not()
    missing_before = sum(1 for atom in mol.GetAtoms() if atom.GetPDBResidueInfo() is None)

    _ensure_ligand_atoms_have_residue_info(mol)

    missing_after = sum(1 for atom in mol.GetAtoms() if atom.GetPDBResidueInfo() is None)
    assert missing_after == missing_before


def test_ensure_ligand_atoms_have_residue_info_is_a_noop_when_all_atoms_already_have_it():
    from rdkit import Chem
    from rdkit.Chem import AllChem

    mol = Chem.MolFromSmiles("c1ccccc1O")
    mol = Chem.AddHs(mol)
    AllChem.EmbedMolecule(mol, randomSeed=42)
    for i, atom in enumerate(mol.GetAtoms()):
        info = Chem.AtomPDBResidueInfo()
        info.SetName(f" {atom.GetSymbol()}{i:<2}")
        info.SetResidueName("JZ4")
        info.SetResidueNumber(167)
        info.SetChainId("A")
        atom.SetMonomerInfo(info)

    fixed = _ensure_ligand_atoms_have_residue_info(mol)
    assert all(atom.GetPDBResidueInfo() is not None for atom in fixed.GetAtoms())


def test_ensure_ligand_atoms_have_residue_info_passes_through_when_no_atom_has_any():
    """
    A real, different, legitimate case (confirmed against
    `tests/integration/test_openmm_backend.py`'s own real CID3152 SDF
    fixture): a ligand built straight from a plain SDF, never routed
    through a real docked-complex's HETATM records, has NO
    PDBResidueInfo on any atom at all -- this is not the bug this
    function fixes (nothing to propagate), just a caller with no
    residue identity to begin with. Must pass through unchanged, never
    error and never invent one from nothing.
    """

    from rdkit import Chem

    mol = Chem.AddHs(Chem.MolFromSmiles("c1ccccc1O"))
    result = _ensure_ligand_atoms_have_residue_info(mol)
    assert all(atom.GetPDBResidueInfo() is None for atom in result.GetAtoms())


def test_prepare_refuses_cgenff_cleanly():
    """
    CGenFF's native format (CHARMM .str/.mol2) is a real, separate,
    unstarted conversion problem for this checkpoint -- must refuse
    with a clear, structured error (DD-045's no-silent-correction
    doctrine), never attempt a silent/incorrect conversion.
    """

    backend = OpenMMPreparationBackend()
    with pytest.raises(PreparationError, match="does not yet support"):
        backend.prepare(
            Path("/nonexistent/receptor.pdb"), _fake_native_params("CGenFF"),
            docked_ligand_mol=None, workspace=Path("/nonexistent/ws"),
        )


def test_supported_ligand_families_are_gaff2_and_openff_only():
    """
    DD-088: GAFF2/OpenFF go through `SystemGenerator` for real
    (`tests/integration/test_openmm_backend.py` exercises the full,
    real complex-mode System build for both); CGenFF is refused before
    any real work happens, per `test_prepare_refuses_cgenff_cleanly` above.
    """

    from dock2md.openmm_backend import _SUPPORTED_LIGAND_FAMILIES

    assert _SUPPORTED_LIGAND_FAMILIES == {"GAFF2", "OpenFF"}
    assert "CGenFF" not in _SUPPORTED_LIGAND_FAMILIES


def test_small_molecule_forcefield_mapping_covers_every_supported_family():
    from dock2md.openmm_backend import _SMALL_MOLECULE_FORCEFIELD, _SUPPORTED_LIGAND_FAMILIES

    assert set(_SMALL_MOLECULE_FORCEFIELD) == _SUPPORTED_LIGAND_FAMILIES


# ==========================================================
# D.5: small_molecule_forcefield resolution -- real, per-ligand
# derivation for OpenFF, not a separately-hardcoded default that could
# silently drift out of sync with what OpenFFBackend actually used.
# ==========================================================


def test_resolve_small_molecule_forcefield_derives_openff_from_real_offxml():
    from dock2md.openmm_backend import _resolve_small_molecule_forcefield

    native = _fake_native_params("OpenFF")
    native = NativeLigandParameters(
        backend_identity=native.backend_identity, backend_tool_version=native.backend_tool_version,
        force_field_family="OpenFF", force_field_version="openff-2.1.0.offxml",
        charge_method=native.charge_method, atom_typing_method=native.atom_typing_method,
        source=native.source, topology_path=native.topology_path, coordinate_path=native.coordinate_path,
        parameter_quality_notes=native.parameter_quality_notes,
        backend_run_diagnostics=native.backend_run_diagnostics, net_charge=native.net_charge,
    )

    assert _resolve_small_molecule_forcefield(native, {}) == "openff-2.1.0"


def test_resolve_small_molecule_forcefield_falls_back_when_version_not_offxml_shaped():
    from dock2md.openmm_backend import _resolve_small_molecule_forcefield, _SMALL_MOLECULE_FORCEFIELD

    # A real, malformed/unexpected NativeLigandParameters.force_field_version
    # (not ending in .offxml) -- must fall back to the fixed default, not
    # produce a broken SystemGenerator identifier.
    native = _fake_native_params("OpenFF")  # force_field_version="1.0", from the shared fake helper
    assert _resolve_small_molecule_forcefield(native, {}) == _SMALL_MOLECULE_FORCEFIELD["OpenFF"]


def test_resolve_small_molecule_forcefield_gaff2_uses_fixed_default():
    from dock2md.openmm_backend import _resolve_small_molecule_forcefield, _SMALL_MOLECULE_FORCEFIELD

    native = _fake_native_params("GAFF2")
    assert _resolve_small_molecule_forcefield(native, {}) == _SMALL_MOLECULE_FORCEFIELD["GAFF2"]


def test_resolve_small_molecule_forcefield_explicit_override_wins():
    from dock2md.openmm_backend import _resolve_small_molecule_forcefield

    native = _fake_native_params("OpenFF")
    overrides = {"OpenFF": "openff-1.0.0"}
    assert _resolve_small_molecule_forcefield(native, overrides) == "openff-1.0.0"


def test_preparation_backend_accepts_forcefield_configuration():
    """Real, additive constructor flexibility (D.5) -- not required to change any existing default."""

    backend = OpenMMPreparationBackend(
        small_molecule_forcefield_overrides={"OpenFF": "openff-2.0.0"},
        protein_forcefield_files=("charmm36.xml", "charmm36/water.xml"),
    )
    assert backend.small_molecule_forcefield_overrides == {"OpenFF": "openff-2.0.0"}
    assert backend.protein_forcefield_files == ("charmm36.xml", "charmm36/water.xml")


# ==========================================================
# F-22 / DD-267: declared solvation reaches Modeller.addSolvent
# (Modeller mocked -- no real OpenMM run)
# ==========================================================

from openmm import unit  # noqa: E402

import dock2md.openmm_backend as omb  # noqa: E402
from dock2md.solvation import resolve_solvation_config  # noqa: E402


class _FakeResidue:
    def __init__(self, name):
        self.name = name


class _FakeTopology:
    def __init__(self):
        # One pre-existing crystal K+ -- the ion count must be a diff, never a total.
        self._residues = [_FakeResidue("ALA"), _FakeResidue("K")]

    def atoms(self):
        return []

    def residues(self):
        return list(self._residues)


class _FakeModeller:
    calls: list = []

    def __init__(self, topology, positions):
        self.topology = _FakeTopology()
        self.positions = []

    def delete(self, items):
        pass

    def addHydrogens(self, forcefield, pH=7.0):
        pass

    def addSolvent(self, forcefield, **kwargs):
        _FakeModeller.calls.append(kwargs)
        # 3 neutralising K + 0 salt pairs: the counts must be diffed, not assumed
        self.topology._residues += [_FakeResidue("K")] * 3


class _FakePDB:
    def __init__(self, path):
        self.topology, self.positions = object(), []


class _FakeForceField:
    def __init__(self, *files):
        pass

    def createSystem(self, *args, **kwargs):
        return "SYSTEM"


def _run_prepare_apo(monkeypatch, tmp_path, solvation_config):
    _FakeModeller.calls = []
    monkeypatch.setattr(omb, "Modeller", _FakeModeller)
    monkeypatch.setattr(omb, "PDBFile", _FakePDB)
    monkeypatch.setattr(omb, "ForceField", _FakeForceField)
    # These tests are about solvation arguments; the fake modeller has no real
    # chains or topology to check. Capping and gap refusal are covered in
    # test_openmm_terminal_oxt.py (DD-299) and test_dd303_openmm_chain_gap_refusal.py.
    monkeypatch.setattr(omb, "_refuse_bridged_chain_gaps", lambda modeller: None)
    monkeypatch.setattr(omb, "_cap_missing_c_terminal_oxt", lambda modeller: [])
    captured = {}
    backend = OpenMMPreparationBackend()
    monkeypatch.setattr(backend, "_write_prepared_system", lambda *a, **kw: captured.update(kw) or "PREPARED")
    (tmp_path / "receptor.pdb").write_text("ATOM\n", encoding="utf-8")  # read for the input fingerprint (DD-306)
    assert backend.prepare_apo(
        tmp_path / "receptor.pdb", "GAFF2", tmp_path / "prep", solvation_config=solvation_config,
    ) == "PREPARED"
    assert len(_FakeModeller.calls) == 1
    return _FakeModeller.calls[0], captured


def test_prepare_apo_passes_declared_solvation_to_addsolvent(monkeypatch, tmp_path):
    """F-22: declared box type / salt / ion species reach addSolvent; fails on main (0.15 M, no boxShape)."""
    cfg = resolve_solvation_config({
        "box": {"type": "dodecahedron", "distance_nm": 1.0},
        "ions": {"concentration_m": 0.1, "positive": "K", "negative": "CL"},
    })
    kwargs, captured = _run_prepare_apo(monkeypatch, tmp_path, cfg)
    assert kwargs["boxShape"] == "dodecahedron"
    assert kwargs["positiveIon"] == "K+"
    assert kwargs["negativeIon"] == "Cl-"
    assert kwargs["neutralize"] is True
    assert kwargs["ionicStrength"].value_in_unit(unit.molar) == pytest.approx(0.1)
    assert kwargs["padding"].value_in_unit(unit.nanometer) == pytest.approx(2.0)
    rec = captured["solvation_record"]
    assert rec["box_type"] == "dodecahedron" and rec["ion_concentration_m"] == 0.1 and rec["ion_positive"] == "K"
    assert captured["ions_added"] == {"K": 3, "CL": 0}


def test_prepare_apo_md_standard_default_is_zero_salt_on_openmm(monkeypatch, tmp_path):
    """F-22: md_standard.yaml's 0.0 M default reaches OpenMM as ionicStrength=0 with neutralize on."""
    kwargs, captured = _run_prepare_apo(monkeypatch, tmp_path, resolve_solvation_config(None))
    assert kwargs["ionicStrength"].value_in_unit(unit.molar) == 0.0
    assert kwargs["neutralize"] is True
    assert kwargs["boxShape"] == "cube"
    assert captured["realisation"].provenance()["openmm_ionic_strength_m"] == 0.0


def test_prepare_apo_refuses_triclinic_before_building_anything(monkeypatch, tmp_path):
    cfg = resolve_solvation_config({"box": {"type": "triclinic"}})
    with pytest.raises(PreparationError, match="no OpenMM equivalent"):
        _run_prepare_apo(monkeypatch, tmp_path, cfg)
    assert _FakeModeller.calls == []


def test_prepare_apo_without_solvation_config_keeps_legacy_constructor_values(monkeypatch, tmp_path):
    kwargs, captured = _run_prepare_apo(monkeypatch, tmp_path, None)
    assert kwargs["ionicStrength"].value_in_unit(unit.molar) == pytest.approx(0.15)
    assert kwargs["padding"].value_in_unit(unit.nanometer) == pytest.approx(1.0)
    assert captured["solvation_record"] == {}


def test_write_prepared_system_records_declared_and_realised_solvation(monkeypatch, tmp_path):
    """F-22: resolved_solvation = GROMACS's six keys + openmm_* realisation; ions_added is the real diff."""
    from dock2md.preparation_engine import _solvation_provenance
    from dock2md.solvation import resolve_openmm_solvation

    class _Topology:
        def residues(self):
            return []

    class _Modeller:
        topology, positions = _Topology(), []

    monkeypatch.setattr(omb.XmlSerializer, "serialize", staticmethod(lambda system: "<System/>"))
    monkeypatch.setattr(omb.PDBFile, "writeFile", staticmethod(lambda *a, **kw: None))
    monkeypatch.setattr(omb, "_system_net_charge", lambda system: 0.0)
    cfg = resolve_solvation_config({"box": {"type": "octahedron"}, "ions": {"positive": "SOD", "negative": "CLA"}})
    realisation = resolve_openmm_solvation(cfg)
    prepared = OpenMMPreparationBackend()._write_prepared_system(
        _Modeller(), "SYSTEM", tmp_path, force_field_family="GAFF2", water_model="tip3p",
        receptor_path=tmp_path / "receptor.pdb",
        solvation_record=_solvation_provenance(cfg, "tip3p"), realisation=realisation,
        ions_added={"SOD": 4, "CLA": 1},
    )
    rec = prepared.provenance.resolved_solvation
    assert {k: rec[k] for k in _solvation_provenance(cfg, "tip3p")} == _solvation_provenance(cfg, "tip3p")
    assert rec["openmm_box_shape"] == "octahedron"
    assert rec["openmm_positive_ion"] == "Na+" and rec["openmm_negative_ion"] == "Cl-"
    assert rec["openmm_padding_nm"] == pytest.approx(2.4)
    assert prepared.provenance.ions_added == {"SOD": 4, "CLA": 1}

