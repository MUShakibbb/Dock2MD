"""
test_load_docked_mol.py

DD-087: real, focused coverage for `md_run_orchestrator._load_docked_mol`
itself -- pure RDKit logic, no GROMACS/ACPYPE/CGenFF involved, so this
runs fast on every push.

Motivated by a real bug found while running the cross-ecosystem
consistency experiment against a real donepezil docked pose
(`tests/fixtures/cid3152/`, PubChem CID 3152): `_load_docked_mol`
assumed a docked complex's HETATM block is always heavy-atom-only (true
for the bundled JZ4 example, which is X-ray-derived) and stripped
hydrogens only from the reference-SDF template before calling
`AllChem.AssignBondOrdersFromTemplate`. The CID 3152 docked pose's own
HETATM block carries all 29 explicit hydrogens (a real, valid,
upstream-docking-workflow-dependent variation) -- matching a
heavy-atom-only template against a hydrogen-inclusive target left
RDKit's substructure match ambiguous ("More than one matching pattern
found"), which picked an incorrect atom correspondence and produced an
`AtomValenceException` on bond-order transfer. The fix strips hydrogens
from `raw_mol` too, symmetrically with the template, before the match;
hydrogens are re-added to the whole molecule afterward exactly as
DD-083 already established for every backend.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

import dock2md.md_run_orchestrator as orch
from dock2md.md_workflow_config import MDWorkflowConfig

FIXTURES = Path(__file__).resolve().parent.parent / "fixtures"
EXAMPLE = Path(__file__).resolve().parent.parent.parent / "examples" / "protein-ligand-basic"


def _config(
    docked_complex_path: Path, reference_ligand_path: Path, ligand_resname_override: str | None = None,
) -> MDWorkflowConfig:
    return MDWorkflowConfig(
        engine="gromacs",
        mode="complex", receptor_path=Path("/nonexistent/receptor.pdb"),
        identifier="fake_ligand", docked_complex_path=docked_complex_path,
        reference_ligand_path=reference_ligand_path,
        chemistry_basis="reference_chemistry", ligand_source="docked",
        force_field_family="GAFF2", acpype_bin=None,
        cgenff_str_path=None, cgenff_mol2_path=None, cgenff_resname=None,
        cgenff_ff_dir=None, cgenff_charmm2gmx_script=None, cgenff_err_path=None,
        openff_offxml=None,
        protocol={}, solvation={}, analysis_capabilities=frozenset({"rmsd"}),
        workspace=Path("/nonexistent/run_output"), resume=False, gmx_bin=None, nt=None,
        ligand_resname_override=ligand_resname_override,
    )


def test_heavy_atom_only_docked_complex_still_works():
    """
    DD-083's own regression: the bundled JZ4 example's docked complex
    is heavy-atom-only (X-ray-derived). Confirms the DD-087 fix (which
    now also strips hydrogens from `raw_mol`) doesn't disturb this
    already-working, already-shipped path.
    """

    config = _config(EXAMPLE / "docked_complex.pdb", EXAMPLE / "reference_ligand.sdf")
    docked_mol = orch._load_docked_mol(config)
    assert rdMolDescriptors.CalcMolFormula(docked_mol) == "C9H12O"


def test_hydrogen_inclusive_docked_complex_now_works():
    """
    DD-087's real regression case: a docked complex whose HETATM block
    includes explicit hydrogens (the real CID 3152/donepezil pose) used
    to raise `AtomValenceException` here. Confirms it now succeeds and
    reconstructs the correct heavy-atom skeleton.
    """

    config = _config(
        FIXTURES / "cid3152" / "expected_complex.pdb",
        FIXTURES / "cid3152" / "cid3152_ligand.sdf",
    )
    docked_mol = orch._load_docked_mol(config)
    # RDKit's formula calculation counts implicit hydrogens too, so this
    # is already the full C24H29NO3 formula even though only 28 heavy
    # atoms are explicit `Mol` objects at this point (pre-AddHs).
    assert rdMolDescriptors.CalcMolFormula(docked_mol) == "C24H29NO3"
    assert docked_mol.GetNumAtoms() == 28  # heavy atoms only, pre-AddHs


def test_hydrogen_inclusive_and_heavy_only_inputs_converge_after_addhs():
    """
    The real invariant DD-087 establishes: once `Chem.AddHs(mol,
    addCoords=True)` runs (DD-083, unconditional, right after
    `_load_docked_mol` in `run_md_workflow`), the final molecule's
    heavy-atom formula must be identical regardless of whether the
    docked complex that produced it happened to carry explicit
    hydrogens or not -- the representation Dock2MD receives from
    upstream docking should never change the chemistry it reconstructs.
    """

    config = _config(
        FIXTURES / "cid3152" / "expected_complex.pdb",
        FIXTURES / "cid3152" / "cid3152_ligand.sdf",
    )
    docked_mol = orch._load_docked_mol(config)
    rehydrated = Chem.AddHs(docked_mol, addCoords=True)
    assert rdMolDescriptors.CalcMolFormula(rehydrated) == "C24H29NO3"
    assert rehydrated.GetNumAtoms() == 57


def test_docked_mol_is_sanitized():
    """`_load_docked_mol` must always return a fully sanitized Mol."""

    config = _config(
        FIXTURES / "cid3152" / "expected_complex.pdb",
        FIXTURES / "cid3152" / "cid3152_ligand.sdf",
    )
    docked_mol = orch._load_docked_mol(config)
    # SanitizeMol raises on failure; GetRingInfo() requires the
    # sanitize-time ring-perception step to have actually run.
    docked_mol.GetRingInfo().NumRings()


def test_ambiguous_complex_without_charmm_gui_resname_raises(tmp_path: Path):
    """
    DD-105: before this, EVERY `HETATM` line in a non-CHARMM-GUI
    complex was treated as "the ligand" here, with no way to
    disambiguate a complex carrying more than one real HETATM residue.
    Confirms `_load_docked_mol` now auto-detects via the same
    `resolve_ligand_resname`/`detect_ligand_residue` policy
    `prepare-complex` uses, and refuses rather than silently
    concatenating unrelated residues into one "ligand".
    """

    from dock2md.ligand_chemistry_restoration import LigandDetectionError

    real_complex = (EXAMPLE / "docked_complex.pdb").read_text()
    # ZZZ (not a real PDB ligand code / not in PLIP's biolip_list) --
    # a common crystallization additive like SO4 would be correctly
    # excluded by the DD-107 detector and defeat this test's purpose.
    extra_hetatm = "HETATM  200  C1  ZZZ A 301      30.000  30.000  30.000  1.00  0.00           C\n"
    ambiguous_complex = tmp_path / "ambiguous_complex.pdb"
    ambiguous_complex.write_text(real_complex.replace("END\n", extra_hetatm + "END\n"))

    config = _config(ambiguous_complex, EXAMPLE / "reference_ligand.sdf")

    with pytest.raises(LigandDetectionError, match="Multiple possible ligand candidates found"):
        orch._load_docked_mol(config)


def test_biolip_listed_ligand_needs_yaml_override(tmp_path: Path):
    """
    DD-110: a real, practically-encountered case (VAL-004/1RA2's folic
    acid) -- the deliberate target ligand is ALSO in PLIP's
    biolip_list (a common crystallization/cryoprotection artifact
    elsewhere), so DD-107's auto-detection correctly excludes it,
    finding no candidate at all. `ligand.resname` (`ligand_resname_
    override`) is the general complex-mode's own escape hatch for
    this -- unlike build/batch's `--ligand-resname` (DD-109), this one
    bypasses detection entirely (same as `prepare-complex`'s own
    override), so a BARE resname is sufficient, no CHAIN:RESNAME:RESNUM
    qualification needed.
    """

    from dock2md.ligand_chemistry_restoration import LigandDetectionError

    real_complex = (EXAMPLE / "docked_complex.pdb").read_text()
    # SO4 (in PLIP's biolip_list) as the sole HETATM residue, standing
    # in for a real biolip-listed-but-deliberate ligand -- the actual
    # resname value doesn't matter here, only that it's excluded.
    biolip_complex = real_complex.replace(" JZ4 ", " SO4 ")
    target = tmp_path / "biolip_complex.pdb"
    target.write_text(biolip_complex)

    no_override = _config(target, EXAMPLE / "reference_ligand.sdf")
    with pytest.raises(LigandDetectionError, match="No automatic ligand candidate found"):
        orch._load_docked_mol(no_override)

    with_override = _config(target, EXAMPLE / "reference_ligand.sdf", ligand_resname_override="SO4")
    # The override successfully resolves the resname and reaches real
    # chemistry restoration -- this fixture only relabels JZ4's real
    # atom lines as residue "SO4" (same atoms/coordinates underneath),
    # so reconstruction succeeds; the point being tested is that the
    # override let it get this far at all, past the earlier "no
    # candidate" refusal.
    docked_mol = orch._load_docked_mol(with_override)
    assert docked_mol.GetNumAtoms() == 10
