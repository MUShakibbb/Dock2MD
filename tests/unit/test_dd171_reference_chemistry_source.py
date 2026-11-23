"""
test_dd171_reference_chemistry_source.py

DD-171: `reference:` names a CHEMISTRY SOURCE, not a file format.

The user designates which of their files defines the ligand's chemistry.
Dock2MD preserves what that file declares and never decides on their
behalf — which is exactly what DD-168 got wrong when it silently promoted
a CGenFF `mol2:` parameterization input to be the chemistry template.

The tests are ordered by what they establish. The first four are the
scientific properties; the rest prove the plumbing. If someone later
reintroduces automatic promotion, test 3 is the one that must fail.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from rdkit import Chem

from dock2md.ligand_chemistry_restoration import (
    SUPPORTED_REFERENCE_FORMATS,
    LigandDetectionError,
    load_reference_chemistry,
    reference_format,
    restore_ligand_chemistry_from_complex,
)
from dock2md.md_workflow_config import MDWorkflowConfigError, load_md_workflow_config

FIXTURES = Path(__file__).parent.parent / "fixtures" / "cid3152"
SDF = FIXTURES / "cid3152_ligand.sdf"
MOL2 = FIXTURES / "cid3152_ligand.mol2"


def _heavy(mol):
    return Chem.RemoveHs(Chem.Mol(mol))


def _chemistry(mol) -> dict:
    """The properties Dock2MD actually relies on -- deliberately NOT the
    serialization, since different formats may legitimately serialize the
    same species differently."""

    heavy = _heavy(mol)
    return {
        "heavy_atoms": heavy.GetNumAtoms(),
        "bonds": heavy.GetNumBonds(),
        "aromatic_atoms": sum(1 for a in heavy.GetAtoms() if a.GetIsAromatic()),
        "formal_charge": Chem.GetFormalCharge(mol),
        "stereocentres": Chem.FindMolChiralCenters(
            heavy, includeUnassigned=True, useLegacyImplementation=False
        ),
        "canonical_smiles": Chem.MolToSmiles(heavy),
    }


def _protonated_variant(tmp_path: Path) -> Path:
    """The SDF's own molecule with its basic nitrogen protonated -- the
    same species in a different protonation state, built with RDKit so the
    test needs no external tool."""

    mol = Chem.RWMol(load_reference_chemistry(SDF))
    for atom in mol.GetAtoms():
        if atom.GetSymbol() == "N" and atom.GetTotalNumHs() == 0 and not atom.GetIsAromatic():
            if atom.GetDegree() == 3:
                atom.SetFormalCharge(1)
                atom.SetNumExplicitHs(1)
                break
    else:  # pragma: no cover - fixture would have changed
        pytest.skip("no basic nitrogen found in the fixture")

    # DD-257: write the new H as an ATOM. `SetNumExplicitHs` alone is not
    # serialized, so the file would carry `M  CHG +1` on an N with no H in
    # an otherwise explicit-H file -- the charge/H contradiction that
    # `load_reference_chemistry` now refuses instead of inventing the H.
    out = tmp_path / "protonated.mol"
    Chem.MolToMolFile(Chem.AddHs(mol.GetMol(), addCoords=True), str(out))
    return out


# ====================================================================
# PRIMARY -- these establish the scientific properties
# ====================================================================

def test_1_protonation_state_is_preserved_not_corrected(tmp_path):
    """
    Two references for the same molecule differing only in protonation
    must yield two different chemistries. Neither may be silently
    normalized into the other -- that would mean the reader is making a
    chemical decision the user did not ask for.
    """

    neutral = load_reference_chemistry(SDF)
    protonated = load_reference_chemistry(_protonated_variant(tmp_path))

    assert Chem.GetFormalCharge(neutral) == 0
    assert Chem.GetFormalCharge(protonated) == 1
    assert _heavy(neutral).GetNumAtoms() == _heavy(protonated).GetNumAtoms()


def test_2_the_same_file_may_serve_as_both_reference_and_parameterization_input(tmp_path):
    """
    A file's ROLE comes from explicit configuration, not from its name or
    its context. Designating the CGenFF `.mol2` as the chemistry source is
    legitimate -- it is the user's declaration, recorded in their config.
    """

    for name in ("complex.pdb", "ligand.str"):
        (tmp_path / name).write_text("placeholder\n")
    (tmp_path / "ligand.mol2").write_text(MOL2.read_text())
    (tmp_path / "charmm36.ff").mkdir()

    config = tmp_path / "md.yaml"
    config.write_text(
        "input:\n  complex_cgenff:\n    enabled: true\n    file: complex.pdb\n"
        "    reference: ligand.mol2\n    str: ligand.str\n    mol2: ligand.mol2\n"
        "force_field:\n  charmm36:\n    enabled: true\n    ligand_name: LIG\n"
        "    ff_dir: ./charmm36.ff\noutput:\n  workspace: run_output\n"
    )

    cfg = load_md_workflow_config(config)
    assert cfg.reference_ligand_path.name == "ligand.mol2"
    assert cfg.cgenff_mol2_path.name == "ligand.mol2"


def test_3_a_parameterization_mol2_is_never_promoted_to_reference(tmp_path):
    """
    THE DD-168 REGRESSION TEST. A `mol2:` is present and would be a
    perfectly readable chemistry source -- and it still must not be used
    as one, because the user did not designate it. If this ever passes,
    automatic promotion has been reintroduced.
    """

    for name in ("complex.pdb", "ligand.str"):
        (tmp_path / name).write_text("placeholder\n")
    (tmp_path / "ligand.mol2").write_text(MOL2.read_text())
    (tmp_path / "charmm36.ff").mkdir()

    config = tmp_path / "md.yaml"
    config.write_text(
        "input:\n  complex_cgenff:\n    enabled: true\n    file: complex.pdb\n"
        "    str: ligand.str\n    mol2: ligand.mol2\n"
        "force_field:\n  charmm36:\n    enabled: true\n    ligand_name: LIG\n"
        "    ff_dir: ./charmm36.ff\noutput:\n  workspace: run_output\n"
    )

    with pytest.raises(MDWorkflowConfigError, match=r"'input\.complex_cgenff\.reference' is required"):
        load_md_workflow_config(config)


def test_4_provenance_can_report_the_designated_reference_and_its_charge():
    """
    Provenance must be able to state WHICH file defined the chemistry, in
    what format, and what charge that file declared -- attributed to the
    reference, never as a claim that Dock2MD validated it.
    """

    assert reference_format(SDF) == "sdf"
    assert reference_format(MOL2) == "mol2"
    assert Chem.GetFormalCharge(load_reference_chemistry(SDF)) == 0


def test_4b_complex_mode_provenance_names_the_chemistry_reference(tmp_path):
    """The gap DD-171 found: complex mode returned early and never named
    the reference, so the most common route left no record of it."""

    from dock2md.md_run_orchestrator import _md_system_description

    for name in ("complex.pdb", "reference_ligand.sdf"):
        (tmp_path / name).write_text("placeholder\n")
    config = tmp_path / "md.yaml"
    config.write_text(
        "input:\n  complex:\n    enabled: true\n    file: complex.pdb\n"
        "    reference: reference_ligand.sdf\n"
        "force_field:\n  gaff2:\n    enabled: true\noutput:\n  workspace: run_output\n"
    )

    description = _md_system_description(load_md_workflow_config(config))
    assert "complex.pdb" in description
    assert "reference_ligand.sdf" in description


# ====================================================================
# SUPPORTING -- these prove the plumbing
# ====================================================================

def test_5_cross_format_chemistry_agrees_for_the_same_species(tmp_path):
    """
    Independently prepared references for the SAME chemical state must
    agree on the properties Dock2MD relies on. Compared property by
    property rather than by serialization, since different formats may
    legitimately serialize the same species differently.
    """

    from_sdf = _chemistry(load_reference_chemistry(SDF))
    from_mol2 = _chemistry(load_reference_chemistry(MOL2))

    mol_path = tmp_path / "cid3152.mol"
    Chem.MolToMolFile(load_reference_chemistry(SDF), str(mol_path))
    from_mol = _chemistry(load_reference_chemistry(mol_path))

    for prop in ("heavy_atoms", "bonds", "aromatic_atoms", "formal_charge", "stereocentres"):
        assert from_sdf[prop] == from_mol2[prop], f"sdf vs mol2 disagree on {prop}"
        assert from_sdf[prop] == from_mol[prop], f"sdf vs mol disagree on {prop}"


@pytest.mark.parametrize("fmt", ["sdf", "mol", "mol2"])
def test_6_every_advertised_format_is_actually_readable(fmt, tmp_path):
    if fmt == "mol":
        path = tmp_path / "x.mol"
        Chem.MolToMolFile(load_reference_chemistry(SDF), str(path))
    else:
        path = {"sdf": SDF, "mol2": MOL2}[fmt]

    assert fmt in SUPPORTED_REFERENCE_FORMATS
    assert load_reference_chemistry(path) is not None


def test_7_an_unsupported_reference_format_is_refused_at_config_load(tmp_path):
    """Pre-flight, not during parameterization -- a wrong format costs a
    second, not a stage."""

    (tmp_path / "complex.pdb").write_text("placeholder\n")
    (tmp_path / "ligand.xyz").write_text("not a molecule\n")
    config = tmp_path / "md.yaml"
    config.write_text(
        "input:\n  complex:\n    enabled: true\n    file: complex.pdb\n"
        "    reference: ligand.xyz\n"
        "force_field:\n  gaff2:\n    enabled: true\noutput:\n  workspace: run_output\n"
    )

    with pytest.raises(MDWorkflowConfigError, match="not a supported chemistry-reference format"):
        load_md_workflow_config(config)


def test_8_an_unreadable_reference_is_refused_with_the_file_named(tmp_path):
    broken = tmp_path / "broken.sdf"
    broken.write_text("garbage\n")

    with pytest.raises(LigandDetectionError, match="could not read a ligand chemistry template"):
        load_reference_chemistry(broken)


def test_9_supported_formats_are_derived_from_the_reader_not_restated():
    """One source of truth: the advertised list and the dispatch table
    cannot drift apart."""

    from dock2md.ligand_chemistry_restoration import _REFERENCE_READERS

    assert set(SUPPORTED_REFERENCE_FORMATS) == {s.lstrip(".") for s in _REFERENCE_READERS}
