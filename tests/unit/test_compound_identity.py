"""
Unit tests for Dock2MD's dataset-native compound-identity normalization
(`CompoundIdentity`) and its use in `DirectoryMatcher`/duplicate-identity
detection.

Deliberately separate from PubChem-CID resolution
(`IdentifierResolver.resolve`, `resolve_identifier_as_cid`,
`extract_explicit_cid`) -- a compound identifier is any string, never
coerced to int, never required to be numeric or CID-shaped, and never
sent to PubChem. These tests confirm that separation holds.

Pure in-memory/tmp_path tests -- no receptor, no PLIP, no RDKit.
"""

from __future__ import annotations

import pytest

from dock2md.exceptions import AmbiguousLigandMatchError, DuplicateCompoundIdentityError
from dock2md.parser import (
    CompoundIdentity,
    DirectoryMatcher,
    IdentifierResolver,
    check_no_duplicate_docking_identities,
    discover_pdbqt_files,
)


# ==========================================================
# A/B. Real-style dataset naming
# ==========================================================


def test_docking_output_rank_mol_style():
    assert CompoundIdentity.from_docking_filename("rank_1_Mol_0_out.pdbqt") == "rank_1_Mol_0"


def test_reference_ligand_rank_mol_style():
    assert CompoundIdentity.from_reference_filename("rank_1_Mol_0.pdbqt") == "rank_1_Mol_0"


def test_docking_and_reference_normalize_identically_for_rank_mol_style():
    assert (
        CompoundIdentity.from_docking_filename("rank_1_Mol_0_out.pdbqt")
        == CompoundIdentity.from_reference_filename("rank_1_Mol_0.pdbqt")
    )


# ==========================================================
# C. Real-style pair matching via DirectoryMatcher
# ==========================================================


def test_directory_matcher_matches_rank_mol_pair(tmp_path):
    ligand_dir = tmp_path / "Ligands"
    ligand_dir.mkdir()
    ref = ligand_dir / "rank_1_Mol_0.pdbqt"
    ref.write_text("ROOT\nATOM      1  C   UNL     1       0.000   0.000   0.000  1.00  0.00     0.000 C \nENDROOT\nTORSDOF 0\n")

    matcher = DirectoryMatcher(ligand_dir)
    match = matcher.find(tmp_path / "rank_1_Mol_0_out.pdbqt")

    assert match == ref


@pytest.mark.parametrize(
    "docking_name, reference_name",
    [
        ("ZINC000123_out.pdbqt", "ZINC000123.sdf"),
        ("CHEMBL25_docked.pdbqt", "CHEMBL25.mol2"),
        ("ligand_A_dock.pdbqt", "ligand_A.pdbqt"),
        ("Mol_0042_vina.pdbqt", "Mol_0042.sdf"),
    ],
)
def test_directory_matcher_matches_real_style_pairs(tmp_path, docking_name, reference_name):
    ligand_dir = tmp_path / "Ligands"
    ligand_dir.mkdir()
    ref = ligand_dir / reference_name
    ref.write_text("dummy content -- identity matching does not parse chemistry")

    matcher = DirectoryMatcher(ligand_dir)
    match = matcher.find(tmp_path / docking_name)

    assert match == ref


# ==========================================================
# D/E/F/G/H. Identifier-shape coverage
# ==========================================================


def test_zinc_identifier_matching():
    assert CompoundIdentity.from_docking_filename("ZINC000123_out.pdbqt") == "ZINC000123"
    assert CompoundIdentity.from_reference_filename("ZINC000123.sdf") == "ZINC000123"


def test_chembl_identifier_matching():
    assert CompoundIdentity.from_docking_filename("CHEMBL25_docked.pdbqt") == "CHEMBL25"
    assert CompoundIdentity.from_reference_filename("CHEMBL25.mol2") == "CHEMBL25"


def test_alphabetic_identifier_matching():
    assert CompoundIdentity.from_docking_filename("ligand_A_dock.pdbqt") == "ligand_A"
    assert CompoundIdentity.from_reference_filename("ligand_A.pdbqt") == "ligand_A"


def test_underscore_rich_identifier_preserved():
    assert CompoundIdentity.from_docking_filename("rank_1_Mol_0_out.pdbqt") == "rank_1_Mol_0"
    assert CompoundIdentity.from_reference_filename("rank_1_Mol_0.pdbqt") == "rank_1_Mol_0"


def test_leading_zero_preserved():
    #
    # '0042' must remain a string with its leading zero -- never
    # int()-coerced to 42.
    #
    identity = CompoundIdentity.from_docking_filename("Mol_0042_vina.pdbqt")
    assert identity == "Mol_0042"
    assert identity != "Mol_42"


# ==========================================================
# I/J. Existing CID behavior unchanged
# ==========================================================


def test_cid_prefixed_docking_filename_unchanged():
    assert CompoundIdentity.from_docking_filename("CID3152.pdbqt") == "3152"
    assert IdentifierResolver.resolve("CID3152.pdbqt") == "3152"


def test_plain_numeric_docking_filename_unchanged():
    assert CompoundIdentity.from_docking_filename("3152.pdbqt") == "3152"
    assert IdentifierResolver.resolve("3152.pdbqt") == "3152"


def test_cid_prefix_case_insensitive_and_reused_from_identifier_resolver():
    #
    # CompoundIdentity reuses IdentifierResolver._DATABASE_PREFIX
    # directly -- never a reimplementation -- so this stays correct by
    # construction, not by coincidence.
    #
    assert CompoundIdentity.from_docking_filename("cid3152_docking.pdbqt") == "3152"


# ==========================================================
# K/L. Docking-output suffix anchoring
# ==========================================================


@pytest.mark.parametrize(
    "filename, expected",
    [
        ("outstanding_ligand.pdbqt", "outstanding_ligand"),
        ("compound_outlier.pdbqt", "compound_outlier"),
        ("vina_like_candidate.pdbqt", "vina_like_candidate"),
        ("compound_result.pdbqt", "compound_result"),
    ],
)
def test_unanchored_or_unknown_suffix_text_never_stripped(filename, expected):
    assert CompoundIdentity.from_docking_filename(filename) == expected


@pytest.mark.parametrize(
    "filename, expected",
    [
        ("rank_1_Mol_0_out.pdbqt", "rank_1_Mol_0"),
        ("ZINC000123_out.pdbqt", "ZINC000123"),
        ("CHEMBL25_docked.pdbqt", "CHEMBL25"),
        ("ligand_A_dock.pdbqt", "ligand_A"),
        ("Mol_0042_vina.pdbqt", "Mol_0042"),
    ],
)
def test_recognized_docking_output_suffix_stripped_anchored_at_end(filename, expected):
    assert CompoundIdentity.from_docking_filename(filename) == expected


# ==========================================================
# M. Reference-ligand stems are never docking-suffix-normalized
# ==========================================================


def test_reference_filename_keeps_docking_like_suffix_text_whole():
    #
    # A reference file literally containing docking-suffix-like text
    # is NOT stripped -- only DOCKING-OUTPUT filenames ever have a
    # trailing suffix removed.
    #
    assert CompoundIdentity.from_reference_filename("ligand_dock.pdbqt") == "ligand_dock"
    assert CompoundIdentity.from_reference_filename("compound_out.sdf") == "compound_out"


# ==========================================================
# N/O. Ambiguous reference-match rejection
# ==========================================================


def test_ambiguous_reference_match_sdf_vs_mol2_rejected(tmp_path):
    ligand_dir = tmp_path / "Ligands"
    ligand_dir.mkdir()
    (ligand_dir / "compound.sdf").write_text("dummy")
    (ligand_dir / "compound.mol2").write_text("dummy")

    matcher = DirectoryMatcher(ligand_dir)

    with pytest.raises(AmbiguousLigandMatchError, match="more than one"):
        matcher.find(tmp_path / "compound_out.pdbqt")


def test_ambiguous_reference_match_pdbqt_vs_sdf_rejected(tmp_path):
    ligand_dir = tmp_path / "Ligands"
    ligand_dir.mkdir()
    (ligand_dir / "rank_1_Mol_0.pdbqt").write_text("dummy")
    (ligand_dir / "rank_1_Mol_0.sdf").write_text("dummy")

    matcher = DirectoryMatcher(ligand_dir)

    with pytest.raises(AmbiguousLigandMatchError, match="more than one"):
        matcher.find(tmp_path / "rank_1_Mol_0_out.pdbqt")


def test_exact_stem_match_disambiguates_without_error(tmp_path):
    #
    # Two candidates can share one normalized identity through
    # DIFFERENT paths -- here, '3152.mol2' via the plain full-stem
    # fallback and 'cid3152_ligand.sdf' via the CID-prefix match --
    # both resolving to reference identity '3152'. If exactly one
    # candidate's own raw stem matches the docking file's raw stem
    # exactly, that is not ambiguous -- it is picked directly.
    #
    ligand_dir = tmp_path / "Ligands"
    ligand_dir.mkdir()
    exact = ligand_dir / "3152.mol2"
    exact.write_text("dummy")
    (ligand_dir / "cid3152_ligand.sdf").write_text("dummy")

    matcher = DirectoryMatcher(ligand_dir)
    match = matcher.find(tmp_path / "3152.pdbqt")

    assert match == exact


# ==========================================================
# P/Q. Duplicate normalized docking-identity rejection
# ==========================================================


# ==========================================================
# DD-185, Defect 1: `dock2md dock`'s own output directory retains a
# compound's PREPARED input (`<id>.pdbqt`) alongside its DOCKED pose
# (`<id>_out.pdbqt`) in the same directory. `discover_pdbqt_files`
# must drop the bare, unsuffixed one when a docking-output-suffixed
# sibling exists -- otherwise both resolve to the same compound
# identity and `check_no_duplicate_docking_identities` refuses every
# compound in a directory `dock2md dock` itself produced.
# ==========================================================


def test_discover_pdbqt_files_drops_prepared_input_when_out_sibling_exists(tmp_path):
    compound_dir = tmp_path / "0_bdb50013212"
    compound_dir.mkdir()
    prepared = compound_dir / "bdb50013212.pdbqt"
    docked = compound_dir / "bdb50013212_out.pdbqt"
    prepared.write_text("dummy prepared input")
    docked.write_text("dummy docked pose")

    result = discover_pdbqt_files(tmp_path)

    assert result == [docked]


def test_discover_pdbqt_files_keeps_standalone_bare_pdbqt(tmp_path):
    # No suffixed sibling -- a genuinely standalone/external docking
    # output must be returned exactly as before.
    lone = tmp_path / "external_tool_output.pdbqt"
    lone.write_text("dummy")

    result = discover_pdbqt_files(tmp_path)

    assert result == [lone]


def test_discover_pdbqt_files_keeps_two_differently_suffixed_siblings(tmp_path):
    # Both files ARE docking-output-suffixed (neither is bare) -- this
    # is a genuine, distinct ambiguity DD-185 does not touch; both must
    # still be returned so check_no_duplicate_docking_identities can
    # keep refusing it.
    a = tmp_path / "compound_out.pdbqt"
    b = tmp_path / "compound_docked.pdbqt"
    a.write_text("dummy")
    b.write_text("dummy")

    result = discover_pdbqt_files(tmp_path)

    assert set(result) == {a, b}


def test_discover_pdbqt_files_scoped_per_directory(tmp_path):
    # A prepared-input/docked pair in one directory must not affect an
    # unrelated bare pdbqt in a sibling directory with the same stem.
    dir_a = tmp_path / "a"
    dir_b = tmp_path / "b"
    dir_a.mkdir()
    dir_b.mkdir()
    (dir_a / "X.pdbqt").write_text("dummy")
    (dir_a / "X_out.pdbqt").write_text("dummy")
    (dir_b / "X.pdbqt").write_text("dummy")

    result = discover_pdbqt_files(tmp_path)

    assert set(result) == {dir_a / "X_out.pdbqt", dir_b / "X.pdbqt"}


def test_dock_then_screen_no_duplicate_identity_error_after_fix(tmp_path):
    """
    DD-185's literal claim, at the discovery layer: dock2md dock's own
    retained-output shape (prepared input + docked pose, same
    directory, same stem) must not raise
    DuplicateCompoundIdentityError once discover_pdbqt_files is the
    thing doing the discovering.
    """
    compound_dir = tmp_path / "0_bdb50013212"
    compound_dir.mkdir()
    (compound_dir / "bdb50013212.pdbqt").write_text("dummy prepared input")
    (compound_dir / "bdb50013212_out.pdbqt").write_text("dummy docked pose")

    check_no_duplicate_docking_identities(discover_pdbqt_files(tmp_path))  # must not raise


def test_duplicate_docking_identity_rejected(tmp_path):
    a = tmp_path / "compound_out.pdbqt"
    b = tmp_path / "compound_docked.pdbqt"
    a.write_text("dummy")
    b.write_text("dummy")

    with pytest.raises(DuplicateCompoundIdentityError, match="compound"):
        check_no_duplicate_docking_identities([a, b])


def test_duplicate_docking_identity_rejected_real_style(tmp_path):
    a = tmp_path / "rank_1_Mol_0_out.pdbqt"
    b = tmp_path / "rank_1_Mol_0_docked.pdbqt"
    a.write_text("dummy")
    b.write_text("dummy")

    with pytest.raises(DuplicateCompoundIdentityError, match="rank_1_Mol_0"):
        check_no_duplicate_docking_identities([a, b])


def test_no_duplicate_for_distinct_identities(tmp_path):
    a = tmp_path / "rank_1_Mol_0_out.pdbqt"
    b = tmp_path / "rank_2_Mol_1_out.pdbqt"
    a.write_text("dummy")
    b.write_text("dummy")

    check_no_duplicate_docking_identities([a, b])  # must not raise


# ==========================================================
# R. Multi-pose compound identity stability
# ==========================================================


def test_multi_pose_identity_is_the_docking_filename_identity_not_a_model_number():
    #
    # CompoundIdentity has no concept of pose/MODEL number at all --
    # the same file's identity is computed purely from its filename,
    # independent of how many poses it contains.
    #
    identity = CompoundIdentity.from_docking_filename("rank_1_Mol_0_out.pdbqt")
    assert identity == "rank_1_Mol_0"
    # Recomputing (as every pose's processing loop does) is idempotent.
    assert CompoundIdentity.from_docking_filename("rank_1_Mol_0_out.pdbqt") == identity


# ==========================================================
# Y. Generic identifiers are never heuristically sent to PubChem
# ==========================================================


def test_generic_identifier_never_treated_as_cid():
    from dock2md.pubchem_client import resolve_identifier_as_cid

    for identity in ("rank_1_Mol_0", "ligand_A", "Mol_0042", "cid_3152"):
        assert resolve_identifier_as_cid(identity) is None
