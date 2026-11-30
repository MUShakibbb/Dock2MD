"""
test_charmm_gui_project.py

DD-090 Phase 1: pure-Python validation of `charmm_gui_project.
resolve_charmm_gui_project` -- no OpenMM/ParmEd import, no real
CHARMM-GUI download needed. Placeholder files stand in for real
content, exactly like `test_md_workflow_config.py`'s own established
style, since this module only resolves paths.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.charmm_gui_project import (
    CharmmGuiProjectError, resolve_charmm_gui_project, resolve_charmm_gui_split_project,
)

_FIXED_RELATIVE_PATHS = (
    "step1_pdbreader.pdb",
    "toppar/top_all36_cgenff.rtf",
    "toppar/par_all36_cgenff.prm",
)
_LIGAND_DIR_ONLY_RELATIVE_PATHS = (
    "lig/lig.rtf",
    "lig/lig.prm",
)


def _write_full_layout(
    directory: Path, *, ligand_sdf_name: str = "LIG.sdf", ligand_mol2_name: str = "LIG.mol2",
) -> None:
    for relative in _FIXED_RELATIVE_PATHS + _LIGAND_DIR_ONLY_RELATIVE_PATHS:
        path = directory / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("placeholder\n")
    (directory / "lig" / ligand_sdf_name).write_text("placeholder\n")
    (directory / "lig" / ligand_mol2_name).write_text("placeholder\n")


@pytest.fixture
def charmm_gui_dir(tmp_path):
    directory = tmp_path / "charmm-gui-8471736604"
    directory.mkdir()
    _write_full_layout(directory)
    return directory


def test_full_layout_resolves_every_path(charmm_gui_dir):
    project = resolve_charmm_gui_project(charmm_gui_dir)
    assert project.directory == charmm_gui_dir
    assert project.complex_pdb == charmm_gui_dir / "step1_pdbreader.pdb"
    assert project.cgenff_rtf == charmm_gui_dir / "toppar" / "top_all36_cgenff.rtf"
    assert project.cgenff_prm == charmm_gui_dir / "toppar" / "par_all36_cgenff.prm"
    assert project.ligand_rtf == charmm_gui_dir / "lig" / "lig.rtf"
    assert project.ligand_prm == charmm_gui_dir / "lig" / "lig.prm"
    assert project.ligand_sdf == charmm_gui_dir / "lig" / "LIG.sdf"
    assert project.ligand_mol2 == charmm_gui_dir / "lig" / "LIG.mol2"


def test_protein_rtf_and_prm_are_not_required(charmm_gui_dir):
    """DD-090 bug fix: OpenMMPreparationBackend never reads these -- the protein force field comes from
    openmmforcefields' bundled charmm36.xml, not the CHARMM-GUI job's own toppar/ copies. A job directory that
    never had (or has since lost) top_all36_prot.rtf/par_all36m_prot.prm must still resolve."""

    (charmm_gui_dir / "toppar" / "top_all36_prot.rtf").unlink(missing_ok=True)
    (charmm_gui_dir / "toppar" / "par_all36m_prot.prm").unlink(missing_ok=True)
    project = resolve_charmm_gui_project(charmm_gui_dir)
    assert not hasattr(project, "protein_rtf")
    assert not hasattr(project, "protein_prm")


def test_accepts_a_plain_string_path(charmm_gui_dir):
    project = resolve_charmm_gui_project(str(charmm_gui_dir))
    assert project.directory == charmm_gui_dir
    assert isinstance(project.complex_pdb, Path)


def test_extra_unrelated_files_are_ignored(charmm_gui_dir):
    """Real CHARMM-GUI jobs ship dozens of toppar/*.str files this layout never uses -- their presence must not matter."""

    (charmm_gui_dir / "toppar" / "toppar_water_ions.str").write_text("placeholder\n")
    (charmm_gui_dir / "glycan.yml").write_text("placeholder\n")
    (charmm_gui_dir / "lig" / "ndihe.str").write_text("placeholder\n")
    project = resolve_charmm_gui_project(charmm_gui_dir)
    assert project.ligand_sdf == charmm_gui_dir / "lig" / "LIG.sdf"


def test_nonexistent_directory_raises(tmp_path):
    with pytest.raises(CharmmGuiProjectError, match="not a real directory"):
        resolve_charmm_gui_project(tmp_path / "does_not_exist")


def test_file_passed_instead_of_directory_raises(tmp_path):
    a_file = tmp_path / "not_a_directory.txt"
    a_file.write_text("placeholder\n")
    with pytest.raises(CharmmGuiProjectError, match="not a real directory"):
        resolve_charmm_gui_project(a_file)


def test_empty_directory_lists_every_missing_path(tmp_path):
    directory = tmp_path / "empty"
    directory.mkdir()
    with pytest.raises(CharmmGuiProjectError) as excinfo:
        resolve_charmm_gui_project(directory)
    err = excinfo.value
    for relative in _FIXED_RELATIVE_PATHS:
        assert relative in err.found
    # DD-117: no ligand-signal directory exists at all -- reported as
    # the generic placeholder, not a name-specific path.
    assert "<ligand-dir>/<ligand-dir>.rtf" in err.found
    assert "<ligand-dir>/<ligand-dir>.prm" in err.found


def test_missing_single_file_is_named_exactly(charmm_gui_dir):
    (charmm_gui_dir / "lig" / "lig.prm").unlink()
    with pytest.raises(CharmmGuiProjectError) as excinfo:
        resolve_charmm_gui_project(charmm_gui_dir)
    err = excinfo.value
    # DD-117: the ligand directory is still found (its .rtf/.sdf/.mol2
    # remain, real ligand-signal), so only the actually-missing .prm is
    # named -- precise, not degraded to "whole directory missing".
    assert "lig/lig.prm" in err.found
    assert "step1_pdbreader.pdb" not in err.found


def test_missing_multiple_files_are_all_named(charmm_gui_dir):
    (charmm_gui_dir / "lig" / "lig.prm").unlink()
    (charmm_gui_dir / "toppar" / "par_all36_cgenff.prm").unlink()
    with pytest.raises(CharmmGuiProjectError) as excinfo:
        resolve_charmm_gui_project(charmm_gui_dir)
    err = excinfo.value
    assert "lig/lig.prm" in err.found
    assert "toppar/par_all36_cgenff.prm" in err.found


def test_missing_ligand_sdf_directory_entirely(charmm_gui_dir):
    for sdf in (charmm_gui_dir / "lig").glob("*.sdf"):
        sdf.unlink()
    with pytest.raises(CharmmGuiProjectError) as excinfo:
        resolve_charmm_gui_project(charmm_gui_dir)
    assert "lig/*.sdf" in excinfo.value.found


def test_missing_ligand_mol2_directory_entirely(charmm_gui_dir):
    for mol2 in (charmm_gui_dir / "lig").glob("*.mol2"):
        mol2.unlink()
    with pytest.raises(CharmmGuiProjectError) as excinfo:
        resolve_charmm_gui_project(charmm_gui_dir)
    assert "lig/*.mol2" in excinfo.value.found


def test_missing_lig_directory_entirely_does_not_crash(charmm_gui_dir):
    import shutil

    shutil.rmtree(charmm_gui_dir / "lig")
    with pytest.raises(CharmmGuiProjectError) as excinfo:
        resolve_charmm_gui_project(charmm_gui_dir)
    err = excinfo.value
    # DD-117: no candidate ligand directory exists at all anymore --
    # the generic placeholder, not name-specific paths.
    assert "<ligand-dir>/<ligand-dir>.rtf" in err.found
    assert "<ligand-dir>/<ligand-dir>.prm" in err.found


def test_two_sdf_files_in_lig_dir_raises_multi_ligand_error(charmm_gui_dir):
    (charmm_gui_dir / "lig" / "LIG2.sdf").write_text("placeholder\n")
    with pytest.raises(CharmmGuiProjectError, match="multi-ligand CHARMM-GUI jobs are not supported"):
        resolve_charmm_gui_project(charmm_gui_dir)


def test_two_mol2_files_in_lig_dir_raises_multi_ligand_error(charmm_gui_dir):
    (charmm_gui_dir / "lig" / "LIG2.mol2").write_text("placeholder\n")
    with pytest.raises(CharmmGuiProjectError, match="multi-ligand CHARMM-GUI jobs are not supported"):
        resolve_charmm_gui_project(charmm_gui_dir)


def test_ligand_resname_override_bypasses_content_sniffing(charmm_gui_dir):
    """
    DD-122: an explicit `ligand_resname` locates the directory by name
    directly (`lig/` for resname `LIG`), skipping
    `_find_ligand_directory`'s content-sniffing scan entirely -- proven
    here by using a resname whose case differs from the directory's own
    name, which the plain auto-detect path never has to reconcile.
    """

    project = resolve_charmm_gui_project(charmm_gui_dir, ligand_resname="LIG")
    assert project.ligand_rtf == charmm_gui_dir / "lig" / "lig.rtf"
    assert project.ligand_prm == charmm_gui_dir / "lig" / "lig.prm"


def test_ligand_resname_override_wins_when_two_candidate_directories_exist(charmm_gui_dir):
    """
    A second, unrelated ligand-shaped directory (e.g. a leftover from a
    prior CHARMM-GUI run) makes `_find_ligand_directory`'s auto-detect
    ambiguous (more than one candidate -> `None`). The explicit override
    is unaffected by that ambiguity since it never scans at all.
    """

    other = charmm_gui_dir / "jz4"
    other.mkdir()
    (other / "jz4.rtf").write_text("placeholder\n")
    (other / "jz4.prm").write_text("placeholder\n")

    with pytest.raises(CharmmGuiProjectError):
        resolve_charmm_gui_project(charmm_gui_dir)

    project = resolve_charmm_gui_project(charmm_gui_dir, ligand_resname="LIG")
    assert project.ligand_rtf == charmm_gui_dir / "lig" / "lig.rtf"


def test_ligand_resname_override_reports_missing_when_no_matching_directory(charmm_gui_dir):
    with pytest.raises(CharmmGuiProjectError) as excinfo:
        resolve_charmm_gui_project(charmm_gui_dir, ligand_resname="ZZZ")
    assert "<ligand-dir>/<ligand-dir>.rtf" in excinfo.value.found
    assert "<ligand-dir>/<ligand-dir>.prm" in excinfo.value.found


def test_error_names_the_one_supported_layout(tmp_path):
    directory = tmp_path / "solution_builder_output"
    directory.mkdir()
    (directory / "step5_charmm2omm.psf").write_text("placeholder\n")
    with pytest.raises(CharmmGuiProjectError) as excinfo:
        resolve_charmm_gui_project(directory)
    assert "PDB Reader" in excinfo.value.expected
    assert "Ligand Reader" in excinfo.value.expected


def test_fix_suggestion_names_the_unsupported_case(tmp_path):
    directory = tmp_path / "membrane_builder_output"
    directory.mkdir()
    with pytest.raises(CharmmGuiProjectError) as excinfo:
        resolve_charmm_gui_project(directory)
    assert "Solution Builder" in excinfo.value.fix_suggestion
    assert "Membrane Builder" in excinfo.value.fix_suggestion


def test_ligand_resname_reads_the_real_resi_record():
    """
    Real, non-placeholder validation against the committed fixture
    directory (`charmm-gui/charmm-gui-8471736604/`) -- the placeholder
    `.rtf` used by every other test in this file has no real `RESI`
    record, so this one test exercises `ligand_resname` against real
    content instead.
    """

    real_dir = Path(__file__).parent.parent.parent / "charmm-gui" / "charmm-gui-8471736604"
    if not real_dir.is_dir():
        pytest.skip("real charmm-gui fixture directory not available")
    project = resolve_charmm_gui_project(real_dir)
    assert project.ligand_resname == "LIG"


def test_ligand_resname_is_not_read_at_resolution_time(charmm_gui_dir):
    """
    `resolve_charmm_gui_project` stays pure path resolution -- the
    placeholder `.rtf` this fixture writes has no real `RESI` record
    and would fail if parsed, but resolution itself must not touch it.
    """

    project = resolve_charmm_gui_project(charmm_gui_dir)
    assert project.ligand_rtf.exists()


def test_directory_that_is_actually_a_symlinked_pdb_target_still_resolves(charmm_gui_dir, tmp_path):
    """A directory reached via a symlink (this project's own D:-drive convention) resolves the same as a plain one."""

    link = tmp_path / "charmm_gui_link"
    try:
        link.symlink_to(charmm_gui_dir, target_is_directory=True)
    except OSError:
        pytest.skip("directory symlinks require elevated privileges or Developer Mode on Windows")
    project = resolve_charmm_gui_project(link)
    assert project.complex_pdb.name == "step1_pdbreader.pdb"


def test_real_fresh_resname_named_ligand_directory_resolves(real_charmm_gui_fresh_resname_ligand_dir):
    """
    DD-117's own real regression proof: a genuinely fresh CHARMM-GUI
    job (VAL-007's 3HTB+JZ4 acquisition) whose ligand directory is
    named after the real ligand resname (`jz4/jz4.rtf`), not the
    literal `lig/lig.rtf` DD-090 was originally built and tested
    against. Before DD-117, this real job failed resolution outright.
    """

    if real_charmm_gui_fresh_resname_ligand_dir is None:
        pytest.skip("real fresh-resname charmm-gui fixture directory not available")
    project = resolve_charmm_gui_project(real_charmm_gui_fresh_resname_ligand_dir)
    assert project.ligand_resname == "JZ4"
    assert project.ligand_rtf.name == "jz4.rtf"
    assert project.ligand_prm.name == "jz4.prm"
    assert project.ligand_sdf.suffix == ".sdf"
    assert project.ligand_mol2.suffix == ".mol2"


# =========================================================================
# DD-174: resolve_charmm_gui_split_project -- two independent CHARMM-GUI
# jobs (a receptor-only "PDB Reader" job and a ligand-only "Ligand Reader
# & Modeler" job), never a single combined directory.
# =========================================================================

@pytest.fixture
def charmm_gui_receptor_only_dir(tmp_path):
    directory = tmp_path / "charmm-gui-receptor-only"
    directory.mkdir()
    (directory / "step1_pdbreader.pdb").write_text("placeholder\n")
    toppar = directory / "toppar"
    toppar.mkdir()
    (toppar / "top_all36_cgenff.rtf").write_text("placeholder\n")
    (toppar / "par_all36_cgenff.prm").write_text("placeholder\n")
    return directory


@pytest.fixture
def charmm_gui_ligand_only_dir(tmp_path):
    directory = tmp_path / "charmm-gui-ligand-only"
    lig = directory / "lig"
    lig.mkdir(parents=True)
    (lig / "lig.rtf").write_text("placeholder\n")
    (lig / "lig.prm").write_text("placeholder\n")
    return directory


@pytest.fixture
def split_extras(tmp_path):
    """`pose`/`reference`/`mol2` are always user-supplied, plain files -- never auto-discovered (see the resolver's own docstring)."""

    pose = tmp_path / "pose.pdb"
    reference = tmp_path / "reference.sdf"
    mol2 = tmp_path / "ligand.mol2"
    for path in (pose, reference, mol2):
        path.write_text("placeholder\n")
    return pose, reference, mol2


def test_split_full_layout_resolves_every_path(
    charmm_gui_receptor_only_dir, charmm_gui_ligand_only_dir, split_extras,
):
    pose, reference, mol2 = split_extras
    project = resolve_charmm_gui_split_project(
        charmm_gui_receptor_only_dir, charmm_gui_ligand_only_dir, pose, reference, mol2,
    )
    assert project.directory == charmm_gui_receptor_only_dir
    # `pose`, not the receptor-only job's own step1_pdbreader.pdb, becomes
    # complex_pdb -- neither directory carries the ligand's position.
    assert project.complex_pdb == pose
    assert project.ligand_sdf == reference
    assert project.ligand_mol2 == mol2
    assert project.ligand_rtf == charmm_gui_ligand_only_dir / "lig" / "lig.rtf"
    assert project.ligand_prm == charmm_gui_ligand_only_dir / "lig" / "lig.prm"
    assert project.cgenff_rtf == charmm_gui_receptor_only_dir / "toppar" / "top_all36_cgenff.rtf"
    assert project.cgenff_prm == charmm_gui_receptor_only_dir / "toppar" / "par_all36_cgenff.prm"


def test_split_receptor_directory_not_a_real_directory_raises(charmm_gui_ligand_only_dir, split_extras, tmp_path):
    pose, reference, mol2 = split_extras
    with pytest.raises(CharmmGuiProjectError, match="not a real directory"):
        resolve_charmm_gui_split_project(
            tmp_path / "does_not_exist", charmm_gui_ligand_only_dir, pose, reference, mol2,
        )


def test_split_ligand_directory_not_a_real_directory_raises(charmm_gui_receptor_only_dir, split_extras, tmp_path):
    pose, reference, mol2 = split_extras
    with pytest.raises(CharmmGuiProjectError, match="not a real directory"):
        resolve_charmm_gui_split_project(
            charmm_gui_receptor_only_dir, tmp_path / "does_not_exist", pose, reference, mol2,
        )


def test_split_missing_step1_pdbreader_is_named(
    charmm_gui_receptor_only_dir, charmm_gui_ligand_only_dir, split_extras,
):
    (charmm_gui_receptor_only_dir / "step1_pdbreader.pdb").unlink()
    pose, reference, mol2 = split_extras
    with pytest.raises(CharmmGuiProjectError) as excinfo:
        resolve_charmm_gui_split_project(
            charmm_gui_receptor_only_dir, charmm_gui_ligand_only_dir, pose, reference, mol2,
        )
    assert "step1_pdbreader.pdb" in excinfo.value.found


def test_split_missing_base_cgenff_toppar_is_named(
    charmm_gui_receptor_only_dir, charmm_gui_ligand_only_dir, split_extras,
):
    (charmm_gui_receptor_only_dir / "toppar" / "par_all36_cgenff.prm").unlink()
    pose, reference, mol2 = split_extras
    with pytest.raises(CharmmGuiProjectError) as excinfo:
        resolve_charmm_gui_split_project(
            charmm_gui_receptor_only_dir, charmm_gui_ligand_only_dir, pose, reference, mol2,
        )
    assert "par_all36_cgenff.prm" in excinfo.value.found


def test_split_missing_ligand_rtf_prm_directory_entirely(
    charmm_gui_receptor_only_dir, charmm_gui_ligand_only_dir, split_extras,
):
    import shutil

    shutil.rmtree(charmm_gui_ligand_only_dir / "lig")
    pose, reference, mol2 = split_extras
    with pytest.raises(CharmmGuiProjectError) as excinfo:
        resolve_charmm_gui_split_project(
            charmm_gui_receptor_only_dir, charmm_gui_ligand_only_dir, pose, reference, mol2,
        )
    err = excinfo.value
    assert "<ligand-dir>/<ligand-dir>.rtf" in err.found
    assert "<ligand-dir>/<ligand-dir>.prm" in err.found


def test_split_missing_pose_reference_mol2_are_all_named(
    charmm_gui_receptor_only_dir, charmm_gui_ligand_only_dir, tmp_path,
):
    pose = tmp_path / "pose.pdb"
    reference = tmp_path / "reference.sdf"
    mol2 = tmp_path / "ligand.mol2"  # none of these three written -- all missing
    with pytest.raises(CharmmGuiProjectError) as excinfo:
        resolve_charmm_gui_split_project(
            charmm_gui_receptor_only_dir, charmm_gui_ligand_only_dir, pose, reference, mol2,
        )
    err = excinfo.value
    assert repr(str(pose)) in err.found
    assert repr(str(reference)) in err.found
    assert repr(str(mol2)) in err.found


def test_split_ligand_resname_override_bypasses_content_sniffing(
    charmm_gui_receptor_only_dir, charmm_gui_ligand_only_dir, split_extras,
):
    pose, reference, mol2 = split_extras
    project = resolve_charmm_gui_split_project(
        charmm_gui_receptor_only_dir, charmm_gui_ligand_only_dir, pose, reference, mol2,
        ligand_resname="LIG",
    )
    assert project.ligand_rtf == charmm_gui_ligand_only_dir / "lig" / "lig.rtf"


def test_split_auto_detects_mol2_inside_lig_subdir(
    charmm_gui_receptor_only_dir, charmm_gui_ligand_only_dir, split_extras,
):
    """Mirrors the combined mode's own convention: a real linked-job-style lig/ subdirectory carries its own .mol2."""

    pose, reference, _mol2 = split_extras
    lig_dir = charmm_gui_ligand_only_dir / "lig"
    real_mol2 = lig_dir / "lig.mol2"
    real_mol2.write_text("placeholder\n")

    project = resolve_charmm_gui_split_project(
        charmm_gui_receptor_only_dir, charmm_gui_ligand_only_dir, pose, reference,
    )
    assert project.ligand_mol2 == real_mol2


def test_split_auto_detects_mol2_at_top_level_when_lig_subdir_lacks_one(
    charmm_gui_receptor_only_dir, charmm_gui_ligand_only_dir, split_extras,
):
    """A real standalone 'Ligand Reader & Modeler' job's own layout: no .mol2 inside lig/, one at the job's top level."""

    pose, reference, _mol2 = split_extras
    top_level_mol2 = charmm_gui_ligand_only_dir / "ligand.mol2"
    top_level_mol2.write_text("placeholder\n")

    project = resolve_charmm_gui_split_project(
        charmm_gui_receptor_only_dir, charmm_gui_ligand_only_dir, pose, reference,
    )
    assert project.ligand_mol2 == top_level_mol2


def test_split_deduplicates_byte_identical_mol2_at_top_level(
    charmm_gui_receptor_only_dir, charmm_gui_ligand_only_dir, split_extras,
):
    """A real browser-download rename (space vs. underscore) leaves two byte-identical files -- not a real ambiguity."""

    pose, reference, _mol2 = split_extras
    original = charmm_gui_ligand_only_dir / "ligand.mol2"
    original.write_text("identical content\n")
    renamed = charmm_gui_ligand_only_dir / "ligand (1).mol2"
    renamed.write_text("identical content\n")

    project = resolve_charmm_gui_split_project(
        charmm_gui_receptor_only_dir, charmm_gui_ligand_only_dir, pose, reference,
    )
    assert project.ligand_mol2 in (original, renamed)


def test_split_raises_on_genuinely_ambiguous_mol2_candidates(
    charmm_gui_receptor_only_dir, charmm_gui_ligand_only_dir, split_extras,
):
    pose, reference, _mol2 = split_extras
    (charmm_gui_ligand_only_dir / "ligand.mol2").write_text("content A\n")
    (charmm_gui_ligand_only_dir / "drawing_3D.mol2").write_text("content B\n")

    with pytest.raises(CharmmGuiProjectError, match="mol2"):
        resolve_charmm_gui_split_project(
            charmm_gui_receptor_only_dir, charmm_gui_ligand_only_dir, pose, reference,
        )


def test_split_reference_falls_back_to_resolved_mol2_when_no_sdf_exists(
    charmm_gui_receptor_only_dir, charmm_gui_ligand_only_dir, split_extras,
):
    """No .sdf anywhere in this real standalone-job shape -- reference defaults to the same file as mol2 (documented precedent)."""

    pose, _reference, _mol2 = split_extras
    top_level_mol2 = charmm_gui_ligand_only_dir / "ligand.mol2"
    top_level_mol2.write_text("placeholder\n")

    project = resolve_charmm_gui_split_project(
        charmm_gui_receptor_only_dir, charmm_gui_ligand_only_dir, pose,
    )
    assert project.ligand_sdf == top_level_mol2 == project.ligand_mol2


def test_split_reference_prefers_a_real_sdf_over_the_mol2_fallback(
    charmm_gui_receptor_only_dir, charmm_gui_ligand_only_dir, split_extras,
):
    pose, _reference, _mol2 = split_extras
    top_level_mol2 = charmm_gui_ligand_only_dir / "ligand.mol2"
    top_level_mol2.write_text("placeholder\n")
    real_sdf = charmm_gui_ligand_only_dir / "ligand.sdf"
    real_sdf.write_text("placeholder\n")

    project = resolve_charmm_gui_split_project(
        charmm_gui_receptor_only_dir, charmm_gui_ligand_only_dir, pose,
    )
    assert project.ligand_sdf == real_sdf
    assert project.ligand_mol2 == top_level_mol2


def test_split_explicit_mol2_override_skips_auto_detection_even_when_ambiguous(
    charmm_gui_receptor_only_dir, charmm_gui_ligand_only_dir, split_extras, tmp_path,
):
    """DD-122's own precedent: an explicit override always wins, bypassing auto-detection entirely -- even genuine ambiguity."""

    pose, reference, _mol2 = split_extras
    (charmm_gui_ligand_only_dir / "ligand.mol2").write_text("content A\n")
    (charmm_gui_ligand_only_dir / "drawing_3D.mol2").write_text("content B\n")
    explicit_mol2 = tmp_path / "explicit.mol2"
    explicit_mol2.write_text("explicit\n")

    project = resolve_charmm_gui_split_project(
        charmm_gui_receptor_only_dir, charmm_gui_ligand_only_dir, pose, reference, explicit_mol2,
    )
    assert project.ligand_mol2 == explicit_mol2


def test_split_real_fixtures_resolve(tmp_path):
    """
    Real, non-placeholder validation against the two sample CHARMM-GUI
    job directories DD-174 was designed against -- a receptor-only "PDB
    Reader" job with zero ligand atoms and a standalone "Ligand Reader &
    Modeler" job with zero protein atoms. `pose`/`reference`/`mol2` are
    synthesized placeholders here (this resolver never reads their
    content, only checks they exist -- see the module docstring), but the
    receptor/ligand directory resolution itself is exercised for real.
    """

    receptor_dir = Path(r"/mnt/c/Users/DELL/Downloads/charmm-gui(Receptor)/charmm-gui-8688884414")
    ligand_dir = Path(r"/mnt/c/Users/DELL/Downloads/charmm-gui(ligand)/charmm-gui-8689351325")
    if not receptor_dir.is_dir() or not ligand_dir.is_dir():
        pytest.skip("real split CHARMM-GUI fixture directories not available")

    pose = tmp_path / "pose.pdb"
    reference = tmp_path / "reference.mol"
    mol2 = tmp_path / "ligand.mol2"
    for path in (pose, reference, mol2):
        path.write_text("placeholder\n")

    project = resolve_charmm_gui_split_project(receptor_dir, ligand_dir, pose, reference, mol2)
    assert project.ligand_resname == "LIG"
    assert project.ligand_rtf == ligand_dir / "lig" / "lig.rtf"
    assert project.ligand_prm == ligand_dir / "lig" / "lig.prm"
    assert project.cgenff_rtf == receptor_dir / "toppar" / "top_all36_cgenff.rtf"


def test_split_ambiguous_mol2_hint_names_the_input_key(
    charmm_gui_receptor_only_dir, charmm_gui_ligand_only_dir, split_extras,
):
    """DD-251: the hint named only the older 'charmm_gui.mol2' spelling."""

    pose, reference, _mol2 = split_extras
    (charmm_gui_ligand_only_dir / "ligand.mol2").write_text("content A\n")
    (charmm_gui_ligand_only_dir / "drawing_3D.mol2").write_text("content B\n")
    with pytest.raises(CharmmGuiProjectError, match=r"input\.charmm_gui_split\.ligand_mol2"):
        resolve_charmm_gui_split_project(
            charmm_gui_receptor_only_dir, charmm_gui_ligand_only_dir, pose, reference,
        )


def test_split_ambiguous_sdf_hint_names_the_input_key(
    charmm_gui_receptor_only_dir, charmm_gui_ligand_only_dir, split_extras,
):
    pose, _reference, mol2 = split_extras
    (charmm_gui_ligand_only_dir / "lig" / "a.sdf").write_text("A\n")
    (charmm_gui_ligand_only_dir / "lig" / "b.sdf").write_text("B\n")
    with pytest.raises(CharmmGuiProjectError, match=r"input\.charmm_gui_split\.reference"):
        resolve_charmm_gui_split_project(
            charmm_gui_receptor_only_dir, charmm_gui_ligand_only_dir, pose, None, mol2,
        )
