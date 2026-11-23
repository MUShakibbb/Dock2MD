"""
test_dd179_reference_compound.py

DD-179 §11: `interaction_similarity`'s reference is ONE input -- the known
binder's pose -- validated at config load and analysed at execution.

The interface arrived at three simplifications after the first draft, each
removing something: a mandatory chemistry file, a separate `receptor:`, and
the stored-dataset form. What is pinned here is that the survivor is small,
that its validation is cheap and eager, and that the legacy spelling it
replaced still loads.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.workflow_config import (
    ReferenceCompoundSpec,
    WorkflowConfigError,
    load_workflow_config,
)

_RESIDUES = [("ASP", "A", 123), ("GLU", "A", 166), ("HIS", "A", 57)]


def _receptor(tmp_path: Path) -> Path:
    tmp_path.mkdir(parents=True, exist_ok=True)
    path = tmp_path / "receptor.pdb"
    path.write_text("\n".join(
        f"ATOM  {i + 1:>5} CA   {rn:>3} {ch}{rs:>4}"
        "    0.000   0.000   0.000  1.00  0.00           C"
        for i, (rn, ch, rs) in enumerate(_RESIDUES)
    ) + "\n")
    return path


def _load(tmp_path: Path, reference_block: str):
    receptor = _receptor(tmp_path)
    (tmp_path / "ligands.sdf").write_text("")
    path = tmp_path / "workflow.yaml"
    path.write_text(
        "meta:\n  schema_version: 2\n"
        f"receptor: {receptor}\nligands: {tmp_path / 'ligands.sdf'}\n"
        "docking:\n  box:\n    center: [0.0, 0.0, 0.0]\n"  # DD-464: a box is required
        "output:\n"
        f"  interactions_csv: {tmp_path / 'i.csv'}\n"
        f"  final_ranking_csv: {tmp_path / 'r.csv'}\n"
        "ranking:\n"
        "  strategy: weighted_rank_sum\n"
        "  metrics:\n"
        "    docking_score:\n      weight: 0.60\n"
        "    interaction_similarity:\n      weight: 0.40\n"
        + reference_block
    )
    return load_workflow_config(path, cli_overrides={})


def _pose(tmp_path: Path, name: str = "known_binder.pdb") -> Path:
    tmp_path.mkdir(parents=True, exist_ok=True)
    path = tmp_path / name
    path.write_text("HETATM    1  C1  LIG L   1       0.000   0.000   0.000  1.00  0.00           C\nEND\n")
    return path


# ====================================================================
# The one advertised form
# ====================================================================

def test_1_a_pose_is_the_whole_reference(tmp_path):
    pose = _pose(tmp_path)
    config = _load(tmp_path, f"      reference_compound:\n        pose: {pose}\n")

    reference = config.reference_fingerprint
    assert isinstance(reference, ReferenceCompoundSpec)
    assert reference.is_pose_form
    assert reference.pose_path == pose
    assert reference.ligand_reference_path is None


def test_2_the_reference_is_NOT_analysed_at_config_load(tmp_path):
    """
    DD-179 §7c, and the reason the whole thing is a spec rather than a
    fingerprint: config loading validates, execution analyses. If this ever
    returns an `InteractionFingerprint`, PLIP has been pulled back into the
    parser.
    """

    from dock2md.fingerprint import InteractionFingerprint

    pose = _pose(tmp_path)
    config = _load(tmp_path, f"      reference_compound:\n        pose: {pose}\n")

    assert not isinstance(config.reference_fingerprint, InteractionFingerprint)


@pytest.mark.parametrize("suffix", [".pdb", ".pdbqt", ".sdf", ".mol2"])
def test_3_every_pose_format_the_pipeline_reads_is_accepted(tmp_path, suffix):
    pose = _pose(tmp_path, f"known_binder{suffix}")
    config = _load(tmp_path, f"      reference_compound:\n        pose: {pose}\n")
    assert config.reference_fingerprint.pose_path.suffix == suffix


def test_4_an_unsupported_pose_format_is_refused_at_config_load(tmp_path):
    pose = _pose(tmp_path, "known_binder.xyz")
    with pytest.raises(WorkflowConfigError, match="unsupported format"):
        _load(tmp_path, f"      reference_compound:\n        pose: {pose}\n")


def test_5_a_missing_pose_file_is_refused_before_anything_runs(tmp_path):
    """Eager existence checking is the point of validating at config load: a
    typo costs a second, not a docking run."""

    with pytest.raises(WorkflowConfigError, match="file not found"):
        _load(tmp_path, f"      reference_compound:\n        pose: {tmp_path / 'nope.pdb'}\n")


# ====================================================================
# The optional chemistry companion
# ====================================================================

def test_6_ligand_reference_is_optional(tmp_path):
    """It ships commented out because it is conditional -- a real .sdf pose
    needs nothing further."""

    pose = _pose(tmp_path, "known_binder.sdf")
    config = _load(tmp_path, f"      reference_compound:\n        pose: {pose}\n")
    assert config.reference_fingerprint.ligand_reference_path is None


def test_7_ligand_reference_is_validated_when_given(tmp_path):
    pose = _pose(tmp_path)
    chemistry = _pose(tmp_path, "ligand.sdf")
    config = _load(tmp_path, (
        f"      reference_compound:\n        pose: {pose}\n"
        f"        ligand_reference: {chemistry}\n"
    ))
    assert config.reference_fingerprint.ligand_reference_path == chemistry


def test_8_a_missing_ligand_reference_is_refused(tmp_path):
    pose = _pose(tmp_path)
    with pytest.raises(WorkflowConfigError, match="file not found"):
        _load(tmp_path, (
            f"      reference_compound:\n        pose: {pose}\n"
            f"        ligand_reference: {tmp_path / 'nope.sdf'}\n"
        ))


def test_9_whether_the_pose_chemistry_SUFFICES_is_not_decided_here(tmp_path):
    """
    A coordinates-only `.pdb` with no companion loads fine. Whether its
    chemistry is enough is `generic_parser`'s question (a bond table AND
    explicit hydrogens, DD-082/083), answerable only by reading the
    molecule -- deciding it a second time in the parser would create two
    notions of the same thing.
    """

    pose = _pose(tmp_path, "heavy_atoms_only.pdb")
    config = _load(tmp_path, f"      reference_compound:\n        pose: {pose}\n")
    assert config.reference_fingerprint.pose_path == pose


# ====================================================================
# What was removed, and what still parses
# ====================================================================

def test_10_csv_only_selectors_are_refused_on_the_pose_form(tmp_path):
    pose = _pose(tmp_path)
    for key, value in (("identifier", "known_binder"), ("pose_index", "1")):
        with pytest.raises(WorkflowConfigError, match="stored-dataset form"):
            _load(tmp_path, (
                f"      reference_compound:\n        pose: {pose}\n"
                f"        {key}: {value}\n"
            ))


def test_11_a_receptor_cannot_be_named_here(tmp_path):
    """
    DD-179 §8: the workflow already declares one, and offering a second
    would invite comparing against a different protein or numbering. The key
    is simply unknown.
    """

    pose = _pose(tmp_path)
    with pytest.raises(WorkflowConfigError):
        _load(tmp_path, (
            f"      reference_compound:\n        pose: {pose}\n"
            f"        receptor: {tmp_path / 'other.pdb'}\n"
        ))


def test_12_a_reference_block_with_no_input_says_what_is_missing(tmp_path):
    """Names the one key that IS the reference, rather than listing forms."""

    with pytest.raises(WorkflowConfigError, match="requires 'pose'"):
        _load(tmp_path, (
            "      reference_compound:\n"
            f"        ligand_reference: {tmp_path / 'lig.sdf'}\n"
        ))


def test_13_ligand_reference_is_refused_alongside_the_stored_dataset_form(tmp_path):
    """A stored dataset already carries its own chemistry; accepting a
    companion there would imply it does something."""

    csv = tmp_path / "ref.csv"
    csv.parent.mkdir(parents=True, exist_ok=True)
    csv.write_text("")
    with pytest.raises(WorkflowConfigError, match="belongs with 'pose'"):
        _load(tmp_path, (
            f"      reference_compound:\n        interactions_csv: {csv}\n"
            f"        ligand_reference: {tmp_path / 'lig.sdf'}\n"
        ))


def test_14_the_legacy_stored_dataset_spelling_still_reaches_its_own_loader(tmp_path):
    """
    §9a: dropping the ADVERTISED option and dropping SUPPORT are different
    acts, and only the first happened. The legacy form must still be routed
    to the dataset loader -- proven here by it failing on the dataset's
    absence rather than on the key being unknown.
    """

    with pytest.raises(WorkflowConfigError, match="dataset not found"):
        _load(tmp_path, (
            "      reference_compound:\n"
            f"        interactions_csv: {tmp_path / 'previous.csv'}\n"
        ))


# ====================================================================
# The shipped template
# ====================================================================

def test_15_the_template_advertises_only_the_pose_form():
    import yaml

    template = (
        Path(__file__).parent.parent.parent
        / "src" / "dock2md" / "templates" / "workflow_standard.yaml"
    )
    text = template.read_text()
    block = yaml.safe_load(text)["ranking"]["metrics"]["interaction_similarity"]
    reference = block["reference_compound"]

    assert set(reference) == {"pose"}, "only `pose:` should be active"
    assert reference["pose"].endswith(".pdb"), "a co-crystal PDB is the common case"
    assert "# [OFF] ligand_reference:" in text, (
        "the conditional companion must ship as a commented, valid shape"
    )

    # Scoped to the ranking section: `output.interactions_csv` is a real,
    # unrelated key and must not be caught by this.
    ranking_section = text[text.index("\nranking:"):text.index("\n# =", text.index("\nranking:"))]
    assert "interactions_csv" not in ranking_section, (
        "the stored-dataset reference form must no longer be advertised"
    )


# ====================================================================
# DD-190: compound_id -- the pose's identity in the RANKED population
# ====================================================================

def test_16_compound_id_is_accepted_on_the_pose_form(tmp_path):
    """
    A pose file's own name has no relationship to the identifier a campaign
    docked the same compound under (e.g. a crystal ligand SDF named
    `thrombin_ref.sdf` describing a compound docked and screened as
    "REFLIG"). `compound_id` lets a config state that identity explicitly.
    """
    pose = _pose(tmp_path)
    config = _load(
        tmp_path,
        f"      reference_compound:\n        pose: {pose}\n        compound_id: REFLIG\n",
    )
    reference = config.reference_fingerprint
    assert reference.ranked_compound_id == "REFLIG"


def test_17_compound_id_defaults_to_none_when_not_given():
    """Backward compatible: every caller that predates DD-190 is unaffected."""
    import inspect
    from dock2md.workflow_config import ReferenceCompoundSpec
    default = inspect.signature(ReferenceCompoundSpec).parameters["ranked_compound_id"].default
    assert default is None


def test_18_reference_identifier_prefers_compound_id_over_the_pose_stem(tmp_path):
    """
    DD-190's actual fix: `_reference_identifier` (reference_resolution.py)
    must use the declared compound_id, not the pose file's stem, whenever
    one is given -- that is what lets `rank_compounds`'
    `is_reference_compound` marking (DD-183 item 6) find the right row.
    """
    from dock2md.reference_resolution import _reference_identifier
    from dock2md.workflow_config import ReferenceCompoundSpec

    pose = _pose(tmp_path, "thrombin_ref.sdf")

    with_override = ReferenceCompoundSpec(pose_path=pose, ranked_compound_id="REFLIG")
    assert _reference_identifier(with_override) == "REFLIG"

    without_override = ReferenceCompoundSpec(pose_path=pose)
    assert _reference_identifier(without_override) == "thrombin_ref", (
        "unchanged, backward-compatible fallback when compound_id is absent"
    )
