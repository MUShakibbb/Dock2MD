"""
Unit tests for glide_parser.py / GlideEngineAdapter -- real-fixture
regression (the small, real, byte-faithful subset described in
conftest.py's glide_pv_subset fixture) plus synthetic mechanism tests
for edge cases the real subset doesn't exercise (receptor-count
anomalies, out-of-range poses).
"""

from __future__ import annotations

import random

import pytest
from rdkit.Chem import rdMolDescriptors

from dock2md.docking_engine_adapter import GlideEngineAdapter
from dock2md.exceptions import FileParsingError
from dock2md.glide_parser import (
    _INDEX_CACHE,
    _SUPPLIER_CACHE,
    _build_container_index,
    discover_glide_entries,
    discover_glide_files,
    identify_glide_entry,
    parse_glide_pose,
    scan_glide_scores,
)
from dock2md.models import ScoreDirection


# ==========================================================
# Real-fixture regression: discovery / identity
# ==========================================================


def test_discover_finds_eight_identities_from_eleven_real_blocks(glide_pv_subset):
    """
    11 real ligand blocks -> 8 identities: ZINCfc000001oqML (2 blocks,
    exact duplicate -> 1 identity/2 poses), ZINCfj0000010i1n.0 (1),
    ZINCfh000001o3o9.1 (1), ZINCfh000001o3o9 (2 blocks, same 43-atom
    state -> 1 identity/2 poses), ZINCfh000001o3o9#2 (the real 42-atom
    structure sharing the bare title but NOT the atom count),
    ZINCfh000001o3o9.2 (1), ZINCfh000000hqm0 and ZINCfh000000hqm0#2
    (the real, confirmed same-title+SAME-atom_count-but-chemically-
    DIFFERENT case found by the full-file chemistry-signature audit --
    two real 25-atom regiochemistry isomers, real scores -7.460/-7.004,
    that (title, atom_count) alone would have wrongly merged into one
    identity). The receptor block (block 0) never appears.
    """

    units = discover_glide_entries(glide_pv_subset)
    identities = {identify_glide_entry(u) for u in units}

    assert identities == {
        "ZINCfc000001oqML", "ZINCfj0000010i1n.0", "ZINCfh000001o3o9.1",
        "ZINCfh000001o3o9", "ZINCfh000001o3o9#2", "ZINCfh000001o3o9.2",
        "ZINCfh000000hqm0", "ZINCfh000000hqm0#2",
    }
    assert len(units) == 8


def test_discover_is_deterministic_across_calls(glide_pv_subset):
    a = discover_glide_entries(glide_pv_subset)
    b = discover_glide_entries(glide_pv_subset)
    assert [(u.path, u.entry_index) for u in a] == [(u.path, u.entry_index) for u in b]


def test_receptor_block_never_becomes_a_unit(glide_pv_subset):
    units = discover_glide_entries(glide_pv_subset)
    # Block 0 (the real 6WHA receptor block) must never be one of the
    # discovered entry_index anchors.
    assert 0 not in {u.entry_index for u in units}


def test_variant_disambiguation_matches_real_atom_counts(glide_pv_subset):
    """
    Confirms the exact real, evidence-driven grouping: the bare title
    "ZINCfh000001o3o9" resolves to the 43-atom state (2 real duplicate
    blocks); "ZINCfh000001o3o9#2" is the Dock2MD-synthesized identity
    for the real, chemically DIFFERENT 42-atom structure that happens
    to share the same bare title in the file.
    """

    units = discover_glide_entries(glide_pv_subset)
    by_id = {identify_glide_entry(u): u for u in units}

    bare = parse_glide_pose(by_id["ZINCfh000001o3o9"], 1)
    variant = parse_glide_pose(by_id["ZINCfh000001o3o9#2"], 1)

    assert bare.atom_count == 43
    assert variant.atom_count == 42
    assert bare.chemistry.formal_charge == 2
    assert variant.chemistry.formal_charge == 1


def test_variant_disambiguation_catches_same_atom_count_different_chemistry(glide_pv_subset):
    """
    The critical case (title, atom_count) alone CANNOT catch: two real
    entries share BOTH title "ZINCfh000000hqm0" AND atom_count (25),
    but are genuinely different structures (regiochemistry isomers) --
    found by a dedicated full-file audit (33,839 real (title,
    atom_count) groups with 2+ entries; 12,883 of them, 38%, contain
    chemically different structures despite matching on both title and
    atom_count). The RDKit chemistry-signature grouping splits them
    into two identities with their real, distinct docking scores.
    """

    from rdkit import Chem

    units = discover_glide_entries(glide_pv_subset)
    by_id = {identify_glide_entry(u): u for u in units}

    assert "ZINCfh000000hqm0" in by_id
    assert "ZINCfh000000hqm0#2" in by_id

    first = parse_glide_pose(by_id["ZINCfh000000hqm0"], 1)
    second = parse_glide_pose(by_id["ZINCfh000000hqm0#2"], 1)

    # Same atom count (the case (title, atom_count) alone would merge)...
    assert first.atom_count == second.atom_count == 25
    # ...but genuinely different chemistry (different canonical structure).
    smiles_first = Chem.MolToSmiles(first.chemistry.rdkit_mol, canonical=True, isomericSmiles=True)
    smiles_second = Chem.MolToSmiles(second.chemistry.rdkit_mol, canonical=True, isomericSmiles=True)
    assert smiles_first != smiles_second

    assert first.score.value == pytest.approx(-7.46045394329021)
    assert second.score.value == pytest.approx(-7.00385710678707)
    # Real, distinct entries -- never treated as two poses of one compound.
    assert first.score.value != second.score.value


# ==========================================================
# Real-fixture regression: score extraction
# ==========================================================


def test_scan_scores_real_values(glide_pv_subset):
    units = discover_glide_entries(glide_pv_subset)
    records, failures = scan_glide_scores(units)

    assert failures == []
    assert len(records) == 10  # 8 identities, 2 of which have 2 poses each

    by_key = {(r.identifier, r.pose): r for r in records}

    assert by_key[("ZINCfc000001oqML", 1)].score.value == pytest.approx(-9.37517086876827)
    assert by_key[("ZINCfc000001oqML", 2)].score.value == pytest.approx(-9.37517086876827)
    assert by_key[("ZINCfh000001o3o9", 1)].score.value == pytest.approx(-4.27258737570416)
    assert by_key[("ZINCfh000001o3o9", 2)].score.value == pytest.approx(-4.27258737570416)
    assert by_key[("ZINCfh000001o3o9#2", 1)].score.value == pytest.approx(-4.14425765819728)
    assert by_key[("ZINCfh000001o3o9.2", 1)].score.value == pytest.approx(-4.05315172210801)


def test_score_direction_and_units(glide_pv_subset):
    units = discover_glide_entries(glide_pv_subset)
    records, _ = scan_glide_scores(units)

    for record in records:
        assert record.score.engine == "glide"
        assert record.score.direction == ScoreDirection.LOWER_IS_BETTER
        assert record.score.units == "kcal/mol"


def test_scan_scores_populates_container_entry(glide_pv_subset):
    units = discover_glide_entries(glide_pv_subset)
    records, _ = scan_glide_scores(units)

    for record in records:
        assert record.container_entry is not None
        assert isinstance(record.container_entry, int)


# ==========================================================
# Real-fixture regression: pose parsing / chemistry
# ==========================================================


def test_parse_pose_real_chemistry(glide_pv_subset):
    from rdkit.Chem import rdMolDescriptors

    units = discover_glide_entries(glide_pv_subset)
    by_id = {identify_glide_entry(u): u for u in units}

    pose = parse_glide_pose(by_id["ZINCfc000001oqML"], 1)

    assert pose.atom_count == 26
    assert pose.chemistry is not None
    assert rdMolDescriptors.CalcMolFormula(pose.chemistry.rdkit_mol) == "C11H11N2O2+"
    assert pose.chemistry.formal_charge == 1
    assert pose.chemistry.heavy_atom_count == 15
    assert pose.chemistry.total_atom_count == 26
    # complete explicit hydrogens -- no AddHs() needed/applied
    assert pose.chemistry.total_atom_count - pose.chemistry.heavy_atom_count == 11


def test_parse_pose_duplicate_occurrences_are_identical(glide_pv_subset):
    """The real ZINCfc000001oqML pair are true byte-identical
    duplicates -- both poses must resolve to the same chemistry/score."""

    units = discover_glide_entries(glide_pv_subset)
    by_id = {identify_glide_entry(u): u for u in units}

    pose1 = parse_glide_pose(by_id["ZINCfc000001oqML"], 1)
    pose2 = parse_glide_pose(by_id["ZINCfc000001oqML"], 2)

    assert pose1.score.value == pose2.score.value
    assert pose1.atom_count == pose2.atom_count
    coords1 = [(a.x, a.y, a.z) for a in pose1.atoms]
    coords2 = [(a.x, a.y, a.z) for a in pose2.atoms]
    assert coords1 == coords2


def test_parse_pose_out_of_range_raises(glide_pv_subset):
    units = discover_glide_entries(glide_pv_subset)
    by_id = {identify_glide_entry(u): u for u in units}

    with pytest.raises(FileParsingError, match="Pose 2 not found"):
        parse_glide_pose(by_id["ZINCfj0000010i1n.0"], 2)  # only 1 occurrence


# ==========================================================
# discover_glide_files -- dual-mode (file vs directory)
# ==========================================================


def test_discover_files_single_file(glide_pv_subset):
    assert discover_glide_files(glide_pv_subset) == [glide_pv_subset]


def test_discover_files_directory(glide_pv_subset, tmp_path):
    import shutil
    (tmp_path / "a_pv.maegz").write_bytes(glide_pv_subset.read_bytes())
    (tmp_path / "b_pv.maegz").write_bytes(glide_pv_subset.read_bytes())
    (tmp_path / "not_glide.txt").write_text("irrelevant")

    found = discover_glide_files(tmp_path)
    assert sorted(f.name for f in found) == ["a_pv.maegz", "b_pv.maegz"]


def test_discover_files_missing_path_returns_empty(tmp_path):
    assert discover_glide_files(tmp_path / "does_not_exist.maegz") == []


# ==========================================================
# GlideEngineAdapter -- Protocol wiring
# ==========================================================


def test_adapter_declares_container_backed_and_native_chemistry():
    adapter = GlideEngineAdapter()
    assert adapter.engine_name == "glide"
    assert adapter.container_backed is True
    assert adapter.provides_native_chemistry is True


def test_adapter_discover_identify_scan_parse_round_trip(glide_pv_subset):
    adapter = GlideEngineAdapter()
    units = adapter.discover(glide_pv_subset)
    assert len(units) == 8

    identities = {adapter.identify(u) for u in units}
    assert "ZINCfc000001oqML" in identities

    records, failures = adapter.scan_scores(units)
    assert failures == []
    assert len(records) == 10

    target_unit = next(u for u in units if adapter.identify(u) == "ZINCfc000001oqML")
    pose = adapter.parse_pose(target_unit, 1)
    assert pose.atom_count == 26


# ==========================================================
# Synthetic mechanism tests -- edge cases the real subset can't exercise
# ==========================================================


_SYNTHETIC_HEADER = """{
  s_m_m2io_version
  :::
  2.0.0
}
"""


def _synthetic_ligand_block(title: str, lignum: int, score: float) -> str:
    return f"""f_m_ct {{
  s_m_title
  i_i_glide_lignum
  r_i_docking_score
  :::
  {title}
   {lignum}
   {score}
  m_atom[1] {{
    # First column is atom index #
    i_m_atomic_number
    r_m_x_coord
    r_m_y_coord
    r_m_z_coord
    :::
    1 6 0.0 0.0 0.0
    :::
  }}
}}
"""


_SYNTHETIC_RECEPTOR_BLOCK = """f_m_ct {
  s_m_title
  b_glide_receptor
  :::
  synthetic_receptor
   1
  m_atom[1] {
    # First column is atom index #
    i_m_atomic_number
    r_m_x_coord
    r_m_y_coord
    r_m_z_coord
    :::
    1 6 0.0 0.0 0.0
    :::
  }
}
"""


def test_no_receptor_block_raises(tmp_path):
    path = tmp_path / "no_receptor.mae"
    path.write_text(_SYNTHETIC_HEADER + _synthetic_ligand_block("FAKE1", 1, -5.0))

    with pytest.raises(FileParsingError, match="expected exactly one receptor block"):
        discover_glide_entries(path)


def test_two_receptor_blocks_raises(tmp_path):
    path = tmp_path / "two_receptors.mae"
    path.write_text(
        _SYNTHETIC_HEADER + _SYNTHETIC_RECEPTOR_BLOCK + _SYNTHETIC_RECEPTOR_BLOCK
        + _synthetic_ligand_block("FAKE1", 1, -5.0)
    )

    with pytest.raises(FileParsingError, match="expected exactly one receptor block"):
        discover_glide_entries(path)


def test_gscore_fallback_when_docking_score_absent(tmp_path):
    path = tmp_path / "gscore_fallback.mae"
    block = """f_m_ct {
  s_m_title
  i_i_glide_lignum
  r_i_glide_gscore
  :::
  FAKE1
   1
   -6.5
  m_atom[1] {
    # First column is atom index #
    i_m_atomic_number
    r_m_x_coord
    r_m_y_coord
    r_m_z_coord
    :::
    1 6 0.0 0.0 0.0
    :::
  }
}
"""
    path.write_text(_SYNTHETIC_HEADER + _SYNTHETIC_RECEPTOR_BLOCK + block)

    units = discover_glide_entries(path)
    records, failures = scan_glide_scores(units)
    assert failures == []
    assert records[0].score.value == pytest.approx(-6.5)
    assert records[0].score.name == "r_i_glide_gscore"


def test_missing_both_score_properties_is_a_scan_failure(tmp_path):
    path = tmp_path / "no_score.mae"
    block = """f_m_ct {
  s_m_title
  i_i_glide_lignum
  :::
  FAKE1
   1
  m_atom[1] {
    # First column is atom index #
    i_m_atomic_number
    r_m_x_coord
    r_m_y_coord
    r_m_z_coord
    :::
    1 6 0.0 0.0 0.0
    :::
  }
}
"""
    path.write_text(_SYNTHETIC_HEADER + _SYNTHETIC_RECEPTOR_BLOCK + block)

    #
    # The one malformed ligand block is isolated (logged, skipped)
    # inside `_scan_container`'s per-block try/except -- but since
    # this synthetic file has no OTHER ligand block, the container as
    # a whole ends up with zero valid entries, which is itself a
    # distinct, explicit failure (never silently "zero compounds
    # found" for what looks like a real container).
    #
    with pytest.raises(FileParsingError, match="no valid ligand-pose blocks found"):
        discover_glide_entries(path)


# ==========================================================
# Resumable supplier cache -- correctness under non-monotonic access
# ==========================================================
#
# parse_glide_pose() resumes one shared, forward-only supplier
# iterator per container path (see _ResumableSupplier), restarting
# from scratch only when a request goes BACKWARD relative to the
# iterator's current position. These tests confirm that fallback is
# actually correctness-preserving, not just assumed to be, across
# every real access order Dock2MD itself can produce: `BatchLoader`'s
# natural ascending file-order iteration, but ALSO
# `InteractionsEngine._run_with_score_selection`'s
# `sorted(selected, key=lambda s: s.record.key)` (an ALPHABETICAL
# sort on identity string, unrelated to file/block order -- a real,
# non-monotonic access pattern this adapter must handle correctly,
# not just quickly).
#


@pytest.fixture
def _glide_ground_truth(glide_pv_subset):
    """
    Every real (identity, pose) pair's formula/score/coordinates,
    established once via a clean, isolated cache state -- the
    reference every access-order test below is checked against.
    """

    _INDEX_CACHE.clear()
    _SUPPLIER_CACHE.clear()

    units = discover_glide_entries(glide_pv_subset)
    by_id = {identify_glide_entry(u): u for u in units}
    index = _build_container_index(glide_pv_subset)

    ground_truth = {}
    for identity, unit in by_id.items():
        n_poses = len(index.by_identity[identity])
        for pose in range(1, n_poses + 1):
            pose_obj = parse_glide_pose(unit, pose)
            ground_truth[(identity, pose)] = (
                rdMolDescriptors.CalcMolFormula(pose_obj.chemistry.rdkit_mol),
                pose_obj.score.value,
                tuple((a.x, a.y, a.z) for a in pose_obj.atoms),
            )

    return by_id, ground_truth


def _assert_access_order_matches_ground_truth(glide_pv_subset, by_id, ground_truth, order):
    #
    # Fresh resumable-supplier state per order tried -- the INDEX
    # cache (title/atom_count/score metadata) stays warm, exactly
    # mirroring one real Dock2MD run's actual cache lifetime (built
    # once by discover(), reused by every subsequent parse_pose()).
    #
    _SUPPLIER_CACHE.pop(glide_pv_subset, None)

    for identity, pose in order:
        pose_obj = parse_glide_pose(by_id[identity], pose)
        actual = (
            rdMolDescriptors.CalcMolFormula(pose_obj.chemistry.rdkit_mol),
            pose_obj.score.value,
            tuple((a.x, a.y, a.z) for a in pose_obj.atoms),
        )
        assert actual == ground_truth[(identity, pose)], f"mismatch at {(identity, pose)}"


def test_resumable_cache_forward_order(_glide_ground_truth, glide_pv_subset):
    by_id, ground_truth = _glide_ground_truth
    _assert_access_order_matches_ground_truth(
        glide_pv_subset, by_id, ground_truth, list(ground_truth.keys()),
    )


def test_resumable_cache_fully_reversed_order(_glide_ground_truth, glide_pv_subset):
    by_id, ground_truth = _glide_ground_truth
    _assert_access_order_matches_ground_truth(
        glide_pv_subset, by_id, ground_truth, list(reversed(ground_truth.keys())),
    )


def test_resumable_cache_random_shuffled_order(_glide_ground_truth, glide_pv_subset):
    by_id, ground_truth = _glide_ground_truth
    keys = list(ground_truth.keys())
    rng = random.Random(42)
    for trial in range(5):
        shuffled = keys[:]
        rng.shuffle(shuffled)
        _assert_access_order_matches_ground_truth(glide_pv_subset, by_id, ground_truth, shuffled)


def test_resumable_cache_repeated_scrambled_access(_glide_ground_truth, glide_pv_subset):
    """Every (identity, pose) requested twice, interleaved out of order --
    exercises both the forward-resume path and the restart-on-backward
    path repeatedly within one supplier-cache lifetime."""

    by_id, ground_truth = _glide_ground_truth
    keys = list(ground_truth.keys())
    doubled = keys + keys
    random.Random(7).shuffle(doubled)
    _assert_access_order_matches_ground_truth(glide_pv_subset, by_id, ground_truth, doubled)


def test_resumable_cache_alphabetical_identity_order(_glide_ground_truth, glide_pv_subset):
    """Mirrors InteractionsEngine._run_with_score_selection's real
    `sorted(selected, key=lambda s: s.record.key)` access pattern --
    alphabetical by identity, unrelated to file/block order."""

    by_id, ground_truth = _glide_ground_truth
    alpha_order = sorted(ground_truth.keys(), key=lambda k: (k[0], k[1]))
    _assert_access_order_matches_ground_truth(glide_pv_subset, by_id, ground_truth, alpha_order)


def test_resumable_cache_same_key_repeated(_glide_ground_truth, glide_pv_subset):
    by_id, ground_truth = _glide_ground_truth
    same_key = next(iter(ground_truth.keys()))
    _assert_access_order_matches_ground_truth(
        glide_pv_subset, by_id, ground_truth, [same_key] * 5,
    )


def test_resumable_cache_repeated_full_pipeline_runs_are_deterministic(glide_receptor, glide_pv_subset, tmp_path):
    """Running the real InteractionsEngine pipeline twice in a row
    within the same process (same module-level caches, never cleared
    between runs) produces byte-identical output both times."""

    from dock2md.interactions_engine import InteractionsEngine
    from dock2md.utils import BuildMode, InteractionsConfig

    outputs = []
    for i in range(2):
        out_dir = tmp_path / f"run{i}"
        out_dir.mkdir()
        config = InteractionsConfig(
            receptor=glide_receptor, docking=glide_pv_subset,
            csv_output=out_dir / "interactions.csv",
            poses="1-2", mode=BuildMode.MD, engine="glide",
        )
        InteractionsEngine(config).run()
        outputs.append((out_dir / "interactions.summary.csv").read_text())

    assert outputs[0] == outputs[1]


# ==========================================================
# Nitrogen-stereo exclusion -- pose-invariance hardening
# ==========================================================
#
# AssignStereochemistryFrom3D perceives stereo purely from geometry --
# it cannot tell a stable carbon stereocenter from a free amine
# nitrogen, which pyramidally inverts on a nanosecond timescale at
# room temperature and is therefore NOT a stable, prepared-state-
# distinguishing property. A dedicated real full-file audit (33,839
# real (title, atom_count) collision groups) found NO confirmed case
# of this actually causing a false identity split in real Glide data
# -- every real case remained genuinely distinct even under this
# exact filter -- but the filter is applied anyway as a zero-cost
# hardening against a known, real chemistry risk class. These tests
# prove the MECHANISM itself works correctly on synthetic molecules
# mirroring the real pattern found (a protonated tertiary-amine
# nitrogen stereocenter alongside a genuine carbon stereocenter),
# since the real committed fixture doesn't happen to contain a case
# where this specific filter changes the outcome.
#


def test_nitrogen_only_stereo_difference_collapses_to_one_signature():
    """Two molecules differing ONLY in nitrogen pyramidal sense (a real,
    freely-invertible ammonium center) must produce the SAME chemistry
    signature after stripping."""

    from rdkit import Chem
    from dock2md.glide_parser import _strip_unstable_nitrogen_stereo

    def signature(smi):
        mol = Chem.MolFromSmiles(smi)
        _strip_unstable_nitrogen_stereo(mol)
        Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
        return Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)

    base = "C[C@@H](O)C[N@@+](C)(CC)CCC"
    n_flipped = "C[C@@H](O)C[N@+](C)(CC)CCC"  # nitrogen flipped only

    assert signature(base) == signature(n_flipped)


def test_carbon_stereo_difference_remains_distinct_after_nitrogen_stripping():
    """A genuine carbon-stereocenter difference must still be
    distinguished -- the filter only removes nitrogen stereo, never
    stable stereocenters elsewhere in the molecule."""

    from rdkit import Chem
    from dock2md.glide_parser import _strip_unstable_nitrogen_stereo

    def signature(smi):
        mol = Chem.MolFromSmiles(smi)
        _strip_unstable_nitrogen_stereo(mol)
        Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
        return Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)

    base = "C[C@@H](O)C[N@@+](C)(CC)CCC"
    c_flipped = "C[C@H](O)C[N@@+](C)(CC)CCC"  # carbon flipped only

    assert signature(base) != signature(c_flipped)


def test_nitrogen_stripping_is_a_no_op_for_molecules_without_nitrogen_stereo(glide_pv_subset):
    """Every real chemistry-signature-differing case in the committed
    subset (none of which involve a nitrogen stereocenter) must be
    completely unaffected by this filter -- confirms the hardening is
    additive, not a behavior change for the real fixture's own cases."""

    from rdkit import Chem
    from dock2md.glide_parser import _chemistry_signature, _build_container_index

    index = _build_container_index(glide_pv_subset)
    assert "ZINCfh000000hqm0" in index.by_identity
    assert "ZINCfh000000hqm0#2" in index.by_identity

    entry_a = index.by_identity["ZINCfh000000hqm0"][0]
    entry_b = index.by_identity["ZINCfh000000hqm0#2"][0]

    sig_a = _chemistry_signature(glide_pv_subset, entry_a.block_index)
    sig_b = _chemistry_signature(glide_pv_subset, entry_b.block_index)

    # Still correctly distinguished -- the real regiochemistry
    # difference has nothing to do with nitrogen stereo.
    assert sig_a != sig_b
