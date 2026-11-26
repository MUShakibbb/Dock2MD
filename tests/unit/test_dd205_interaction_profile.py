"""
test_dd205_interaction_profile.py

DD-205: a curated interaction-profile CSV as the THIRD `reference_compound`
form for `interaction_similarity` (alongside `pose:` and `interactions_csv:`),
and the `dock2md profile-template` CLI that generates one from a complex.

Two scientific decisions are pinned here:

* D1 -- a curated profile is AUTHORED INTENT, not a measurement, so the
  `require_matching_chemistry_basis` gate (which prevents comparing two
  different analysis tiers) is lifted for it. `compute_retention` gains an
  `enforce_chemistry_basis` switch that defaults to the old behavior; only
  the curated path turns it off.
* D2 -- a curated profile scores by DESIRED COVERAGE (`|Q n R| / |R|`),
  not Jaccard (`|Q n R| / |Q u R|`), because the point of declaring a
  profile is "does the candidate form the interactions I asked for", and
  a candidate that forms every required interaction plus some extras must
  not be penalised for the extras.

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

from dock2md.exceptions import FingerprintDatasetError
from dock2md.fingerprint import FeaturePolicy, InteractionFingerprint
from dock2md.interaction_profile import (
    CURATED_PROFILE_CHEMISTRY_BASIS,
    build_profile_fingerprint,
    is_curated_profile,
    read_interaction_profile,
    write_interaction_profile,
)
from dock2md.retention import compute_retention
from dock2md.workflow_config import (
    ReferenceCompoundSpec,
    WorkflowConfigError,
    load_workflow_config,
)

_VALID_PROFILE = (
    "chain,residue,interaction_type,weight,comment\n"
    "A,ASP123,hydrogen_bond,,catalytic acid\n"
    "A,HIS57,hydrogen_bond,,catalytic dyad\n"
    "B,TRP286,pi_stacking,,aromatic stacking\n"
    "_,PHE100,hydrophobic,,hydrophobic pocket\n"
)

_PROFILE_COLUMNS = ("chain", "residue", "interaction_type")


def _write_profile(tmp_path: Path, name: str = "profile.csv", content: str = _VALID_PROFILE) -> Path:
    tmp_path.mkdir(parents=True, exist_ok=True)
    path = tmp_path / name
    path.write_text(content, encoding="utf-8")
    return path


# ====================================================================
# Part A -- parsing / validation / build / round-trip
# ====================================================================

def test_parse_valid_profile_returns_canonical_keys(tmp_path):
    path = _write_profile(tmp_path)
    keys = read_interaction_profile(path)
    assert keys == frozenset({
        "A:ASP123:hydrogen_bond",
        "A:HIS57:hydrogen_bond",
        "B:TRP286:pi_stacking",
        "_:PHE100:hydrophobic",
    })


def test_inline_chain_overrides_the_column_chain(tmp_path):
    # Row 2 names chain 'A' in the column but an explicit 'X:' inline in the
    # residue cell; the inline chain must win for that row.
    content = "chain,residue,interaction_type\nA,ASP123,hydrogen_bond\nA,X:GLU270,salt_bridge\n"
    path = _write_profile(tmp_path, content=content)
    keys = read_interaction_profile(path)
    assert "A:ASP123:hydrogen_bond" in keys
    assert "X:GLU270:salt_bridge" in keys
    assert "A:GLU270:salt_bridge" not in keys  # inline chain won


def test_blank_chain_column_uses_the_placeholder(tmp_path):
    content = "chain,residue,interaction_type\n,ASP123,hydrogen_bond\n"
    path = _write_profile(tmp_path, content=content)
    keys = read_interaction_profile(path)
    assert keys == frozenset({"_:ASP123:hydrogen_bond"})


def test_unknown_interaction_type_is_rejected(tmp_path):
    content = "chain,residue,interaction_type\nA,ASP123,not_a_real_type\n"
    path = _write_profile(tmp_path, content=content)
    with pytest.raises(FingerprintDatasetError, match="unrecognized interaction_type"):
        read_interaction_profile(path)


def test_malformed_residue_is_rejected(tmp_path):
    content = "chain,residue,interaction_type\nA,123,hydrogen_bond\n"
    path = _write_profile(tmp_path, content=content)
    with pytest.raises(FingerprintDatasetError, match="Malformed 'residue'"):
        read_interaction_profile(path)


def test_empty_profile_is_rejected(tmp_path):
    content = "chain,residue,interaction_type\n"
    path = _write_profile(tmp_path, content=content)
    with pytest.raises(FingerprintDatasetError, match="declares no interactions"):
        read_interaction_profile(path)


def test_missing_required_column_is_rejected(tmp_path):
    content = "chain,residue\nA,ASP123\n"
    path = _write_profile(tmp_path, content=content)
    with pytest.raises(FingerprintDatasetError, match="missing the required column"):
        read_interaction_profile(path)


def test_duplicate_rows_collapse_to_one_feature(tmp_path):
    content = _VALID_PROFILE + "A,ASP123,hydrogen_bond,,\n"
    path = _write_profile(tmp_path, content=content)
    keys = read_interaction_profile(path)
    # The duplicated ASP123 row must not add a second feature.
    assert sum(1 for k in keys if k.startswith("A:ASP123:")) == 1


def test_build_profile_fingerprint_stamps_the_curated_basis(tmp_path):
    path = _write_profile(tmp_path)
    fp = build_profile_fingerprint(path)
    assert isinstance(fp, InteractionFingerprint)
    assert fp.chemistry_basis == CURATED_PROFILE_CHEMISTRY_BASIS
    assert fp.ligand_source == "curated_profile"
    assert fp.feature_policy_id == FeaturePolicy.default().policy_id


def test_is_curated_profile_distinguishes_profile_from_pose():
    policy = FeaturePolicy.default()
    profile_fp = InteractionFingerprint(
        identifier="prof", pose=1, score_value=None,
        features=frozenset({"A:ASP123:hydrogen_bond"}),
        chemistry_basis=CURATED_PROFILE_CHEMISTRY_BASIS,
        feature_policy_id=policy.policy_id, feature_policy=policy.policy_string,
    )
    pose_fp = InteractionFingerprint(
        identifier="pose", pose=1, score_value=None,
        features=frozenset({"A:ASP123:hydrogen_bond"}),
        chemistry_basis="reference_chemistry",
        feature_policy_id=policy.policy_id, feature_policy=policy.policy_string,
    )
    assert is_curated_profile(profile_fp) is True
    assert is_curated_profile(pose_fp) is False


def test_roundtrip_write_then_read_is_equal(tmp_path):
    path = _write_profile(tmp_path)
    keys = read_interaction_profile(path)
    out = tmp_path / "out.csv"
    n = write_interaction_profile(out, keys, source="test")
    assert n == len(keys)
    assert read_interaction_profile(out) == keys


def test_write_refuses_an_empty_feature_set(tmp_path):
    out = tmp_path / "empty.csv"
    with pytest.raises(FingerprintDatasetError, match="No interactions to write"):
        write_interaction_profile(out, [])


# ====================================================================
# Part B -- config-load dispatch (the third reference_compound form)
# ====================================================================

# DD-507: stub receptor carries the residues referenced by `_VALID_PROFILE`
# (A:ASP123, A:GLU166, A:HIS57, B:TRP286, A:PHE100), mirroring DD-353's
# fixture update in test_workflow_config.py.
_RESIDUES = [
    ("ASP", "A", 123),
    ("GLU", "A", 166),
    ("HIS", "A", 57),
    ("TRP", "B", 286),
    ("PHE", "A", 100),
]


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


def test_profile_csv_form_resolves_at_config_load(tmp_path):
    """A curated profile is resolved into a fingerprint at config load -- no
    receptor, no PLIP, no execution -- exactly like `interactions_csv`."""
    profile = _write_profile(tmp_path)
    config = _load(tmp_path, f"      reference_compound:\n        profile_csv: {profile}\n")

    reference = config.reference_fingerprint
    assert isinstance(reference, InteractionFingerprint)
    assert not isinstance(reference, ReferenceCompoundSpec)
    assert reference.chemistry_basis == CURATED_PROFILE_CHEMISTRY_BASIS
    assert is_curated_profile(reference)


def test_profile_csv_is_mutually_exclusive_with_pose(tmp_path):
    profile = _write_profile(tmp_path)
    pose = _receptor(tmp_path).with_name("known_binder.pdb")
    pose.write_text("HETATM    1  C1  LIG L   1       0.000   0.000   0.000  1.00  0.00           C\nEND\n")
    with pytest.raises(WorkflowConfigError, match="exactly one reference form"):
        _load(tmp_path, (
            "      reference_compound:\n"
            f"        pose: {pose}\n        profile_csv: {profile}\n"
        ))


def test_profile_csv_is_mutually_exclusive_with_interactions_csv(tmp_path):
    profile = _write_profile(tmp_path)
    csv = tmp_path / "ref.csv"
    csv.write_text("")
    with pytest.raises(WorkflowConfigError, match="exactly one reference form"):
        _load(tmp_path, (
            "      reference_compound:\n"
            f"        interactions_csv: {csv}\n        profile_csv: {profile}\n"
        ))


def test_profile_csv_requires_a_reference_block(tmp_path):
    with pytest.raises(WorkflowConfigError, match="requires 'pose'"):
        _load(tmp_path, "      reference_compound:\n        ligand_reference: x.sdf\n")


def test_profile_csv_rejects_ligand_reference(tmp_path):
    profile = _write_profile(tmp_path)
    with pytest.raises(WorkflowConfigError, match="belongs with 'pose'"):
        _load(tmp_path, (
            "      reference_compound:\n"
            f"        profile_csv: {profile}\n        ligand_reference: lig.sdf\n"
        ))


def test_profile_csv_rejects_pose_index(tmp_path):
    profile = _write_profile(tmp_path)
    with pytest.raises(WorkflowConfigError, match="belongs with 'pose'"):
        _load(tmp_path, (
            "      reference_compound:\n"
            f"        profile_csv: {profile}\n        pose_index: 1\n"
        ))


def test_profile_csv_rejects_compound_id(tmp_path):
    profile = _write_profile(tmp_path)
    with pytest.raises(WorkflowConfigError, match="belongs with 'pose'"):
        _load(tmp_path, (
            "      reference_compound:\n"
            f"        profile_csv: {profile}\n        compound_id: REFLIG\n"
        ))


def test_profile_csv_missing_file_is_refused(tmp_path):
    with pytest.raises(WorkflowConfigError, match="file not found"):
        _load(tmp_path, (
            "      reference_compound:\n"
            f"        profile_csv: {tmp_path / 'nope.csv'}\n"
        ))


def test_profile_csv_with_unknown_interaction_type_fails_config_load(tmp_path):
    content = "chain,residue,interaction_type\nA,ASP123,bogus_type\n"
    profile = _write_profile(tmp_path, content=content)
    with pytest.raises(FingerprintDatasetError, match="unrecognized interaction_type"):
        _load(tmp_path, f"      reference_compound:\n        profile_csv: {profile}\n")


def test_profile_csv_identifier_relabels_the_fingerprint(tmp_path):
    profile = _write_profile(tmp_path)
    config = _load(tmp_path, (
        "      reference_compound:\n"
        f"        profile_csv: {profile}\n        identifier: MYPROFILE\n"
    ))
    assert config.reference_fingerprint.identifier == "MYPROFILE"


# ====================================================================
# Part C -- D1 (relaxed chemistry_basis) and D2 (desired coverage)
# ====================================================================

def _query_fingerprint(features):
    policy = FeaturePolicy.default()
    return InteractionFingerprint(
        identifier="query", pose=1, score_value=None, features=frozenset(features),
        chemistry_basis="heavy_atom",  # a real analysis tier, NOT curated_profile
        feature_policy_id=policy.policy_id, feature_policy=policy.policy_string,
    )


def _curated_reference(features):
    import tempfile
    d = tempfile.TemporaryDirectory()
    p = Path(d.name) / "p.csv"
    write_interaction_profile(p, features, source="ref")
    fp = build_profile_fingerprint(p)
    d.cleanup()
    return fp


def test_curated_reference_scored_by_desired_coverage():
    """D2: coverage is |Q n R| / |R|, so a candidate that forms every required
    interaction AND extras scores a perfect 1.0, not a Jaccard penalty."""
    reference = _curated_reference({
        "A:ASP123:hydrogen_bond", "A:HIS57:hydrogen_bond",
    })
    # Query forms BOTH required interactions plus an extra one of its own.
    query = _query_fingerprint({
        "A:ASP123:hydrogen_bond", "A:HIS57:hydrogen_bond", "A:TYR99:pi_stacking",
    })
    result = compute_retention(query, reference, enforce_chemistry_basis=False)
    assert result.reference_retention_fraction == 1.0


def test_curated_reference_coverage_is_partial_when_some_missing():
    reference = _curated_reference({
        "A:ASP123:hydrogen_bond", "A:HIS57:hydrogen_bond", "B:TRP286:pi_stacking",
    })
    query = _query_fingerprint({"A:ASP123:hydrogen_bond"})  # only 1 of 3
    result = compute_retention(query, reference, enforce_chemistry_basis=False)
    assert result.reference_retention_fraction == pytest.approx(1 / 3)


def test_chemistry_basis_gate_is_lifted_only_for_curated():
    """D1: the default path still enforces the gate; only the curated path
    exempts it. A curated profile (basis 'curated_profile') compared against a
    measured query (basis 'heavy_atom') would raise under the default gate."""
    reference = _curated_reference({"A:ASP123:hydrogen_bond"})
    query = _query_fingerprint({"A:ASP123:hydrogen_bond"})

    with pytest.raises(Exception, match=r"chemistry bas(e|es)"):
        compute_retention(query, reference)  # enforce_chemistry_basis=True default

    # Lifted for the curated form -- and the feature-policy gate still applies.
    assert compute_retention(query, reference, enforce_chemistry_basis=False) is not None


def test_ranking_branch_returns_coverage_for_curated_reference():
    """Mirrors ranking.compute_metric_value's curated-profile branch: when the
    reference is a curated profile, the metric value is the desired-coverage
    fraction, never a Jaccard value."""
    from dock2md.interaction_profile import is_curated_profile

    reference = _curated_reference({"A:ASP123:hydrogen_bond", "A:HIS57:hydrogen_bond"})
    query = _query_fingerprint({"A:ASP123:hydrogen_bond"})  # 1 of 2 -> 0.5

    assert is_curated_profile(reference)
    value = compute_retention(query, reference, enforce_chemistry_basis=False).reference_retention_fraction
    assert value == pytest.approx(0.5)


# ====================================================================
# Part D -- shipped artifacts
# ====================================================================

def test_shipped_template_profile_parses_and_round_trips():
    template = (
        Path(__file__).parent.parent.parent
        / "src" / "dock2md" / "templates" / "interaction_profile.csv"
    )
    keys = read_interaction_profile(template)
    assert keys  # non-empty
    # Every interaction_type in the shipped template must be in the known set.
    import tempfile
    from dock2md.retention import parse_feature_key
    for key in keys:
        assert parse_feature_key(key).interaction_type in {
            "hydrogen_bond", "hydrophobic", "pi_stacking", "pi_cation",
            "salt_bridge", "halogen_bond", "water_bridge", "metal_complex",
        }


def test_shipped_workflow_templates_advertise_profile_csv_as_off():
    import yaml

    for name in ("workflow_standard.yaml", "workflow_existing_docking.yaml"):
        template = (
            Path(__file__).parent.parent.parent / "src" / "dock2md" / "templates" / name
        )
        text = template.read_text()
        assert "# [OFF] reference_compound:" in text, f"{name} should advertise a curated reference_compound form"
        assert "#   profile_csv:" in text, f"{name} should advertise profile_csv under the OFF reference_compound block"


# ---------------------------------------------------------------------------
# DD-206: geometry on a curated profile is refused, not silently ignored.
# ---------------------------------------------------------------------------


def _load_with_geometry(tmp_path: Path, reference_block: str, *, geometry: bool):
    """`_load`, plus an optional `geometry:` block on interaction_similarity.

    Kept separate from `_load` so the DD-205 tests above keep exercising the
    exact config shape they were written against.
    """
    receptor = _receptor(tmp_path)
    (tmp_path / "ligands.sdf").write_text("")
    path = tmp_path / "workflow_geometry.yaml"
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
        + ("      geometry:\n        enabled: true\n" if geometry else "")
        + reference_block
    )
    return load_workflow_config(path, cli_overrides={})


def test_geometry_on_a_curated_profile_is_refused(tmp_path):
    """DD-206 regression.

    This combination used to load in SILENCE: the flag was set to True and
    `_metric_value`'s curated branch returned coverage before the geometry
    branch was reached, handing back the presence/absence answer the user had
    just asked to upgrade. A curated profile has no measured geometry, so
    there is nothing to grade against -- refuse rather than downgrade.
    """
    profile = _write_profile(tmp_path)
    with pytest.raises(WorkflowConfigError) as excinfo:
        _load_with_geometry(
            tmp_path,
            f"      reference_compound:\n        profile_csv: {profile}\n",
            geometry=True,
        )

    message = str(excinfo.value)
    # Names the offending combination, and both ways out.
    assert "geometry" in message
    assert "profile_csv" in message
    assert "coverage" in message
    assert "interactions_csv" in message


def test_curated_profile_without_geometry_still_loads(tmp_path):
    """The refusal is scoped to the combination, not to curated profiles."""
    profile = _write_profile(tmp_path)
    config = _load_with_geometry(
        tmp_path,
        f"      reference_compound:\n        profile_csv: {profile}\n",
        geometry=False,
    )
    assert is_curated_profile(config.reference_fingerprint)
    assert config.ranking_spec.geometry.interaction_similarity is False


def test_geometry_on_a_pose_reference_is_untouched(tmp_path):
    """DD-179 still works where a measured reference exists -- the refusal
    must not have been implemented as "geometry is off for everyone"."""
    pose = _receptor(tmp_path).with_name("known_binder.pdb")
    pose.write_text(
        "HETATM    1  C1  LIG L   1       0.000   0.000   0.000  1.00  0.00           C\nEND\n"
    )
    config = _load_with_geometry(
        tmp_path,
        f"      reference_compound:\n        pose: {pose}\n",
        geometry=True,
    )
    assert config.ranking_spec.geometry.interaction_similarity is True
    assert not is_curated_profile(config.reference_fingerprint)



# ---------------------------------------------------------------------------
# DD-208: `weight` is advertised but unimplemented -- refuse a value for it.
# ---------------------------------------------------------------------------


def test_a_populated_weight_column_is_refused(tmp_path):
    """DD-208 regression.

    `weight` used to be parsed and discarded with no warning: a user who
    weighted a catalytic hydrogen bond 2.0 got an unweighted ranking and no
    indication of it. A warning would have left that wrong RESULT standing,
    so the value is refused instead.
    """
    profile = tmp_path / "weighted.csv"
    profile.write_text(
        "chain,residue,interaction_type,weight,comment\n"
        "A,ASP123,hydrogen_bond,2.0,catalytic acid\n"
        "A,HIS57,hydrogen_bond,,dyad\n"
    )
    with pytest.raises(FingerprintDatasetError) as excinfo:
        read_interaction_profile(profile)

    message = str(excinfo.value)
    assert "weight" in message
    assert "not implemented" in message
    # Names the offending value and points at the alternative, per DD-207.
    assert "2.0" in message
    assert "DD-207" in message


def test_an_empty_weight_column_still_loads(tmp_path):
    """The refusal is on a VALUE, not on the column's presence -- a file
    that merely carries an empty `weight` column keeps working."""
    profile = tmp_path / "empty_weight.csv"
    profile.write_text(
        "chain,residue,interaction_type,weight,comment\n"
        "A,ASP123,hydrogen_bond,,catalytic acid\n"
        "B,TRP286,pi_stacking,,stacking\n"
    )
    features = read_interaction_profile(profile)
    assert features == frozenset({
        "A:ASP123:hydrogen_bond",
        "B:TRP286:pi_stacking",
    })


def test_comment_column_is_still_ignored_silently(tmp_path):
    """Asymmetric on purpose: ignoring a comment IS its behavior, so no
    refusal is owed for one -- unlike `weight`, which promised scoring."""
    profile = tmp_path / "commented.csv"
    profile.write_text(
        "chain,residue,interaction_type,comment\n"
        "A,ASP123,hydrogen_bond,anything at all here\n"
    )
    assert read_interaction_profile(profile) == frozenset({"A:ASP123:hydrogen_bond"})


def test_shipped_template_no_longer_advertises_weight():
    """DD-208: the column was removed from the shipped template rather than
    left advertised and inert."""
    template = (
        Path(__file__).parent.parent.parent
        / "src" / "dock2md" / "templates" / "interaction_profile.csv"
    )
    text = template.read_text()
    assert "weight" not in text
    # ...and the template must still be a profile that actually parses.
    # Asserted by PARSING it, not by matching a literal header string: the
    # header is padded for readability and a user may re-pad it, which must
    # never be what this test is sensitive to.
    assert len(build_profile_fingerprint(template).features) > 0



# ---------------------------------------------------------------------------
# DD-207: author-declared acceptance bands.
# ---------------------------------------------------------------------------

from dock2md.interaction_profile import (  # noqa: E402
    GeometricBand,
    curated_profile_coverage,
    parse_band,
    read_profile_constraints,
)
from dock2md.fingerprint import (  # noqa: E402
    FeaturePolicy,
    build_geometry_index,
)

_POLICY = FeaturePolicy.default()


def _profile_with_bands(tmp_path, body: str, name: str = "banded.csv") -> Path:
    path = tmp_path / name
    path.write_text("chain,residue,interaction_type,distance,angle\n" + body)
    return path


def _query(features, geometry=()):
    """A candidate fingerprint carrying measured geometry."""
    return InteractionFingerprint(
        identifier="cand", pose=1, score_value=-8.0,
        features=frozenset(features),
        chemistry_basis=CURATED_PROFILE_CHEMISTRY_BASIS,
        feature_policy_id=_POLICY.policy_id, feature_policy=_POLICY.policy_string,
        geometry=build_geometry_index(list(geometry)),
    )


# --- grammar -------------------------------------------------------------

@pytest.mark.parametrize("text,lower,upper", [
    ("<=3.2", None, 3.2),
    ("<3.2", None, 3.2),
    (">=2.5", 2.5, None),
    (">2.5", 2.5, None),
    ("2.7-3.1", 2.7, 3.1),
])
def test_band_grammar_parses_every_documented_form(text, lower, upper):
    band = parse_band(text, quantity="distance", where="x")
    assert (band.lower, band.upper) == (lower, upper)


def test_band_boundaries_respect_strict_versus_inclusive():
    assert parse_band("<=3.2", quantity="distance", where="x").accepts(3.2)
    assert not parse_band("<3.2", quantity="distance", where="x").accepts(3.2)
    assert parse_band(">=2.5", quantity="distance", where="x").accepts(2.5)
    assert not parse_band(">2.5", quantity="distance", where="x").accepts(2.5)


def test_an_unmeasurable_quantity_never_satisfies_a_band():
    """Opposite of geometry_quality's convention, deliberately: for a
    REQUIREMENT, unknown means unmet -- reporting a criterion as satisfied
    when it was never evaluated is the DD-206 silent-pass trap."""
    assert parse_band("<=3.2", quantity="distance", where="x").accepts(None) is False


def test_a_blank_cell_is_presence_only():
    assert parse_band("", quantity="distance", where="x") is None
    assert parse_band("   ", quantity="angle", where="x") is None


@pytest.mark.parametrize("bad", ["3.5-2.7", "<=", "abc", "<=abc", "~3.0"])
def test_malformed_or_inverted_bands_are_refused(bad):
    with pytest.raises(FingerprintDatasetError):
        parse_band(bad, quantity="distance", where="line 2")


# --- per-type refusals ---------------------------------------------------

def test_a_distance_band_on_hydrophobic_is_refused_with_dd182_evidence(tmp_path):
    profile = _profile_with_bands(tmp_path, "A,PHE100,hydrophobic,<=3.0,\n")
    with pytest.raises(FingerprintDatasetError) as excinfo:
        read_interaction_profile(profile)
    message = str(excinfo.value)
    assert "hydrophobic" in message
    assert "DD-182" in message
    # Carries the evidence, not merely a verdict.
    assert "buried surface area" in message


@pytest.mark.parametrize("interaction_type", [
    "hydrophobic", "salt_bridge", "pi_cation", "metal_complex",
])
def test_an_angle_band_on_a_type_with_no_angle_is_refused(tmp_path, interaction_type):
    profile = _profile_with_bands(
        tmp_path, f"A,ASP123,{interaction_type},,>=120\n",
    )
    with pytest.raises(FingerprintDatasetError, match="records no angle"):
        read_interaction_profile(profile)


@pytest.mark.parametrize("interaction_type", [
    "hydrogen_bond", "water_bridge", "pi_stacking", "halogen_bond",
])
def test_an_angle_band_is_accepted_where_plip_records_one(tmp_path, interaction_type):
    profile = _profile_with_bands(
        tmp_path, f"A,ASP123,{interaction_type},,>=120\n",
    )
    assert read_interaction_profile(profile) == frozenset(
        {f"A:ASP123:{interaction_type}"}
    )


def test_a_band_beyond_plips_detection_ceiling_is_refused(tmp_path):
    """`>=5.0` on a hydrogen bond (ceiling 4.1 A) could never match -- it
    must fail loudly rather than score a silent zero forever."""
    profile = _profile_with_bands(tmp_path, "A,ASP123,hydrogen_bond,>=5.0,\n")
    with pytest.raises(FingerprintDatasetError) as excinfo:
        read_interaction_profile(profile)
    assert "detection ceiling" in str(excinfo.value)
    assert "4.1" in str(excinfo.value)


# --- the fingerprint carries them ---------------------------------------

def test_bands_reach_the_reference_fingerprint(tmp_path):
    profile = _profile_with_bands(
        tmp_path,
        "A,ASP123,hydrogen_bond,<=3.2,\n"
        "B,TRP286,pi_stacking,,\n",
    )
    reference = build_profile_fingerprint(profile)
    # Only the row that declared one appears.
    assert [key for key, _, _ in reference.constraints] == ["A:ASP123:hydrogen_bond"]
    assert reference.constraint_for("B:TRP286:pi_stacking") == (None, None)
    # Still hashable, like `geometry`.
    assert hash(reference) is not None


def test_a_presence_only_profile_declares_no_constraints(tmp_path):
    """The DD-205 path must stay byte-identical: an empty `constraints`
    tuple is what keeps the band-scoring branch from being entered."""
    profile = _write_profile(tmp_path)
    assert build_profile_fingerprint(profile).constraints == ()
    assert read_profile_constraints(profile) == ()


# --- scoring -------------------------------------------------------------

def test_a_band_excludes_a_candidate_that_forms_the_contact_too_far_away(tmp_path):
    """The point of the feature: forming the interaction is no longer
    sufficient if the author declared how close it has to be."""
    profile = _profile_with_bands(tmp_path, "A,ASP123,hydrogen_bond,<=3.2,\n")
    reference = build_profile_fingerprint(profile)

    close = _query(
        ["A:ASP123:hydrogen_bond"],
        [("A:ASP123:hydrogen_bond", 3.0, 160.0)],
    )
    far = _query(
        ["A:ASP123:hydrogen_bond"],
        [("A:ASP123:hydrogen_bond", 3.9, 160.0)],
    )
    assert curated_profile_coverage(close, reference) == 1.0
    assert curated_profile_coverage(far, reference) == 0.0


def test_the_best_of_several_measurements_satisfies_the_band(tmp_path):
    """Two hydrogen bonds to one residue collapse to a single feature key;
    the band is satisfied if ANY of them falls inside it (DD-179's rule)."""
    profile = _profile_with_bands(tmp_path, "A,ASP123,hydrogen_bond,<=3.2,\n")
    reference = build_profile_fingerprint(profile)

    query = _query(
        ["A:ASP123:hydrogen_bond"],
        [
            ("A:ASP123:hydrogen_bond", 3.9, 160.0),   # too far
            ("A:ASP123:hydrogen_bond", 3.0, 155.0),   # inside
        ],
    )
    assert curated_profile_coverage(query, reference) == 1.0


def test_a_missing_measurement_does_not_satisfy_a_band(tmp_path):
    profile = _profile_with_bands(tmp_path, "A,ASP123,hydrogen_bond,<=3.2,\n")
    reference = build_profile_fingerprint(profile)
    # Feature present, no geometry recorded at all.
    query = _query(["A:ASP123:hydrogen_bond"])
    assert curated_profile_coverage(query, reference) == 0.0


def test_a_distance_and_angle_band_must_both_hold_on_the_same_measurement(tmp_path):
    profile = _profile_with_bands(tmp_path, "A,ASP123,hydrogen_bond,<=3.2,>=140\n")
    reference = build_profile_fingerprint(profile)

    both = _query(["A:ASP123:hydrogen_bond"], [("A:ASP123:hydrogen_bond", 3.0, 150.0)])
    angle_fails = _query(["A:ASP123:hydrogen_bond"], [("A:ASP123:hydrogen_bond", 3.0, 120.0)])
    # Distance from one measurement, angle from another -- must NOT combine.
    split = _query(
        ["A:ASP123:hydrogen_bond"],
        [
            ("A:ASP123:hydrogen_bond", 3.0, 120.0),
            ("A:ASP123:hydrogen_bond", 3.9, 150.0),
        ],
    )
    assert curated_profile_coverage(both, reference) == 1.0
    assert curated_profile_coverage(angle_fails, reference) == 0.0
    assert curated_profile_coverage(split, reference) == 0.0


def test_unbanded_rows_still_count_on_presence_alone(tmp_path):
    """A mixed profile: the banded row is filtered, the plain row is not."""
    profile = _profile_with_bands(
        tmp_path,
        "A,ASP123,hydrogen_bond,<=3.2,\n"
        "B,TRP286,pi_stacking,,\n",
    )
    reference = build_profile_fingerprint(profile)
    query = _query(
        ["A:ASP123:hydrogen_bond", "B:TRP286:pi_stacking"],
        [("A:ASP123:hydrogen_bond", 3.9, 160.0)],   # band fails
    )
    # pi_stacking counts on presence; the hydrogen bond does not.
    assert curated_profile_coverage(query, reference) == 0.5


def test_the_denominator_is_the_declared_set_not_the_banded_subset(tmp_path):
    profile = _profile_with_bands(
        tmp_path,
        "A,ASP123,hydrogen_bond,<=3.2,\n"
        "B,TRP286,pi_stacking,,\n"
        "A,LYS45,salt_bridge,,\n",
    )
    reference = build_profile_fingerprint(profile)
    query = _query(
        ["A:ASP123:hydrogen_bond"],
        [("A:ASP123:hydrogen_bond", 3.0, 160.0)],
    )
    assert curated_profile_coverage(query, reference) == pytest.approx(1 / 3)


def test_the_shipped_template_still_parses_with_its_bands():
    template = (
        Path(__file__).parent.parent.parent
        / "src" / "dock2md" / "templates" / "interaction_profile.csv"
    )
    reference = build_profile_fingerprint(template)
    assert len(reference.features) == 5
    # The hydrophobic example row must stay unbanded -- a distance there
    # is refused, so a banded example would make the template unloadable.
    assert reference.constraint_for("_:PHE100:hydrophobic") == (None, None)


def test_a_band_changes_the_score_the_dd205_path_would_have_given(tmp_path):
    """The seed of DD-207's promotion gate.

    A candidate that FORMS the declared hydrogen bond but at 3.9 A scores a
    perfect 1.0 under DD-205's presence-only coverage. The same candidate
    against the same profile, with a `<=3.2` band declared, scores 0.0.
    That gap is the whole feature: without it a band could parse correctly
    and still change nothing.
    """
    from dock2md.retention import compute_retention

    plain = _write_profile(tmp_path, name="plain.csv", content=(
        "chain,residue,interaction_type\n"
        "A,ASP123,hydrogen_bond\n"
    ))
    banded = _profile_with_bands(tmp_path, "A,ASP123,hydrogen_bond,<=3.2,\n")

    query = _query(
        ["A:ASP123:hydrogen_bond"],
        [("A:ASP123:hydrogen_bond", 3.9, 160.0)],
    )

    presence_only = compute_retention(
        query, build_profile_fingerprint(plain), enforce_chemistry_basis=False,
    ).reference_retention_fraction
    with_band = curated_profile_coverage(query, build_profile_fingerprint(banded))

    assert presence_only == 1.0
    assert with_band == 0.0


def test_band_refusals_surface_at_config_load_not_at_scoring(tmp_path):
    """DD-206's placement rule: a config that can never be satisfied must
    fail when the config is READ, not after docking has already run."""
    bad = _profile_with_bands(tmp_path, "A,PHE100,hydrophobic,<=3.0,\n", name="bad.csv")
    with pytest.raises((WorkflowConfigError, FingerprintDatasetError)) as excinfo:
        _load(tmp_path, f"      reference_compound:\n        profile_csv: {bad}\n")
    assert "hydrophobic" in str(excinfo.value)


def test_bands_reach_the_reference_through_config_load(tmp_path):
    good = _profile_with_bands(
        tmp_path, "A,ASP123,hydrogen_bond,<=3.2,\n", name="good.csv",
    )
    config = _load(tmp_path, f"      reference_compound:\n        profile_csv: {good}\n")
    reference = config.reference_fingerprint
    assert is_curated_profile(reference)
    distance_band, _ = reference.constraint_for("A:ASP123:hydrogen_bond")
    assert distance_band is not None and distance_band.upper == 3.2



# ---------------------------------------------------------------------------
# Formatting invariance: the parser reads TEXT, never layout.
#
# The shipped template tells users their layout is free -- padding, blank
# lines, comments above or below the rows, row order, case. That promise is
# only worth making if it is pinned, so every layout below must produce the
# byte-identical parse of the same profile. If one of these ever diverges,
# the template's own instructions have become a lie.
# ---------------------------------------------------------------------------


_CANONICAL = (
    "chain,residue,interaction_type,distance,angle,comment\n"
    "A,ASP123,hydrogen_bond,<=3.2,,catalytic acid\n"
    "A,HIS57,hydrogen_bond,2.7-3.1,>=140,dyad\n"
    "B,TRP286,pi_stacking,<=5.5,,stacking\n"
    "_,PHE100,hydrophobic,,,pocket\n"
)

_LAYOUTS = {
    "padded_and_aligned": (
        "chain , residue , interaction_type , distance , angle , comment\n"
        "A     , ASP123  , hydrogen_bond    , <=3.2    ,       , catalytic acid\n"
        "A     , HIS57   , hydrogen_bond    , 2.7-3.1  , >=140 , dyad\n"
        "B     , TRP286  , pi_stacking      , <=5.5    ,       , stacking\n"
        "_     , PHE100  , hydrophobic      ,          ,       , pocket\n"
    ),
    "comments_above_only": (
        "# a banner\n# and another line\n" + _CANONICAL
    ),
    "comments_below_only": (
        _CANONICAL + "\n# trailing reference material\n# more of it\n"
    ),
    "comments_interleaved": (
        "# top\n"
        "chain,residue,interaction_type,distance,angle,comment\n"
        "# about the catalytic acid\n"
        "A,ASP123,hydrogen_bond,<=3.2,,catalytic acid\n"
        "A,HIS57,hydrogen_bond,2.7-3.1,>=140,dyad\n"
        "# ---- a decorative rule ----\n"
        "B,TRP286,pi_stacking,<=5.5,,stacking\n"
        "_,PHE100,hydrophobic,,,pocket\n"
        "# bottom\n"
    ),
    "blank_lines_everywhere": (
        "\n\nchain,residue,interaction_type,distance,angle,comment\n\n"
        "A,ASP123,hydrogen_bond,<=3.2,,catalytic acid\n\n\n"
        "A,HIS57,hydrogen_bond,2.7-3.1,>=140,dyad\n"
        "B,TRP286,pi_stacking,<=5.5,,stacking\n\n"
        "_,PHE100,hydrophobic,,,pocket\n\n\n"
    ),
    "rows_reordered": (
        "chain,residue,interaction_type,distance,angle,comment\n"
        "_,PHE100,hydrophobic,,,pocket\n"
        "B,TRP286,pi_stacking,<=5.5,,stacking\n"
        "A,HIS57,hydrogen_bond,2.7-3.1,>=140,dyad\n"
        "A,ASP123,hydrogen_bond,<=3.2,,catalytic acid\n"
    ),
    "mixed_case_types": (
        "CHAIN,Residue,Interaction_Type,Distance,Angle,Comment\n"
        "A,ASP123,Hydrogen_Bond,<=3.2,,catalytic acid\n"
        "A,HIS57,HYDROGEN_BOND,2.7-3.1,>=140,dyad\n"
        "B,TRP286,Pi_Stacking,<=5.5,,stacking\n"
        "_,PHE100,HydroPhobic,,,pocket\n"
    ),
    "everything_at_once": (
        "# =====================================\n"
        "#   A HEAVILY DECORATED PROFILE\n"
        "# =====================================\n"
        "\n"
        "CHAIN , Residue , Interaction_Type , Distance , Angle , Comment\n"
        "\n"
        "_     , PHE100  , HydroPhobic      ,          ,       , pocket\n"
        "# ------------------------------------\n"
        "B     , TRP286  , Pi_Stacking      , <=5.5    ,       , stacking\n"
        "\n"
        "A     , HIS57   , HYDROGEN_BOND    , 2.7-3.1  , >=140 , dyad\n"
        "A     , ASP123  , Hydrogen_Bond    , <=3.2    ,       , catalytic acid\n"
        "\n"
        "# -------------------------------------\n"
        "#   REFERENCE MATERIAL BELOW THE ROWS\n"
        "# -------------------------------------\n"
        "#   none of this may change the meaning\n"
    ),
}


def _parsed(tmp_path, text, name):
    path = tmp_path / f"{name}.csv"
    path.write_text(text)
    fingerprint = build_profile_fingerprint(path)
    return fingerprint.features, fingerprint.constraints


@pytest.mark.parametrize("layout", sorted(_LAYOUTS))
def test_reformatting_a_profile_cannot_change_its_meaning(tmp_path, layout):
    expected = _parsed(tmp_path, _CANONICAL, "canonical")
    assert _parsed(tmp_path, _LAYOUTS[layout], layout) == expected


def test_deleting_the_band_columns_returns_to_presence_only(tmp_path):
    """The template promises the columns can be DELETED, not just blanked."""
    without = (
        "chain,residue,interaction_type,comment\n"
        "A,ASP123,hydrogen_bond,catalytic acid\n"
        "B,TRP286,pi_stacking,stacking\n"
    )
    features, constraints = _parsed(tmp_path, without, "no_band_columns")
    assert features == frozenset({"A:ASP123:hydrogen_bond", "B:TRP286:pi_stacking"})
    assert constraints == ()


def test_the_shipped_template_puts_its_rows_before_its_documentation():
    """The configurable part must come first: a screenful of explanation
    above the data buries the thing the user actually edits."""
    template = (
        Path(__file__).parent.parent.parent
        / "src" / "dock2md" / "templates" / "interaction_profile.csv"
    )
    lines = template.read_text().splitlines()
    header = next(i for i, l in enumerate(lines) if l.strip().lower().startswith("chain"))
    first_data = next(
        i for i, l in enumerate(lines[header + 1:], start=header + 1)
        if l.strip() and not l.lstrip().startswith("#")
    )
    # The bulk of the commentary must sit BELOW the data, not above it.
    above = sum(1 for l in lines[:header] if l.lstrip().startswith("#"))
    below = sum(1 for l in lines[first_data:] if l.lstrip().startswith("#"))
    assert below > above * 3, (
        f"{above} comment lines above the rows vs {below} below -- the "
        "configurable part should come first."
    )


def test_the_feature_is_documented_where_users_look():
    """A capability nobody can find is a capability nobody uses.

    `profile_csv` and `profile-template` are discoverable only if the two
    user-facing documents carry them -- the design ledger does not count,
    since users do not read DESIGN_DECISIONS.md. Pinned so a future doc
    pass cannot quietly drop them.
    """
    repo = Path(__file__).parent.parent.parent

    usage = (repo / "docs" / "USAGE.md").read_text()
    assert "reference_compound.profile_csv" in usage
    assert "dock2md profile-template" in usage
    # The band grammar must be shown, not just named.
    assert "2.7-3.1" in usage and "<=3.2" in usage

    reference = (repo / "Dock2MD Command Reference.md").read_text()
    assert "profile-template" in reference
    # Present in the command table and the contents, not only buried in a
    # section -- being listed is what makes it findable.
    assert "| `profile-template` |" in reference
    assert "#9a-curated-interaction-profile--profile-template" in reference
