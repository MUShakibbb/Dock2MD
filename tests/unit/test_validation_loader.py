"""
test_validation_loader.py

DD-145: the loader's three rules, each asserted against a manifest
built to break it.

The rules are version compatibility (framework §18c), the fixture size
policy (§18), and integrity. All three exist because their absence
fails silently: a manifest read by the wrong reader, a trajectory that
crept in-repo, or a hash nobody checked all produce a validation run
that looks exactly like a correct one.

Every negative case is constructed in `tmp_path` rather than by editing
the committed corpus, so a test can express "a trajectory declared
in-repo" without one ever existing.
"""

from __future__ import annotations

import hashlib
import sys
from pathlib import Path

import pytest

yaml = pytest.importorskip("yaml")
pytest.importorskip("jsonschema")

REPO_ROOT = Path(__file__).resolve().parents[2]
VALIDATION = REPO_ROOT / "validation"
sys.path.insert(0, str(VALIDATION))

import loader  # noqa: E402


# ==========================================================
# Manifest construction helper
# ==========================================================


def _write_system(
    tmp_path: Path, *, assets: list[dict], system: str = "VAL-002",
    version: str = loader.ASSET_SCHEMA_VERSION, canonical_reference: dict | None = None,
) -> Path:
    directory = tmp_path / f"{system}_synthetic"
    directory.mkdir(parents=True, exist_ok=True)
    document: dict = {
        "asset_schema_version": version,
        "system": system,
        "assets": assets,
    }
    if canonical_reference is not None:
        document["canonical_reference"] = canonical_reference
    (directory / "assets.yaml").write_text(yaml.safe_dump(document, sort_keys=False))
    return directory


def _in_repo_asset(directory: Path, name: str, content: bytes, *, role: str = "receptor",
                   asset_id: str = "primary", fmt: str = "pdb") -> dict:
    (directory / name).parent.mkdir(parents=True, exist_ok=True)
    (directory / name).write_bytes(content)
    return {
        "id": asset_id,
        "role": role,
        "format": fmt,
        "sha256": hashlib.sha256(content).hexdigest(),
        "location": {"in_repo": {"path": name, "bytes": len(content)}},
    }


# ==========================================================
# The committed corpus loads
# ==========================================================


def test_val002_loads_and_verifies():
    manifest = loader.load_system("VAL-002")
    assert manifest.system == "VAL-002"
    #
    # An exact set, deliberately: adding an asset to a corpus system is
    # a change that should require a deliberate edit here rather than
    # slipping in under a subset assertion.
    #
    assert {a.id for a in manifest.assets} == {
        "receptor_cocrystal", "complex_generic", "docked_smina", "ligand_reference_ccd",
        "charmm_gui_package",
    }
    manifest.verify_all()


def test_val002_in_repo_assets_are_available_and_hash_correctly():
    manifest = loader.load_system("VAL-002")
    for asset_id in ("receptor_cocrystal", "ligand_reference_ccd"):
        asset = manifest.by_id(asset_id)
        assert asset.in_repo and asset.available
        assert loader.content_hash(asset.path) == asset.sha256


def test_val002_canonical_reference_is_resolved():
    reference = loader.load_system("VAL-002").canonical_reference
    assert reference.chemistry_asset == "ligand_reference_ccd"
    assert reference.structure_asset == "receptor_cocrystal"
    assert reference.ligand["resname"] == "JZ4"


def test_entry_point_lookup_maps_assets_to_consumers():
    manifest = loader.load_system("VAL-002")
    assert {a.id for a in manifest.for_entry_point("EP-2")} == {
        "receptor_cocrystal", "ligand_reference_ccd",
    }
    assert {a.id for a in manifest.for_entry_point("EP-5")} == {"charmm_gui_package"}


def test_unknown_system_and_unknown_asset_are_refused_by_name():
    with pytest.raises(loader.AssetError, match="VAL-999"):
        loader.load_system("VAL-999")
    with pytest.raises(loader.AssetError, match="nonexistent_asset"):
        loader.load_system("VAL-002").by_id("nonexistent_asset")


# ==========================================================
# Integrity
# ==========================================================


def test_hash_mismatch_is_refused(tmp_path):
    """
    Same size, different content -- so the size check cannot be what
    catches it, and the hash has to.
    """

    directory = tmp_path / "VAL-002_synthetic"
    directory.mkdir()
    asset = _in_repo_asset(directory, "x.pdb", b"original")
    (directory / "x.pdb").write_bytes(b"tampered")
    assert len(b"tampered") == len(b"original")
    _write_system(tmp_path, assets=[asset])

    with pytest.raises(loader.AssetError, match="failed integrity check"):
        loader.load_manifest(directory)


def test_declared_byte_count_is_checked_before_the_hash(tmp_path):
    """
    A wholesale replacement should be reported as a size difference,
    which names the problem, rather than as a hash mismatch, which only
    says the file is not the file.
    """

    directory = tmp_path / "VAL-002_synthetic"
    directory.mkdir()
    content = b"ATOM  \n"
    asset = _in_repo_asset(directory, "x.pdb", content)
    asset["location"]["in_repo"]["bytes"] = 999
    _write_system(tmp_path, assets=[asset])

    with pytest.raises(loader.AssetError, match=r"declares 999 bytes"):
        loader.load_manifest(directory)


def test_verify_can_be_deferred_but_defaults_to_on(tmp_path):
    directory = tmp_path / "VAL-002_synthetic"
    directory.mkdir()
    asset = _in_repo_asset(directory, "x.pdb", b"real")
    asset["sha256"] = "0" * 64
    _write_system(tmp_path, assets=[asset])

    manifest = loader.load_manifest(directory, verify=False)
    with pytest.raises(loader.AssetError, match="failed integrity check"):
        manifest.verify_all()


def test_directory_hash_is_order_independent_but_location_sensitive(tmp_path):
    """
    A package must hash the same however its files are enumerated, and
    differently when a file moves -- otherwise a rearranged package
    reads as intact.
    """

    first = tmp_path / "pkg1"
    (first / "sub").mkdir(parents=True)
    (first / "a.txt").write_text("a")
    (first / "sub" / "b.txt").write_text("b")

    second = tmp_path / "pkg2"
    (second / "sub").mkdir(parents=True)
    (second / "sub" / "b.txt").write_text("b")
    (second / "a.txt").write_text("a")

    assert loader.hash_directory(first) == loader.hash_directory(second)

    moved = tmp_path / "pkg3"
    moved.mkdir()
    (moved / "a.txt").write_text("a")
    (moved / "b.txt").write_text("b")
    assert loader.hash_directory(moved) != loader.hash_directory(first)


# ==========================================================
# The fixture size policy (framework §18)
# ==========================================================


def test_in_repo_asset_over_the_ceiling_is_refused(tmp_path):
    directory = tmp_path / "VAL-002_synthetic"
    directory.mkdir()
    content = b"x" * (loader.IN_REPO_BYTE_CEILING + 1)
    asset = _in_repo_asset(directory, "big.pdb", content)
    _write_system(tmp_path, assets=[asset])

    with pytest.raises(loader.AssetError, match="exceeds the .* in-repo ceiling"):
        loader.load_manifest(directory)


@pytest.mark.parametrize("role", sorted(loader.ROLES_REFUSED_IN_REPO))
def test_categorically_out_of_repo_roles_are_refused_in_repo_at_any_size(tmp_path, role):
    """
    The rule is about the role, not the byte count. A small trajectory
    is still a trajectory, and admitting one because it fits under the
    ceiling is how a repository stops being clonable a year later.
    """

    directory = tmp_path / f"VAL-002_{role}"
    directory.mkdir()
    asset = _in_repo_asset(directory, "tiny.bin", b"x", role=role, fmt="directory")
    assert asset["location"]["in_repo"]["bytes"] < loader.IN_REPO_BYTE_CEILING
    (directory / "assets.yaml").write_text(yaml.safe_dump({
        "asset_schema_version": loader.ASSET_SCHEMA_VERSION,
        "system": "VAL-002", "assets": [asset],
    }, sort_keys=False))

    with pytest.raises(loader.AssetError, match="may not live in-repo at any size"):
        loader.load_manifest(directory)


def test_the_same_roles_are_accepted_out_of_repo(tmp_path):
    """The policy relocates these assets; it does not forbid them."""

    directory = tmp_path / "VAL-002_synthetic"
    directory.mkdir()
    (directory / "assets.yaml").write_text(yaml.safe_dump({
        "asset_schema_version": loader.ASSET_SCHEMA_VERSION,
        "system": "VAL-002",
        "assets": [{
            "id": "traj", "role": "trajectory", "format": "xtc", "sha256": "a" * 64,
            "location": {"external": {"uri": "doi:10.0/x", "doi": "10.0/x", "bytes": 10 ** 9}},
        }],
    }, sort_keys=False))

    manifest = loader.load_manifest(directory)
    assert manifest.by_id("traj").in_repo is False


def test_in_repo_path_cannot_escape_the_system_directory(tmp_path):
    directory = tmp_path / "VAL-002_synthetic"
    directory.mkdir()
    (tmp_path / "outside.pdb").write_bytes(b"secret")
    (directory / "assets.yaml").write_text(yaml.safe_dump({
        "asset_schema_version": loader.ASSET_SCHEMA_VERSION,
        "system": "VAL-002",
        "assets": [{
            "id": "escapee", "role": "receptor", "format": "pdb", "sha256": "a" * 64,
            "location": {"in_repo": {"path": "sub/../../outside.pdb", "bytes": 6}},
        }],
    }, sort_keys=False))

    with pytest.raises(loader.AssetError):
        loader.load_manifest(directory)


# ==========================================================
# Version compatibility (framework §18c)
# ==========================================================


@pytest.mark.parametrize("declared", ["1.0.0", "1.0.9"])
def test_compatible_versions_are_accepted(declared):
    loader.check_schema_compatibility(declared, reader="1.0.0")


def test_an_older_minor_still_loads_under_a_newer_reader():
    """A minor bump is additive, so the reader understands every key."""

    loader.check_schema_compatibility("1.0.0", reader="1.3.0")


def test_a_newer_minor_is_refused():
    """
    It may carry keys this reader would silently ignore -- and an
    ignored key in an integrity manifest is the exact silent failure
    the version declaration exists to prevent.
    """

    with pytest.raises(loader.AssetError, match="newer than this reader"):
        loader.check_schema_compatibility("1.4.0", reader="1.0.0")


def test_a_different_major_is_refused_in_both_directions():
    with pytest.raises(loader.AssetError, match="Major versions differ"):
        loader.check_schema_compatibility("2.0.0", reader="1.0.0")
    with pytest.raises(loader.AssetError, match="Major versions differ"):
        loader.check_schema_compatibility("1.0.0", reader="2.0.0")


def test_a_malformed_version_is_refused_rather_than_guessed():
    with pytest.raises(loader.AssetError, match="MAJOR.MINOR.PATCH"):
        loader.check_schema_compatibility("1.0")


def test_manifest_with_an_incompatible_version_is_refused(tmp_path):
    directory = tmp_path / "VAL-002_synthetic"
    directory.mkdir()
    asset = _in_repo_asset(directory, "x.pdb", b"x")
    (directory / "assets.yaml").write_text(yaml.safe_dump({
        "asset_schema_version": "2.0.0", "system": "VAL-002", "assets": [asset],
    }, sort_keys=False))

    with pytest.raises(loader.AssetError, match="Major versions differ"):
        loader.load_manifest(directory)


# ==========================================================
# Out-of-repo resolution
# ==========================================================


def _external_manifest(directory: Path, *, doi: str | None, cache_name: str = "pkg") -> None:
    external: dict = {"uri": "doi:10.0/x", "cache_name": cache_name, "bytes": 1}
    if doi is not None:
        external["doi"] = doi
    directory.mkdir(parents=True, exist_ok=True)
    (directory / "assets.yaml").write_text(yaml.safe_dump({
        "asset_schema_version": loader.ASSET_SCHEMA_VERSION,
        "system": "VAL-002",
        "assets": [{
            "id": "pkg", "role": "charmm_gui_package", "format": "directory",
            "sha256": "a" * 64, "entry_points": ["EP-5"],
            "location": {"external": external},
        }],
    }, sort_keys=False))


def test_external_asset_without_a_cache_is_unavailable_not_an_error(tmp_path, monkeypatch):
    """
    A machine that has not fetched the archive must still be able to
    load the corpus -- otherwise every contributor needs the full
    dataset to run anything at all.
    """

    monkeypatch.delenv(loader.ASSET_CACHE_ENV_VAR, raising=False)
    directory = tmp_path / "VAL-002_synthetic"
    _external_manifest(directory, doi="10.0/x")

    asset = loader.load_manifest(directory).by_id("pkg")
    assert not asset.available
    assert "no local cache is configured" in asset.unavailable_reason


def test_external_asset_resolves_against_a_configured_cache(tmp_path, monkeypatch):
    monkeypatch.delenv(loader.ASSET_CACHE_ENV_VAR, raising=False)
    cache = tmp_path / "cache"
    (cache / "pkg").mkdir(parents=True)
    directory = tmp_path / "VAL-002_synthetic"
    _external_manifest(directory, doi="10.0/x")

    manifest = loader.load_manifest(directory, cache_root=cache, verify=False)
    asset = manifest.by_id("pkg")
    assert asset.available and asset.path == (cache / "pkg").resolve()


def test_the_cache_root_can_come_from_the_environment(tmp_path, monkeypatch):
    cache = tmp_path / "cache"
    (cache / "pkg").mkdir(parents=True)
    monkeypatch.setenv(loader.ASSET_CACHE_ENV_VAR, str(cache))
    directory = tmp_path / "VAL-002_synthetic"
    _external_manifest(directory, doi="10.0/x")

    assert loader.load_manifest(directory, verify=False).by_id("pkg").available


def test_a_missing_doi_warns_rather_than_failing(tmp_path, monkeypatch):
    """
    An asset cannot carry the DOI of an archive that does not exist
    yet. Requiring one now would make every out-of-repo asset unusable
    until the corpus is frozen; it becomes a release blocker at freeze
    time, which is when it is real.
    """

    monkeypatch.delenv(loader.ASSET_CACHE_ENV_VAR, raising=False)
    directory = tmp_path / "VAL-002_synthetic"
    _external_manifest(directory, doi=None)

    manifest = loader.load_manifest(directory)
    assert any("carries no DOI" in warning for warning in manifest.warnings)


def test_the_committed_corpus_warns_about_its_unarchived_package(monkeypatch):
    monkeypatch.delenv(loader.ASSET_CACHE_ENV_VAR, raising=False)
    manifest = loader.load_system("VAL-002")
    assert any("charmm_gui_package" in warning for warning in manifest.warnings)


# ==========================================================
# Structural refusals
# ==========================================================


def test_duplicate_asset_ids_are_refused(tmp_path):
    directory = tmp_path / "VAL-002_synthetic"
    directory.mkdir()
    first = _in_repo_asset(directory, "a.pdb", b"a", asset_id="dup")
    second = _in_repo_asset(directory, "b.pdb", b"b", asset_id="dup")
    (directory / "assets.yaml").write_text(yaml.safe_dump({
        "asset_schema_version": loader.ASSET_SCHEMA_VERSION,
        "system": "VAL-002", "assets": [first, second],
    }, sort_keys=False))

    with pytest.raises(loader.AssetError, match="Duplicate asset id"):
        loader.load_manifest(directory)


def test_canonical_reference_pointing_at_an_undeclared_asset_is_refused(tmp_path):
    """
    Caught at load, where the message can say so, rather than during a
    run as a confusing lookup failure.
    """

    directory = tmp_path / "VAL-002_synthetic"
    directory.mkdir()
    asset = _in_repo_asset(directory, "a.pdb", b"a", asset_id="present")
    (directory / "assets.yaml").write_text(yaml.safe_dump({
        "asset_schema_version": loader.ASSET_SCHEMA_VERSION,
        "system": "VAL-002", "assets": [asset],
        "canonical_reference": {
            "chemistry_asset": "absent", "structure_asset": "present",
        },
    }, sort_keys=False))

    with pytest.raises(loader.AssetError, match="names 'absent'"):
        loader.load_manifest(directory)


def test_a_manifest_declaring_the_wrong_system_is_refused(tmp_path):
    directory = tmp_path / "VAL-002_mislabelled"
    directory.mkdir()
    asset = _in_repo_asset(directory, "a.pdb", b"a")
    (directory / "assets.yaml").write_text(yaml.safe_dump({
        "asset_schema_version": loader.ASSET_SCHEMA_VERSION,
        "system": "VAL-003", "assets": [asset],
    }, sort_keys=False))

    with pytest.raises(loader.AssetError, match="declares system 'VAL-003'"):
        loader.load_system("VAL-002", systems_root=tmp_path)


def test_a_schema_invalid_manifest_is_refused_with_its_location(tmp_path):
    directory = tmp_path / "VAL-002_synthetic"
    directory.mkdir()
    (directory / "assets.yaml").write_text(yaml.safe_dump({
        "asset_schema_version": loader.ASSET_SCHEMA_VERSION,
        "system": "VAL-002",
        "assets": [{"id": "x", "role": "receptor", "format": "pdb"}],  # no sha256/location
    }, sort_keys=False))

    with pytest.raises(loader.AssetError, match="does not conform"):
        loader.load_manifest(directory)


# ==========================================================
# The registry stays the owner of system metadata
# ==========================================================


def test_corpus_entry_is_read_from_the_registry():
    entry = loader.corpus_entry("VAL-002")
    assert entry["id"] == "VAL-002"
    assert entry["assets"] == "systems/VAL-002_3HTB_JZ4"


def test_corpus_versions_reports_every_declared_version():
    versions = loader.corpus_versions()
    assert set(versions) == {
        "corpus_version", "schema_version", "taxonomy_version", "asset_schema_version",
    }


def test_the_asset_manifest_does_not_restate_corpus_metadata():
    """
    DD-132: one owner per fact. If a manifest carried a selection
    rationale or a challenge list, it could disagree with the registry
    and nothing would notice.
    """

    manifest = yaml.safe_load(
        (VALIDATION / "systems" / "VAL-002_3HTB_JZ4" / "assets.yaml").read_text()
    )
    forbidden = {
        "selection_rationale", "challenges", "pathways", "expected_outcomes",
        "support_status", "tier", "status", "regression_permanent",
    }
    assert not (forbidden & set(manifest))
