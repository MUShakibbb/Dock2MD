"""
test_validation_asset_schema.py

DD-145: the asset schema, and its agreement with the two machine-readable
artifacts that already existed.

These tests guard the contract itself rather than any behaviour: that
the schema is well-formed, that the one materialized system conforms to
it, that `corpus.yaml` and the schemas agree about which versions they
were authored against (framework §18c), and that adding `assets` to
`system.schema.json` did not invalidate a single existing corpus entry.

The last one matters most. A schema edit that quietly broke an existing
entry would not fail anywhere until someone tried to load it.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

yaml = pytest.importorskip("yaml")
jsonschema = pytest.importorskip("jsonschema")

REPO_ROOT = Path(__file__).resolve().parents[2]
VALIDATION = REPO_ROOT / "validation"
ASSET_SCHEMA = VALIDATION / "schema" / "asset.schema.json"
SYSTEM_SCHEMA = VALIDATION / "schema" / "system.schema.json"
CORPUS = VALIDATION / "corpus.yaml"


def _json(path: Path) -> dict:
    return json.loads(path.read_text())


def _yaml(path: Path) -> dict:
    return yaml.safe_load(path.read_text())


# ==========================================================
# The schema itself
# ==========================================================


def test_asset_schema_is_a_valid_json_schema():
    schema = _json(ASSET_SCHEMA)
    jsonschema.Draft202012Validator.check_schema(schema)


def test_asset_schema_declares_its_own_version():
    """
    1.1.0 added the optional `ligand_selector` (DD-145, VAL-004). An
    additive change, so manifests still declaring 1.0.0 keep loading --
    which the loader's minor-version rule is what actually enforces.
    """

    assert _json(ASSET_SCHEMA)["schema_version"] == "1.1.0"


def test_location_is_exactly_one_of_in_repo_or_external():
    """
    The size policy is only mechanical if a location cannot be both or
    neither -- an asset with both would satisfy the in-repo ceiling and
    the out-of-repo DOI rule simultaneously, which is how a policy stops
    meaning anything.
    """

    schema = _json(ASSET_SCHEMA)
    location = schema["properties"]["assets"]["items"]["properties"]["location"]
    assert location["oneOf"] == [{"required": ["in_repo"]}, {"required": ["external"]}]


def test_sha256_is_required_for_every_asset_regardless_of_location():
    """Integrity is not conditional on where a file lives."""

    item = _json(ASSET_SCHEMA)["properties"]["assets"]["items"]
    assert "sha256" in item["required"]


@pytest.mark.parametrize("bad_path", ["../outside.pdb", "/etc/passwd", "a/../../b.pdb"])
def test_in_repo_path_pattern_rejects_escaping_paths(bad_path):
    schema = _json(ASSET_SCHEMA)
    pattern_schema = (
        schema["properties"]["assets"]["items"]["properties"]["location"]
        ["properties"]["in_repo"]["properties"]["path"]
    )
    with pytest.raises(jsonschema.ValidationError):
        jsonschema.validate(bad_path, pattern_schema)


# ==========================================================
# The materialized system
# ==========================================================


def test_val002_manifest_conforms_to_the_asset_schema():
    manifest = _yaml(VALIDATION / "systems" / "VAL-002_3HTB_JZ4" / "assets.yaml")
    jsonschema.validate(manifest, _json(ASSET_SCHEMA))


def test_val002_canonical_reference_names_declared_assets():
    manifest = _yaml(VALIDATION / "systems" / "VAL-002_3HTB_JZ4" / "assets.yaml")
    declared = {asset["id"] for asset in manifest["assets"]}
    reference = manifest["canonical_reference"]
    assert reference["chemistry_asset"] in declared
    assert reference["structure_asset"] in declared


def test_val002_declares_a_fully_qualified_reference_ligand():
    """
    Chain, resname and resnum together. Selecting the reference ligand
    by residue name alone would merge two copies in different chains
    into one pose, and the resulting atom-count mismatch would be
    blamed on the branch rather than on the selection.
    """

    manifest = _yaml(VALIDATION / "systems" / "VAL-002_3HTB_JZ4" / "assets.yaml")
    ligand = manifest["canonical_reference"]["ligand"]
    assert set(ligand) >= {"chain", "resname", "resnum"}


# ==========================================================
# Cross-artifact version agreement (framework §18c)
# ==========================================================


def test_corpus_declares_the_asset_schema_and_its_version():
    corpus = _yaml(CORPUS)
    assert corpus["asset_schema"] == "schema/asset.schema.json"
    assert corpus["asset_schema_version"] == _json(ASSET_SCHEMA)["schema_version"]


def test_corpus_declares_the_system_schema_version_it_was_authored_against():
    """
    `assets` is a schema-1.1.0 key, `evidence` a schema-1.2.0 one. A
    corpus still claiming 1.0.0 while using either is exactly the drift
    the version declaration exists to make visible -- and 1.2.0 exists
    because the drift ran the other way for a while: five entries
    carried `evidence` against a schema that forbade it (EV-LIMIT-048).
    """

    assert _yaml(CORPUS)["schema_version"] == _json(SYSTEM_SCHEMA)["schema_version"]


def test_loader_and_schema_agree_on_the_asset_schema_version():
    import sys

    sys.path.insert(0, str(VALIDATION))
    import loader

    assert loader.ASSET_SCHEMA_VERSION == _json(ASSET_SCHEMA)["schema_version"]


# ==========================================================
# The system schema, after DD-145's additive edit
# ==========================================================


def test_system_schema_gained_assets_as_a_pointer_not_an_inline_list():
    """
    corpus.yaml owns what a system means; asset.schema.json owns where
    its bytes are. Inlining the asset list here would create a second
    record of the same facts, free to drift from the manifest (DD-132).
    """

    assets = _json(SYSTEM_SCHEMA)["properties"]["assets"]
    assert assets["type"] == "string"


def test_every_corpus_entry_still_validates_against_the_system_schema():
    schema = _json(SYSTEM_SCHEMA)
    corpus = _yaml(CORPUS)
    for entry in corpus["systems"]:
        jsonschema.validate(entry, schema)


def test_every_declared_assets_pointer_resolves_to_a_matching_manifest():
    """
    The pointer and the manifest must agree about which system they
    describe, or a corpus entry could point at another system's bytes.
    """

    corpus = _yaml(CORPUS)
    pointed = [e for e in corpus["systems"] if "assets" in e]
    assert pointed, "DD-145 materializes VAL-002; if that changed, this test must too"

    for entry in pointed:
        directory = VALIDATION / entry["assets"]
        assert directory.is_dir(), f"{entry['id']} points at a missing {directory}"
        manifest = _yaml(directory / "assets.yaml")
        assert manifest["system"] == entry["id"]
