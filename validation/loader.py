"""
loader.py

DD-145: the single owner of "where are this system's bytes, and are
they the bytes we think they are".

`corpus.yaml` says what a system MEANS -- why it was admitted, which
challenges it carries, what its expected outcomes are. Stream B
(`phase1/`) consumes normalized in-memory records. Between those two
there was nothing: no statement of what files a system consists of, no
way to know a file is intact, no mapping from a file to the entry point
that consumes it. This module is that layer, and it is deliberately the
ONLY one -- an entry-point builder that opened a path of its own
choosing would put a second, unhashed, undeclared source of bytes into
a validation run whose entire value rests on knowing exactly what it
read.

Three rules live here and nowhere else (DD-132, one owner per rule):

* **Version compatibility.** A manifest declares the schema version it
  was authored against, and compatibility is decided by field, never
  inferred from a filename (framework §18c).
* **The fixture size policy.** Framework §18's 500 KB in-repo ceiling,
  and the three roles refused in-repo regardless of size.
* **Integrity.** Every asset carries a SHA-256, in-repo or external
  alike, and resolution verifies it.

This module imports nothing from `dock2md` and nothing from
`phase1/`. It is a leaf: it reads YAML and files and returns plain
objects. That is what lets it be the shared contract rather than one
more consumer with an opinion.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import hashlib
import json
import os
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Optional

VALIDATION_ROOT = Path(__file__).resolve().parent
SCHEMA_PATH = VALIDATION_ROOT / "schema" / "asset.schema.json"
CORPUS_PATH = VALIDATION_ROOT / "corpus.yaml"
SYSTEMS_ROOT = VALIDATION_ROOT / "systems"

#
# The version of asset.schema.json this reader implements. A manifest
# is accepted when its MAJOR equals this and its MINOR is no greater:
# a minor bump is additive, so an older manifest still loads, while a
# newer one may use keys this reader would silently ignore -- which is
# the failure §18c exists to prevent.
#
ASSET_SCHEMA_VERSION = "1.1.0"

#
# Framework §18: "Actual PDB inputs live in-repo only below 500 KB."
# One number, one place.
#
IN_REPO_BYTE_CEILING = 500 * 1024

#
# Framework §18 again, and the reason the rule is expressed as roles
# rather than as a size: trajectories, full topologies and CHARMM-GUI
# packages live outside the repository categorically. A small
# trajectory is still a trajectory, and admitting one because it
# happens to fit under the ceiling establishes exactly the precedent
# that makes a repository unclonable a year later.
#
ROLES_REFUSED_IN_REPO = frozenset({"trajectory", "topology", "charmm_gui_package"})

#
# Where out-of-repo assets are looked for. An environment variable
# rather than a corpus field, because the cache location is a property
# of the MACHINE running the validation, not of the corpus -- writing
# it into a committed manifest would make the manifest unusable on any
# other machine.
#
ASSET_CACHE_ENV_VAR = "DOCK2MD_VALIDATION_ASSET_CACHE"


class AssetError(Exception):
    """
    A manifest, or an asset within it, cannot be used as declared.

    Always raised rather than returned: a validation run that proceeds
    on bytes it could not verify produces evidence that means nothing,
    and "the file was different from what the manifest says" is never
    a recoverable condition.
    """


# ==========================================================
# Hashing
# ==========================================================


def _hash_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def hash_directory(root: Path) -> str:
    """
    Content hash of a directory: SHA-256 over its sorted per-file
    manifest, in `"<sha256>  <relative/posix/path>\\n"` lines.

    Defined here, once, because a directory asset's hash has no
    canonical meaning until someone picks one -- and two callers
    picking differently would produce two hashes for the same intact
    package, which reads as corruption. Paths are included, so moving a
    file within the package changes the hash; symlinks are skipped
    rather than followed, so a package cannot hash differently
    depending on what lives outside it.
    """

    lines = []
    for candidate in sorted(
        item for item in root.rglob("*") if item.is_file() and not item.is_symlink()
    ):
        lines.append(f"{_hash_file(candidate)}  {candidate.relative_to(root).as_posix()}\n")
    return hashlib.sha256("".join(lines).encode()).hexdigest()


def content_hash(path: Path) -> str:
    """SHA-256 of a file, or the directory manifest hash of a directory."""

    return hash_directory(path) if path.is_dir() else _hash_file(path)


# ==========================================================
# Version compatibility
# ==========================================================


def _parse_version(text: str, *, what: str) -> tuple[int, int, int]:
    parts = str(text).split(".")
    if len(parts) != 3 or not all(part.isdigit() for part in parts):
        raise AssetError(f"{what} is not a MAJOR.MINOR.PATCH version: {text!r}")
    major, minor, patch = (int(part) for part in parts)
    return major, minor, patch


def check_schema_compatibility(declared: str, *, reader: str = ASSET_SCHEMA_VERSION) -> None:
    """
    Framework §18c, applied to the asset schema.

    Accepts a manifest whose MAJOR matches the reader's and whose MINOR
    is no greater. The asymmetry is the point: a minor bump is
    additive, so this reader understands every key an older manifest
    can contain, but a NEWER manifest may carry keys this reader would
    ignore without noticing -- and an ignored key in an integrity
    manifest is precisely the silent failure the version declaration
    exists to make impossible.
    """

    declared_major, declared_minor, _ = _parse_version(
        declared, what="asset_schema_version",
    )
    reader_major, reader_minor, _ = _parse_version(reader, what="reader schema version")

    if declared_major != reader_major:
        raise AssetError(
            f"Asset manifest declares asset_schema_version {declared}, but this reader "
            f"implements {reader}. Major versions differ, so the manifest's meaning is "
            "not guaranteed to survive being read here. Regenerate the manifest against "
            "the current schema, or use a reader of the matching major version."
        )
    if declared_minor > reader_minor:
        raise AssetError(
            f"Asset manifest declares asset_schema_version {declared}, which is newer "
            f"than this reader's {reader}. It may use fields this reader would silently "
            "ignore; refusing rather than reading it partially."
        )


# ==========================================================
# Records
# ==========================================================


@dataclass(frozen=True)
class Asset:
    """
    One declared file (or package) belonging to a system.

    `path` is where it should be; `available` says whether it is
    actually there. The two are separate because an out-of-repo asset
    is legitimately absent on a machine that has not fetched it, and
    that is a reason to SKIP the entry points needing it -- with the
    reason recorded -- not a reason for the run to fail. A run that
    crashed on a missing trajectory would make the whole corpus
    unusable to anyone without the full archive.
    """

    id: str
    role: str
    format: str
    sha256: str
    in_repo: bool
    path: Optional[Path]
    declared_bytes: Optional[int]
    entry_points: tuple[str, ...] = ()
    provenance: dict[str, Any] = field(default_factory=dict)
    doi: Optional[str] = None
    uri: Optional[str] = None
    notes: Optional[str] = None
    unavailable_reason: Optional[str] = None

    @property
    def available(self) -> bool:
        return self.unavailable_reason is None

    def verify(self) -> None:
        """
        Confirm the bytes on disk are the bytes the manifest declares.

        Size is checked before content, deliberately: when a file has
        been replaced wholesale, "declared 165078 bytes, found 111706"
        names the problem, where a hash mismatch would only say the
        file is not the file.
        """

        if not self.available:
            raise AssetError(
                f"Asset '{self.id}' cannot be verified: {self.unavailable_reason}"
            )

        assert self.path is not None  # guaranteed by `available`

        if self.declared_bytes is not None and not self.path.is_dir():
            actual_bytes = self.path.stat().st_size
            if actual_bytes != self.declared_bytes:
                raise AssetError(
                    f"Asset '{self.id}' declares {self.declared_bytes} bytes but "
                    f"{self.path} is {actual_bytes} bytes."
                )

        actual = content_hash(self.path)
        if actual != self.sha256:
            raise AssetError(
                f"Asset '{self.id}' failed integrity check.\n"
                f"  declared: {self.sha256}\n"
                f"  actual:   {actual}\n"
                f"  path:     {self.path}\n"
                "The corpus records a specific set of bytes; validating different ones "
                "would produce evidence about an unknown input."
            )


@dataclass(frozen=True)
class CanonicalReference:
    """
    Which assets supply the ground truth, and the deposited identity of
    the reference ligand.

    `ligand` is carried here rather than looked up later because the
    reference must not consult Dock2MD's ligand detection -- that
    detector is one of the things a branch exercises, and a reference
    that moved with it would agree for the wrong reason.
    """

    chemistry_asset: str
    structure_asset: str
    ligand: Optional[dict[str, Any]] = None


@dataclass(frozen=True)
class AssetManifest:
    """One system's declared bytes, resolved against a machine."""

    system: str
    asset_schema_version: str
    directory: Path
    assets: tuple[Asset, ...]
    canonical_reference: Optional[CanonicalReference] = None
    #
    # The `--ligand-resname` a real user would need for this system, or
    # None when automatic detection resolves it unaided. Carried on the
    # manifest rather than passed per builder, because it is a property
    # of the input rather than of any one entry point -- every branch
    # that has to name the ligand needs the same answer.
    #
    ligand_selector: Optional[str] = None
    warnings: tuple[str, ...] = ()

    def by_id(self, asset_id: str) -> Asset:
        for asset in self.assets:
            if asset.id == asset_id:
                return asset
        known = ", ".join(sorted(item.id for item in self.assets)) or "(none)"
        raise AssetError(
            f"'{self.system}' declares no asset with id '{asset_id}'. Declared: {known}."
        )

    def for_entry_point(self, entry_point: str) -> tuple[Asset, ...]:
        """Every asset that names `entry_point` as a consumer."""

        return tuple(a for a in self.assets if entry_point in a.entry_points)

    def missing_for_entry_point(self, entry_point: str) -> tuple[Asset, ...]:
        return tuple(a for a in self.for_entry_point(entry_point) if not a.available)

    def verify_all(self) -> None:
        """Verify every available asset. Unavailable ones are skipped, not failed."""

        for asset in self.assets:
            if asset.available:
                asset.verify()


# ==========================================================
# Policy
# ==========================================================


def _policy_violations(role: str, in_repo: bool, declared_bytes: Optional[int]) -> list[str]:
    """
    Framework §18, in one function so the two rules cannot be applied
    in one place and forgotten in another.

    Violations are errors rather than warnings. The policy exists to
    keep the repository clonable, and a warning that everyone learns to
    scroll past enforces nothing.
    """

    violations: list[str] = []
    if not in_repo:
        return violations

    if role in ROLES_REFUSED_IN_REPO:
        violations.append(
            f"role '{role}' may not live in-repo at any size (framework §18): "
            "trajectories, full topologies and CHARMM-GUI packages are out-of-repo "
            "categorically, with a manifest and a DOI"
        )
    if declared_bytes is not None and declared_bytes > IN_REPO_BYTE_CEILING:
        violations.append(
            f"{declared_bytes} bytes exceeds the {IN_REPO_BYTE_CEILING}-byte in-repo "
            "ceiling (framework §18); move it out-of-repo with a manifest and a DOI"
        )
    return violations


# ==========================================================
# Loading
# ==========================================================


def _load_yaml(path: Path) -> dict:
    import yaml

    if not path.exists():
        raise AssetError(f"No such file: {path}")
    with path.open() as handle:
        return yaml.safe_load(handle) or {}


def validate_against_schema(document: dict, schema_path: Path = SCHEMA_PATH) -> None:
    """
    Structural validation against the JSON Schema.

    `jsonschema` is an optional dependency (`pip install dock2md[validation]`),
    and its absence is refused rather than skipped: a manifest that was
    never checked against the schema is indistinguishable from one that
    passed, and silently downgrading the check would make every
    downstream guarantee conditional on an import nobody sees fail.
    """

    try:
        import jsonschema
    except ImportError as exc:  # pragma: no cover - environment-dependent
        raise AssetError(
            "jsonschema is required to validate asset manifests. "
            "Install it with `pip install dock2md[validation]`."
        ) from exc

    schema = json.loads(schema_path.read_text())
    try:
        jsonschema.validate(document, schema)
    except jsonschema.ValidationError as exc:
        location = "/".join(str(part) for part in exc.absolute_path) or "(document root)"
        raise AssetError(
            f"Asset manifest does not conform to {schema_path.name} at {location}: "
            f"{exc.message}"
        ) from exc


def asset_cache_root(explicit: Optional[Path] = None) -> Optional[Path]:
    """The local cache for out-of-repo assets, or None when unconfigured."""

    if explicit is not None:
        return Path(explicit)
    raw = os.environ.get(ASSET_CACHE_ENV_VAR)
    return Path(raw) if raw else None


def _build_asset(
    entry: dict, *, system_dir: Path, cache_root: Optional[Path], warnings: list[str],
) -> Asset:
    location = entry["location"]
    in_repo = "in_repo" in location

    if in_repo:
        body = location["in_repo"]
        declared_bytes = body["bytes"]
        path: Optional[Path] = (system_dir / body["path"]).resolve()
        doi = uri = None
        #
        # Containment is enforced here rather than left to the schema's
        # path pattern. A pattern is a spelling rule and can be worked
        # around; what actually matters is that a manifest cannot reach
        # outside its own system directory and pull in bytes the corpus
        # does not own -- which would make an asset's hash a statement
        # about a file nobody committed.
        #
        if not path.is_relative_to(system_dir):
            raise AssetError(
                f"Asset '{entry['id']}' resolves to {path}, outside its system directory "
                f"{system_dir}. An in-repo asset must live within the system it belongs to."
            )
        unavailable = None if path.exists() else f"declared in-repo path is missing: {path}"
    else:
        body = location["external"]
        declared_bytes = body.get("bytes")
        doi = body.get("doi")
        uri = body.get("uri")
        cache_name = body.get("cache_name", entry["id"])
        if cache_root is None:
            path, unavailable = None, (
                f"out-of-repo asset, and no local cache is configured "
                f"(set {ASSET_CACHE_ENV_VAR})"
            )
        else:
            path = (cache_root / cache_name).resolve()
            unavailable = (
                None if path.exists()
                else f"out-of-repo asset not present in the cache at {path}"
            )
        if not doi:
            #
            # A warning rather than an error: an asset cannot carry the
            # DOI of an archive that does not exist yet, and requiring
            # one now would make every out-of-repo asset unusable until
            # the corpus is frozen. It becomes a release blocker at
            # freeze time (framework §19), which is when it is real.
            #
            warnings.append(
                f"asset '{entry['id']}' is out-of-repo and carries no DOI; framework §18 "
                "requires one before the corpus version that includes it is frozen"
            )

    violations = _policy_violations(entry["role"], in_repo, declared_bytes)
    if violations:
        raise AssetError(
            f"Asset '{entry['id']}' violates the fixture size policy: "
            + "; ".join(violations)
        )

    return Asset(
        id=entry["id"],
        role=entry["role"],
        format=entry["format"],
        sha256=entry["sha256"],
        in_repo=in_repo,
        path=path,
        declared_bytes=declared_bytes,
        entry_points=tuple(entry.get("entry_points", ())),
        provenance=dict(entry.get("provenance", {})),
        doi=doi,
        uri=uri,
        notes=entry.get("notes"),
        unavailable_reason=unavailable,
    )


def load_manifest(
    system_dir: Path,
    *,
    cache_root: Optional[Path] = None,
    verify: bool = True,
) -> AssetManifest:
    """
    Load, schema-check, version-check and resolve one system's asset
    manifest.

    `verify=True` is the default because the cost of hashing a corpus
    system is trivial next to the cost of publishing a result derived
    from the wrong bytes. It exists as a switch only so a test can
    construct a deliberately-corrupt manifest and assert that
    verification catches it.
    """

    system_dir = Path(system_dir).resolve()
    document = _load_yaml(system_dir / "assets.yaml")

    validate_against_schema(document)
    check_schema_compatibility(document["asset_schema_version"])

    warnings: list[str] = []
    assets = tuple(
        _build_asset(entry, system_dir=system_dir, cache_root=asset_cache_root(cache_root),
                     warnings=warnings)
        for entry in document["assets"]
    )

    seen: set[str] = set()
    for asset in assets:
        if asset.id in seen:
            raise AssetError(f"Duplicate asset id '{asset.id}' in {system_dir.name}.")
        seen.add(asset.id)

    reference = None
    raw_reference = document.get("canonical_reference")
    if raw_reference is not None:
        reference = CanonicalReference(
            chemistry_asset=raw_reference["chemistry_asset"],
            structure_asset=raw_reference["structure_asset"],
            ligand=raw_reference.get("ligand"),
        )
        #
        # Checked here rather than by the schema, which can require a
        # string but not that the string names something. A reference
        # pointing at an undeclared asset would fail much later, during
        # a run, as a confusing lookup error.
        #
        for role_name, asset_id in (
            ("chemistry_asset", reference.chemistry_asset),
            ("structure_asset", reference.structure_asset),
        ):
            if asset_id not in seen:
                raise AssetError(
                    f"canonical_reference.{role_name} names '{asset_id}', which "
                    f"{document['system']} does not declare."
                )

    manifest = AssetManifest(
        system=document["system"],
        asset_schema_version=document["asset_schema_version"],
        directory=system_dir,
        assets=assets,
        canonical_reference=reference,
        ligand_selector=document.get("ligand_selector"),
        warnings=tuple(warnings),
    )

    if verify:
        manifest.verify_all()
    return manifest


def load_system(
    system_id: str,
    *,
    systems_root: Path = SYSTEMS_ROOT,
    cache_root: Optional[Path] = None,
    verify: bool = True,
) -> AssetManifest:
    """
    Load a system's manifest by corpus id (e.g. `"VAL-002"`).

    The directory is found by ID PREFIX rather than by an exact name,
    so the human-readable suffix (`VAL-002_3HTB_JZ4`) stays free to
    describe the system without becoming a second identifier that has
    to agree with `corpus.yaml`.
    """

    systems_root = Path(systems_root)
    matches = sorted(
        item for item in systems_root.glob(f"{system_id}*") if item.is_dir()
    )
    if not matches:
        raise AssetError(
            f"No asset directory for '{system_id}' under {systems_root}. A corpus entry "
            "may legitimately have no assets yet; this function is for the ones that do."
        )
    if len(matches) > 1:
        names = ", ".join(item.name for item in matches)
        raise AssetError(f"'{system_id}' matches more than one directory: {names}.")

    manifest = load_manifest(matches[0], cache_root=cache_root, verify=verify)
    if manifest.system != system_id:
        raise AssetError(
            f"{matches[0].name}/assets.yaml declares system '{manifest.system}', but it "
            f"was loaded as '{system_id}'."
        )
    return manifest


def corpus_entry(system_id: str, corpus_path: Path = CORPUS_PATH) -> dict:
    """
    The `corpus.yaml` entry for a system.

    The registry stays the single owner of system metadata: an asset
    manifest never restates a selection rationale, a challenge tag or
    an expected outcome, so there is nothing here that can disagree
    with the corpus (DD-132).
    """

    corpus = _load_yaml(corpus_path)
    for entry in corpus.get("systems", ()):
        if entry.get("id") == system_id:
            return entry
    raise AssetError(f"'{system_id}' is not a system in {corpus_path.name}.")


def corpus_versions(corpus_path: Path = CORPUS_PATH) -> dict[str, str]:
    """
    The version fields `corpus.yaml` declares, for a report to record
    (framework §18c). Every report must be able to say which corpus,
    schema and taxonomy versions its numbers mean something against.
    """

    corpus = _load_yaml(corpus_path)
    return {
        key: str(corpus[key])
        for key in (
            "corpus_version", "schema_version", "taxonomy_version",
            "asset_schema_version",
        )
        if key in corpus
    }
