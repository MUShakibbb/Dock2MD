"""
docking_engine_adapter.py

The docking-engine adapter boundary: everything genuinely specific to
ONE docking engine's OUTPUT FORMAT (result discovery, identity
resolution, score scanning, pose parsing) lives behind one small
`DockingEngineAdapter` protocol. Everything downstream of a parsed
`DockingPose` is already engine-neutral (see the multi-engine
architecture audit) and must never import this module.

Kept as ONE small protocol, not a separate public protocol per engine:
a per-engine ABC would be justified only once an engine needs its OWN
set of operations, and at the time this was written only Vina was
implemented -- so one Protocol with four single-conformer ABCs would
have been speculative public surface with no second implementation to
justify it.

That reasoning has since been settled by measurement rather than
argument: the module now carries eight conformers (Vina, RDock, Smina,
Gnina, Glide, AutoDock4, Gold, GenericPose) behind that ONE protocol,
and every one of them reuses the concrete parsing helpers this module
calls internally (`DockingPoseParser`'s ATOM/HETATM logic,
`CompoundIdentity`, `discover_pdbqt_files`) rather than needing those
helpers to be public protocols themselves. The single protocol is
therefore no longer a provisional shape -- it is the shape eight real
engines converged on.

(DD-289: this paragraph previously still read "only one engine (Vina)
is implemented" and speculated about Smina as a *future* engine. Both
were stale by eight adapters. The rot is the same class
`tests/unit/test_template_off_blocks.py` exists to catch -- a shipped
claim about the code that outlived the code -- one layer up, in prose.)

This is deliberately NOT a docking-execution ("run Vina/Smina/...")
layer -- executing docking software is the separate `DockingRunner`
concern (`docking_runner.py` and the per-engine `*_runner.py` modules).
This module only reads and normalizes EXISTING docking output.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

from pathlib import Path
from typing import Optional, Protocol

from .autodock4_parser import (
    discover_autodock4_files,
    identify_autodock4_file,
    parse_autodock4_pose,
    scan_autodock4_scores,
)
from .docking_scores import DockingScoreRecord, ScoreScanFailure, scan_pdbqt_scores
from .generic_parser import (
    discover_generic_files,
    identify_generic_file,
    parse_generic_pose,
    scan_generic_scores,
)
from .gnina_parser import (
    DEFAULT_GNINA_PRIMARY_SCORE,
    discover_gnina_files,
    identify_gnina_file,
    parse_gnina_pose,
    scan_gnina_scores,
)
from .gold_parser import (
    discover_gold_files,
    identify_gold_file,
    parse_gold_pose,
    scan_gold_scores,
)
from .glide_parser import (
    discover_glide_entries,
    identify_glide_entry,
    parse_glide_pose,
    scan_glide_scores,
)
from .models import DockingPose, DockingUnit
from .parser import CompoundIdentity, DockingPoseParser, discover_pdbqt_files
from .rdock_parser import (
    discover_rdock_files,
    identify_rdock_file,
    parse_rdock_pose,
    scan_rdock_scores,
)
from .smina_parser import (
    discover_smina_files,
    identify_smina_file,
    parse_smina_pose,
    scan_smina_scores,
)


def _as_unit(value: Path | DockingUnit) -> DockingUnit:
    """
    Normalizes a bare `Path` into a `DockingUnit` (`entry_index=None`)
    -- every concrete adapter's `identify`/`scan_scores`/`parse_pose`
    accepts either, so a caller holding a plain `Path` for a file-
    backed engine (every existing direct caller/test predating
    `DockingUnit`) keeps working unchanged, matching the same
    tolerant-input pattern `StructureLoader.load` already uses.
    """

    return value if isinstance(value, DockingUnit) else DockingUnit(path=value)


def _as_units(values: list[Path | DockingUnit]) -> list[DockingUnit]:
    return [_as_unit(v) for v in values]


class DockingEngineAdapter(Protocol):
    """
    The one seam a docking engine must implement to plug into Dock2MD's
    discovery/identity/score-selection/pose-parsing pipeline.

    Every method operates on `DockingUnit` (a `path` plus an optional
    `entry_index`), not a bare `Path` -- see `models.DockingUnit` for
    the full rationale. For file-backed adapters (Vina/rDock/rxDock/
    Smina/GNINA/AutoDock4/GOLD/GenericPose), `entry_index` is always
    `None` and each unit's `path` is a real, distinct file, exactly
    matching this protocol's behavior before `DockingUnit` was
    introduced. A container-backed adapter (`GlideEngineAdapter`, whose
    `_pv.maegz` pose-viewer output holds many compounds in one physical
    file -- confirmed on a real ~490,000-entry production file) returns
    many units sharing one `path`, distinguished by `entry_index`.

    Contract per method:

    * `discover(path)` -- input: a docking-result directory. Output: a
      deterministically ordered list of `DockingUnit`s, one per
      COMPOUND this engine's output format recognizes under that
      directory (never one per pose -- poses of one compound are
      addressed via `parse_pose`'s separate pose index, exactly as
      today). Never raises for an empty/no-match directory (returns
      `[]`); must never silently include a unit this engine cannot
      actually parse.
    * `identify(unit)` -- input: one `DockingUnit`. Output: a compound
      identity string. Pure, total, no file I/O for a file-backed
      adapter whose identity is filename-only (Vina/Smina); an adapter
      whose identity is embedded in the file itself (rDock/rxDock's
      molecule title/`Name` property, or a container-backed adapter's
      per-entry title) legitimately reads the file here.
    * `scan_scores(units)` -- input: `DockingUnit`s. Output:
      `(records, failures)` with per-unit fault isolation -- one
      malformed unit is reported as a `ScoreScanFailure`, never raised
      out of the whole batch. Every returned record's `score` carries
      this engine's authoritative `engine`/`direction`/`units`.
    * `parse_pose(unit, pose_index)` -- input: one `DockingUnit` and a
      1-based pose index. Output: a fully normalized `DockingPose`.
      Raises for a missing/malformed pose. Pose-index semantics are
      engine-specific and must be documented by each adapter: Vina's
      `pose_index` is the file's own `MODEL` number; rDock/rxDock's is
      a RANK assigned after deterministic score-sorting (raw record
      order is proven not to be rank order for that format -- see
      `rdock_parser.py`), never raw record position.

    `provides_native_chemistry` is an explicit protocol attribute:
    `True` only for an adapter whose native pose format has been
    empirically validated (on at least one real system or fixture) as a
    trustworthy chemistry source in its own right (see
    `DockingPose.chemistry`) -- `False` for every adapter (like Vina)
    whose raw pose format carries no bond-order information at all and
    therefore always requires a separate reference ligand.

    `container_backed` is `True` only for an adapter whose `-d` input
    is ALWAYS a multi-compound container even when it is a single
    physical file (currently only `GlideEngineAdapter` -- see DD-037)
    -- it exists so `InteractionsEngine.run()`'s single-file-vs-
    directory dispatch can route a single container FILE through the
    same discovery/batch path a directory already uses, instead of
    the single-compound path every file-backed engine's single file
    correctly uses. `False` (unchanged) for every file-backed adapter.

    `identity_shared_across_units` is `True` only for an adapter whose
    real output shape is the MIRROR IMAGE of every other adapter here:
    one compound's poses are separate physical files/units, rather
    than one file/unit holding every pose (currently only
    `GoldEngineAdapter` -- see DD-096). Every other adapter's identity
    is meant to be unique per discovered unit -- two DISTINCT units
    resolving to the same identity is a real naming collision there
    (`check_no_duplicate_docking_identities` exists to catch exactly
    that). For GOLD, many distinct units sharing one identity is the
    NORMAL, EXPECTED multi-pose case (mirroring "multiple poses inside
    one file" for every other engine) -- `False` (unchanged) for every
    other adapter.
    """

    engine_name: str
    provides_native_chemistry: bool
    container_backed: bool
    identity_shared_across_units: bool

    def discover(self, path: Path) -> list[DockingUnit]: ...

    def identify(self, unit: DockingUnit) -> str: ...

    def scan_scores(
        self, units: list[DockingUnit],
    ) -> tuple[list[DockingScoreRecord], list[ScoreScanFailure]]: ...

    def parse_pose(self, unit: DockingUnit, pose: int) -> DockingPose: ...


class VinaEngineAdapter:
    """
    AutoDock Vina / PDBQT docking-output adapter. Adds no
    new parsing behavior of its own -- it delegates entirely to the
    existing, unchanged Vina/PDBQT logic in `parser.py` and
    `docking_scores.py`, giving that logic one deterministic entry
    point so discovery is never duplicated across call sites again.
    """

    engine_name = "vina"
    provides_native_chemistry = False
    container_backed = False
    identity_shared_across_units = False

    def discover(self, path: Path) -> list[DockingUnit]:
        return [DockingUnit(path=p) for p in discover_pdbqt_files(path)]

    def identify(self, unit: DockingUnit) -> str:
        return CompoundIdentity.from_docking_filename(_as_unit(unit).path)

    def scan_scores(
        self, units: list[DockingUnit],
    ) -> tuple[list[DockingScoreRecord], list[ScoreScanFailure]]:
        return scan_pdbqt_scores([u.path for u in _as_units(units)])

    def parse_pose(self, unit: DockingUnit, pose: int) -> DockingPose:
        return DockingPoseParser().parse(_as_unit(unit).path, pose)


class RDockEngineAdapter:
    """
    rDock/rxDock output adapter -- reads multi-record SD/SDF docking
    output produced by either classic rDock (bioconda `rdock` 2013.1,
    `SCORE`-family SD tags) or the actively-maintained rxDock fork
    (`rxdock.score`-family SD tags), detecting which family a given
    file uses rather than assuming one.

    All parsing/ranking/identity/chemistry logic lives in
    `rdock_parser.py` -- this class only wires that logic to the
    `DockingEngineAdapter` contract, the same thin-wrapper shape
    `VinaEngineAdapter` uses.

    `provides_native_chemistry = True`: empirically validated on one
    real system (PDB 1YET, geldanamycin bound to Hsp90) -- the docked
    pose's own SD chemistry (bond order, aromaticity, formal charge)
    was confirmed identical to the original reference ligand's
    chemistry. This is NOT a general "SDF docking output is always
    trustworthy chemistry" claim -- it is scoped to this adapter,
    which only ever reads rDock/rxDock's own SD output.
    """

    engine_name = "rdock"
    provides_native_chemistry = True
    container_backed = False
    identity_shared_across_units = False

    def discover(self, path: Path) -> list[DockingUnit]:
        return [DockingUnit(path=p) for p in discover_rdock_files(path)]

    def identify(self, unit: DockingUnit) -> str:
        return identify_rdock_file(_as_unit(unit).path)

    def scan_scores(
        self, units: list[DockingUnit],
    ) -> tuple[list[DockingScoreRecord], list[ScoreScanFailure]]:
        return scan_rdock_scores([u.path for u in _as_units(units)])

    def parse_pose(self, unit: DockingUnit, pose: int) -> DockingPose:
        return parse_rdock_pose(_as_unit(unit).path, pose)


class SminaEngineAdapter:
    """
    Smina output adapter -- reads the same PDBQT grammar as Vina
    (confirmed empirically: `DockingPoseParser` parses a real Smina
    file's atoms/coordinates unmodified), recognizing Smina's own
    `REMARK minimizedAffinity` score line instead of Vina's `REMARK
    VINA RESULT:`. Raw `MODEL` order is confirmed empirically to
    already be rank order (unlike GNINA) -- no re-ranking needed.

    `provides_native_chemistry = False`: same reasoning as Vina --
    Smina's PDBQT ATOM records carry no bond-order information.
    """

    engine_name = "smina"
    provides_native_chemistry = False
    container_backed = False
    identity_shared_across_units = False

    def discover(self, path: Path) -> list[DockingUnit]:
        return [DockingUnit(path=p) for p in discover_smina_files(path)]

    def identify(self, unit: DockingUnit) -> str:
        return identify_smina_file(_as_unit(unit).path)

    def scan_scores(
        self, units: list[DockingUnit],
    ) -> tuple[list[DockingScoreRecord], list[ScoreScanFailure]]:
        return scan_smina_scores([u.path for u in _as_units(units)])

    def parse_pose(self, unit: DockingUnit, pose: int) -> DockingPose:
        return parse_smina_pose(_as_unit(unit).path, pose)


class GninaEngineAdapter:
    """
    GNINA output adapter -- reads the same PDBQT grammar as Vina/Smina
    (confirmed empirically), but exposes THREE possible score terms
    per pose (`minimizedAffinity`, `CNNscore`, `CNNaffinity`), one of
    which is the configurable `primary_score` Dock2MD ranks/selects on
    (default `CNNscore`, matching GNINA's own empirically-confirmed
    default pose ordering). The other two are preserved, per record,
    in `DockingScoreRecord.raw_scores` -- audit-only, never read by
    ranking/selection logic.

    Raw `MODEL` order is confirmed to match ONLY `CNNscore`'s rank by
    default -- NOT `minimizedAffinity`'s (they empirically disagree).
    Because which score is primary is a user choice, ranking is always
    computed explicitly here, regardless of `primary_score`, exactly
    mirroring rDock's approach -- never trusting raw file order.

    `provides_native_chemistry = False`: same reasoning as Vina/Smina
    -- GNINA's PDBQT ATOM records carry no bond-order information.
    """

    engine_name = "gnina"
    provides_native_chemistry = False
    container_backed = False
    identity_shared_across_units = False

    def __init__(self, primary_score: str = DEFAULT_GNINA_PRIMARY_SCORE):
        self.primary_score = primary_score

    def discover(self, path: Path) -> list[DockingUnit]:
        return [DockingUnit(path=p) for p in discover_gnina_files(path)]

    def identify(self, unit: DockingUnit) -> str:
        return identify_gnina_file(_as_unit(unit).path)

    def scan_scores(
        self, units: list[DockingUnit],
    ) -> tuple[list[DockingScoreRecord], list[ScoreScanFailure]]:
        return scan_gnina_scores([u.path for u in _as_units(units)], primary_score=self.primary_score)

    def parse_pose(self, unit: DockingUnit, pose: int) -> DockingPose:
        return parse_gnina_pose(_as_unit(unit).path, pose, primary_score=self.primary_score)


class GlideEngineAdapter:
    """
    Schrodinger Glide `_pv.maegz` (Maestro pose-viewer) output adapter
    -- see `glide_parser.py`'s module docstring for the full real-
    fixture-audited facts this adapter encodes, and DD-037 for the
    design decisions. Unlike every other adapter, `discover()` does
    NOT return one unit per physical file -- a real `_pv.maegz` file
    is a MULTI-COMPOUND CONTAINER (confirmed: ~490,000 real ligand-pose
    blocks in one real production file), so `discover()` returns one
    `DockingUnit` per resolved COMPOUND IDENTITY, all sharing the same
    `path`, distinguished by `entry_index` (the block index of that
    identity's first occurrence).

    `provides_native_chemistry = True`: real Maestro ligand blocks
    carry complete bond order/formal charge/explicit-hydrogen
    chemistry, confirmed via RDKit sanitization succeeding without
    `AddHs()`. Unlike rDock/rxDock's `True` (cross-validated against an
    INDEPENDENT reference ligand on a real system), this is validated
    via INTERNAL consistency only (RDKit sanitization + correct
    formula/charge on real entries) -- no independent reference exists
    for this fixture. A real valence error WAS found elsewhere in the
    real full file during broad sampling -- chemistry extraction is
    therefore per-entry fault-isolated in `glide_parser.py`, never
    assumed universally clean.

    `container_backed = True`: the one adapter-declared flag that
    tells `InteractionsEngine.run()` to route a single physical
    `_pv.maegz` FILE through the same discovery/batch path a directory
    already uses (see DD-037) -- a single Glide container file is
    never one compound the way every other engine's single file is.
    """

    engine_name = "glide"
    provides_native_chemistry = True
    container_backed = True
    identity_shared_across_units = False

    def discover(self, path: Path) -> list[DockingUnit]:
        return discover_glide_entries(path)

    def identify(self, unit: DockingUnit) -> str:
        return identify_glide_entry(_as_unit(unit))

    def scan_scores(
        self, units: list[DockingUnit],
    ) -> tuple[list[DockingScoreRecord], list[ScoreScanFailure]]:
        return scan_glide_scores(_as_units(units))

    def parse_pose(self, unit: DockingUnit, pose: int) -> DockingPose:
        return parse_glide_pose(_as_unit(unit), pose)


class AutoDock4EngineAdapter:
    """
    AutoDock4 `.dlg` output adapter -- one file per compound, N
    independent GA runs embedded inside, exactly the shape Vina/rDock/
    Smina/GNINA already assume (never a Glide-style container).

    Reuses `DockingPoseParser` entirely for atom/coordinate parsing
    after stripping AutoDock4's real, literal `"DOCKED: "` line prefix
    (confirmed empirically -- the stripped block is byte-identical
    Vina-style PDBQT). Raw run order is confirmed empirically NOT to be
    rank order, so ranking is always computed explicitly by sorting on
    the real "Estimated Free Energy of Binding" score, mirroring
    rDock/GNINA's approach -- never trusting raw file order. Real
    cluster rank/sub-rank/size/RMSD metadata (when a clustering
    analysis was run) and secondary real energy/Ki terms are preserved
    per-candidate in `raw_scores`, mirroring GNINA's pattern -- audit-
    only, never read by ranking/selection logic.

    `provides_native_chemistry = False`: same reasoning as Vina/Smina/
    GNINA -- AutoDock4's own PDBQT-like ATOM records carry no bond-
    order information at all.
    """

    engine_name = "autodock4"
    provides_native_chemistry = False
    container_backed = False
    identity_shared_across_units = False

    def discover(self, path: Path) -> list[DockingUnit]:
        return [DockingUnit(path=p) for p in discover_autodock4_files(path)]

    def identify(self, unit: DockingUnit) -> str:
        return identify_autodock4_file(_as_unit(unit).path)

    def scan_scores(
        self, units: list[DockingUnit],
    ) -> tuple[list[DockingScoreRecord], list[ScoreScanFailure]]:
        return scan_autodock4_scores([u.path for u in _as_units(units)])

    def parse_pose(self, unit: DockingUnit, pose: int) -> DockingPose:
        return parse_autodock4_pose(_as_unit(unit).path, pose)


class GoldEngineAdapter:
    """
    CCDC GOLD `gold_soln_*.sdf` output adapter (DD-096) -- see
    `gold_parser.py`'s own module docstring for the full real-fixture-
    audited facts. Unlike every file-backed adapter above (Vina/Smina/
    GNINA/rDock/AutoDock4, one file holds every pose), GOLD's real
    output shape is the mirror image: one compound's poses are
    separate physical FILES. `discover()` still returns one
    `DockingUnit` per physical file (`entry_index` stays unused,
    exactly like Vina/GNINA) -- `scan_scores()` receives the whole
    batch and does the cross-file grouping-then-ranking itself
    (DD-096's own frozen rule: grouping and ranking are two separate
    steps).

    `provides_native_chemistry = True`: GOLD's own SDF pose output is
    a real, complete, all-hydrogen SD molblock (confirmed on the real
    fixture: atom count matches the original PubChem input's explicit-
    hydrogen conformer exactly) -- no `AddHs()` step needed, unlike
    rDock's polar-hydrogens-only output.
    """

    engine_name = "gold"
    provides_native_chemistry = True
    container_backed = False
    identity_shared_across_units = True

    def discover(self, path: Path) -> list[DockingUnit]:
        return [DockingUnit(path=p) for p in discover_gold_files(path)]

    def identify(self, unit: DockingUnit) -> str:
        return identify_gold_file(_as_unit(unit).path)

    def scan_scores(
        self, units: list[DockingUnit],
    ) -> tuple[list[DockingScoreRecord], list[ScoreScanFailure]]:
        return scan_gold_scores([u.path for u in _as_units(units)])

    def parse_pose(self, unit: DockingUnit, pose: int) -> DockingPose:
        return parse_gold_pose(_as_unit(unit).path, pose)


class GenericPoseEngineAdapter:
    """
    DD-102: a pose-SOURCE adapter, not a docking engine, for poses
    that carry no docking-engine provenance at all -- a real
    co-crystallized ligand, a PyMOL/ChimeraX/MOE/Discovery Studio/
    Maestro export, an MD-snapshot ligand, or a manually edited pose.
    Every engine-specific adapter above remains the preferred path
    whenever its native metadata (scores, multi-pose ranking, SD tags)
    is actually available -- `generic` is the fallback for coordinate-
    only or chemistry-defined poses that don't have that metadata, not
    a replacement for `vina`/`gold`/`gnina`/etc.

    Scoped to `build`/`batch` only (`utils.py`'s `POSE_SOURCE_ENGINES`,
    not `SUPPORTED_ENGINES` -- `interactions`/`screen`/`rank`/`dock`
    keep the plain `SUPPORTED_ENGINES` choice list, so `--engine
    generic` is rejected by argparse itself before this class is ever
    constructed for them).

    `provides_native_chemistry = False` at the class level even though
    a `.sdf`/`.mol2` pose MAY carry real chemistry -- DD-102's
    chemistry-vs-coordinates split happens PER FILE inside
    `parse_pose` (`DockingPose.chemistry`), never per adapter. This
    class-level flag is only ever read by `interactions_engine.py`,
    which `--engine generic` never reaches in this implementation, so
    its value here is inert, not a claim about the file this adapter
    was actually given.

    `scan_scores` always returns empty (`generic_parser.py`'s own
    documented non-goal: a generic pose has no score) -- harmless
    because neither `build` nor `batch` calls `scan_scores` for a
    non-`identity_shared_across_units` adapter.
    """

    engine_name = "generic"
    provides_native_chemistry = False
    container_backed = False
    identity_shared_across_units = False

    def __init__(self, ligand_resname: Optional[str] = None):
        self.ligand_resname = ligand_resname

    def discover(self, path: Path) -> list[DockingUnit]:
        return [DockingUnit(path=p) for p in discover_generic_files(path)]

    def identify(self, unit: DockingUnit) -> str:
        return identify_generic_file(_as_unit(unit).path)

    def scan_scores(
        self, units: list[DockingUnit],
    ) -> tuple[list[DockingScoreRecord], list[ScoreScanFailure]]:
        return scan_generic_scores([u.path for u in _as_units(units)])

    def parse_pose(self, unit: DockingUnit, pose: int) -> DockingPose:
        return parse_generic_pose(_as_unit(unit).path, pose, ligand_resname=self.ligand_resname)


_ENGINE_ADAPTERS = {
    "vina": VinaEngineAdapter,
    "rdock": RDockEngineAdapter,
    "smina": SminaEngineAdapter,
    "gnina": GninaEngineAdapter,
    "glide": GlideEngineAdapter,
    "autodock4": AutoDock4EngineAdapter,
    "gold": GoldEngineAdapter,
    "generic": GenericPoseEngineAdapter,
}


def get_engine_adapter(
    engine_name: str, *,
    gnina_score: str = DEFAULT_GNINA_PRIMARY_SCORE,
    generic_ligand_resname: Optional[str] = None,
) -> DockingEngineAdapter:
    """
    One construction point from a plain engine-name string (as given
    by `--engine`/`BuildConfig.engine`/`InteractionsConfig.engine`/
    `ScreenConfig.engine`) -- keeps the name-to-class mapping defined
    in exactly one place rather than duplicated at every call site.

    `gnina_score` is ignored for every engine except `"gnina"`;
    `generic_ligand_resname` is ignored for every engine except
    `"generic"` -- each a single, explicitly-named keyword rather than
    a generic `**kwargs` escape hatch, since each is the only adapter
    with that particular configurable knob today.
    """

    try:
        adapter_cls = _ENGINE_ADAPTERS[engine_name]
    except KeyError:
        raise ValueError(
            f"No docking-engine adapter registered for '{engine_name}' "
            f"(known: {sorted(_ENGINE_ADAPTERS)})."
        ) from None

    if adapter_cls is GninaEngineAdapter:
        return GninaEngineAdapter(primary_score=gnina_score)
    if adapter_cls is GenericPoseEngineAdapter:
        return GenericPoseEngineAdapter(ligand_resname=generic_ligand_resname)
    return adapter_cls()
