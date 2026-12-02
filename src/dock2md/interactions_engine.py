"""
interactions_engine.py

Orchestrates Dock2MD's transient, streaming PLIP interaction-analysis
workflow -- the `interactions` command's engine, analogous to
`engine.py`'s `BuildEngine` for `build`/`batch`.

Execution flow, per compound/pose
----------------------------------
    resolve reference ligand:
        1. explicit -l/--ligand (single-file mode)
        2. --ligand-dir match (existing DirectoryMatcher, unchanged)
        3. co-located companion (DD-185; shared with build/batch, DD-263): a .sdf/.mol2 file
           in the docking file's OWN parent directory -- the shape
           `dock2md dock`'s own retained output already is, so this is
           what lets `screen`/`interactions` consume it directly with
           no `--ligand-dir` at all. Tried only after tier 2, so an
           explicit --ligand-dir still wins when both could match.
        4. PubChem, if enabled and a CID can be resolved under the
           selected identifier policy (see pubchem_client.py)
        5. clear per-compound failure -- never a silent fallback to
           visualization/PDBQT-only analysis
        -> BuildEngine.reconstruct(pose)      [frozen chemistry, reused]
        -> temporary PDB (tempfile.TemporaryDirectory, always cleaned up)
        -> PLIPRunner.analyze(...)
        -> normalize_interactions(...)
        -> InteractionDatasetWriter.write_records(...) / write_summary(...)
        -> continue to next compound/pose

One failure never stops the run: every stage is wrapped in its own
try/except, tagged with a `failure_stage`, and recorded in the
processing-summary CSV before moving on.

PubChem note
------------
`--fetch-pubchem` and `--identifier-source pubchem` are deliberately
NOT equivalent (see pubchem_client.py for the exact CID-resolution
rules each one uses):

* `--fetch-pubchem` only trusts an *explicit* CID marker in the
  filename (`CID_3152`, `COMPOUND_CID_3152`, `PUBCHEM_CID_3152`,
  `PUBCHEM_3152`, or the no-separator form `CID3152`) --
  `1771653_uff_E=355.78_out.pdbqt` has no such marker and is never
  treated as CID 1771653 under this flag alone.
* `--identifier-source pubchem` is the user explicitly declaring "in
  this library, a bare numeric identifier IS a PubChem CID" -- it
  trusts whatever `IdentifierResolver` already resolves the filename
  to, with no marker required.

A resolved CID is fetched through a per-run cache
(`PubChemLigandCache`) so repeated poses of the same CID cause at most
one network request.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import json
import logging
import shutil
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Optional

from . import __version__
from .candidate_eligibility import resolve_candidate_eligibility
from .constants import PDBQT_EXTENSION
from .docking_engine_adapter import get_engine_adapter
from .docking_scores import read_score_csv, resolve_docking_file
from .engine import BuildEngine, DEFAULT_MAXIMUM_POSE
from .exceptions import Dock2MDError, FileParsingError, PubChemError
from .interaction_dataset import (
    InteractionDatasetWriter,
    InteractionRecord,
    ProcessingSummaryRecord,
)
from .models import DockingUnit, ScoreDirection
from .output_preflight import check_existing_outputs, check_manifest_ownership, check_output_collisions
from .parser import (
    ColocatedLigandResolver,
    DirectoryMatcher,
    IdentifierResolver,
    PoseSelector,
    check_no_duplicate_docking_identities,
)
from .plip_runner import (
    PLIPRunner,
    normalize_interactions,
    plip_id_to_file_serial,
    remap_atom_ids,
    select_ligand_site,
    select_site,
    serialize_complex_for_plip,
)
from .reference_resolution import ensure_reference_fingerprint
from .rank_engine import reconstruct_ranking_rows, reduce_to_representative
from .validate_config import resolve_reference_preflight
from .ranking import (
    INTERACTION_DERIVED_METRICS,
    METRIC_DOCKING_SCORE,
    CompoundRankingRow,
    build_query_fingerprint,
    fingerprint_from_records,
    rank_compounds,
    select_pose_cohort,
    write_final_ranking_csv,
)
from .requirement_expression import evaluate_expression_detailed
from .pubchem_client import (
    PubChemClient,
    PubChemLigandCache,
    extract_explicit_cid,
    resolve_identifier_as_cid,
    resolve_pubchem_sdf,
)
from .dependency_tracking import format_used_dependencies_summary
from .publication_provenance import (
    format_dependency_summary_lines, write_citation_file, write_provenance_markdown,
)
from .run_manifest import (
    FunnelCounts, InteractionsStageDetail, RunManifest, StageTimer, capture_run_provenance,
)
from .score_selection import (
    REASON_REJECTED_NONBEST_COMPOUND_POSE,
    select_records,
    write_score_audit_csv,
)
from .utils import BuildConfig, BuildMode, ChemistryBasis, InteractionsConfig, LigandSource

logger = logging.getLogger(__name__)


def _require_interaction_csv_header(path: Path) -> None:
    """
    DD-183 item 7: the `interactions_csv_input` schema-equivalence check
    -- the supplied file's header must be EXACTLY
    `InteractionRecord.FIELDNAMES` (the same real columns `dock2md
    interactions`/`dock2md rank` already read and write), not a
    hand-rolled parallel schema.
    """

    import csv

    with path.open("r", newline="", encoding="utf-8") as handle:
        header = next(csv.reader(handle), None)
    if header is None:
        raise FileParsingError(f"'{path}' is empty -- no header row.")
    if tuple(header) != InteractionRecord.FIELDNAMES:
        raise FileParsingError(
            f"'{path}' is not a Dock2MD interactions.csv -- its header "
            f"does not match the expected columns. Expected: "
            f"{list(InteractionRecord.FIELDNAMES)}. Got: {header}."
        )


@dataclass(slots=True)
class ProcessOneResult:
    """
    DD-166: `_process_one`'s successful-completion payload -- everything
    a ranking row needs (`records` for fingerprint construction,
    `docking_score`/`heavy_atom_count`/`raw_scores` for the row itself),
    returned rather than discarded once written. `None` (every existing
    early `return` in `_process_one`, unchanged) still means "no
    ranking-eligible result for this pose", identical to today's
    behavior for every caller that ignores the return value.
    """

    records: tuple
    docking_score: Any
    heavy_atom_count: Optional[int]
    raw_scores: Optional[dict]


class InteractionsEngine:
    """Runs transient PLIP interaction analysis for one or many docking results."""

    def __init__(self, config: InteractionsConfig, *, workflow=None,
                 emit_citation_summary: bool = True):
        self.config = config
        #
        # DD-334: whether this engine owns the run's one user-facing
        # "Dependencies used (please cite)" line. True for a standalone
        # `interactions` invocation, which is the only caller that does.
        # `ScreenEngine` passes False: it runs this engine as its stage 1
        # and prints its own combined summary when every stage is done, so
        # an emission here produced the same line twice (and, with
        # `--run-manifest`, four times across two channels). The default
        # keeps standalone behaviour exactly as DD-173 specified it.
        #
        self._emit_citation_summary = emit_citation_summary
        #
        # DD-166: optional master-workflow context (mirrors RunEngine's
        # own `workflow` parameter exactly) -- `None` for the plain CLI
        # path, where ranking/requirements have no flags and therefore
        # cannot exist. `workflow.ranking_spec`/`workflow.
        # eligibility_expression` are only ever non-None when this run
        # came from `--config` (analysis_workflow_config.py's
        # `InteractionsWorkflowConfig`).
        #
        self._workflow = workflow
        self._ranking_active = workflow is not None and workflow.ranking_spec is not None
        self._ranking_rows = []
        # DD-183 item 5 follow-up: same preflight cache RunEngine carries --
        # see RunEngine._run_reference_preflight's docstring.
        self._reference_preflight_done: bool = False
        self._resolved_reference_fingerprint = None

        #
        # The one docking-engine adapter for this run, selected by
        # config.engine ("vina" by default) -- every discovery/identity/
        # score-scan call below goes through this seam rather than
        # duplicating engine-specific logic inline.
        #
        self._engine_adapter = get_engine_adapter(config.engine, gnina_score=config.gnina_score)

        #
        # BuildEngine is reused as-is for reconstruction chemistry --
        # `.reconstruct(pose)` is called after pointing its config at
        # whichever docking/ligand file the current compound needs.
        # `output_directory` only matters if --keep-complexes is set;
        # otherwise this BuildEngine's ComplexWriter is never invoked.
        # The SAME adapter instance is handed to BuildEngine so
        # discovery/identity/scoring and reconstruction pose-parsing
        # can never disagree about which engine is active.
        #
        # DD-183 item 7: `complex_directory`/`interactions_csv_input` skip
        # reconstruction entirely (the former still runs PLIP directly on
        # each already-built complex; the latter runs no analysis at
        # all), so `BuildEngine` -- which requires a real `docking` path
        # -- is only ever constructed for the original `docking:` input.
        self._build_config: Optional[BuildConfig] = None
        self._build_engine: Optional[BuildEngine] = None
        if config.docking is not None:
            self._build_config = BuildConfig(
                receptor=config.receptor,
                docking=config.docking,
                ligand=config.ligand,
                output_directory=config.keep_complexes or Path(tempfile.gettempdir()),
                poses=config.poses,
                mode=config.mode,
                include_hetatm=config.include_hetatm,
                overwrite=True,
                validate=config.validate,
                engine=config.engine,
                gnina_score=config.gnina_score,
            )
            self._build_engine = BuildEngine(self._build_config, engine_adapter=self._engine_adapter)

        self._directory_matcher = (
            DirectoryMatcher(config.ligand_dir) if config.ligand_dir else None
        )
        #
        # DD-185: co-located companion resolution cache, keyed by the
        # docking file's own parent directory -- `dock2md dock`'s own
        # retained output puts each compound's `.sdf` companion beside
        # its `.pdbqt`, one directory per compound, so this tier (see
        # `_resolve_and_process`) is what lets `screen`/`interactions`
        # consume that output directly, with no `--ligand-dir` at all.
        # Memoized per parent directory so a flat `--docking` directory
        # (many files sharing one parent) doesn't rebuild the same
        # `DirectoryMatcher` index once per file. DD-263: the lookup
        # itself is shared with `build`/`batch` (`ColocatedLigandResolver`).
        #
        self._colocated_resolver = ColocatedLigandResolver()

        self._pubchem_client = PubChemClient()
        self._pubchem_cache = PubChemLigandCache()

        #
        # Structured run-provenance accumulators -- populated
        # regardless of whether config.run_manifest is set (cheap
        # counters/timings), only ever written to disk if it is. Never
        # invents a count/timing this run didn't actually measure.
        #
        self._timer = StageTimer()
        self._reconstruction_success = 0
        self._reconstruction_failure = 0
        self._plip_success = 0
        self._plip_failure = 0
        self._chemistry_basis_counts: dict[str, int] = {}
        self._failure_reason_counts: dict[str, int] = {}
        #
        # Explicit compound-vs-pose count units throughout -- a
        # scientific/auditable funnel must never compare counts from
        # different population units under one generic name (e.g.
        # 1,735 discovered FILES vs. 13,244 eligible POSE records).
        # See run_manifest.py's FunnelCounts docstring.
        #
        self._discovered_compound_count: Optional[int] = None
        self._discovered_pose_count: Optional[int] = None
        # DD-096: real, discovered GOLD run-level scoring provenance --
        # taken from the first successfully-scanned score record, since
        # `gold.conf`'s own `gold_fitfunc_path` is fixed for the whole
        # run (every record shares the same scoring function -- a
        # mismatched group is already a scan failure, see
        # gold_parser.py's `_group_and_rank`). Stays `None` for every
        # non-GOLD engine and for a GOLD run with zero scanned poses.
        self._gold_scoring_function: Optional[str] = None
        self._gold_scoring_function_property: Optional[str] = None
        self._gold_engine_version: Optional[str] = None
        self._eligible_compound_count: Optional[int] = None
        self._eligible_pose_count: Optional[int] = None
        self._ineligible_compound_count: Optional[int] = None
        self._ineligible_pose_count: Optional[int] = None
        self._selected_compound_count: Optional[int] = None
        self._selected_pose_count: Optional[int] = None
        self._rejected_compound_count: Optional[int] = None
        self._rejected_pose_count: Optional[int] = None
        self._selection_policy: Optional[str] = None
        #
        # Post-run diagnostic surface (read by ScreenEngine, never by
        # anything inside this engine): every (identifier, pose) that
        # WAS discovered and scored but did NOT survive the active
        # docking-score selection policy, mapped to the controlled
        # `score_selection.REASON_REJECTED_*` vocabulary that rejected
        # it. Rejected candidates are never reconstructed, never run
        # through PLIP, and therefore never get a row in
        # interactions.csv or interactions.summary.csv -- so this
        # in-memory map is the ONLY place a downstream stage can tell
        # "excluded by selection" apart from "never existed". It
        # changes no selection semantics whatsoever; it only records
        # what `select_records` already decided.
        #
        # Stays empty for every code path that runs no score selection
        # (--complex-directory, --interactions-csv), which is correct:
        # nothing was excluded by a policy there.
        #
        self.selection_exclusions: dict[tuple[str, int], str] = {}

    # ------------------------------------------------------

    def run(self) -> None:
        """Execute the interactions workflow (single file or directory)."""

        #
        # DD-183 item 5 follow-up: automatic, silent whole-workflow
        # preflight -- resolves a configured `interaction_similarity`
        # pose-form reference NOW, before any reconstruction/PLIP begins.
        # Same function `dock2md validate-config` calls explicitly
        # (`validate_config.resolve_reference_preflight`); the result is
        # cached and reused by `_finalize_ranking` below. A no-op when
        # ranking or a reference pose is not configured.
        #
        self._run_reference_preflight()

        interactions_csv = self.config.csv_output
        summary_csv = InteractionDatasetWriter.derive_summary_path(interactions_csv)

        output_roles = {
            "interactions": interactions_csv,
            "summary": summary_csv,
            "interaction_coordinates": InteractionDatasetWriter.derive_coordinates_path(
                interactions_csv
            ),
        }
        if self.config.scores_output is not None:
            output_roles["scores_output"] = self.config.scores_output

        #
        # scores_input participates in the COLLISION check (it must
        # never resolve to the same path as an output this run would
        # write) but never the existing-file check -- it's an input
        # that's expected, and required, to already exist.
        #
        collision_roles = dict(output_roles)
        if self.config.scores_input is not None:
            collision_roles["scores_input"] = self.config.scores_input

        #
        # Validated atomically before any score loading/scanning,
        # network access, reconstruction, or PLIP begins -- independent
        # of, and in addition to, InteractionDatasetWriter's own
        # (redundant but harmless) narrower preflight over just
        # interactions/summary.
        #
        check_output_collisions(collision_roles)
        # #179: never overwrite another run's manifest, even with --overwrite.
        check_manifest_ownership(
            self.config.run_manifest, interactions_csv,
            allow_foreign=self.config.overwrite_manifest,
        )
        if not self.config.overwrite:
            check_existing_outputs(output_roles)

        # DD-183 item 7: skip reconstruction AND PLIP entirely -- the
        # supplied file already IS the finished dataset. No
        # InteractionDatasetWriter streaming loop runs at all in this
        # mode; ranking (if active) is rebuilt from the copied files.
        if self.config.interactions_csv_input is not None:
            self._run_interactions_csv_input(interactions_csv, summary_csv)
            if self._ranking_active:
                self._finalize_ranking()
            if self.config.run_manifest is not None:
                self._write_run_manifest()
            return

        with InteractionDatasetWriter(
            interactions_csv, overwrite=self.config.overwrite
        ) as writer:
            #
            # writer.summary_path is the one source of truth for the
            # derived summary-CSV naming rule (InteractionDatasetWriter
            # .derive_summary_path) -- logged here rather than
            # re-deriving it independently, so this can never drift out
            # of sync with the actual file written.
            #
            logger.info("Interactions CSV: %s", writer.csv_path)
            logger.info("Summary CSV: %s", writer.summary_path)
            logger.info("Interaction coordinates CSV: %s", writer.coordinates_path)

            #
            # Backward compatibility is structural, not a special case:
            # when none of the five score-selection options are set,
            # this is False and the exact, unmodified _run_batch/
            # _run_single code below runs -- byte-identical to every
            # `interactions` invocation before this subsystem existed.
            #
            score_selection_active = (
                self.config.scores_input is not None
                or self.config.scores_output is not None
                or self.config.score_cutoff is not None
                or self.config.top_percent is not None
                or self.config.top_n is not None
            )
            #
            # identity_shared_across_units (currently only GOLD,
            # DD-096): one compound's poses are separate physical
            # files, so `_run_batch`'s "one discovered unit = one job"
            # loop below is structurally wrong for it (it would
            # process every sibling file as its own, wrongly-labeled
            # compound). `_run_with_score_selection` is the only path
            # that groups sibling files by identity via the adapter's
            # own `scan_scores` before dispatching one job per
            # (identity, pose) -- it must always be used for such an
            # engine, not just when an explicit score-selection flag
            # is set (`select_records` with no active policy still
            # selects every eligible record, so this is a superset of
            # `_run_batch`'s behavior, not a narrower one).
            #
            #
            # DD-166: ranking also requires this pre-pass -- it's the
            # only place a single ranking-representative pose per
            # compound is resolved (`select_pose_cohort`, below), the
            # same reason population-aware `selection:` was already
            # restricted to this path.
            #
            if self.config.complex_directory is not None:
                # DD-183 item 7: skip reconstruction and score selection, still
                # run PLIP. Score-based ranking metrics are refused at config-
                # load time (pre-built complexes carry no docking score), while
                # interaction-only ranking metrics append scoreless ranking rows
                # directly inside `_run_complex_directory`.
                self._run_complex_directory(writer)
            elif score_selection_active or self._ranking_active or getattr(
                self._engine_adapter, "identity_shared_across_units", False,
            ):
                self._run_with_score_selection(writer)
            elif self.config.docking.is_dir() or self._engine_adapter.container_backed:
                #
                # container_backed (currently only Glide): a single
                # physical file is still a multi-compound container,
                # never one compound the way every file-backed
                # engine's single file is -- route it through the same
                # discovery/batch path a directory already uses. See
                # DD-037.
                #
                self._run_batch(writer)
            else:
                self._run_single(writer)

        if self._ranking_active:
            self._finalize_ranking()

        if self.config.run_manifest is not None:
            self._write_run_manifest()
        else:
            #
            # DD-173: no --run-manifest, so there is no citation-report
            # infra to hang a full report off of -- but the concise
            # summary costs nothing and this run may still have used
            # real scientifically-citable dependencies (PLIP, RDKit,
            # Meeko/Open Babel via reconstruction). CLI() also prints
            # this for every OTHER command; `interactions` is excluded
            # from that generic path specifically so the --run-manifest
            # branch below (which prints its own, tied to the written
            # citation report) is never duplicated.
            #
            summary = format_used_dependencies_summary()
            if summary and self._emit_citation_summary:
                print(summary)

        #
        # DD-331: every compound/pose failed is a failed command, not a
        # success with a header-only CSV -- the same rule DD-263/DD-278
        # already apply to `batch` ("no complexes were built"), which
        # this path contradicted by returning 0. Raised last, so every
        # artifact the run would otherwise produce (both CSVs, a
        # `--run-manifest`, a finalized ranking) is still written
        # exactly as before and the summary CSV's `failed` rows remain
        # the detailed record; only the exit code changes.
        #
        # Deliberately NOT "no interaction rows were written": a
        # `zero_interactions` compound is a valid analysis that found
        # nothing, and `writer.succeeded` counts it as the success it
        # is. The guard fires only when nothing at all got through.
        #
        # `interactions_csv_input` mode returns before this point: it
        # copies an already-finished dataset and attempts nothing, so
        # there is no outcome of its own to judge.
        #
        if writer.summarized and not writer.succeeded:
            raise Dock2MDError(
                f"interactions: no compound/pose was analyzed successfully "
                f"-- 0 of {writer.summarized} processed unit(s) produced a "
                f"result; every one failed (see the warnings above and the "
                f"'failed' rows in '{writer.summary_path.name}')."
            )

    # ------------------------------------------------------

    def _reference_chemistry_basis(self) -> str:
        """Chemistry basis matching this run's candidate fingerprints."""
        if self.config.complex_directory is not None:
            return ChemistryBasis.HEAVY_ATOM.value
        return ChemistryBasis.REFERENCE_CHEMISTRY.value

    def _run_reference_preflight(self) -> None:
        """DD-183 item 5 follow-up -- see RunEngine's identical method."""

        if self._workflow is not None and self._workflow.ranking_spec is not None:
            self._resolved_reference_fingerprint = resolve_reference_preflight(
                self._workflow,
                receptor=self.config.receptor,
                engine=self.config.engine,
                chemistry_basis=self._reference_chemistry_basis(),
            )
        self._reference_preflight_done = True

    def _finalize_ranking(self) -> None:
        """
        DD-166: rank every accumulated `CompoundRankingRow` and write
        `final_ranking.csv` -- reuses `rank_compounds`/
        `write_final_ranking_csv` unchanged (imported from `ranking.py`,
        the exact functions `RunEngine._finalize_ranking` also calls),
        never a second ranking implementation.
        """

        spec = self._workflow.ranking_spec
        # DD-183 item 5 follow-up: reuse `run()`'s preflight result --
        # see RunEngine._finalize_ranking's identical comment.
        if self._reference_preflight_done:
            reference_fingerprint = self._resolved_reference_fingerprint
        else:
            # DD-179 §7c -- see RunEngine's own call site; the same
            # resolve-or-pass-through, so both entry points treat a
            # reference identically.
            reference_fingerprint, _resolved_from = ensure_reference_fingerprint(
                self._workflow.reference_fingerprint,
                receptor=self.config.receptor,
                engine=self.config.engine,
                chemistry_basis=self._reference_chemistry_basis(),
            )
        ranked = rank_compounds(
            self._ranking_rows, spec,
            key_contacts=self._workflow.key_contacts,
            reference_fingerprint=reference_fingerprint,
            essential_residues=self._workflow.essential_residues,
            binding_site=self._workflow.binding_site,
        )
        ineligible = [r for r in self._ranking_rows if not r.interaction_eligibility_pass]
        write_final_ranking_csv(ranked, ineligible, spec, self._workflow.final_ranking_csv)
        logger.info(
            "Final ranking CSV written to '%s' (%d ranked, %d ineligible).",
            self._workflow.final_ranking_csv, len(ranked), len(ineligible),
        )

    def _write_run_manifest(self) -> None:
        funnel = FunnelCounts(
            discovered_compound_count=self._discovered_compound_count,
            discovered_pose_count=self._discovered_pose_count,
            eligible_compound_count=self._eligible_compound_count,
            eligible_pose_count=self._eligible_pose_count,
            ineligible_compound_count=self._ineligible_compound_count,
            ineligible_pose_count=self._ineligible_pose_count,
            selected_compound_count=self._selected_compound_count,
            selected_pose_count=self._selected_pose_count,
            rejected_compound_count=self._rejected_compound_count,
            rejected_pose_count=self._rejected_pose_count,
            reconstruction_success_count=self._reconstruction_success,
            reconstruction_failure_count=self._reconstruction_failure,
            plip_success_count=self._plip_success,
            plip_failure_count=self._plip_failure,
        )
        stage_detail = InteractionsStageDetail(
            docking_engine=self._engine_adapter.engine_name,
            selection_policy=self._selection_policy,
            chemistry_basis_distribution=self._chemistry_basis_counts or None,
            failure_reason_counts=self._failure_reason_counts or None,
            stage_timings_seconds=self._timer.stages or None,
            gold_scoring_function=self._gold_scoring_function,
            gold_scoring_function_property=self._gold_scoring_function_property,
            gold_engine_version=self._gold_engine_version,
        )
        manifest = RunManifest(
            command="interactions", dock2md_version=__version__,
            funnel=funnel, interactions_stage=stage_detail,
            provenance=capture_run_provenance(),
            owner=str(Path(self.config.csv_output).resolve()),
        )
        manifest.write(self.config.run_manifest)
        logger.info("Run manifest written to '%s'.", self.config.run_manifest)

        #
        # DD-173: `interactions --config` is a YAML-driven workflow --
        # it gets the same CITATION.txt/PROVENANCE.md siblings `run`/
        # `md run` already write, generated from the SAME
        # write_citation_file/write_provenance_markdown machinery (never
        # a second, competing report format). Best-effort, same as
        # `run_engine.py`'s own citation write: a failure here must
        # never turn an otherwise-successful `interactions` run into a
        # failure.
        #
        try:
            manifest_dir = self.config.run_manifest.parent
            citation_path = manifest_dir / "CITATION.txt"
            provenance_path = manifest_dir / "PROVENANCE.md"
            write_citation_file(citation_path, manifest)
            write_provenance_markdown(
                provenance_path, manifest,
                receptor=self.config.receptor,
                ligands=str(
                    self.config.docking or self.config.complex_directory
                    or self.config.interactions_csv_input
                ),
                citation_path=citation_path, run_manifest_path=self.config.run_manifest,
            )
            logger.info("Wrote publication provenance: %s, %s", provenance_path, citation_path)
            summary = format_dependency_summary_lines(manifest)
            if summary and self._emit_citation_summary:
                #
                # DD-334: one line, one channel. This was `logger.info`
                # (stderr) AND `print` (stdout) on the same string, so a
                # single notice was emitted twice. It is report content,
                # not progress, so stdout keeps it -- the same channel the
                # no-manifest branch above has always used.
                #
                print(
                    f"Dependencies used: {', '.join(summary)} "
                    f"(full citation list: {citation_path})"
                )
        except Exception:
            logger.warning(
                "Failed to write PROVENANCE.md/CITATION.txt -- run_manifest.json "
                "was written successfully regardless.", exc_info=True,
            )

    # ------------------------------------------------------

    def _selected_poses(self) -> list[int]:
        return PoseSelector.parse(self.config.poses, DEFAULT_MAXIMUM_POSE)

    def _is_single_compound_input(self) -> bool:
        """
        True only when `-d` genuinely names exactly one compound --
        false for a directory AND false for a container-backed
        engine's single physical file (e.g. Glide), which is still
        many compounds. An explicit `-l`/`--ligand` reference only
        makes sense when this is true (see DD-037).
        """

        return not self.config.docking.is_dir() and not self._engine_adapter.container_backed

    def _candidate_docking_units(self) -> list[DockingUnit]:
        if self.config.docking.is_dir() or self._engine_adapter.container_backed:
            return self._engine_adapter.discover(self.config.docking)
        return [DockingUnit(path=self.config.docking)]

    # ------------------------------------------------------

    def _run_with_score_selection(self, writer: InteractionDatasetWriter) -> None:
        """
        Docking-score discovery + selection pre-pass: only jobs that
        survive --pose restriction and the active selection policy (if
        any) ever reach ligand resolution / PubChem / reconstruction /
        PLIP -- see docking_scores.py / score_selection.py for the
        actual discovery/normalization/ranking logic; this method only
        orchestrates them and feeds the surviving jobs into the exact
        same per-job pipeline (`_resolve_and_process`) every other code
        path already uses. Never reimplements ligand resolution,
        PubChem retrieval, reconstruction, or PLIP.
        """

        docking_units = self._candidate_docking_units()
        check_no_duplicate_docking_identities(
            docking_units, identify=self._engine_adapter.identify,
            allow_shared_identity=getattr(self._engine_adapter, "identity_shared_across_units", False),
        )
        manifest_mode = self.config.scores_input is not None
        self._discovered_compound_count = len(docking_units)
        #
        # `resolve_docking_file` (manifest mode only, below) resolves a
        # CSV row's `docking_file` value against real, physical files --
        # a container-backed engine's units can share one physical
        # `path`, so this is deliberately paths, not units. See
        # `resolve_docking_file`'s own docstring.
        #
        docking_paths = [u.path for u in docking_units]

        if manifest_mode:
            #
            # A hand-written manifest that omits docking_engine/score_name/
            # score_direction/score_units is labeled with the ACTIVE
            # run's own engine adapter defaults -- never silently assumed
            # to be Vina regardless of --engine. A manifest that IS a
            # previous --scores-output already carries these columns
            # explicitly and overrides these defaults per-row.
            #
            engine_name = self._engine_adapter.engine_name
            records = read_score_csv(
                self.config.scores_input,
                default_engine=engine_name,
                default_score_name=(
                    "vina_affinity" if engine_name == "vina" else "score_value"
                ),
                default_direction=ScoreDirection.LOWER_IS_BETTER,
                default_units="kcal/mol" if engine_name == "vina" else None,
            )
            logger.info(
                "Loaded %d score record(s) from manifest '%s'.",
                len(records), self.config.scores_input,
            )
        else:
            records, scan_failures = self._engine_adapter.scan_scores(docking_units)
            logger.info(
                "Scanned %d score record(s) from %d docking file(s) "
                "(%d file(s) failed to scan).",
                len(records), len(docking_units), len(scan_failures),
            )

        if self._engine_adapter.engine_name == "gold" and records:
            first = records[0]
            self._gold_scoring_function = first.score.name
            self._gold_scoring_function_property = first.score_property
            self._gold_engine_version = first.engine_version

        #
        # discovered_pose_count is deliberately the total normalized
        # score-record count (pose-level), never conflated with
        # discovered_compound_count (file/identity-level) above -- see
        # run_manifest.py's FunnelCounts docstring.
        #
        self._discovered_pose_count = len(records)

        selected_poses = set(self._selected_poses())
        pose_filtered = [r for r in records if r.pose in selected_poses]

        logger.info(
            "%d of %d score record(s) remain after --pose restriction.",
            len(pose_filtered), len(records),
        )

        #
        # ELIGIBILITY stage: a candidate with no resolvable reference-
        # chemistry source (no --ligand-dir match, no PubChem CID
        # resolvable from its filename, and no single explicit -l
        # ligand) must never consume top-percent/top-N quota -- it
        # could never proceed past reconstruction anyway. Restricting
        # the population handed to select_records() to only eligible
        # candidates makes the top-percent/top-N denominator correct
        # and auditable, instead of silently shrinking the effective
        # selected set once ineligible "selections" fail downstream.
        #
        explicit_ligand_for_eligibility = (
            self.config.ligand if self._is_single_compound_input() else None
        )
        eligibility_results = resolve_candidate_eligibility(
            pose_filtered,
            directory_matcher=self._directory_matcher,
            explicit_ligand=explicit_ligand_for_eligibility,
            fetch_pubchem=self.config.fetch_pubchem,
            identifier_source=self.config.identifier_source,
        )
        eligible_records = [e.record for e in eligibility_results if e.eligible]
        ineligible_results = [e for e in eligibility_results if not e.eligible]
        #
        # Explicit compound-vs-pose counts: a compound with multiple
        # scored poses is one compound identity but contributes one
        # pose record per pose -- these must never share a field name
        # (see run_manifest.py's FunnelCounts docstring).
        #
        self._eligible_compound_count = len({r.identifier for r in eligible_records})
        self._eligible_pose_count = len(eligible_records)
        self._ineligible_compound_count = len({e.record.identifier for e in ineligible_results})
        self._ineligible_pose_count = len(ineligible_results)

        logger.info(
            "%d of %d score record(s) eligible for chemistry-aware "
            "processing (%d ineligible -- no resolvable reference).",
            len(eligible_records), len(pose_filtered), len(ineligible_results),
        )

        for ineligible in ineligible_results:
            self._record_failure(
                writer, identifier=ineligible.record.identifier,
                pose=ineligible.record.pose, cid=None, ligand_source="none",
                stage="eligibility",
                exc=FileParsingError(
                    f"No reference ligand or resolvable PubChem CID for "
                    f"'{ineligible.record.docking_file.name}' (identifier "
                    f"'{ineligible.record.identifier}') -- excluded before "
                    "score selection so it cannot consume top-percent/top-N "
                    "quota it could never fulfill."
                ),
            )

        selections = select_records(
            eligible_records,
            selection_unit=self.config.selection_unit,
            cutoff=self.config.score_cutoff,
            top_percent=self.config.top_percent,
            top_n=self.config.top_n,
            manifest_mode=manifest_mode,
        )

        if self.config.scores_output is not None:
            write_score_audit_csv(selections, self.config.scores_output)
            logger.info(
                "Docking score audit CSV written to '%s'.",
                self.config.scores_output,
            )

        selected = [s for s in selections if s.selected]
        rejected = [s for s in selections if not s.selected]
        #
        # Record-only: which discovered candidates the policy excluded,
        # and under which controlled reason. Nothing downstream of this
        # line reads it; it exists so ScreenEngine can turn a later
        # "reference has no fingerprint" into an accurate explanation
        # instead of a generic one. See __init__'s note.
        #
        # `record.key` is DockingScoreRecord's own canonical
        # (identifier, pose) identity -- reused rather than rebuilt, so
        # this map can never disagree with the rest of the selection
        # subsystem about what identifies a candidate.
        self.selection_exclusions = {
            s.record.key: s.selection_reason for s in rejected
        }
        #
        # selected_compound_count/selected_pose_count coincide exactly
        # when selection_unit="compound" (one representative pose per
        # compound); they can differ under selection_unit="pose" (more
        # than one pose of the same compound may be selected) -- both
        # are always reported explicitly rather than assuming they're
        # interchangeable.
        #
        self._selected_compound_count = len({s.record.identifier for s in selected})
        self._selected_pose_count = len(selected)
        #
        # rejected_compound_count deliberately excludes
        # "rejected_nonbest_compound_pose" reasons: under
        # selection_unit="compound", every non-representative pose of
        # EVERY compound (selected or not) is marked that way -- it is
        # a structural consequence of compound-mode selection, not a
        # genuine ranking decision, and including it would make even a
        # SELECTED compound also count as "rejected" (via its own
        # other poses), which is not a coherent funnel concept. Only
        # representative-pose rejections (the compound was genuinely
        # ranked and lost) count here, so
        # eligible_compound_count == selected_compound_count +
        # rejected_compound_count holds exactly.
        #
        self._rejected_compound_count = len({
            s.record.identifier for s in rejected
            if s.selection_reason != REASON_REJECTED_NONBEST_COMPOUND_POSE
        })
        self._rejected_pose_count = len(rejected)
        self._selection_policy = (
            f"cutoff<={self.config.score_cutoff}" if self.config.score_cutoff is not None
            else f"top_percent={self.config.top_percent}" if self.config.top_percent is not None
            else f"top_n={self.config.top_n}" if self.config.top_n is not None
            else "no_filter"
        ) + f";selection_unit={self.config.selection_unit}"

        logger.info(
            "%d of %d eligible score record(s) selected (selection_unit=%s).",
            len(selected), len(eligible_records), self.config.selection_unit,
        )

        #
        # DD-166: ranking's own representative-pose resolution --
        # DELIBERATELY a second, independent pass from `select_records`'s
        # compound-mode collapsing above (which picks by raw score
        # direction, not necessarily `ranking.primary_metric` -- e.g.
        # `gnina_score: cnnscore` execution default vs. a declared
        # `ranking.primary_metric: cnn_affinity`). Grouped by identity
        # among this compound's SELECTED records only -- consistent with
        # `selection:`'s own population already restricting who is even
        # candidate for ranking. Uses the exact same `select_pose_cohort`
        # `run_engine.py` calls for `poses_per_compound`, so both paths
        # provably converge, not merely resemble each other.
        #
        ranking_representative_keys: set = set()
        if self._ranking_active:
            by_identity: dict[str, list] = {}
            for s in selected:
                by_identity.setdefault(s.record.identifier, []).append(s.record)
            primary_metric = self._workflow.ranking_spec.primary_metric
            for identity_records in by_identity.values():
                cohort = select_pose_cohort(identity_records, primary_metric, 1)
                ranking_representative_keys.add(cohort[0].key)

        for selection in sorted(selected, key=lambda s: s.record.key):
            record = selection.record

            if manifest_mode:
                #
                # Docking-file resolution is isolated per selected job,
                # here, not at manifest-load time -- a resolution
                # failure never invalidates the whole manifest, and
                # rejected candidates never pay for it at all.
                #
                try:
                    dock_file = resolve_docking_file(record.docking_file, docking_paths)
                except Exception as exc:
                    self._record_failure(
                        writer, identifier=record.identifier, pose=record.pose,
                        cid=None, ligand_source="none",
                        stage="docking_file_resolution", exc=exc,
                    )
                    continue
                #
                # A CSV manifest has no column for `DockingUnit.entry_index`
                # today -- always None here. Known, documented scope limit
                # for a future container-backed engine's manifest-mode use
                # (see EV-LIMIT entries), not relevant to any currently
                # implemented (file-backed) engine.
                #
                container_entry = None
            else:
                #
                # PDBQT-sourced records already carry a real, scanned
                # file path -- no separate resolution step needed.
                #
                dock_file = record.docking_file
                container_entry = record.container_entry

            explicit_ligand = (
                self.config.ligand if self._is_single_compound_input() else None
            )

            result = self._resolve_and_process(
                writer,
                dock_file=dock_file,
                container_entry=container_entry,
                identifier=record.identifier,
                pose=record.pose,
                explicit_ligand=explicit_ligand,
                raw_scores=record.raw_scores,
            )

            if (
                self._ranking_active
                and result is not None
                and record.key in ranking_representative_keys
            ):
                self._append_ranking_row(record, result)

    # ------------------------------------------------------

    def _append_ranking_row(self, record, result: "ProcessOneResult") -> None:
        """
        DD-166: build this compound's `CompoundRankingRow` from its
        ranking-representative pose's just-produced result -- reuses
        `build_query_fingerprint` (moved to `ranking.py` in this same
        checkpoint) unchanged, the identical fingerprint `RunEngine`
        builds for the live-docking path.
        """

        query_fp = build_query_fingerprint(record.identifier, record, result.records)
        eligibility_expression = self._workflow.eligibility_expression
        eligibility_pass = True
        eligibility_reason = ""
        if eligibility_expression is not None:
            outcome = evaluate_expression_detailed(eligibility_expression, query_fp)
            eligibility_pass = outcome.passed
            eligibility_reason = outcome.reason

        self._ranking_rows.append(CompoundRankingRow(
            compound_id=record.identifier,
            representative_pose=record.pose,
            representative_pose_primary_metric=self._workflow.ranking_spec.primary_metric,
            docking_engine=record.score.engine,
            docking_score=result.docking_score if result.docking_score is not None else record.score,
            heavy_atom_count=result.heavy_atom_count,
            raw_scores=result.raw_scores,
            query_fingerprint=query_fp,
            interaction_eligibility_pass=eligibility_pass,
            interaction_eligibility_failure_reason=eligibility_reason,
        ))

    def _run_single(self, writer: InteractionDatasetWriter) -> None:
        """Single docking file -- one compound, one or more poses."""

        dock_file = self.config.docking
        container_entry = self.config.container_entry
        identifier = self._engine_adapter.identify(
            DockingUnit(path=dock_file, entry_index=container_entry)
        )

        for pose in self._selected_poses():
            self._resolve_and_process(
                writer,
                dock_file=dock_file,
                container_entry=container_entry,
                identifier=identifier,
                pose=pose,
                explicit_ligand=self.config.ligand,
            )

    # ------------------------------------------------------

    def _run_batch(self, writer: InteractionDatasetWriter) -> None:
        """Docking directory -- many compounds, streamed one at a time."""

        docking_units = self._engine_adapter.discover(self.config.docking)
        check_no_duplicate_docking_identities(
            docking_units, identify=self._engine_adapter.identify,
            allow_shared_identity=getattr(self._engine_adapter, "identity_shared_across_units", False),
        )
        total = len(docking_units)
        selected_poses = self._selected_poses()
        self._discovered_compound_count = total
        #
        # No score-selection/eligibility stage runs in this path --
        # every discovered compound is attempted at every selected
        # pose, so "discovered" and "attempted" coincide here.
        #
        self._discovered_pose_count = total * len(selected_poses)

        for pose in selected_poses:
            for idx, unit in enumerate(docking_units, 1):
                identifier = self._engine_adapter.identify(unit)

                logger.info(
                    "Processing %d/%d | %s (pose %d)",
                    idx, total, unit.path.name, pose,
                )

                self._resolve_and_process(
                    writer,
                    dock_file=unit.path,
                    container_entry=unit.entry_index,
                    identifier=identifier,
                    pose=pose,
                    explicit_ligand=None,
                )

    # ------------------------------------------------------

    def _complex_file_ligand_site(self, complex_path: Path, interaction_sets: dict) -> dict:
        """
        DD-276: narrow PLIP's sites for one `complex_directory` file to the
        file's ligand. A pre-built complex carries no record of which residue
        is the ligand, so, in order:

        1. `complex_ligand_resname` (`--ligand-resname`) names it: exactly
           one site with that residue name, or refuse;
        2. PLIP found exactly one site: that site, as before this fix, so a
           file with nothing else in it is unaffected -- including one whose
           ligand the shared detector would reject (VAL-004's FOL is on its
           BioLiP exclusion list);
        3. several sites: the shared detector every complex-based entry point
           uses (`detect_ligand_residue`, DD-107) picks the residue, and its
           site is kept; an ambiguous or failed detection refuses the file.

        No site at all is refused too: that file has no ligand to analyse,
        which is a different outcome from a ligand with zero contacts
        (`zero_interactions`). Never falls back to every site.
        """

        from .exceptions import PLIPSiteSelectionError
        from .ligand_chemistry_restoration import LigandDetectionError, detect_ligand_residue

        context = f"'{complex_path.name}'"
        sites = ", ".join(sorted(interaction_sets)) or "none"
        override = self.config.complex_ligand_resname

        if override is not None:
            matched = {
                key: value for key, value in interaction_sets.items()
                if key.split(":", 1)[0] == override
            }
            if len(matched) != 1:
                raise PLIPSiteSelectionError(
                    f"{context}: --ligand-resname {override!r} matches "
                    f"{len(matched)} PLIP site(s) (PLIP sites: {sites}); "
                    "exactly one is required (DD-276)."
                )
            return matched

        if not interaction_sets:
            raise PLIPSiteSelectionError(
                f"{context}: PLIP found no ligand site in this file, so there is "
                "no ligand to analyse (not the same as a ligand with zero "
                "interactions) (DD-276)."
            )
        if len(interaction_sets) == 1:
            return interaction_sets

        try:
            resname, chain, resnum = detect_ligand_residue(complex_path)
        except LigandDetectionError as exc:
            raise PLIPSiteSelectionError(
                f"{context}: PLIP found {len(interaction_sets)} sites ({sites}) "
                f"and the ligand could not be identified automatically: "
                f"{exc.message} Other sites' contacts are never scored as the "
                "ligand's (DD-276).",
                fix_suggestion=(
                    "Name the ligand residue with --ligand-resname (YAML: "
                    "complexes.ligand_resname)."
                ),
            ) from exc
        return select_site(
            interaction_sets, resname=resname, chain=chain, resnum=resnum, context=context,
        )

    def _run_complex_directory(self, writer: InteractionDatasetWriter) -> None:
        """
        DD-183 item 7: `complex_directory` input -- each file is already a
        reconstructed protein-ligand complex, so this skips
        `BuildEngine.reconstruct` entirely and runs PLIP directly on it
        (the same "PLIP on an already-complete complex" pattern
        `reference_resolution.py`'s `_analyze` already uses for a single
        pose). One file = one compound, always pose 1 -- a directory of
        pre-built complexes holds one already-selected pose per compound,
        the same convention `build`/`batch` use for a `generic` pose (no
        docking-engine multi-pose file to select from). Filename stem is
        the identifier, matching the `ligand_dir` matching-by-identifier
        convention used everywhere else in this module.

        No docking score exists for a pre-built complex, so score-based
        ranking metrics (`docking_score`, GNINA terms, etc.) are refused at
        config-load time (`analysis_workflow_config.py`). When `self._ranking_active`
        is True with interaction-only metrics, each analyzed complex appends a
        scoreless `CompoundRankingRow` (`docking_score=None`) for `_finalize_ranking`.
        """

        complex_files = sorted(
            p for p in self.config.complex_directory.iterdir() if p.is_file()
        )
        total = len(complex_files)
        self._discovered_compound_count = total
        self._discovered_pose_count = total

        for idx, complex_path in enumerate(complex_files, 1):
            identifier = complex_path.stem
            logger.info("Processing %d/%d | %s", idx, total, complex_path.name)

            with tempfile.TemporaryDirectory(prefix="dock2md_plip_") as tmp_dir:
                tmp_dir_path = Path(tmp_dir)
                try:
                    with self._timer.time_stage("plip"):
                        interaction_sets = PLIPRunner(tmp_dir_path).analyze(complex_path)
                except Exception as exc:
                    self._plip_failure += 1
                    self._record_failure(
                        writer, identifier=identifier, pose=1, cid=None,
                        ligand_source=LigandSource.DOCKING_POSE.value,
                        stage="plip_analysis", exc=exc,
                    )
                    continue
                self._plip_success += 1

                try:
                    # DD-276: only the file's ligand's own PLIP site is
                    # scored; a refusal is a failure row, never zero rows.
                    records = normalize_interactions(
                        self._complex_file_ligand_site(complex_path, interaction_sets),
                        identifier=identifier, pose=1, docking_score=None,
                        ligand_source=LigandSource.DOCKING_POSE.value,
                        chemistry_basis=ChemistryBasis.HEAVY_ATOM.value,
                    )
                    # DD-274, contract A: a recorded atom id is a serial of
                    # THIS file. PLIP renumbers a verbatim file with serial
                    # holes (or dropped `...H` lines), so its ids are mapped
                    # back by coordinates; an unmappable id refuses the file.
                    records = remap_atom_ids(
                        records, plip_id_to_file_serial(complex_path),
                        context=f"'{complex_path.name}'",
                    )
                except Exception as exc:
                    self._record_failure(
                        writer, identifier=identifier, pose=1, cid=None,
                        ligand_source=LigandSource.DOCKING_POSE.value,
                        stage="interaction_normalization", exc=exc,
                    )
                    continue

                if self.config.keep_plip_output is not None:
                    self._preserve_plip_output(tmp_dir_path, identifier, 1)

            try:
                writer.write_records(records)
                writer.write_summary(ProcessingSummaryRecord(
                    identifier=identifier, pose=1, cid=None,
                    ligand_source=LigandSource.DOCKING_POSE.value,
                    status="ok" if records else "zero_interactions",
                    interaction_count=len(records),
                    chemistry_basis=ChemistryBasis.HEAVY_ATOM.value,
                ))
            except Exception as exc:
                self._record_failure(
                    writer, identifier=identifier, pose=1, cid=None,
                    ligand_source=LigandSource.DOCKING_POSE.value,
                    stage="csv_write", exc=exc,
                )
                continue

            self._chemistry_basis_counts[ChemistryBasis.HEAVY_ATOM.value] = (
                self._chemistry_basis_counts.get(ChemistryBasis.HEAVY_ATOM.value, 0) + 1
            )
            logger.info("'%s' pose 1: %d interaction(s) recorded.", identifier, len(records))

            if self._ranking_active:
                query_fp = fingerprint_from_records(
                    identifier, 1, records,
                    chemistry_basis=ChemistryBasis.HEAVY_ATOM.value,
                )
                eligibility_expression = self._workflow.eligibility_expression
                eligibility_pass = True
                eligibility_reason = ""
                if eligibility_expression is not None:
                    outcome = evaluate_expression_detailed(eligibility_expression, query_fp)
                    eligibility_pass = outcome.passed
                    eligibility_reason = outcome.reason
                self._ranking_rows.append(CompoundRankingRow(
                    compound_id=identifier,
                    representative_pose=1,
                    representative_pose_primary_metric=self._workflow.ranking_spec.primary_metric,
                    docking_engine="",
                    docking_score=None,
                    heavy_atom_count=None,
                    raw_scores={},
                    query_fingerprint=query_fp,
                    interaction_eligibility_pass=eligibility_pass,
                    interaction_eligibility_failure_reason=eligibility_reason,
                ))

    # ------------------------------------------------------

    def _run_interactions_csv_input(self, interactions_csv: Path, summary_csv: Path) -> None:
        """
        DD-183 item 7: `interactions_csv_input` -- skip reconstruction AND
        PLIP entirely. The supplied file (+ its `.summary.csv` sibling)
        must already be schema-equivalent to what `dock2md interactions`
        itself produces -- exactly the same contract the ranking-
        reference `interactions_csv` input and `dock2md rank` already
        enforce, reused here rather than a new validator (checked via the
        real `InteractionRecord.FIELDNAMES` header, not a hand-rolled
        schema).
        """

        source_summary = InteractionDatasetWriter.derive_summary_path(
            self.config.interactions_csv_input
        )
        if not source_summary.exists():
            raise FileParsingError(
                f"'{self.config.interactions_csv_input}' has no companion "
                f"summary CSV at the expected path '{source_summary}'."
            )
        _require_interaction_csv_header(self.config.interactions_csv_input)

        interactions_csv.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(self.config.interactions_csv_input, interactions_csv)
        shutil.copy2(source_summary, summary_csv)

        # DD-361: the coordinates file travels with the dataset when the
        # supplied one has it. It is optional here because a dataset
        # written before DD-361 has none, and that dataset is still a
        # complete input for everything this mode goes on to do.
        source_coordinates = InteractionDatasetWriter.derive_coordinates_path(
            self.config.interactions_csv_input
        )
        if source_coordinates.exists():
            shutil.copy2(
                source_coordinates,
                InteractionDatasetWriter.derive_coordinates_path(interactions_csv),
            )

        if self._ranking_active:
            # DD-507: forward eligibility_expression and reduce multi-pose
            # datasets to one representative row per compound, matching
            # docking mode and `dock2md rank --config` (DD-186 / DD-416).
            allow_scoreless = all(
                m in INTERACTION_DERIVED_METRICS
                for m in self._workflow.ranking_spec.metrics
            )
            reconstructed_rows, _skipped = reconstruct_ranking_rows(
                interactions_csv, summary_csv,
                primary_metric=self._workflow.ranking_spec.primary_metric,
                eligibility_expression=self._workflow.eligibility_expression,
                allow_scoreless=allow_scoreless,
            )
            self._ranking_rows = reduce_to_representative(
                reconstructed_rows,
                self._workflow.ranking_spec.primary_metric,
                interactions_csv,
            )

    # ------------------------------------------------------

    def _resolve_cid(self, dock_file: Path) -> Optional[int]:
        """
        Resolve a PubChem CID for this docking file under the
        currently selected identifier policy -- the two flags are
        deliberately NOT equivalent:

        * `--identifier-source pubchem`: the user has declared that
          this library's numeric identifiers ARE PubChem CIDs, so
          whatever `IdentifierResolver` already resolves the filename
          to is trusted directly (if it's purely numeric).
        * `--fetch-pubchem` (identifier_source left at "auto"): only
          an explicit, unambiguous marker in the filename counts --
          a bare numeric filename is never assumed to be a CID.

        Returns None if PubChem wasn't requested at all, or if the
        selected policy can't safely resolve a CID from this filename.
        """

        if self.config.identifier_source == "pubchem":
            return resolve_identifier_as_cid(IdentifierResolver.resolve(dock_file))

        if self.config.fetch_pubchem:
            return extract_explicit_cid(dock_file)

        return None

    # ------------------------------------------------------

    def _resolve_and_process(
        self,
        writer: InteractionDatasetWriter,
        *,
        dock_file: Path,
        identifier: str,
        pose: int,
        explicit_ligand: Optional[Path],
        container_entry: Optional[int] = None,
        raw_scores: Optional[dict] = None,
    ) -> Optional["ProcessOneResult"]:
        """
        Resolve the reference ligand through the full priority chain
        (explicit -> --ligand-dir -> co-located companion (DD-185) ->
        PubChem -> failure) and, if
        successful, reconstruct/analyze/normalize/record it. Shared by
        both single-file and batch modes so the resolution policy
        itself is defined in exactly one place.

        `container_entry` mirrors `DockingUnit.entry_index` -- `None`
        for every currently implemented (file-backed) engine, unchanged
        today; forwarded onto the shared `BuildEngine`'s config so a
        future container-backed engine's reconstruction resolves the
        exact same entry this job's score/identity came from.

        Any temporary PubChem SDF this resolves lives exactly as long
        as this one compound/pose's processing -- cleaned up in the
        `finally` below regardless of what happens downstream.
        """

        temp_dir: Optional[tempfile.TemporaryDirectory] = None
        cid: Optional[int] = None
        ligand_path: Optional[Path] = None
        ligand_source = "none"

        try:
            if explicit_ligand is not None:
                ligand_path, ligand_source = explicit_ligand, "explicit_ligand"

            else:
                if self._directory_matcher is not None:
                    matched = self._directory_matcher.find(dock_file, identity=identifier)
                    if matched is not None:
                        ligand_path, ligand_source = matched, "ligand_directory"

                if ligand_path is None:
                    #
                    # DD-185: unlike the explicit --ligand-dir tier
                    # above, ambiguity here is NOT a hard failure --
                    # `ColocatedLigandResolver` returns None for it, so
                    # this falls through to PubChem/failure exactly as
                    # if this tier didn't exist.
                    #
                    matched = self._colocated_resolver.find(dock_file, identity=identifier)
                    if matched is not None:
                        ligand_path, ligand_source = matched, "ligand_colocated"

            if ligand_path is None:
                cid = self._resolve_cid(dock_file)

                if cid is not None:
                    text = resolve_pubchem_sdf(
                        cid, self._pubchem_client, self._pubchem_cache
                    )
                    temp_dir = tempfile.TemporaryDirectory(prefix="dock2md_pubchem_")
                    ligand_path = Path(temp_dir.name) / f"cid{cid}.sdf"
                    ligand_path.write_text(text, encoding="utf-8")
                    ligand_source = "pubchem"

            #
            # Last-resort tier: no explicit/directory/PubChem reference
            # resolved, but the active engine adapter's own pose format
            # has been empirically validated as a trustworthy chemistry
            # source (DockingPose.chemistry, currently rDock/rxDock
            # only). `ligand_path` deliberately stays None here -- that
            # is exactly what routes BuildEngine into its native-
            # chemistry reconstruction branch instead of AtomMapper/
            # CoordinateTransfer (see engine.py::_reconstruct_md).
            #
            if ligand_path is None and self._engine_adapter.provides_native_chemistry:
                ligand_source = "docking_pose"

        except PubChemError as exc:
            self._record_failure(
                writer, identifier=identifier, pose=pose, cid=cid,
                ligand_source="none", stage="pubchem_retrieval", exc=exc,
            )
            return
        except Exception as exc:
            self._record_failure(
                writer, identifier=identifier, pose=pose, cid=cid,
                ligand_source="none", stage="ligand_resolution", exc=exc,
            )
            return

        try:
            if ligand_path is None and ligand_source != "docking_pose":
                self._record_failure(
                    writer, identifier=identifier, pose=pose, cid=cid,
                    ligand_source="none", stage="ligand_resolution",
                    exc=FileParsingError(
                        f"No reference ligand available for "
                        f"'{dock_file.name}' (identifier '{identifier}')."
                    ),
                )
                return

            self._build_engine.config.docking = dock_file
            self._build_engine.config.container_entry = container_entry
            self._build_engine.config.ligand = ligand_path

            return self._process_one(
                writer,
                dock_file=dock_file,
                identifier=identifier,
                pose=pose,
                ligand_path=ligand_path,
                ligand_source=ligand_source,
                cid=cid,
                raw_scores=raw_scores,
            )
        finally:
            if temp_dir is not None:
                temp_dir.cleanup()

    # ------------------------------------------------------

    def _process_one(
        self,
        writer: InteractionDatasetWriter,
        *,
        dock_file: Path,
        identifier: str,
        pose: int,
        ligand_path: Optional[Path],
        ligand_source: str,
        cid: Optional[int] = None,
        raw_scores: Optional[dict] = None,
    ) -> Optional["ProcessOneResult"]:
        """
        Reconstruct, analyze, normalize, and stream results for one
        compound/pose. Every stage is isolated so one failure is
        recorded and skipped rather than stopping the run; the
        temporary directory is always removed, success or failure.

        DD-166: returns a `ProcessOneResult` on success (`None` on any
        of the early-return failure paths, unchanged) so a caller that
        needs a ranking row (`_run_with_score_selection`, when ranking
        is active) can build one from the exact same `records`/
        `docking_score` this method already computes -- every existing
        caller that ignores the return value (the default) sees zero
        behavior change; `writer.write_records`/`write_summary` still
        run exactly as before.
        """

        stage = "reconstruction"

        if ligand_source == "docking_pose":
            chemistry_basis = ChemistryBasis.DOCKING_ENGINE_NATIVE_CHEMISTRY.value
        elif ligand_path is not None and ligand_path.suffix.lower() == PDBQT_EXTENSION:
            chemistry_basis = ChemistryBasis.PDBQT_EMBEDDED_SMILES.value
        else:
            chemistry_basis = ChemistryBasis.REFERENCE_CHEMISTRY.value

        try:
            with self._timer.time_stage("reconstruction"):
                complex_obj = self._build_engine.reconstruct(pose)
        except Exception as exc:
            self._reconstruction_failure += 1
            self._record_failure(
                writer, identifier=identifier, pose=pose, cid=cid,
                ligand_source=ligand_source, stage=stage, exc=exc,
            )
            return
        self._reconstruction_success += 1

        docking_score = complex_obj.docking_pose.score if complex_obj.docking_pose else None

        if self.config.keep_complexes is not None:
            #
            # Reuse the exact Complex just reconstructed -- no second
            # reconstruction -- and the existing ComplexWriter for
            # collision-safe {identifier}_pose{N}_complex.pdb naming.
            #
            try:
                self._build_engine.writer.write(
                    protein=complex_obj.protein,
                    ligand=complex_obj.ligand,
                    identifier=identifier,
                    pose=pose,
                    visualization=False,
                )
            except Exception:
                logger.exception(
                    "Failed to preserve complex for '%s' pose %d "
                    "(--keep-complexes); continuing.",
                    identifier, pose,
                )

        with tempfile.TemporaryDirectory(prefix="dock2md_plip_") as tmp_dir:
            tmp_dir_path = Path(tmp_dir)

            stage = "temporary_serialization"
            try:
                pdb_path = serialize_complex_for_plip(complex_obj, tmp_dir_path)
            except Exception as exc:
                self._record_failure(
                    writer, identifier=identifier, pose=pose, cid=cid,
                    ligand_source=ligand_source, stage=stage, exc=exc,
                )
                return

            stage = "plip_analysis"
            try:
                with self._timer.time_stage("plip"):
                    interaction_sets = PLIPRunner(tmp_dir_path).analyze(pdb_path)
            except Exception as exc:
                self._plip_failure += 1
                self._record_failure(
                    writer, identifier=identifier, pose=pose, cid=cid,
                    ligand_source=ligand_source, stage=stage, exc=exc,
                )
                return
            self._plip_success += 1

            stage = "interaction_normalization"
            try:
                # DD-276: only the ligand's own PLIP site is scored; a
                # refusal is a failure row in this stage, never zero
                # interactions.
                records = normalize_interactions(
                    select_ligand_site(
                        interaction_sets, complex_obj,
                        context=f"'{identifier}' pose {pose}",
                    ),
                    identifier=identifier,
                    pose=pose,
                    docking_score=docking_score,
                    ligand_source=ligand_source,
                    chemistry_basis=chemistry_basis,
                )
            except Exception as exc:
                self._record_failure(
                    writer, identifier=identifier, pose=pose, cid=cid,
                    ligand_source=ligand_source, stage=stage, exc=exc,
                )
                return

            if self.config.keep_plip_output is not None:
                self._preserve_plip_output(tmp_dir_path, identifier, pose)

        stage = "csv_write"
        try:
            writer.write_records(records)
            writer.write_summary(ProcessingSummaryRecord(
                identifier=identifier,
                pose=pose,
                cid=cid,
                ligand_source=ligand_source,
                status="ok" if records else "zero_interactions",
                interaction_count=len(records),
                chemistry_basis=chemistry_basis,
                heavy_atom_count=(
                    getattr(complex_obj.ligand, "heavy_atom_count", None) or None
                ),
                # M5: same score-provenance persistence as RunEngine's
                # post-gate summary rows, so `dock2md rank` over an
                # `interactions`-produced dataset reconstructs the same
                # population too (zero-interaction poses included --
                # the score comes from the reconstructed pose itself,
                # independent of what PLIP found). All-or-nothing per
                # the ProcessingSummaryRecord convention: a pose with
                # no parseable score leaves every column None.
                docking_engine=docking_score.engine if docking_score else None,
                score_name=docking_score.name if docking_score else None,
                score_value=docking_score.value if docking_score else None,
                score_direction=(
                    docking_score.direction.value if docking_score else None
                ),
                score_units=docking_score.units if docking_score else None,
                raw_scores_json=(
                    json.dumps(raw_scores, sort_keys=True) if raw_scores else None
                ),
            ))
        except Exception as exc:
            self._record_failure(
                writer, identifier=identifier, pose=pose, cid=cid,
                ligand_source=ligand_source, stage=stage, exc=exc,
            )
            return

        self._chemistry_basis_counts[chemistry_basis] = (
            self._chemistry_basis_counts.get(chemistry_basis, 0) + 1
        )

        logger.info(
            "'%s' pose %d: %d interaction(s) recorded.",
            identifier, pose, len(records),
        )

        heavy_atom_count = getattr(complex_obj.ligand, "heavy_atom_count", None)
        return ProcessOneResult(
            records=tuple(records), docking_score=docking_score,
            heavy_atom_count=heavy_atom_count, raw_scores=raw_scores,
        )

    # ------------------------------------------------------

    def _preserve_plip_output(self, tmp_dir: Path, identifier: str, pose: int) -> None:
        """Copy whatever PLIP itself wrote into the temp dir (e.g. the
        protonated structure) before it's removed."""

        destination = self.config.keep_plip_output / f"{identifier}_pose{pose}"

        try:
            destination.mkdir(parents=True, exist_ok=True)
            for artifact in tmp_dir.iterdir():
                if artifact.name == "complex.pdb":
                    continue
                shutil.copy2(artifact, destination / artifact.name)
        except Exception:
            logger.exception(
                "Failed to preserve PLIP output for '%s' pose %d; continuing.",
                identifier, pose,
            )

    # ------------------------------------------------------

    def _record_failure(
        self,
        writer: InteractionDatasetWriter,
        *,
        identifier: str,
        pose: Optional[int],
        cid: Optional[int],
        ligand_source: str,
        stage: str,
        exc: Exception,
    ) -> None:
        logger.warning(
            "Failed '%s' pose %s at stage '%s': %s: %s",
            identifier, pose, stage, type(exc).__name__, exc,
        )
        self._failure_reason_counts[stage] = self._failure_reason_counts.get(stage, 0) + 1
        writer.write_summary(ProcessingSummaryRecord(
            identifier=identifier,
            pose=pose,
            cid=cid,
            ligand_source=ligand_source,
            status="failed",
            interaction_count=0,
            chemistry_basis=ChemistryBasis.REFERENCE_CHEMISTRY.value,
            failure_stage=stage,
            exception_type=type(exc).__name__,
            message=str(exc),
        ))
