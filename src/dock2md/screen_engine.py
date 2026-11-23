"""
screen_engine.py

Orchestrates Dock2MD's `screen` command: docking -> InteractionsEngine
-> FingerprintEngine -> reference retention screening, behind one
command with one output directory and one upfront preflight.

This module is workflow orchestration only. It introduces no new
scientific calculation, ranking, interaction definition, fingerprint
definition, retention formula, reconstruction chemistry, or PLIP
behavior -- every scientific step is delegated to the existing,
unmodified `InteractionsEngine`/`FingerprintEngine`. `ScreenEngine`
only:

* fixes the seven default output paths under one output directory,
* validates all of them atomically before any processing starts
  (via `output_preflight.py`, the same utility `interactions`/
  `fingerprint` already use),
* calls the two existing engines in sequence, verifying each stage's
  expected outputs actually exist before moving on,
* and reads the already-produced CSVs to report existing metrics --
  it never computes a new one.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import csv
import json
import logging
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

from .exceptions import ScreenError
from .fingerprint_dataset import read_interaction_rows, read_summary_rows
from .publication_provenance import (
    format_dependency_summary_lines, write_citation_file, write_provenance_markdown,
)
from .run_manifest import RunManifest, combine_screen_manifest
from .fingerprint_engine import FingerprintEngine
from .interaction_dataset import InteractionDatasetWriter
from .interactions_engine import InteractionsEngine
from .output_preflight import check_existing_outputs, check_output_collisions
from .score_selection import (
    REASON_REJECTED_CUTOFF,
    REASON_REJECTED_NONBEST_COMPOUND_POSE,
    REASON_REJECTED_TOP_N,
    REASON_REJECTED_TOP_PERCENT,
)
from .utils import FingerprintConfig, InteractionsConfig, ScreenConfig

logger = logging.getLogger(__name__)


#
# Which user-facing flag produced each controlled rejection reason.
# Presentation only -- the vocabulary itself is owned by
# score_selection.py and is never redefined here.
#
_REJECTION_REASON_FLAGS = {
    REASON_REJECTED_CUTOFF: "--score-cutoff",
    REASON_REJECTED_TOP_PERCENT: "--top-percent",
    REASON_REJECTED_TOP_N: "--top-n",
    REASON_REJECTED_NONBEST_COMPOUND_POSE: "--selection-unit compound",
}


# ==========================================================
# Screen Result
# ==========================================================


@dataclass(frozen=True, slots=True)
class ScreenResult:
    """
    A concise summary of one completed screen run, built entirely by
    reading the CSVs the run itself just produced -- no new counting
    logic duplicated inside the scientific engines, no interpretation
    (ranking, hit/non-hit labeling) beyond what already exists in
    those files.
    """

    output_directory: Path
    reference_id: str
    reference_pose: int

    discovered_jobs: int
    successful_jobs: int
    zero_interaction_jobs: int
    failed_jobs: int

    normalized_interaction_rows: int
    fingerprint_count: int
    screening_row_count: int

    interactions_csv: Path
    summary_csv: Path
    fingerprints_csv: Path
    comparison_csv: Path
    screening_csv: Path
    retention_detail_csv: Path


# ==========================================================
# Screen Engine
# ==========================================================


class ScreenEngine:
    """Runs the full docking -> interactions -> fingerprint -> retention workflow."""

    def __init__(self, config: ScreenConfig):
        self.config = config
        #
        # Filled in by the interactions stage from the engine's own
        # post-run `selection_exclusions` map: (identifier, pose) ->
        # controlled rejection reason, for candidates that WERE
        # discovered and scored but did not survive selection.
        #
        self._selection_exclusions: dict[tuple[str, int], str] = {}

    # ------------------------------------------------------

    def run(self) -> ScreenResult:
        output_dir = self.config.output_directory

        interactions_csv = output_dir / "interactions.csv"
        summary_csv = InteractionDatasetWriter.derive_summary_path(interactions_csv)
        fingerprints_csv = output_dir / "fingerprints.csv"
        comparison_csv = output_dir / "comparison.csv"
        screening_csv = output_dir / "screening.csv"
        retention_detail_csv = output_dir / "retention_detail.csv"

        #
        # --scores-output is a boolean on ScreenConfig (like
        # --keep-complexes/--keep-plip-output): screen fixes its
        # location under the output directory rather than accepting an
        # arbitrary path, consistent with the rest of screen's output
        # layout policy.
        #
        scores_output_csv = (
            output_dir / "docking_scores.csv" if self.config.scores_output else None
        )
        feature_schema_output_csv = (
            output_dir / "feature_schema.csv" if self.config.feature_schema_output else None
        )
        summary_bundle_dir = (
            output_dir / "summary" if self.config.summary_bundle else None
        )
        run_manifest_json = (
            output_dir / "run_manifest.json" if self.config.run_manifest else None
        )

        output_roles = {
            "interactions": interactions_csv,
            "summary": summary_csv,
            "interaction_coordinates": InteractionDatasetWriter.derive_coordinates_path(
                interactions_csv
            ),
            "fingerprints": fingerprints_csv,
            "comparison": comparison_csv,
            "screening": screening_csv,
            "retention_detail": retention_detail_csv,
        }
        if scores_output_csv is not None:
            output_roles["scores_output"] = scores_output_csv
        if feature_schema_output_csv is not None:
            output_roles["feature_schema_output"] = feature_schema_output_csv
        if summary_bundle_dir is not None:
            output_roles["summary_bundle_fingerprint_summary"] = summary_bundle_dir / "fingerprint_summary.csv"
            output_roles["summary_bundle_feature_prevalence"] = summary_bundle_dir / "feature_prevalence.csv"
            output_roles["summary_bundle_residue_prevalence"] = summary_bundle_dir / "residue_prevalence.csv"
            output_roles["summary_bundle_interaction_type_prevalence"] = (
                summary_bundle_dir / "interaction_type_prevalence.csv"
            )
        if run_manifest_json is not None:
            output_roles["run_manifest"] = run_manifest_json

        #
        # scores_input/feature_schema_input participate only in the
        # collision check (they must never resolve to the same path as
        # any planned screen output) -- never the existing-file check,
        # since they're required, pre-existing inputs.
        #
        collision_roles = dict(output_roles)
        if self.config.scores_input is not None:
            collision_roles["scores_input"] = self.config.scores_input
        if self.config.feature_schema_input is not None:
            collision_roles["feature_schema_input"] = self.config.feature_schema_input

        #
        # The complete screen-owned output set (+ scores_input
        # collision) validated atomically before stage 1 starts --
        # reconstruction/PLIP never begin if any output already exists
        # (overwrite=False) or if two paths resolve to the same file.
        # This is deliberately independent of, and in addition to,
        # InteractionsEngine's/FingerprintEngine's own internal
        # preflights (each of which only knows about its own outputs).
        #
        check_output_collisions(collision_roles)
        if not self.config.overwrite:
            check_existing_outputs(output_roles)

        logger.info("Starting Dock2MD screening workflow.")
        logger.info("Stage 1/2: interaction analysis.")

        interactions_manifest_json = (
            output_dir / "_interactions_run_manifest.json" if run_manifest_json is not None else None
        )
        self._run_interactions_stage(interactions_csv, scores_output_csv, interactions_manifest_json)

        if not interactions_csv.exists() or not summary_csv.exists():
            raise ScreenError(
                "Screen workflow failed at stage 'interactions': "
                "InteractionsEngine completed without producing the "
                f"expected dataset ('{interactions_csv}' / '{summary_csv}').",
                fix_suggestion=(
                    "No fingerprint stage was started; inspect the "
                    "interactions-stage log output above."
                ),
            )

        #
        # Diagnosability gate between the two stages: score selection
        # ran in stage 1, the reference is resolved in stage 2, and a
        # selection-rejected candidate leaves NO trace in
        # interactions.csv/interactions.summary.csv -- so stage 2 alone
        # can only ever report "not found". Checked here, where both
        # stages' information is available, before any fingerprint
        # output is written.
        #
        self._check_reference_survived_selection(interactions_csv, summary_csv)

        logger.info("Stage 2/2: fingerprint and retention analysis.")

        self._run_fingerprint_stage(
            interactions_csv, summary_csv, fingerprints_csv,
            comparison_csv, screening_csv, retention_detail_csv,
            feature_schema_output_csv, summary_bundle_dir, run_manifest_json,
        )

        if run_manifest_json is not None:
            #
            # Compose the two sub-engines' own manifests into one file
            # at screen's own fixed path -- semantically, via
            # combine_screen_manifest, never by summing shared lifecycle/
            # funnel fields (a screen run is one workflow lifecycle;
            # InteractionsEngine and FingerprintEngine each observed a
            # different SLICE of it, not two independent counts of the
            # same entities). The two temporary per-stage manifests are
            # removed afterward; they are an implementation detail of
            # the composition, not a screen output.
            #
            interactions_manifest = RunManifest.from_dict(
                json.loads(interactions_manifest_json.read_text(encoding="utf-8"))
            )
            fingerprint_manifest = RunManifest.from_dict(
                json.loads(run_manifest_json.read_text(encoding="utf-8"))
            )
            combined = combine_screen_manifest(interactions_manifest, fingerprint_manifest)
            combined.write(run_manifest_json)
            interactions_manifest_json.unlink(missing_ok=True)

            #
            # DD-173: `screen` is a YAML-driven workflow (like `run`/
            # `md run`/`interactions --config`) -- it gets the same
            # CITATION.txt/PROVENANCE.md siblings, from the SAME
            # write_citation_file/write_provenance_markdown machinery.
            # Best-effort: a failure here must never turn an otherwise-
            # successful screen into a failure.
            #
            try:
                citation_path = run_manifest_json.parent / "CITATION.txt"
                provenance_path = run_manifest_json.parent / "PROVENANCE.md"
                write_citation_file(citation_path, combined)
                write_provenance_markdown(
                    provenance_path, combined,
                    receptor=self.config.receptor, ligands=str(self.config.docking),
                    citation_path=citation_path, run_manifest_path=run_manifest_json,
                )
                logger.info("Wrote publication provenance: %s, %s", provenance_path, citation_path)
                summary = format_dependency_summary_lines(combined)
                if summary:
                    # DD-334: one line, one channel -- see the identical
                    # site in `interactions_engine._write_run_manifest`.
                    print(
                        f"Dependencies used: {', '.join(summary)} "
                        f"(full citation list: {citation_path})"
                    )
            except Exception:
                logger.warning(
                    "Failed to write PROVENANCE.md/CITATION.txt -- run_manifest.json "
                    "was written successfully regardless.", exc_info=True,
                )

        for path in (fingerprints_csv, comparison_csv, screening_csv, retention_detail_csv):
            if not path.exists():
                raise ScreenError(
                    f"Screen workflow failed at stage 'fingerprint': "
                    f"expected output '{path}' was not created.",
                    fix_suggestion=(
                        "The interaction dataset "
                        f"('{interactions_csv}' / '{summary_csv}') was "
                        "preserved; inspect the fingerprint-stage log "
                        "output above."
                    ),
                )

        result = self._summarize(
            interactions_csv, summary_csv, fingerprints_csv, screening_csv,
            comparison_csv, retention_detail_csv,
        )

        logger.info("Screening workflow completed.")
        logger.info("Interactions CSV: %s", interactions_csv)
        logger.info("Summary CSV: %s", summary_csv)
        logger.info(
            "Interaction coordinates CSV: %s",
            InteractionDatasetWriter.derive_coordinates_path(interactions_csv),
        )
        logger.info("Fingerprints CSV: %s", fingerprints_csv)
        logger.info("Comparison CSV: %s", comparison_csv)
        logger.info("Screening CSV: %s", screening_csv)
        logger.info("Retention detail CSV: %s", retention_detail_csv)
        if scores_output_csv is not None:
            logger.info("Docking scores CSV: %s", scores_output_csv)
        if feature_schema_output_csv is not None:
            logger.info("Feature schema CSV: %s", feature_schema_output_csv)
        if summary_bundle_dir is not None:
            logger.info("Generic fingerprint analysis bundle: %s", summary_bundle_dir)
        if run_manifest_json is not None:
            logger.info("Run manifest: %s", run_manifest_json)
        else:
            # DD-173: no --run-manifest, so no citation-report infra to
            # hang a full report off of, but the concise summary is
            # cheap and this run may still have used real dependencies.
            from .dependency_tracking import format_used_dependencies_summary

            summary = format_used_dependencies_summary()
            if summary:
                print(summary)

        return result

    # ------------------------------------------------------

    def _run_interactions_stage(
        self, interactions_csv: Path, scores_output_csv: Optional[Path],
        run_manifest_json: Optional[Path] = None,
    ) -> None:
        config = InteractionsConfig(
            receptor=self.config.receptor,
            docking=self.config.docking,
            csv_output=interactions_csv,
            ligand=self.config.ligand,
            ligand_dir=self.config.ligand_dir,
            poses=self.config.poses,
            mode=self.config.mode,
            include_hetatm=self.config.include_hetatm,
            validate=self.config.validate,
            fetch_pubchem=self.config.fetch_pubchem,
            identifier_source=self.config.identifier_source,
            #
            # Fixed, predictable subdirectories under the screen
            # output directory -- keeps the whole run self-contained
            # in one place rather than accepting an arbitrary
            # user-specified path (see ScreenConfig's docstring).
            #
            keep_complexes=(
                self.config.output_directory / "complexes"
                if self.config.keep_complexes else None
            ),
            keep_plip_output=(
                self.config.output_directory / "plip_output"
                if self.config.keep_plip_output else None
            ),
            #
            # Docking-score discovery/selection is entirely owned by
            # InteractionsConfig/InteractionsEngine -- ScreenEngine
            # never parses PDBQT scores, reads the score CSV, or ranks
            # candidates itself; these are a straight pass-through of
            # the same configuration `interactions` itself exposes.
            #
            scores_input=self.config.scores_input,
            scores_output=scores_output_csv,
            score_cutoff=self.config.score_cutoff,
            top_percent=self.config.top_percent,
            top_n=self.config.top_n,
            selection_unit=self.config.selection_unit,
            #
            # Safe to pass straight through: the screen-level preflight
            # above already established, atomically, that it's safe to
            # proceed (either nothing existed, or --overwrite was
            # given) -- InteractionsEngine's own internal preflight
            # only re-checks the paths it owns (interactions_csv/
            # summary_csv/scores_output), which is redundant here but
            # harmless, not a source of spurious rejection.
            #
            overwrite=self.config.overwrite,
            quiet=self.config.quiet,
            run_manifest=run_manifest_json,
            engine=self.config.engine,
            gnina_score=self.config.gnina_score,
        )

        #
        # DD-334: this engine is stage 1 of a screen, not a standalone
        # run. `ScreenEngine.run` prints the combined citation summary
        # once every stage has finished, so the stage must not print its
        # own -- that is what made a successful screen restate the line
        # verbatim on its second line of output.
        #
        engine = InteractionsEngine(config, emit_citation_summary=False)

        try:
            engine.run()
        except Exception as exc:
            raise ScreenError(
                f"Screen workflow failed at stage 'interactions': {exc}",
                fix_suggestion="No fingerprint stage was started.",
            ) from exc

        #
        # Read AFTER a successful run only -- a partially-populated map
        # from a crashed stage would be a worse diagnostic than none.
        # `getattr` keeps this tolerant of a test double / alternative
        # engine implementation that doesn't expose the attribute:
        # the absence of exclusion information degrades to today's
        # behavior, never to a crash.
        #
        self._selection_exclusions = dict(getattr(engine, "selection_exclusions", {}) or {})

    # ------------------------------------------------------

    def _check_reference_survived_selection(
        self, interactions_csv: Path, summary_csv: Path,
    ) -> None:
        """
        `screen` applies docking-score selection (--score-cutoff /
        --top-percent / --top-n, at --selection-unit granularity) in
        stage 1, and resolves --reference-id/--reference-pose in stage
        2. The reference is deliberately NOT exempt from selection --
        that is the documented, unchanged behavior and this method does
        not alter it. What it changes is only what the user is TOLD
        when the two interact: a candidate rejected by selection is
        never reconstructed and never analyzed, so it has no row in
        interactions.csv or interactions.summary.csv at all, and
        `fingerprint_dataset.find_reference` -- which sees only those
        two files -- can report nothing better than "it may not exist
        in the dataset, or may correspond to a failed compound".

        ScreenEngine is the one layer that holds both facts, so the
        distinction is drawn here: if the requested reference appears
        in the interactions stage's own record of policy-excluded
        candidates, it was discovered, scored, and then excluded --
        stated as such, naming the flag responsible, before any
        fingerprint output is written. Anything else (present in the
        dataset, or genuinely never discovered) is left entirely to
        stage 2's existing behavior.
        """

        key = (self.config.reference_id, self.config.reference_pose)
        reason = self._selection_exclusions.get(key)

        if reason is None:
            return

        flag = _REJECTION_REASON_FLAGS.get(reason)
        policy = (
            f"--score-cutoff {self.config.score_cutoff}"
            if self.config.score_cutoff is not None
            else f"--top-percent {self.config.top_percent}"
            if self.config.top_percent is not None
            else f"--top-n {self.config.top_n}"
            if self.config.top_n is not None
            else "no score-selection policy"
        )
        cause = (
            f"the active selection policy ({policy}, "
            f"--selection-unit {self.config.selection_unit})"
            if flag is None else
            f"{flag} (active policy: {policy}, "
            f"--selection-unit {self.config.selection_unit})"
        )

        raise ScreenError(
            f"Screen workflow stopped before stage 'fingerprint': the "
            f"requested reference identifier '{self.config.reference_id}' "
            f"pose {self.config.reference_pose} WAS discovered and scored, "
            f"but was excluded by {cause} "
            f"[selection_reason='{reason}']. Excluded candidates are never "
            f"reconstructed or analyzed, so the reference has no entry in "
            f"the interaction dataset and no fingerprint to compare "
            f"against. The reference is not exempt from score selection.",
            fix_suggestion=(
                "Widen the selection policy so the reference is retained "
                "(a larger --top-n/--top-percent, a less strict "
                "--score-cutoff, or --selection-unit pose if a non-best "
                "pose of the reference compound was requested), or choose "
                "a reference the policy selects. Re-running with "
                "--scores-output writes every candidate's score and "
                "selection_reason for inspection. The interaction dataset "
                f"('{interactions_csv}' / '{summary_csv}') was preserved."
            ),
        )

    # ------------------------------------------------------

    def _run_fingerprint_stage(
        self,
        interactions_csv: Path,
        summary_csv: Path,
        fingerprints_csv: Path,
        comparison_csv: Path,
        screening_csv: Path,
        retention_detail_csv: Path,
        feature_schema_output_csv: Optional[Path] = None,
        summary_bundle_dir: Optional[Path] = None,
        run_manifest_json: Optional[Path] = None,
    ) -> None:
        config = FingerprintConfig(
            interactions_csv=interactions_csv,
            summary_csv=summary_csv,
            output=fingerprints_csv,
            #
            # No --matrix, no --pairwise: screen is the scalable,
            # reference-based screening path. Dense feature matrices
            # and O(n^2) pairwise comparison remain explicit,
            # standalone `fingerprint` workflows.
            #
            reference_id=self.config.reference_id,
            reference_pose=self.config.reference_pose,
            comparison=comparison_csv,
            screening=screening_csv,
            retention_detail=retention_detail_csv,
            #
            # Same shared FeaturePolicy screen resolved from its own
            # --interaction-types/--exclude-interaction-types/--residues/
            # --exclude-residues flags -- one definition, reaching
            # build_fingerprints() through the identical FingerprintEngine
            # path standalone `fingerprint` uses, so both commands
            # resolve equivalent filter definitions identically.
            #
            feature_policy=self.config.feature_policy,
            requirement=self.config.requirement,
            #
            # Same reasoning as the interactions stage: the screen-
            # level preflight already validated the complete output
            # set atomically before stage 1 began, and FingerprintConfig's
            # own outputs (fingerprints/comparison/screening/detail)
            # never overlap with InteractionsConfig's outputs
            # (interactions/summary), so passing the same overwrite
            # value through cannot cause this stage to reject files the
            # previous stage of this same run just created.
            #
            overwrite=self.config.overwrite,
            quiet=self.config.quiet,
            feature_schema_output=feature_schema_output_csv,
            summary_bundle=summary_bundle_dir,
            run_manifest=run_manifest_json,
        )

        try:
            #
            # DD-340: stage 1 already logged one warning per failed
            # compound/pose, with the same identifier, pose, stage and
            # message, so the stage-2 per-row warnings were pure
            # restatement inside a screen. The count line and
            # `interactions.summary.csv` still report them.
            #
            FingerprintEngine(config, report_failed_rows=False).run()
        except Exception as exc:
            raise ScreenError(
                f"Screen workflow failed at stage 'fingerprint': {exc}",
                fix_suggestion=(
                    f"The interaction dataset ('{interactions_csv}' / "
                    f"'{summary_csv}') was preserved."
                ),
            ) from exc

    # ------------------------------------------------------

    def _summarize(
        self,
        interactions_csv: Path,
        summary_csv: Path,
        fingerprints_csv: Path,
        screening_csv: Path,
        comparison_csv: Path,
        retention_detail_csv: Path,
    ) -> ScreenResult:
        """
        Every count below is read directly from a CSV the run itself
        already produced -- no new scientific counting logic, no
        ranking, no hit/non-hit interpretation. `status` values
        ("ok"/"zero_interactions"/"failed") are exactly the existing
        `ProcessingSummaryRecord` vocabulary, not redefined here.
        """

        summary_rows = read_summary_rows(summary_csv)
        interaction_rows = read_interaction_rows(interactions_csv)

        successful_jobs = sum(1 for row in summary_rows if row["status"] == "ok")
        zero_interaction_jobs = sum(
            1 for row in summary_rows if row["status"] == "zero_interactions"
        )
        failed_jobs = sum(1 for row in summary_rows if row["status"] == "failed")

        with fingerprints_csv.open("r", newline="", encoding="utf-8") as handle:
            fingerprint_count = sum(1 for _ in csv.DictReader(handle))

        with screening_csv.open("r", newline="", encoding="utf-8") as handle:
            screening_row_count = sum(1 for _ in csv.DictReader(handle))

        return ScreenResult(
            output_directory=self.config.output_directory,
            reference_id=self.config.reference_id,
            reference_pose=self.config.reference_pose,
            discovered_jobs=len(summary_rows),
            successful_jobs=successful_jobs,
            zero_interaction_jobs=zero_interaction_jobs,
            failed_jobs=failed_jobs,
            normalized_interaction_rows=len(interaction_rows),
            fingerprint_count=fingerprint_count,
            screening_row_count=screening_row_count,
            interactions_csv=interactions_csv,
            summary_csv=summary_csv,
            fingerprints_csv=fingerprints_csv,
            comparison_csv=comparison_csv,
            screening_csv=screening_csv,
            retention_detail_csv=retention_detail_csv,
        )
