"""
fingerprint_engine.py

Orchestrates Dock2MD's `fingerprint` command: reads a finished
interaction dataset, builds fingerprints, and writes whichever export
forms were requested. Analogous in role to `BuildEngine`/
`InteractionsEngine`, but this one is a batch/offline analysis step
over a complete pair of CSVs, not a streaming per-compound pipeline --
there is nothing left to stream once interactions.csv already exists.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import logging

from . import __version__
from .fingerprint import FeatureSchema, FeatureSpaceMode, FingerprintDatasetError, normalize_residue_number
from .fingerprint_analysis import (
    compute_feature_prevalence,
    compute_interaction_type_prevalence,
    compute_pairwise_summary,
    compute_residue_prevalence,
    summarize_fingerprints,
    write_feature_prevalence_csv,
    write_fingerprint_summary_csv,
    write_interaction_type_prevalence_csv,
    write_residue_prevalence_csv,
)
from .fingerprint_dataset import (
    _row_residue_identity,
    build_fingerprints,
    find_reference,
    read_feature_schema_csv,
    read_interaction_rows,
    read_summary_rows,
    validate_reference_not_policy_emptied,
    write_comparison_csv,
    write_feature_schema_csv,
    write_matrix_csv,
    write_pairwise_csv,
    write_sparse_csv,
)
from .output_preflight import preflight_outputs
from .retention import parse_feature_key, validate_schema_within_policy, warn_if_requirement_absent_from_reference
from .retention_dataset import write_retention_detail_csv, write_screening_csv
from .run_manifest import (
    FingerprintStageDetail, FunnelCounts, RunManifest, StageTimer, capture_run_provenance,
)
from .utils import FingerprintConfig

logger = logging.getLogger(__name__)


def _warn_residues_absent_from_rows(interaction_rows, feature_policy, requirement, source) -> None:
    """
    DD-353: this command has no receptor, so a mistyped `--residues` /
    `--require-features` residue cannot be refused; it is indistinguishable
    from a real residue that no compound contacts. Say so instead of
    returning silently empty fingerprints. Warns once per absent residue.
    """

    wanted: dict[str, str] = {}
    if feature_policy.residue_mode in ("include", "exclude"):
        flag = "--residues" if feature_policy.residue_mode == "include" else "--exclude-residues"
        for identity in feature_policy.residues:
            wanted[str(identity)] = flag
    if requirement is not None:
        for feature in requirement.features:
            wanted.setdefault(parse_feature_key(feature).residue_key, "--require-features")
    if not wanted:
        return

    present = set()
    for row in interaction_rows:
        try:
            resnum = normalize_residue_number(row["protein_resnum"])
        except (FingerprintDatasetError, KeyError):
            continue  # build_fingerprints reports malformed rows itself
        present.add(str(_row_residue_identity(row, resnum)))

    for residue, flag in sorted(wanted.items()):
        if residue not in present:
            logger.warning(
                "%s: residue %s appears in no interaction row of %s -- check the chain, "
                "name and number; a mistyped residue matches nothing (DD-353).",
                flag, residue, source,
            )


class FingerprintEngine:
    """Builds and exports interaction fingerprints from a finished dataset."""

    def __init__(self, config: FingerprintConfig, *, report_failed_rows: bool = True):
        self.config = config
        #
        # DD-340: whether this engine reports each excluded compound/pose
        # itself. True for a standalone `fingerprint` run, which is the
        # only caller for whom these rows are news: it reads a summary CSV
        # some earlier, possibly separate, invocation wrote, so without
        # this the user would never hear which compounds were dropped.
        #
        # `ScreenEngine` passes False. It runs interactions as its stage 1,
        # and that stage already logged one warning per failure with the
        # same identifier, pose, stage and message -- so repeating them
        # here stated every failure twice in one command (three times with
        # the closing error), roughly 1000 lines for ~250 distinct causes
        # on a 500-compound screen. The count stays: the "Built N
        # fingerprint(s) (M failed compound/pose skipped)" line above is
        # emitted either way, so a screen still says how many were dropped,
        # and `interactions.summary.csv` remains the per-row record.
        #
        self._report_failed_rows = report_failed_rows

    def run(self) -> None:
        timer = StageTimer()

        #
        # Every requested output validated together, before the first
        # one (the sparse CSV, previously the first thing written
        # unconditionally) is created -- a later flag pointing at an
        # existing file, or two flags pointing at the same file, must
        # fail before anything is written, not after some outputs
        # already exist. `None` (not requested) is excluded, never a
        # planned output.
        #
        planned_outputs = {"output": self.config.output}

        for role, path in (
            ("matrix", self.config.matrix),
            ("comparison", self.config.comparison),
            ("screening", self.config.screening),
            ("retention_detail", self.config.retention_detail),
            ("pairwise", self.config.pairwise),
            ("feature_schema_output", self.config.feature_schema_output),
            ("run_manifest", self.config.run_manifest),
        ):
            if path is not None:
                planned_outputs[role] = path

        if self.config.summary_bundle is not None:
            planned_outputs["fingerprint_summary"] = self.config.summary_bundle / "fingerprint_summary.csv"
            planned_outputs["feature_prevalence"] = self.config.summary_bundle / "feature_prevalence.csv"
            planned_outputs["residue_prevalence"] = self.config.summary_bundle / "residue_prevalence.csv"
            planned_outputs["interaction_type_prevalence"] = (
                self.config.summary_bundle / "interaction_type_prevalence.csv"
            )

        preflight_outputs(planned_outputs, overwrite=self.config.overwrite)

        schema: FeatureSchema | None = None
        if self.config.feature_schema_input is not None:
            schema = read_feature_schema_csv(self.config.feature_schema_input)
            validate_schema_within_policy(schema, self.config.feature_policy)
            logger.info(
                "Using fixed feature schema '%s' (%d features, schema_id=%s).",
                self.config.feature_schema_input, len(schema.features), schema.schema_id,
            )

        interaction_rows = read_interaction_rows(self.config.interactions_csv)
        summary_rows = read_summary_rows(self.config.summary_csv)
        _warn_residues_absent_from_rows(
            interaction_rows, self.config.feature_policy, self.config.requirement,
            self.config.interactions_csv,
        )

        with timer.time_stage("fingerprint_construction"):
            fingerprints, failed_rows = build_fingerprints(
                interaction_rows, summary_rows, feature_policy=self.config.feature_policy,
            )

        logger.info(
            "Built %d fingerprint(s) (%d failed compound/pose skipped).",
            len(fingerprints), len(failed_rows),
        )

        for row in failed_rows if self._report_failed_rows else ():
            #
            # Failed compounds are already fully recorded in
            # interactions.summary.csv (that's where these rows came
            # from) -- logging rather than writing a second, redundant
            # "failed fingerprints" file.
            #
            # DD-340: skipped entirely when a caller has already reported
            # these same failures itself -- see this class's `__init__`.
            #
            logger.warning(
                "Excluded from fingerprints (failed): identifier '%s' "
                "pose %s, stage '%s': %s",
                row.get("identifier"), str(row.get("pose") or "").strip() or "(none)",
                row.get("failure_stage"), row.get("message"),
            )

        write_sparse_csv(fingerprints, self.config.output)
        logger.info("Sparse fingerprint CSV written to '%s'.", self.config.output)

        observed_outside_schema_count = None
        matrix_vocabulary_size = None

        if self.config.matrix is not None:
            matrix_result = write_matrix_csv(fingerprints, self.config.matrix, schema=schema)
            matrix_vocabulary_size = len(matrix_result.vocabulary)
            logger.info(
                "Dense matrix CSV written to '%s' (%d compounds/poses x %d features, "
                "feature_space_mode=%s).",
                self.config.matrix, len(fingerprints), matrix_vocabulary_size,
                schema.mode if schema is not None else FeatureSpaceMode.OBSERVED,
            )
            if matrix_result.observed_outside_schema:
                observed_outside_schema_count = len(matrix_result.observed_outside_schema)
                logger.warning(
                    "%d feature(s) observed in this dataset fall outside the "
                    "supplied fixed schema and were excluded from the matrix "
                    "(the frozen feature space was not changed): %s",
                    observed_outside_schema_count,
                    matrix_result.observed_outside_schema,
                )

        if self.config.feature_schema_output is not None:
            derived_schema = schema or FeatureSchema.from_fingerprints(fingerprints)
            write_feature_schema_csv(derived_schema, self.config.feature_schema_output)
            logger.info(
                "Feature schema CSV written to '%s' (%d features, schema_id=%s).",
                self.config.feature_schema_output, len(derived_schema.features),
                derived_schema.schema_id,
            )

        needs_reference = (
            self.config.comparison is not None
            or self.config.screening is not None
            or self.config.retention_detail is not None
        )

        if needs_reference:
            #
            # Resolved once and reused for all three reference-based
            # outputs below -- comparison (plain Jaccard-only),
            # screening (compact retention metrics), and
            # retention_detail (feature/residue lists) all compare the
            # same set of fingerprints against the same reference.
            #
            reference = find_reference(
                fingerprints, self.config.reference_id, self.config.reference_pose
            )

            #
            # find_reference stays identity-only; the policy/status
            # check is a separate, explicit step -- the reference's
            # ORIGINAL interactions.summary.csv status is looked up
            # here (not inside find_reference or
            # validate_reference_not_policy_emptied), independent of
            # feature-policy semantics.
            #
            reference_status = next(
                row["status"] for row in summary_rows
                if row["identifier"] == reference.identifier
                and str(row["pose"] or "").strip()  # DD-369: skip poseless rows
                and int(row["pose"]) == reference.pose
            )
            validate_reference_not_policy_emptied(reference, reference_status)

            #
            # Warning, not rejection (see validate_requirement_within_policy
            # in utils.py's config __post_init__ for the HARD-reject case,
            # which fires much earlier, before preflight): a required
            # feature absent from this specific reference's own features
            # is unusual -- it tests an independent structural criterion,
            # not reference-retention -- but not impossible.
            #
            warn_if_requirement_absent_from_reference(self.config.requirement, reference)

            if self.config.comparison is not None:
                write_comparison_csv(fingerprints, reference, self.config.comparison)
                logger.info(
                    "Reference comparison CSV written to '%s' (reference: "
                    "identifier '%s' pose %d).",
                    self.config.comparison, reference.identifier, reference.pose,
                )

            if self.config.screening is not None:
                write_screening_csv(
                    fingerprints, reference, self.config.screening,
                    requirement=self.config.requirement,
                )
                logger.info(
                    "Retention screening CSV written to '%s' (reference: "
                    "identifier '%s' pose %d).",
                    self.config.screening, reference.identifier, reference.pose,
                )

            if self.config.retention_detail is not None:
                write_retention_detail_csv(
                    fingerprints, reference, self.config.retention_detail,
                    requirement=self.config.requirement,
                )
                logger.info(
                    "Retention detail CSV written to '%s' (reference: "
                    "identifier '%s' pose %d).",
                    self.config.retention_detail, reference.identifier, reference.pose,
                )

        if self.config.pairwise is not None:
            logger.warning(
                "Computing pairwise similarity for %d fingerprints -- "
                "O(n^2); this is an explicit, opt-in operation.",
                len(fingerprints),
            )
            with timer.time_stage("similarity_analysis"):
                write_pairwise_csv(fingerprints, self.config.pairwise)
            logger.info("Pairwise similarity matrix written to '%s'.", self.config.pairwise)

        pairwise_summary = None
        if self.config.summary_bundle is not None:
            with timer.time_stage("summary_analysis"):
                fp_summary = summarize_fingerprints(fingerprints)
                if len(fingerprints) >= 2:
                    pairwise_summary = compute_pairwise_summary(fingerprints)

                write_fingerprint_summary_csv(
                    fp_summary, self.config.summary_bundle / "fingerprint_summary.csv",
                    pairwise_summary=pairwise_summary,
                )
                write_feature_prevalence_csv(
                    compute_feature_prevalence(fingerprints),
                    self.config.summary_bundle / "feature_prevalence.csv",
                )
                write_residue_prevalence_csv(
                    compute_residue_prevalence(fingerprints),
                    self.config.summary_bundle / "residue_prevalence.csv",
                )
                write_interaction_type_prevalence_csv(
                    compute_interaction_type_prevalence(fingerprints),
                    self.config.summary_bundle / "interaction_type_prevalence.csv",
                )
            logger.info(
                "Generic fingerprint analysis bundle written to '%s'.",
                self.config.summary_bundle,
            )

        if self.config.run_manifest is not None:
            #
            # fingerprint_count lives in FunnelCounts (it is the one
            # identity-level lifecycle number this stage contributes),
            # never in FingerprintStageDetail -- every other field here
            # is stage-specific detail, never a funnel/lifecycle count,
            # so combine_screen_manifest can safely carry it through
            # without risk of double-counting anything (see
            # run_manifest.py).
            #
            funnel = FunnelCounts(fingerprint_count=len(fingerprints))
            stage_detail = FingerprintStageDetail(
                feature_policy_id=self.config.feature_policy.policy_id,
                feature_policy=self.config.feature_policy.policy_string,
                requirement_policy_id=(
                    self.config.requirement.requirement_policy_id
                    if self.config.requirement is not None else None
                ),
                requirement_policy=(
                    self.config.requirement.requirement_policy_string
                    if self.config.requirement is not None else None
                ),
                feature_space_mode=(schema.mode if schema is not None else (
                    FeatureSpaceMode.OBSERVED if self.config.matrix is not None else None
                )),
                observed_feature_count=matrix_vocabulary_size if schema is None else None,
                schema_feature_count=len(schema.features) if schema is not None else None,
                feature_schema_id=schema.schema_id if schema is not None else None,
                observed_outside_schema_count=observed_outside_schema_count,
                empty_fingerprint_count=sum(1 for fp in fingerprints if fp.feature_count == 0),
                pairwise_exported=self.config.pairwise is not None,
                pairwise_entity_count=len(fingerprints) if self.config.pairwise is not None else None,
                stage_timings_seconds=timer.stages or None,
            )
            manifest = RunManifest(
                command="fingerprint", dock2md_version=__version__,
                funnel=funnel, fingerprint_stage=stage_detail,
                provenance=capture_run_provenance(),
            )
            manifest.write(self.config.run_manifest)
            logger.info("Run manifest written to '%s'.", self.config.run_manifest)
