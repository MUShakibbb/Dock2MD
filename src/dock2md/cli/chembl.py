"""Part of the dock2md CLI -- see cli/__init__.py."""

from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path
from typing import Callable, Optional

from ..chembl_client import ChemblClient
from ..chembl_config import ChemblConfigError, load_chembl_config
from ..chembl_curation import (
    curate_activities,
    curate_inactives,
    format_funnel_summary,
    qualifying_active_activity_ids,
    select_molecule_ids,
    validate_target_identity,
    write_discordant_csv,
    write_metadata_csv,
)
from ..chembl_provenance import PCHEMBL_PREFILTER_NOTE, capture_chembl_retrieval_provenance
from ..chemistry import LigandComparator
from ..complex_preparation import prepare_complex
from ..constants import DEFAULT_VALIDATION_OUTPUT_DIR
from ..dependency_tracking import format_used_dependencies_summary, reset_dependency_tracking
from ..engine import BuildEngine
from ..exceptions import ChemblError, Dock2MDError
from ..fingerprint_engine import FingerprintEngine
from ..interactions_engine import InteractionsEngine
from ..ligand_preparer import write_batch_sdf
from ..md_project_init import (
    DEFAULT_MD_TEMPLATE,
    MD_TEMPLATE_NAMES,
    MDProjectInitConfig,
    MDProjectInitializer,
)
from ..parser import ComplexLigandParser
from ..receptor_ligand_extraction import (
    extract_and_clean_receptor,
    identify_receptor_bound_ligand,
)
from ..redocking_validation import RedockingValidator, ValidationConfig
from ..docking_runner import DockingBox
from ..reference_box import DEFAULT_AUTOBOX_PADDING, _box_from_coordinates
from ..project_init import (
    DEFAULT_TEMPLATE,
    ProjectInitConfig,
    ProjectInitializer,
    TEMPLATE_NAMES,
)
from ..ranking import (
    STRATEGY_LEXICOGRAPHIC,
    STRATEGY_RANK_SUM,
    STRATEGY_SINGLE,
    STRATEGY_WEIGHTED_RANK_SUM,
)
from ..rank_engine import RankConfig, RankEngine, RankError, load_rank_config
from ..run_engine import RunEngine
from ..screen_engine import ScreenEngine

_VALID_RANKING_STRATEGIES = frozenset({
    STRATEGY_SINGLE, STRATEGY_LEXICOGRAPHIC, STRATEGY_RANK_SUM, STRATEGY_WEIGHTED_RANK_SUM,
})
from ..validation import RESUME_MODES
from ..utils import (
    BuildConfig,
    AutoDiscovery,
    EXECUTION_ENGINES,
    FingerprintConfig,
    GNINA_SCORE_CHOICES,
    InteractionsConfig,
    POSE_SOURCE_ENGINES,
    RunConfig,
    ScreenConfig,
    SUPPORTED_ENGINES,
    resolve_feature_policy,
    resolve_feature_requirement,
)


class _ChemblMixin:
    def _chembl_command(self, subparsers):
        """
        DD-161: `dock2md chembl ...` -- ChEMBL active-compound
        acquisition/curation, a command GROUP with two sub-actions
        (`retrieve`, `resolve-target`), same nested pattern as `md`.
        Entirely separate from `filtering.yaml`/DD-160 (that governs
        chemical-property/ADMET filtering AFTER a compound library
        already exists; `chembl.yaml` governs which compounds/
        activity evidence enter one at all) and from every docking/MD
        command -- this group performs no docking, reconstruction, or
        simulation, and requires network access only for `retrieve`/
        `resolve-target` themselves. Every other Dock2MD command is
        unaffected and needs no ChEMBL/network access.
        """

        parser = subparsers.add_parser(
            "chembl", help="Acquire and curate ChEMBL active-compound data (DD-161).",
        )
        chembl_subparsers = parser.add_subparsers(dest="chembl_command", required=True)
        self._chembl_retrieve_command(chembl_subparsers)
        self._chembl_resolve_target_command(chembl_subparsers)

    def _chembl_retrieve_command(self, subparsers):
        parser = subparsers.add_parser(
            "retrieve",
            help="Retrieve and curate ChEMBL activity data for one target into a docking-ready SDF + metadata CSV.",
            description=(
                "Runs DD-161's full acquisition/curation pipeline from a "
                "'chembl.yaml' config: fetch the named target (refusing if "
                "its organism/target_type don't match the config's own "
                "'target.organism'/'target.target_type'), page through every "
                "matching activity record, evaluate each one's "
                "standard_type/standard_relation/standard_value/pchembl_value "
                "and any configured 'activity.quality'/'assay' filters (DD-162; "
                "optional, off by default) against the configured eligibility "
                "rule (never aggregated -- "
                "every qualifying activity for a retained molecule is "
                "preserved as its own evidence row), fetch structures for "
                "every retained molecule, then run them through Dock2MD's "
                "existing ligand-preparation pipeline (RDKit "
                "standardization/3D embedding, DD-045 duplicate-integrity "
                "checks) -- never a second chemistry implementation. Writes "
                "a docking-ready multi-molecule SDF, a per-activity metadata "
                "CSV, and a full provenance JSON (query, ChEMBL release, "
                "retrieval timestamp, funnel counts) into 'output.directory'. "
                "Requires network access to https://www.ebi.ac.uk/chembl/ -- "
                "no other Dock2MD command needs it."
            ),
        )
        parser.add_argument("config", type=Path, help="chembl.yaml (see templates/chembl.yaml).")
        parser.add_argument(
            "-o", "--output", "--out-dir", dest="out_dir", type=Path, default=None,
            help="Override the config's 'output.directory'.",
        )

    def _chembl_resolve_target_command(self, subparsers):
        parser = subparsers.add_parser(
            "resolve-target",
            help="Look up candidate ChEMBL targets for a UniProt accession (informational only).",
            description=(
                "Prints every ChEMBL target record matching the given "
                "UniProt accession -- target_chembl_id, preferred name, "
                "target_type, organism. Purely informational: this command "
                "NEVER selects a target automatically and its output never "
                "feeds directly into 'chembl retrieve'. A UniProt accession "
                "can back several target records (a single protein, a "
                "complex it participates in, a family) -- copy the exact "
                "target_chembl_id you intend into your own chembl.yaml's "
                "'target.chembl_id' after reviewing the candidates yourself."
            ),
        )
        parser.add_argument(
            "--uniprot", required=True, help="UniProt accession, e.g. 'P00533'.",
        )

    def _run_chembl(self, args: argparse.Namespace) -> int:
        if args.chembl_command == "retrieve":
            return self._run_chembl_retrieve(args)
        if args.chembl_command == "resolve-target":
            return self._run_chembl_resolve_target(args)
        self.parser.error(f"Unknown 'chembl' subcommand: {args.chembl_command!r}")
        return 2  # unreachable (parser.error exits), kept for clarity

    def _run_chembl_resolve_target(self, args: argparse.Namespace) -> int:
        client = ChemblClient()
        try:
            candidates = client.search_targets_by_uniprot(args.uniprot)
        except Exception as exc:
            print(f"ChEMBL target lookup failed: {exc}", file=sys.stderr)
            return 1

        if not candidates:
            print(f"No ChEMBL target found for UniProt accession '{args.uniprot}'.")
            return 1

        print(f"Candidate ChEMBL targets for UniProt accession '{args.uniprot}':\n")
        for candidate in candidates:
            print(f"  target_chembl_id: {candidate.get('target_chembl_id')}")
            print(f"  pref_name:        {candidate.get('pref_name')}")
            print(f"  target_type:      {candidate.get('target_type')}")
            print(f"  organism:         {candidate.get('organism')}")
            print()
        print(
            "This command never selects a target automatically. Copy the "
            "exact target_chembl_id you intend into your chembl.yaml's "
            "'target.chembl_id' after reviewing the candidates above yourself."
        )
        return 0

    def _run_chembl_retrieve(self, args: argparse.Namespace) -> int:
        try:
            config = load_chembl_config(args.config)
        except ChemblConfigError as exc:
            self.parser.error(f"chembl config: {exc}")
            return 2  # unreachable (parser.error exits), kept for clarity

        client = ChemblClient()
        target_record = client.fetch_target(config.target_chembl_id)
        validate_target_identity(target_record, config)
        status = client.fetch_status()

        activities = list(client.iter_activities(
            config.target_chembl_id,
            standard_types=config.activity_types,
            standard_relations=tuple(config.relation_allowed),
            pchembl_minimum=config.pchembl_minimum,
        ))
        # DD-288: measured inactives need EVERY measurement of the target
        # (not the actives' server-side relation/pChEMBL pre-filter), so
        # deciding that a molecule was never measured potent is possible.
        # Only fetched when `inactivity:` is enabled.
        # DD-412: from here to the structures, a failure with `inactivity:` on
        # loses the actives already retrieved (nothing is written until the
        # end), so say so. All or nothing stays: with `discordant:
        # exclude_from_both` the actives depend on the measurements, and the
        # actives alone would differ from a complete run.
        try:
            measurements = None
            if config.inactivity_enabled:
                measurements = list(client.iter_activities(
                    config.target_chembl_id, standard_types=config.activity_types,
                ))

            # DD-162: only fetch /assay confidence scores when the config
            # actually asks for them -- 'assay.confidence_score_min' unset
            # means zero extra network calls, identical to DD-161's
            # original behavior.
            assay_confidence_scores = None
            if config.assay_confidence_score_min is not None:
                unique_assay_ids = sorted({
                    record.get("assay_chembl_id")
                    for record in [*activities, *(measurements or [])]
                    if record.get("assay_chembl_id")
                })
                assay_confidence_scores = client.fetch_assays(unique_assay_ids)

            molecule_ids = {
                record.get("molecule_chembl_id") for record in activities
                if record.get("molecule_chembl_id")
            }
            if measurements is not None:
                # Structures only for molecules that can end up in an output.
                molecule_ids |= select_molecule_ids(
                    measurements, config, assay_confidence_scores, inactive=True,
                )
            molecule_structures = client.fetch_molecules(sorted(molecule_ids))
        except ChemblError as exc:
            if not config.inactivity_enabled:
                raise
            raise ChemblError(
                f"{exc} -- this failed after {len(activities)} activity record(s) "
                "were retrieved for the actives, while the inactives' data was being "
                "retrieved, and nothing is written until both are done: those actives "
                "are lost. activity.pchembl.minimum applies to the actives only and "
                "does not shorten the inactives query. Set inactivity.enabled: false "
                "to retrieve the actives alone, or re-run."
            ) from exc

        # DD-288: decide discordance BEFORE curating either set, so that
        # `inactivity.discordant: exclude_from_both` can keep the compound
        # out of the actives too.
        active_ids = {}
        exclude_from_actives = frozenset()
        if measurements is not None:
            active_ids = qualifying_active_activity_ids(
                activities, config, assay_confidence_scores,
            )
            if config.inactive_discordant == "exclude_from_both":
                exclude_from_actives = frozenset(active_ids) & select_molecule_ids(
                    measurements, config, assay_confidence_scores, inactive=True,
                )

        result = curate_activities(
            activities, target_record, config, molecule_structures, assay_confidence_scores,
            exclude_molecule_ids=exclude_from_actives,
        )
        inactive_result = None
        if measurements is not None:
            inactive_result = curate_inactives(
                measurements, target_record, config, molecule_structures,
                assay_confidence_scores, active_ids,
            )

        out_dir = args.out_dir or config.output_directory
        out_dir.mkdir(parents=True, exist_ok=True)
        target_slug = config.target_chembl_id

        sdf_path = None
        if "sdf" in config.output_formats and result.prepared_ligands:
            sdf_path = out_dir / f"{target_slug}_chembl.sdf"
            write_batch_sdf(result.prepared_ligands, sdf_path)

        metadata_csv_path = None
        if "csv" in config.output_formats:
            metadata_csv_path = out_dir / f"{target_slug}_chembl_metadata.csv"
            write_metadata_csv(result.metadata_rows, metadata_csv_path)

        inactive_sdf_path = inactive_metadata_csv_path = discordant_csv_path = None
        if inactive_result is not None:
            inactive_formats = config.effective_inactive_output_formats
            if "sdf" in inactive_formats and inactive_result.prepared_ligands:
                inactive_sdf_path = out_dir / f"{target_slug}_chembl_inactives.sdf"
                write_batch_sdf(inactive_result.prepared_ligands, inactive_sdf_path)
            if "csv" in inactive_formats:
                inactive_metadata_csv_path = out_dir / f"{target_slug}_chembl_inactives_metadata.csv"
                write_metadata_csv(inactive_result.metadata_rows, inactive_metadata_csv_path)
                discordant_csv_path = out_dir / f"{target_slug}_chembl_discordant.csv"
                write_discordant_csv(inactive_result.discordant, discordant_csv_path)

        provenance = capture_chembl_retrieval_provenance(
            config, target_record, status, result.funnel,
            sdf_path=sdf_path, metadata_csv_path=metadata_csv_path,
            inactive_funnel=inactive_result.funnel if inactive_result else None,
            discordant_molecules=len(inactive_result.discordant) if inactive_result else 0,
            inactive_sdf_path=inactive_sdf_path,
            inactive_metadata_csv_path=inactive_metadata_csv_path,
            discordant_csv_path=discordant_csv_path,
        )
        provenance_path = out_dir / f"{target_slug}_chembl_provenance.json"
        provenance.write(provenance_path)

        print(
            f"ChEMBL retrieval for target '{config.target_chembl_id}' "
            f"({target_record.get('pref_name')}) complete:"
        )
        if config.pchembl_minimum is not None:
            print(f"  pChEMBL >= {config.pchembl_minimum:g}: {PCHEMBL_PREFILTER_NOTE}")
        print(f"  activities retrieved:  {result.funnel.activities_retrieved}")
        print(f"  activities qualifying: {result.funnel.activities_qualifying}")
        print(f"  molecules considered:  {result.funnel.molecules_considered}")
        print(f"  molecules retained:    {result.funnel.molecules_retained}")
        if "sdf" in config.output_formats:
            print(f"  ligands with 3D SDF:   {len(result.prepared_ligands)}")
        else:
            print("  ligands with 3D SDF:   0 (sdf not requested -- 3D preparation skipped)")
        for line in format_funnel_summary(
            result.funnel, config.allow_salts, undefined_stereo=config.undefined_stereo,
        ):
            print(line)
        if sdf_path:
            print(f"  {sdf_path}")
        if metadata_csv_path:
            print(f"  {metadata_csv_path}")
        if inactive_result is not None:
            funnel = inactive_result.funnel
            print(
                f"  inactives (measured >= {config.inactive_threshold_value:g} "
                f"{config.inactive_threshold_unit}):"
            )
            for line in format_funnel_summary(
                funnel, config.allow_salts, undefined_stereo=config.undefined_stereo,
            ):
                print(f"  {line}")
            where = (
                "excluded from BOTH sets" if config.inactive_discordant == "exclude_from_both"
                else "excluded from inactives only"
            )
            print(
                f"    discordant (also active; {where}): {len(inactive_result.discordant)}"
            )
            for path in (inactive_sdf_path, inactive_metadata_csv_path, discordant_csv_path):
                if path:
                    print(f"  {path}")
        print(f"  {provenance_path}")
        return 0

