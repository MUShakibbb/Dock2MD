"""dock2md.workflow_config.types -- extracted from workflow_config.py (mechanical split, no logic change)."""

from __future__ import annotations

from ..ranking import (ALL_METRICS, GNINA_ONLY_METRICS, INTERACTION_DERIVED_METRICS, METRIC_BINDING_SITE_COVERAGE, METRIC_ESSENTIAL_RESIDUE_SATISFACTION, METRIC_FINGERPRINT_SIMILARITY, METRIC_KEY_CONTACT_SATISFACTION, POSE_SELECTABLE_METRICS, STRATEGY_LEXICOGRAPHIC, STRATEGY_RANK_SUM, STRATEGY_SINGLE, STRATEGY_WEIGHTED_RANK_SUM, GEOMETRY_OFF, WEIGHT_SUM_TOLERANCE, GeometryScoring, KeyContact, KeyContactSet, RankingSpec)
from ..requirement_expression import AllOf, AnyOf, ExactFeaturePredicate, Expression, ResidueEngagementPredicate
from ..utils import RunConfig
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Optional


class WorkflowConfigError(Exception):
    """A strict workflow-YAML parse/validation error (raised, never tolerated)."""


@dataclass
class WorkflowConfig:
    run_config: RunConfig
    schema_version: Optional[int]
    final_ranking_csv: Optional[Path]
    #
    # DD-135 removed `run_manifest_path`. The manifest LOCATION now
    # lives on `RunConfig.run_manifest`, resolved once at that
    # dataclass's boundary, so both entry points share one owner.
    # Keeping a parse-time copy here would leave a second, unread
    # source of truth for the same fact -- which is precisely the
    # dual-ownership shape DD-135 set out to remove.
    #
    ranking_spec: Optional[RankingSpec]
    eligibility_expression: Optional[Expression]
    eligibility_expression_text: Optional[str]
    key_contacts: Optional[KeyContactSet]
    key_contacts_text: Optional[str]
    # DD-074B: 'binding_requirements.mode: penalize' populates these
    # INSTEAD of eligibility_expression -- never both at once (mode is a
    # true either/or, §6a). An unweighted KeyContactSet (every predicate
    # weight fixed at 1.0), reusing the exact same real formula
    # key_contacts already uses -- no new aggregation mechanism.
    essential_residues: Optional[KeyContactSet]
    essential_residues_text: Optional[str]
    # DD-074C: 'ranking.binding_site' -- an unweighted KeyContactSet
    # (every residue engagement predicate weight fixed at 1.0), backing
    # 'binding_site_coverage'. Reuses the same real formula as
    # key_contacts/essential_residues -- no new aggregation mechanism.
    binding_site: Optional[KeyContactSet]
    binding_site_text: Optional[str]
    reference_fingerprint: Any  # InteractionFingerprint | None (kept loose to avoid import churn)
    reference_fingerprint_source: Optional[str]
    interactions_enabled: bool
    flexible_docking_enabled: bool
    flexible_docking_residues: tuple[str, ...]
    property_filter_enabled: bool
    property_filter_thresholds: dict
    admet_prediction_enabled: bool
    admet_endpoint_thresholds: dict
    effective_configuration: dict
    # DD-074A: one entry per deprecated old-vocabulary key/shape actually
    # present in the document (docs/RANKING_REDESIGN_PROPOSAL.md §8) --
    # empty for a document using only the new vocabulary, or only the old
    # one before this checkpoint existed. Never affects parsing/ranking
    # behavior; printed by the CLI (see cli.py's `Warning: {warning}`
    # convention, already used by `dock2md compare`).
    deprecation_warnings: tuple[str, ...]


@dataclass(frozen=True)
class ReferenceCompoundSpec:
    """
    DD-179 §7c: WHAT the user named as the reference, validated but not yet
    analysed.

    Config loading owns validation -- one form, the files exist, the suffix
    is one Dock2MD reads. Turning this into an `InteractionFingerprint` needs
    the receptor, a complex build and a PLIP run, which is preparation work
    with real cost and real failure modes; it happens at EXECUTION, through
    `reference_resolution.resolve_reference_compound`.

    That split is not tidiness. A user-supplied pose cannot be handed to PLIP
    as-is -- it has to be reconstructed against the workflow's receptor and
    re-serialized, by the same path the candidates take. Doing that inside a
    pure config parser would put a subprocess-equivalent step into
    `load_workflow_config`, and doing it any OTHER way than the candidate
    path would break the one guarantee that makes the comparison meaningful.
    """

    pose_path: Optional[Path] = None
    ligand_reference_path: Optional[Path] = None
    interactions_csv: Optional[Path] = None
    identifier: Optional[str] = None
    pose_index: Optional[int] = None
    # DD-190: pose-form-only. The compound_id this pose corresponds to in
    # the ranked population (e.g. "REFLIG"), so `reference_resolution.
    # _reference_identifier` can use it instead of falling back to the
    # pose file's own stem, which is never a valid identity for a
    # campaign-docked compound named under a different convention. `None`
    # preserves today's stem-based fallback unchanged for every existing
    # caller that doesn't set it.
    ranked_compound_id: Optional[str] = None
    section: str = "ranking.reference_compound"

    @property
    def is_pose_form(self) -> bool:
        return self.pose_path is not None

    def describe(self) -> str:
        if self.is_pose_form:
            described = str(self.pose_path)
            if self.ligand_reference_path is not None:
                described += f" (chemistry from {self.ligand_reference_path.name})"
            return described
        return str(self.interactions_csv)
