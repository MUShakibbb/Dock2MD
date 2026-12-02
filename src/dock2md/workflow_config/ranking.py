"""dock2md.workflow_config.ranking -- extracted from workflow_config.py (mechanical split, no logic change)."""

from __future__ import annotations

from ..ranking import (ALL_METRICS, GNINA_ONLY_METRICS, INTERACTION_DERIVED_METRICS, METRIC_BINDING_SITE_COVERAGE, METRIC_CURATED_SITE_CONTACT_SCORE, METRIC_ESSENTIAL_RESIDUE_SATISFACTION, METRIC_FINGERPRINT_SIMILARITY, METRIC_KEY_CONTACT_SATISFACTION, POSE_SELECTABLE_METRICS, STRATEGY_LEXICOGRAPHIC, STRATEGY_RANK_SUM, STRATEGY_SINGLE, STRATEGY_WEIGHTED_RANK_SUM, GEOMETRY_OFF, WEIGHT_SUM_TOLERANCE, GeometryScoring, KeyContact, KeyContactSet, RankingSpec)
from typing import Any, Optional
import math

from .primitives import _reject_unknown, _require_list, _require_mapping, _require_number
from ..interaction_profile import is_curated_profile
from .reference_compound import _load_reference_fingerprint
from .residues import _compile_binding_site, _compile_contact_expression
from .schema import _BINDING_SITE_KEYS, _MULTI_METRIC_STRATEGIES, _NEW_RANKING_SECTION_MARKERS, _NEW_VOCABULARY_INTERACTION_KEY, _RANKING_KEYS, _VALID_STRATEGIES
from .types import WorkflowConfigError


def _parse_metrics(
    raw_metrics: Any, engine: str, *, allow_scoreless: bool = False
) -> tuple[str, ...]:
    if not isinstance(raw_metrics, list) or not raw_metrics:
        raise WorkflowConfigError("ranking.metrics must be a non-empty list.")

    metrics: list[str] = []
    seen: set[str] = set()
    for item in raw_metrics:
        if isinstance(item, dict):
            # A dict metric entry is only used to attempt a direction
            # override -- rejected for every known native metric (DD-050 §7).
            name = item.get("name")
            if "direction" in item:
                raise WorkflowConfigError(
                    f"Metric '{name}' declares a 'direction' override -- a "
                    "user-supplied direction for a known engine-owned metric "
                    "is a hard error (directions are engine-owned/fixed)."
                )
            raise WorkflowConfigError(
                f"Metric entry {item!r} is not a plain metric name."
            )
        name = str(item)
        if name not in ALL_METRICS:
            raise WorkflowConfigError(
                f"Unknown ranking metric '{name}' (known: {sorted(ALL_METRICS)})."
            )
        if name in seen:
            raise WorkflowConfigError(f"Duplicate ranking metric declaration: '{name}'.")
        seen.add(name)
        metrics.append(name)

    # GNINA-only metric under a non-GNINA engine -> hard error (skipped when
    # allow_scoreless=True so all score metrics get the unified scoreless refusal).
    if not allow_scoreless and engine != "gnina":
        gnina_used = [m for m in metrics if m in GNINA_ONLY_METRICS]
        if gnina_used:
            raise WorkflowConfigError(
                f"GNINA-only ranking metric(s) {gnina_used} declared under "
                f"engine '{engine}'. They are only valid with engine 'gnina'."
            )
    return tuple(metrics)


def _parse_weights(
    raw_weights: Any, n_metrics: int, *, label: str = "ranking.weights"
) -> tuple[tuple[float, ...], tuple[float, ...], Optional[str]]:
    """
    `label` (DD-074A) names the YAML shape these weights actually came from
    in error messages -- the old list-form 'ranking.weights', or the new
    nested 'ranking.metrics[*].weight' (docs/RANKING_REDESIGN_PROPOSAL.md
    §2). Validation itself (bool rejection, finiteness, non-negativity,
    sum-to-1.0 tolerance) is identical either way -- reused, not duplicated.

    Returns `(effective_weights, written_weights, warning)` (DD-183 item 4):
    `written_weights` is exactly what was in the YAML (validated, cast to
    float, never renormalized); `effective_weights` is what ranking
    actually uses; `warning` is the human-readable renormalization notice
    when they differ, `None` when `written_weights` already summed to 1.0
    -- making the DD-178 docstring below true: this is what actually gets
    "recorded in the run manifest and echoed", not just claimed.
    """

    if not isinstance(raw_weights, list):
        raise WorkflowConfigError(f"{label} must be a list.")
    if len(raw_weights) != n_metrics:
        raise WorkflowConfigError(
            f"{label} has {len(raw_weights)} entries but there are "
            f"{n_metrics} metrics -- they must match."
        )
    weights: list[float] = []
    for w in raw_weights:
        # Reject bool explicitly: it is an `int` subclass, so YAML `true`/
        # `false` would otherwise be silently coerced to 1.0/0.0 -- a
        # strictness hole in a config surface whose whole contract is that
        # a malformed value is a hard error, not a silent reinterpretation.
        if isinstance(w, bool) or not isinstance(w, (int, float)):
            raise WorkflowConfigError(f"weight {w!r} must be a real number.")
        if math.isnan(w) or math.isinf(w):
            raise WorkflowConfigError(f"weight {w!r} is not finite.")
        if w < 0:
            raise WorkflowConfigError(f"weight {w!r} is negative.")
        weights.append(float(w))
    #
    # DD-178: weights are RELATIVE -- each is divided by the total, so what
    # matters is their ratio, not their sum. This is what lets a metric be
    # switched off without hand-renormalizing every other weight in the
    # section, which is the defect DD-178 was raised to fix.
    #
    # It is backward compatible by construction: any configuration valid
    # before DD-178 already summed to 1.0, and dividing such a set by its own
    # total returns it unchanged, so no existing run's ranking moves. The
    # `WEIGHT_SUM_TOLERANCE` test below is therefore no longer a validity
    # requirement -- it only decides whether normalization actually did
    # anything worth telling the user about.
    #
    # What this gives up, stated plainly: the old sum check would catch a
    # `0.04`-for-`0.40` typo. Under relative weights those are two different
    # legitimate intents and nothing can tell them apart, so that protection
    # was always incidental to a constraint that existed for another reason.
    # The replacement is that the EFFECTIVE weights are recorded in the run
    # manifest and echoed when they differ from what was written.
    #
    written = tuple(weights)
    total = sum(weights)
    if total <= 0.0:
        raise WorkflowConfigError(
            f"{label} must include at least one weight above zero -- weights "
            f"are relative, so an all-zero set names no ranking at all (got "
            f"{weights})."
        )
    if abs(total - 1.0) > WEIGHT_SUM_TOLERANCE:
        effective = tuple(w / total for w in weights)
        warning = (
            f"{label} summed to {total!r}, not 1.0 -- renormalized (weights "
            f"are relative, DD-178). Written: {list(written)}; effective: "
            f"{[round(w, 6) for w in effective]}."
        )
        return effective, written, warning
    return written, written, None


def _detect_ranking_vocabulary(ranking: dict) -> tuple[str, list[str]]:
    """
    DD-074A: decide whether a 'ranking' section uses the old or new
    vocabulary, and collect the exact deprecation-warning text
    (docs/RANKING_REDESIGN_PROPOSAL.md §8) for every deprecated key/shape
    actually present. Mixing both vocabularies in the same 'ranking'
    section is a hard config error, never silently merged.
    """

    raw_metrics = ranking.get("metrics")
    metrics_is_list = isinstance(raw_metrics, list)
    metrics_is_dict = isinstance(raw_metrics, dict)

    old_present = set(_OLD_RANKING_DEPRECATION_WARNINGS) & set(ranking)
    new_present = _NEW_RANKING_SECTION_MARKERS & set(ranking)
    if metrics_is_list:
        old_present = old_present | {"metrics (list form)"}
    if metrics_is_dict:
        new_present = new_present | {"metrics (nested-mapping form)"}

    if old_present and new_present:
        raise WorkflowConfigError(
            "'ranking' mixes old and new vocabulary in the same document -- "
            f"old-vocabulary key(s)/shape(s) present: {sorted(old_present)}, "
            f"new-vocabulary key(s)/shape(s) present: {sorted(new_present)}. "
            "Use one vocabulary consistently within a single 'ranking' "
            "section (docs/RANKING_REDESIGN_PROPOSAL.md §8)."
        )

    warnings = [
        text for key, text in _OLD_RANKING_DEPRECATION_WARNINGS.items() if key in ranking
    ]
    if metrics_is_list:
        warnings.append(
            "list-form 'metrics'/'weights' is deprecated and will be "
            "removed in a future major release. Use the nested "
            "'metrics: {name: {weight: N}}' form instead."
        )

    return ("new" if new_present else "old"), warnings


_METRIC_COMPANIONS: dict[str, tuple[str, str]] = {
    # metric -> (key nested inside the metric, sibling key under `ranking`)
    METRIC_KEY_CONTACT_SATISFACTION: ("residues", "important_residues"),
    METRIC_BINDING_SITE_COVERAGE: ("residues", "binding_site"),
    METRIC_FINGERPRINT_SIMILARITY: ("reference_compound", "reference_compound"),
}


_GEOMETRY_CAPABLE_METRICS = frozenset({
    METRIC_KEY_CONTACT_SATISFACTION,   # important_residue_coverage
    METRIC_FINGERPRINT_SIMILARITY,     # interaction_similarity
})


def _parse_geometry_block(raw: Any, path: str) -> bool:
    """
    DD-179: a metric's `geometry:` block, which currently holds exactly one
    key.

    `enabled` is the ONLY option, on purpose. The kernel shape, sigma and
    angle weighting are real parameters of the scoring, but they are not yet
    calibrated (DD-179 §2), and a knob whose default is a guess invites
    tuning against docking pose noise while looking authoritative. They stay
    internal until the benchmark in DD-179 §3 justifies a default; adding one
    here later is a deliberate act, not a drive-by.
    """

    block = _require_mapping(path, raw if raw is not None else {})
    _reject_unknown(path, block, {"enabled"})
    enabled = block.get("enabled", True)
    if not isinstance(enabled, bool):
        raise WorkflowConfigError(
            f"{path}.enabled must be true or false, got {enabled!r}."
        )
    return enabled


def _normalize_dd178_ranking(
    ranking: dict, strategy: str,
) -> tuple[dict, tuple[str, ...], GeometryScoring]:
    """
    DD-178: rewrite the nested-mapping `metrics:` vocabulary into the shape
    the rest of `_build_ranking` already reads, and drop every metric
    switched off with `enabled: false`.

    Two things happen here and nowhere else, so that no downstream check
    has to learn about either:

    - A **disabled** metric is removed entirely, along with any companion
      section it owns. Nothing inside it is validated, which is what makes
      `enabled: false` a true no-op (principle 4) rather than "off, but
      still has to be correct". Its weight and its residues survive in the
      user's file untouched, which is the whole reason the switch exists
      instead of asking people to comment the block out.
    - An **enabled** metric's companion section is hoisted from inside the
      metric to the sibling position (`ranking.important_residues`,
      `ranking.binding_site`, `ranking.reference_compound`). Every existing
      compile path then runs unchanged -- this is a translation layer, not a
      second parser.

    Returns `(rewritten_ranking, disabled_metric_names, geometry)`; the
    disabled names are carried out purely so a strategy/count refusal can tell
    the user which metrics are sitting there switched off.
    """

    raw_metrics = ranking.get("metrics")
    if not isinstance(raw_metrics, dict):
        return ranking, (), GEOMETRY_OFF  # DD-508: preserve 3-tuple contract when metrics is absent/non-dict

    rewritten = dict(ranking)
    metrics_out: dict[str, Any] = {}
    hoisted: dict[str, Any] = {}
    disabled: list[str] = []
    geometry_flags: dict[str, bool] = {}

    for name, entry in raw_metrics.items():
        old_name = _NEW_METRIC_ALIASES.get(name, name)
        entry_path = f"ranking.metrics.{name}"
        entry = _require_mapping(entry_path, entry if entry is not None else {})

        nested_key, sibling_key = _METRIC_COMPANIONS.get(old_name, (None, None))
        allowed = {"enabled", "weight"} | ({nested_key} if nested_key else set())
        if old_name in _GEOMETRY_CAPABLE_METRICS:
            allowed.add("geometry")
        _reject_unknown(entry_path, entry, allowed)

        enabled = entry.get("enabled", True)
        if not isinstance(enabled, bool):
            raise WorkflowConfigError(
                f"{entry_path}.enabled must be true or false, got {enabled!r}."
            )

        if not enabled:
            disabled.append(name)
            # Its companion section goes too, in whichever spelling it was
            # written. Intent is unambiguous here -- the user named this
            # exact metric and switched it off -- so the usual "configured
            # but not a ranking metric" guard would only get in the way.
            if sibling_key:
                rewritten.pop(sibling_key, None)
            continue

        # Parsed only for an ENABLED metric: a disabled block stays entirely
        # inert, geometry included (DD-178's own rule).
        if "geometry" in entry:
            geometry_flags[old_name] = _parse_geometry_block(
                entry["geometry"], f"{entry_path}.geometry",
            )

        if nested_key and nested_key in entry:
            if sibling_key in ranking:
                raise WorkflowConfigError(
                    f"'{nested_key}' is configured both inside {entry_path} and "
                    f"as 'ranking.{sibling_key}'. Define it in exactly one place: "
                    f"keep the one inside {entry_path} (the current spelling) and "
                    f"delete 'ranking.{sibling_key}', or the other way round -- "
                    "not both."
                )
            hoisted[sibling_key] = _companion_sibling_shape(
                old_name, entry[nested_key], f"{entry_path}.{nested_key}"
            )

        metrics_out[name] = {"weight": entry["weight"]} if "weight" in entry else {}

    if not metrics_out:
        if not disabled:
            raise WorkflowConfigError(
                "ranking.metrics (nested-mapping form) must be a non-empty mapping."
            )
        raise WorkflowConfigError(
            "Every ranking metric is switched off with 'enabled: false' "
            f"({', '.join(disabled)}), so there is nothing to rank by. Enable "
            "at least one metric, or set 'ranking.enabled: false' to skip "
            "ranking altogether and keep the interaction analysis."
        )

    rewritten["metrics"] = metrics_out
    rewritten.update(hoisted)
    geometry = GeometryScoring(
        important_residues=geometry_flags.get(METRIC_KEY_CONTACT_SATISFACTION, False),
        interaction_similarity=geometry_flags.get(METRIC_FINGERPRINT_SIMILARITY, False),
    )
    return rewritten, tuple(disabled), geometry


def _check_metric_count(
    strategy: str, names: tuple[str, ...], disabled: tuple[str, ...],
) -> None:
    """
    DD-178: the strategy has to fit the number of metrics actually ENABLED,
    and a mismatch is refused rather than quietly fixed up -- auto-switching
    strategy when a user disables their way down to one metric would change
    what the run computes without saying so.

    Both messages therefore have to be *actionable*, which means naming the
    weights too: `single`/`lexicographic`/`rank_sum` reject a `weight:`, so
    "just set strategy: single" on its own would send the user straight into a
    second, unexplained error.
    """

    # Review of 2026-11-12 (F11): a misspelt metric name was reported as "1 metric is enabled" for
    # a multi-metric strategy, which sends the user to add metrics instead of fixing the name.
    known = set(ALL_METRICS) | set(_NEW_METRIC_ALIASES)
    for name in names:
        if name not in known:
            raise WorkflowConfigError(f"Unknown ranking metric '{name}' (known: {sorted(known)}).")

    off = f" ({', '.join(disabled)} switched off)" if disabled else ""

    if strategy in _MULTI_METRIC_STRATEGIES and len(names) < 2:
        fix = "set 'strategy: single' to rank by this one alone"
        if strategy == STRATEGY_WEIGHTED_RANK_SUM:
            fix += " (and drop the 'weight:' lines -- one metric has nothing to combine)"
        raise WorkflowConfigError(
            f"ranking.strategy '{strategy}' combines two or more metrics, but "
            f"{len(names)} is enabled: {', '.join(names)}{off}. Either enable "
            f"another metric, or {fix}."
        )

    if strategy == STRATEGY_SINGLE and len(names) > 1:
        # Without this, `single` ranked the whole screen by whichever metric
        # happened to be written FIRST and silently ignored the rest -- see
        # DD-178's third finding.
        raise WorkflowConfigError(
            f"ranking.strategy 'single' ranks by exactly one metric, but "
            f"{len(names)} are enabled: {', '.join(names)}. Switch the ones you "
            "do not want to 'enabled: false', or choose a strategy that combines "
            "metrics (lexicographic, rank_sum, weighted_rank_sum)."
        )


def _companion_sibling_shape(metric: str, value: Any, path: str) -> Any:
    """
    DD-178: convert a metric's nested companion block into the sibling shape
    the existing compile paths expect.

    `binding_site` is a mapping around its residue list; the other two are
    already the right shape. The residue lists are also made to look alike
    from the user's side -- `- A:GLU166` and `- residue: A:GLU166` are both
    accepted -- since two lists of residues sitting a few lines apart in the
    same section should not need two different spellings.
    """

    if metric == METRIC_BINDING_SITE_COVERAGE:
        return {"residues": [
            _binding_site_residue(entry, f"{path}[{i}]")
            for i, entry in enumerate(_require_list(path, value))
        ]}
    if metric == METRIC_KEY_CONTACT_SATISFACTION:
        return [
            {"residue": entry} if isinstance(entry, str) else entry
            for entry in _require_list(path, value)
        ]
    return value


def _binding_site_residue(entry: Any, path: str) -> str:
    """
    One binding-site residue, as a bare string.

    A per-residue `weight` is REFUSED rather than ignored. `ranking.py` fixes
    every binding-site predicate weight at 1.0 by design: binding-site
    coverage is the *fraction of the pocket engaged*, so it counts residues
    and cannot rate them. Honouring a weight here would quietly change what
    the metric measures, and silently dropping one would quietly ignore what
    the user asked for.
    """

    if isinstance(entry, str):
        return entry
    entry = _require_mapping(path, entry)
    if "weight" in entry:
        raise WorkflowConfigError(
            f"{path}: binding-site residues carry no weight (got weight "
            f"{entry['weight']!r}). binding_site_coverage is the fraction of the "
            "pocket engaged -- it counts residues, it does not rate them. To "
            "weight individual residues, use important_residue_coverage, whose "
            "residues DO take a 'weight'."
        )
    _reject_unknown(path, entry, {"residue"})
    return entry["residue"]


def _parse_metrics_new_vocabulary(
    raw_metrics: Any, engine: str, strategy: str, *, allow_scoreless: bool = False,
) -> tuple[tuple[str, ...], Optional[tuple[float, ...]], Optional[tuple[float, ...]], Optional[str]]:
    """
    DD-074A: parses the new nested 'metrics: {name: {weight: N}}'
    vocabulary (docs/RANKING_REDESIGN_PROPOSAL.md §2) into the exact same
    `(metrics, weights)` shape `_parse_metrics`/`_parse_weights` already
    produce for the old list-form vocabulary -- every downstream check
    (GNINA-only legality, weight-sum tolerance, interaction-derived-while-
    disabled, primary_metric legality) is reused unchanged from there,
    never reimplemented for this shape.

    Returns `(metrics, effective_weights, written_weights, warning)`
    (DD-183 item 4) -- the latter two `None` when the strategy isn't
    weighted_rank_sum, mirroring `_parse_weights`'s own return shape.
    """

    if not isinstance(raw_metrics, dict) or not raw_metrics:
        raise WorkflowConfigError(
            "ranking.metrics (nested-mapping form) must be a non-empty mapping."
        )

    old_names: list[str] = []
    raw_weights: list[Any] = []
    seen: set[str] = set()

    for name, entry in raw_metrics.items():
        if name in _DEFERRED_NEW_METRICS:
            raise WorkflowConfigError(
                f"ranking metric '{name}' is a real, named metric from the "
                "ranking redesign (docs/RANKING_REDESIGN_PROPOSAL.md) but is "
                f"not yet implemented -- it ships in {_DEFERRED_NEW_METRICS[name]}, "
                "not this checkpoint."
            )
        old_name = _NEW_METRIC_ALIASES.get(name, name)
        if old_name not in ALL_METRICS:
            raise WorkflowConfigError(
                f"Unknown ranking metric '{name}' (known: "
                f"{sorted(set(ALL_METRICS) | set(_NEW_METRIC_ALIASES))})."
            )
        if old_name in seen:
            raise WorkflowConfigError(f"Duplicate ranking metric declaration: '{name}'.")
        seen.add(old_name)

        entry_path = f"ranking.metrics.{name}"
        entry = _require_mapping(entry_path, entry if entry is not None else {})
        _reject_unknown(entry_path, entry, {"weight"})

        if strategy == STRATEGY_WEIGHTED_RANK_SUM:
            if "weight" not in entry:
                raise WorkflowConfigError(
                    f"{entry_path}: weighted_rank_sum requires a 'weight'."
                )
            raw_weights.append(entry["weight"])
        elif "weight" in entry:
            raise WorkflowConfigError(
                f"{entry_path}.weight is only valid for weighted_rank_sum, "
                f"not '{strategy}'."
            )

        old_names.append(old_name)

    if not allow_scoreless and engine != "gnina":
        gnina_used = [m for m in old_names if m in GNINA_ONLY_METRICS]
        if gnina_used:
            raise WorkflowConfigError(
                f"GNINA-only ranking metric(s) {gnina_used} declared under "
                f"engine '{engine}'. They are only valid with engine 'gnina'."
            )

    weights: Optional[tuple[float, ...]] = None
    written_weights: Optional[tuple[float, ...]] = None
    weight_warning: Optional[str] = None
    if strategy == STRATEGY_WEIGHTED_RANK_SUM:
        weights, written_weights, weight_warning = _parse_weights(
            raw_weights, len(old_names), label="ranking.metrics[*].weight"
        )
    return tuple(old_names), weights, written_weights, weight_warning


def _build_ranking(
    ranking: dict,
    engine: str,
    interactions_enabled: bool,
    receptor_residue_index: dict,
    *,
    essential_residues: Optional[KeyContactSet] = None,
    curated_site: Any = None,
    allow_scoreless: bool = False,
    allow_interaction_only_primary: bool = False,
) -> tuple[
    RankingSpec, Optional[KeyContactSet], Optional[str], Any, Optional[str],
    Optional[KeyContactSet], Optional[str], str, list[str],
]:
    """
    Returns `(spec, key_contacts, key_contacts_text, reference_fp,
    reference_source, binding_site, binding_site_text, vocabulary,
    deprecation_warnings)`. `vocabulary` ('old'/'new', DD-074A) and
    `deprecation_warnings` let the caller decide schema_version
    enforcement and print old-vocabulary warnings -- both concerns that
    belong at the document level, not inside this function.

    `essential_residues` (DD-074B) is the already-compiled
    `binding_requirements.mode: penalize` set, if any -- built BEFORE the
    `ranking:` section is parsed (it comes from `binding_requirements`,
    parsed earlier in `load_workflow_config`), passed in here purely so
    `essential_residue_satisfaction` can be validated the same way
    `key_contact_satisfaction`/`interaction_similarity` validate their own
    prerequisite is configured. `binding_site` (DD-074C) is DIFFERENT --
    it is parsed HERE (from `ranking.binding_site`, a real ranking-section
    key, unlike `binding_requirements`), so it is a return value, not a
    parameter.
    """

    _reject_unknown("ranking", ranking, _RANKING_KEYS)

    strategy = ranking.get("strategy")
    if strategy not in _VALID_STRATEGIES:
        raise WorkflowConfigError(
            f"ranking.strategy must be one of {sorted(_VALID_STRATEGIES)}, "
            f"got {strategy!r}."
        )

    vocabulary, deprecation_warnings = _detect_ranking_vocabulary(ranking)

    if vocabulary == "new":
        # DD-178: drop the switched-off metrics and hoist each surviving
        # metric's companion section to the sibling position, BEFORE anything
        # below looks at either. Everything downstream therefore reasons about
        # enabled metrics only, and never has to ask whether a section belongs
        # to a metric that is currently off.
        ranking, disabled_metrics, geometry = _normalize_dd178_ranking(ranking, strategy)
        # DD-508: a new-vocabulary section marker (e.g. important_residues or
        # reference_compound) without a mapping-form `metrics:` block must
        # fail loudly as WorkflowConfigError instead of KeyError/TypeError.
        if not isinstance(ranking.get("metrics"), dict):
            raise WorkflowConfigError(
                "ranking.metrics (nested-mapping form) must be a non-empty mapping."
            )
        # Checked here, on the PUBLIC metric names, and before weights are
        # validated: "your strategy does not fit how many metrics are on" is a
        # more fundamental problem than "this weight is not valid for that
        # strategy", so the user should see it first.
        _check_metric_count(strategy, tuple(ranking["metrics"]), disabled_metrics)
        metrics, weights, written_weights, weight_warning = _parse_metrics_new_vocabulary(
            ranking.get("metrics"), engine, strategy, allow_scoreless=allow_scoreless,
        )
        # DD-183 item 4 refinement: a disabled metric's weight dropping out
        # of the sum is DD-178's own intended, everyday mechanism ("switch
        # a metric off, its share redistributes over what remains") -- the
        # shipped default templates rely on it (fewer metrics enabled than
        # the weights were written against), and warning on every such run
        # would make the warning meaningless noise rather than a real
        # signal. Suppress it here specifically when a metric WAS disabled
        # (the reason for the mismatch is already visible in the config);
        # keep it when NO metric is disabled and the enabled set's own
        # weights still don't sum to 1.0 -- that case has no other
        # explanation and is exactly the "0.04 for 0.40" typo this is for.
        if disabled_metrics:
            weight_warning = None
    else:
        # The old list-form vocabulary has no place to put a `geometry:`
        # block, so it never scores geometry -- an existing config keeps
        # behaving exactly as it did without having to opt out of anything.
        geometry = GEOMETRY_OFF
        metrics = _parse_metrics(
            ranking.get("metrics"), engine, allow_scoreless=allow_scoreless,
        )
        _check_metric_count(strategy, metrics, ())
        weights = None
        written_weights = None
        weight_warning = None
        if strategy == STRATEGY_WEIGHTED_RANK_SUM:
            if "weights" not in ranking:
                raise WorkflowConfigError("weighted_rank_sum requires 'weights'.")
            weights, written_weights, weight_warning = _parse_weights(
                ranking["weights"], len(metrics)
            )
        elif "weights" in ranking:
            raise WorkflowConfigError(
                f"'weights' is only valid for weighted_rank_sum, not '{strategy}'."
            )

    # DD-183 item 4: make the DD-178 comment in `_parse_weights` true --
    # the effective weights differing from what was written is surfaced
    # as a real warning (reusing the SAME warning channel `deprecation_
    # warnings` already threads to the CLI/manifest, rather than a second
    # one), not just recorded silently.
    if weight_warning is not None:
        deprecation_warnings = deprecation_warnings + [weight_warning]


    # Interaction-derived metric while interactions are disabled -> error.
    if not interactions_enabled:
        derived = [m for m in metrics if m in INTERACTION_DERIVED_METRICS]
        if derived:
            raise WorkflowConfigError(
                f"Interaction-derived metric(s) {derived} declared while "
                "interactions.enabled is false."
                " (The `dock` command analyses no interactions either; use "
                "`run`, or rank on docking-derived metrics only.)"
            )

    # Pre-built complexes carry no docking score: refuse any score-based metric
    # and allow interaction-only metrics cleanly.
    _SCORELESS_SUPPORTED = (
        "hydrogen_bonds, important_residue_coverage, binding_site_coverage, "
        "interaction_similarity, essential_residue_satisfaction"
    )
    if allow_scoreless:
        score_metrics = [m for m in metrics if m in POSE_SELECTABLE_METRICS]
        if score_metrics:
            raise WorkflowConfigError(
                f"Score-based ranking metric(s) {score_metrics} cannot be used "
                "with pre-built complexes because pre-built complexes carry no "
                "docking score. Supported interaction-only metrics: "
                f"{_SCORELESS_SUPPORTED}."
            )

    # primary_metric (representative-pose selector) -- default docking_score,
    # or the first enabled interaction metric when allow_scoreless=True (or
    # when allow_interaction_only_primary=True and every enabled metric is
    # interaction-derived, e.g. standalone `rank` / `interactions_csv:` on a
    # scoreless dataset).
    # Unchanged across vocabularies -- 'docking_score'/'cnn_score'/etc. are
    # spelled identically in both (docs/RANKING_REDESIGN_PROPOSAL.md §12: no
    # rename recommended for engine-native score metrics).
    all_interaction_derived = all(m in INTERACTION_DERIVED_METRICS for m in metrics)
    if allow_scoreless:
        if "primary_metric" in ranking:
            raw_pm = ranking["primary_metric"]
            if not isinstance(raw_pm, str):
                raise WorkflowConfigError(
                    f"ranking.primary_metric must be a string, got {raw_pm!r}."
                )
            primary_metric = _NEW_METRIC_ALIASES.get(raw_pm, raw_pm)
            if primary_metric not in ALL_METRICS:
                raise WorkflowConfigError(
                    f"ranking.primary_metric '{raw_pm}' is not a known metric."
                )
            if primary_metric in POSE_SELECTABLE_METRICS:
                raise WorkflowConfigError(
                    f"ranking.primary_metric '{raw_pm}' is a score-based metric "
                    "and cannot be used with pre-built complexes because pre-built "
                    "complexes carry no docking score. Omit 'primary_metric' or use "
                    f"an interaction-only metric ({_SCORELESS_SUPPORTED})."
                )
        else:
            primary_metric = metrics[0]
    elif allow_interaction_only_primary and all_interaction_derived:
        if "primary_metric" in ranking:
            raw_pm = ranking["primary_metric"]
            if not isinstance(raw_pm, str):
                raise WorkflowConfigError(
                    f"ranking.primary_metric must be a string, got {raw_pm!r}."
                )
            primary_metric = _NEW_METRIC_ALIASES.get(raw_pm, raw_pm)
            if primary_metric not in ALL_METRICS:
                raise WorkflowConfigError(
                    f"ranking.primary_metric '{raw_pm}' is not a known metric."
                )
            if primary_metric in GNINA_ONLY_METRICS and engine != "gnina":
                raise WorkflowConfigError(
                    f"ranking.primary_metric '{primary_metric}' is GNINA-only but the "
                    f"engine is '{engine}'."
                )
        else:
            primary_metric = metrics[0]
    else:
        primary_metric = ranking.get("primary_metric", "docking_score")
        if not isinstance(primary_metric, str):
            raise WorkflowConfigError(
                f"ranking.primary_metric must be a string, got {primary_metric!r}."
            )
        if primary_metric not in ALL_METRICS:
            raise WorkflowConfigError(
                f"ranking.primary_metric '{primary_metric}' is not a known metric."
            )
        if primary_metric not in POSE_SELECTABLE_METRICS:
            raise WorkflowConfigError(
                f"ranking.primary_metric '{primary_metric}' is interaction-derived "
                "and cannot select a representative pose (that would require "
                "per-pose PLIP). Use a score-based metric as primary_metric."
            )
        if primary_metric in GNINA_ONLY_METRICS and engine != "gnina":
            raise WorkflowConfigError(
                f"ranking.primary_metric '{primary_metric}' is GNINA-only but the "
                f"engine is '{engine}'."
            )

    # key_contacts / important_residues (required iff key_contact_satisfaction
    # / important_residue_coverage is a metric -- same real formula either
    # way, docs/RANKING_REDESIGN_PROPOSAL.md §1/§12).
    key_contacts = None
    key_contacts_text = None
    if METRIC_KEY_CONTACT_SATISFACTION in metrics:
        if vocabulary == "new":
            section_key, metric_label = "important_residues", "important_residue_coverage"
            # DD-074A follow-up (project-owner review): 'important_residues'
            # is a NEW-vocabulary section -- unified on 'interaction' like
            # every other new section, not the old 'interaction_type'.
            contact_interaction_key = _NEW_VOCABULARY_INTERACTION_KEY
        else:
            section_key, metric_label = "key_contacts", "key_contact_satisfaction"
            contact_interaction_key = "interaction_type"
        raw_contacts = ranking.get(section_key)
        if not raw_contacts:
            raise WorkflowConfigError(
                f"{metric_label} is a ranking metric but no '{section_key}' "
                "were configured."
            )
        if not isinstance(raw_contacts, list):
            raise WorkflowConfigError(f"ranking.{section_key} must be a list.")
        from ..requirement_expression import describe_expression

        contacts = []
        descriptions = []
        seen_predicates: set = set()  # DD-051 §3: exact-duplicate detection
        for idx, entry in enumerate(raw_contacts):
            entry_path = f"ranking.{section_key}[{idx}]"
            entry = _require_mapping(entry_path, entry)
            weight = (
                _require_number(f"{entry_path}.weight", entry["weight"])
                if "weight" in entry else 1.0
            )
            predicate = _compile_contact_expression(
                {k: v for k, v in entry.items() if k != "weight"},
                receptor_residue_index, entry_path,
                interaction_key=contact_interaction_key,
            )
            #
            # DD-051 §3: reject an EXACT-duplicate canonical predicate
            # (same predicate after chain resolution -- `Expression`'s
            # frozen dataclasses compare/hash structurally) regardless of
            # whether the declared weight matches or differs. Generalizes
            # DD-050 §7(b)'s existing duplicate-ranking-metric rejection.
            # A generic residue contact and an interaction-type-specific
            # contact for the SAME residue compile to different predicate
            # objects (ResidueEngagementPredicate vs ExactFeaturePredicate)
            # -- not caught here, deliberately out of scope for v1 (no
            # subsumption/overlap analysis).
            #
            if predicate in seen_predicates:
                raise WorkflowConfigError(
                    f"Duplicate key contact: {describe_expression(predicate)!r} is "
                    "declared more than once (weights are irrelevant -- an "
                    "exact-duplicate scientific contact is always rejected). "
                    "Use the 'weight' field to express relative importance "
                    "instead of repeating a contact."
                )
            seen_predicates.add(predicate)
            contacts.append(KeyContact(predicate=predicate, weight=float(weight)))
            descriptions.append(f"{describe_expression(predicate)}@{weight}")
        key_contacts = KeyContactSet(contacts=tuple(contacts))  # validates non-empty/weights
        key_contacts_text = "; ".join(descriptions)
    elif "key_contacts" in ranking or "important_residues" in ranking:
        raise WorkflowConfigError(
            "'key_contacts'/'important_residues' configured but "
            "'key_contact_satisfaction'/'important_residue_coverage' is not "
            "a ranking metric."
        )

    # essential_residue_satisfaction (DD-074B, requires
    # 'binding_requirements.mode: penalize' to have been configured --
    # already compiled by the time this function runs, passed in as
    # `essential_residues`). Deliberately NO symmetric "configured but not
    # requested" check here, unlike key_contacts/important_residues above:
    # `mode: penalize` has a real, independent purpose (opting out of hard
    # filtering) even when its satisfaction fraction is never fed into
    # ranking -- unlike key_contacts/important_residues, which exist for
    # no other reason than to feed their one metric.
    if METRIC_ESSENTIAL_RESIDUE_SATISFACTION in metrics and essential_residues is None:
        raise WorkflowConfigError(
            "essential_residue_satisfaction is a ranking metric but "
            "'binding_requirements.mode: penalize' is not configured."
        )

    # DD-507: curated_site_contact_score is a Python-API-only metric (DD-198);
    # no YAML key configures `curated_site`, so declaring it in YAML used to
    # pass `validate-config` and fail only at rank time (`ranking.py`). Refuse
    # at config load instead.
    if METRIC_CURATED_SITE_CONTACT_SCORE in metrics and curated_site is None:
        raise WorkflowConfigError(
            f"'{METRIC_CURATED_SITE_CONTACT_SCORE}' cannot be configured from "
            "workflow YAML because no YAML key supplies 'curated_site' "
            "(Python API only via `rank_compounds(..., curated_site=...)` / "
            "`RankConfig`). Use 'important_residue_coverage' or "
            "'interaction_similarity' with 'profile_csv' in workflow YAML."
        )

    # binding_site (DD-074C, required iff binding_site_coverage is a
    # metric) -- unlike essential_residues above, 'binding_site' has no
    # independent purpose of its own (same "configured but unused" rule
    # as key_contacts/important_residues, not essential_residues' own
    # deliberate exception).
    binding_site = None
    binding_site_text = None
    if METRIC_BINDING_SITE_COVERAGE in metrics:
        raw_binding_site = ranking.get("binding_site")
        if not raw_binding_site:
            raise WorkflowConfigError(
                "binding_site_coverage is a ranking metric but no "
                "'binding_site' was configured."
            )
        raw_binding_site = _require_mapping("ranking.binding_site", raw_binding_site)
        _reject_unknown("ranking.binding_site", raw_binding_site, _BINDING_SITE_KEYS)
        binding_site, binding_site_text = _compile_binding_site(
            raw_binding_site.get("residues"), receptor_residue_index
        )
    elif "binding_site" in ranking:
        raise WorkflowConfigError(
            "'binding_site' configured but 'binding_site_coverage' is not "
            "a ranking metric."
        )

    # fingerprint_reference / reference_compound (required iff
    # fingerprint_similarity / interaction_similarity is a metric).
    reference_fp = None
    reference_source = None
    if METRIC_FINGERPRINT_SIMILARITY in metrics:
        if vocabulary == "new":
            section_key, metric_label = "reference_compound", "interaction_similarity"
        else:
            section_key, metric_label = "fingerprint_reference", "fingerprint_similarity"
        ref_spec = ranking.get(section_key)
        if not ref_spec:
            raise WorkflowConfigError(
                f"{metric_label} is a ranking metric but no '{section_key}' "
                "was configured."
            )
        reference_fp, reference_source = _load_reference_fingerprint(
            ref_spec,
            section=f"ranking.{section_key}",
            receptor_residue_index=receptor_residue_index,
        )
    elif "fingerprint_reference" in ranking or "reference_compound" in ranking:
        raise WorkflowConfigError(
            "'fingerprint_reference'/'reference_compound' configured but "
            "'fingerprint_similarity'/'interaction_similarity' is not a "
            "ranking metric."
        )

    #
    # DD-179: no "geometry enabled on a metric that is not ranked on" check
    # here, deliberately. It would be dead code: `geometry:` lives INSIDE its
    # metric and is only read for an enabled one, so a flag can only ever be
    # set for a metric that is in `metrics`. A geometry block inside a
    # DISABLED metric is inert along with everything else in that block,
    # which is DD-178's rule and the reason the switch is worth having --
    # the configuration survives being switched off.
    #
    #
    # DD-206: a curated profile carries no measured geometry, so grading a
    # candidate's geometry AGAINST it is not a thing that can be done -- and
    # until now saying so was accepted in silence. `geometry: enabled: true`
    # loaded fine, the flag was set to True, and `_metric_value`'s
    # `is_curated_profile` branch returned coverage before the geometry
    # branch was ever reached. The user got the boolean answer while their
    # config said they had asked for a graded one, with nothing anywhere
    # saying otherwise. `ranking.py` even asserted in a comment that config
    # load "refuses that combination outright"; no such refusal existed.
    #
    # It is refused here rather than downgraded, because the two answers are
    # not interchangeable: the whole reason to switch geometry on is that
    # presence/absence was judged insufficient, and silently handing back
    # exactly that is the wrong answer to a question the user asked
    # deliberately. DD-205 D-geometry settles the scope side -- a curated
    # profile is authored INTENT, not a measurement, so it stays
    # presence/absence and this combination stays an error rather than
    # becoming a feature. Geometry grading remains available on the
    # `pose:` / `interactions_csv:` reference forms, which have real
    # measured distances behind them.
    #
    if geometry.interaction_similarity and is_curated_profile(reference_fp):
        raise WorkflowConfigError(
            "interaction_similarity.geometry is enabled but the reference is "
            "a curated profile (reference_compound.profile_csv). A curated "
            "profile declares which interactions a candidate should form; it "
            "carries no measured distances or angles, so there is nothing to "
            "grade a candidate's geometry against. Either remove the "
            "'geometry:' block to score the profile by coverage, or use a "
            "'pose:'/'interactions_csv:' reference, whose measured geometry "
            "is what grading needs. To REQUIRE a particular distance or "
            "angle, declare it in the profile's own 'distance'/'angle' "
            "columns (DD-207): those are acceptance criteria, they need no "
            "toggle, and they are already in force."
        )

    spec = RankingSpec(
        strategy=strategy, metrics=metrics, primary_metric=primary_metric,
        weights=weights, geometry=geometry, written_weights=written_weights,
    )
    return (
        spec, key_contacts, key_contacts_text, reference_fp, reference_source,
        binding_site, binding_site_text, vocabulary, deprecation_warnings,
    )


_NEW_METRIC_ALIASES: dict[str, str] = {
    "interaction_similarity": METRIC_FINGERPRINT_SIMILARITY,
    "important_residue_coverage": METRIC_KEY_CONTACT_SATISFACTION,
}


_DEFERRED_NEW_METRICS: dict[str, str] = {}


_OLD_RANKING_DEPRECATION_WARNINGS: dict[str, str] = {
    "key_contacts": (
        "'key_contacts' is deprecated and will be removed in a future major "
        "release. Use 'important_residues' instead."
    ),
    "fingerprint_reference": (
        "'fingerprint_reference' is deprecated and will be removed in a "
        "future major release. Use 'reference_compound' instead."
    ),
}
