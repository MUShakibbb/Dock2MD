"""dock2md.workflow_config.residues -- extracted from workflow_config.py (mechanical split, no logic change)."""

from __future__ import annotations

from ..constants import PDB_ATOM_RECORD, PDB_CHAIN_ID, PDB_HETATM_RECORD, PDB_RES_ID, PDB_RES_NAME
from ..fingerprint import BLANK_CHAIN_PLACEHOLDER, FeaturePolicy, FingerprintDatasetError, normalize_residue_number
from ..ranking import (ALL_METRICS, GNINA_ONLY_METRICS, INTERACTION_DERIVED_METRICS, METRIC_BINDING_SITE_COVERAGE, METRIC_ESSENTIAL_RESIDUE_SATISFACTION, METRIC_FINGERPRINT_SIMILARITY, METRIC_KEY_CONTACT_SATISFACTION, POSE_SELECTABLE_METRICS, STRATEGY_LEXICOGRAPHIC, STRATEGY_RANK_SUM, STRATEGY_SINGLE, STRATEGY_WEIGHTED_RANK_SUM, GEOMETRY_OFF, WEIGHT_SUM_TOLERANCE, GeometryScoring, KeyContact, KeyContactSet, RankingSpec)
from ..requirement_expression import AllOf, AnyOf, ExactFeaturePredicate, Expression, ResidueEngagementPredicate
from pathlib import Path
from typing import Any, Optional

from .primitives import _reject_unknown, _require_mapping
from .schema import _ESSENTIAL_RESIDUE_KEYS, _NEW_VOCABULARY_INTERACTION_KEY
from .types import WorkflowConfigError


def _read_receptor_residue_index(receptor_path: Path) -> dict[tuple[str, int], set[str]]:
    """
    Map (resname, resnum) -> set of chain ids present in the receptor,
    for chainless-residue resolution (DD-050 §5). Small fixed-column
    PDB/PDBQT reader (same discipline as reference_box.py), never a
    heavyweight parse.
    """

    index: dict[tuple[str, int], set[str]] = {}
    receptor_path = Path(receptor_path)
    #
    # DD-060B: this runs during config LOADING (whenever eligibility/
    # ranking.key_contacts/flexible_docking need chain resolution) --
    # a missing/unreadable receptor here previously raised a raw
    # FileNotFoundError/PermissionError/IsADirectoryError that escaped
    # `load_workflow_config`'s own `except WorkflowConfigError` wrapper
    # in cli.py (a different exception type), producing an unhandled
    # traceback instead of the same clean `parser.error()` handling
    # every other config-validation failure already gets.
    #
    try:
        handle = receptor_path.open("r", encoding="utf-8", errors="ignore")
    except OSError as exc:
        raise WorkflowConfigError(f"Unable to read receptor '{receptor_path}': {exc}.") from exc
    with handle:
        for line in handle:
            if line[:6].strip() not in (PDB_ATOM_RECORD, PDB_HETATM_RECORD):
                continue
            resname = line[PDB_RES_NAME].strip()
            chain = line[PDB_CHAIN_ID].strip() or BLANK_CHAIN_PLACEHOLDER
            # DD-351: column 27 is the insertion code and is part of the number.
            resid_text = (line[PDB_RES_ID] + line[26:27]).strip()
            if not resname or not resid_text:
                continue
            try:
                resnum = normalize_residue_number(resid_text)
            except FingerprintDatasetError:
                continue
            index.setdefault((resname, resnum), set()).add(chain)
    return index


def _split_residue_token(token: str, path: str) -> tuple[Optional[str], str, int]:
    """
    Parse a residue token into (chain_or_None, resname, resnum).
    Accepts chain-qualified 'A:ASP123' and chainless 'ASP123'. `path`
    is the dotted/indexed YAML location of this token (DD-052B-2),
    e.g. 'eligibility.mandatory.all_of[1].residue'.
    """

    from ..fingerprint import _RESIDUE_PATTERN

    token = str(token).strip()
    chain: Optional[str] = None
    body = token
    if ":" in token:
        chain, body = token.split(":", 1)
        chain = chain.strip()
        body = body.strip()
        if not chain:
            raise WorkflowConfigError(f"{path}: residue '{token}' has an empty chain segment.")

    match = _RESIDUE_PATTERN.match(body)
    if match is None or match.group(1).isdigit():
        raise WorkflowConfigError(
            f"{path}: residue '{token}' is malformed -- expected "
            "'CHAIN:RESNAMENUM' (e.g. 'A:ASP123') or 'RESNAMENUM' (e.g. 'ASP123')."
        )
    resname, resnum_text = match.groups()
    return chain, resname.upper(), normalize_residue_number(resnum_text)


def _describe_receptor_position(residue_index, chain, resnum) -> str:
    names = sorted(name for (name, num), chains in residue_index.items()
                   if num == resnum and chain in chains)
    if names:
        return f"chain {chain} residue {resnum} is {'/'.join(names)}"
    if not any(chain in chains for chains in residue_index.values()):
        present = sorted({c for chains in residue_index.values() for c in chains})
        return f"the receptor has no chain {chain} (chains: {', '.join(present)})"
    return f"chain {chain} has no residue {resnum}"


def _resolve_residue_key(
    token: str, residue_index: dict[tuple[str, int], set[str]], path: str
) -> str:
    """
    Resolve a residue token to a canonical chain-qualified key
    'CHAIN:RESNAMENUM' (DD-050 §5). A chain-qualified token is checked
    against the receptor when one was given (DD-353: refused if that
    chain/name/number is absent) and is otherwise canonical. A chainless token is resolved against
    the receptor: exactly one matching chain -> resolved; zero -> hard
    error; more than one -> hard ambiguity error demanding an explicit
    chain. Never silently guesses. `path` (DD-052B-2) is the dotted/
    indexed YAML location of this residue.
    """

    chain, resname, resnum = _split_residue_token(token, path)
    if chain is not None:
        # DD-353: a chain-qualified token used to pass through unchecked, so a
        # mistyped name or number silently matched nothing. Check it whenever a
        # receptor was given (empty index = no receptor; behaviour unchanged).
        if residue_index:
            chains_at_pos = residue_index.get((resname, resnum), ())
            if chain not in chains_at_pos:
                ci_matches = [c for c in chains_at_pos if c.upper() == chain.upper()]
                if len(ci_matches) == 1:
                    chain = ci_matches[0]
                else:
                    raise WorkflowConfigError(
                        f"{path}: residue '{token}' does not match the receptor: "
                        f"{_describe_receptor_position(residue_index, chain, resnum)}. "
                        "Check the residue name, number and insertion code."
                    )
        else:
            chain = chain.upper()
        return f"{chain}:{resname}{resnum}"

    chains = residue_index.get((resname, resnum), set())
    if not chains:
        raise WorkflowConfigError(
            f"{path}: residue '{token}' matches no residue in the receptor "
            "-- cannot resolve a chain. Qualify it explicitly (e.g. 'A:"
            f"{resname}{resnum}')."
        )
    if len(chains) > 1:
        raise WorkflowConfigError(
            f"{path}: residue '{token}' is ambiguous: it exists in chains "
            f"{sorted(chains)}. Qualify it explicitly (e.g. "
            f"'{sorted(chains)[0]}:{resname}{resnum}')."
        )
    only = next(iter(chains))
    return f"{only}:{resname}{resnum}"


def _resolve_autobox_residue_token(
    token: str, residue_index: dict[tuple[str, int], set[str]], path: str
) -> str:
    """
    DD-128A: resolve one `docking.box.autobox_residues` selector to a
    canonical chain-qualified token.

    Delegates to `_resolve_residue_key` above -- the SAME resolver
    `flexible_docking`/`eligibility`/`important_residues` already use --
    so there is one chainless-residue policy in the project rather than
    two that can drift apart. DD-128 originally shipped a stricter,
    separate rule for this key (chain mandatory always), which
    contradicted its own stated rationale: the objection was to a bare
    NUMBER, which carries no self-check because a mistyped number still
    resolves to some real residue, and that objection does not apply to
    a residue NAME.

    The one form this key accepts that the shared grammar does not is
    `CHAIN:RESNUM` ("A:41") -- a chain-qualified number with no name,
    which is unambiguous by construction and is the form binding-site
    residues are usually quoted in. It is passed through untouched;
    everything else goes to the shared resolver, which rejects a bare
    number and reports every matching chain when a chainless name is
    ambiguous.
    """

    raw = str(token).strip()
    if ":" in raw:
        _, _, body = raw.partition(":")
        body = body.strip()
        # DD-352: an insertion code may follow the number ("H:60D").
        core = body[:-1] if len(body) > 1 and body[-1].isalpha() and body[-2].isdigit() else body
        if core and (core.lstrip("-").isdigit()):
            return raw
    return _resolve_residue_key(raw, residue_index, path)


def resolve_autobox_residues(
    tokens, residue_index: dict[tuple[str, int], set[str]], label: str
) -> tuple[str, ...]:
    """DD-128A for a whole selector list; `label` names where it came
    from (`docking.box.autobox_residues` or `--autobox-residues`) so an
    error points at what the user actually typed."""
    return tuple(
        _resolve_autobox_residue_token(token, residue_index, f"{label}[{index}]")
        for index, token in enumerate(tokens)
    )


def resolve_cli_autobox_residues(receptor: Path, raw_tokens) -> tuple[str, ...]:
    """
    F-5: `--autobox-residues` on the no-`--config` path of `dock`/`run`,
    which builds RunConfig directly and so never passes through the
    loader. Same shape check and same DD-128A resolution as the YAML key;
    the extrema box itself (and refusal of residues absent from the
    receptor) stays with `reference_box.compute_residue_autobox`.
    """
    from .box import clean_autobox_residues

    label = "--autobox-residues"
    tokens = clean_autobox_residues(label, raw_tokens)
    return resolve_autobox_residues(
        tokens, _read_receptor_residue_index(Path(receptor)), label,
    )


def _compile_contact_expression(
    node: Any,
    residue_index: dict[tuple[str, int], set[str]],
    path: str,
    *,
    interaction_key: str = "interaction_type",
) -> Expression:
    """
    Compile one eligibility/key-contact node into an Expression, reusing
    the canonical predicate model unchanged (chain resolution happens
    here, at the config boundary). A node is one of:
      * {residue: <token>, <interaction_key>: <type>}  -> exact feature
      * {residue: <token>}                              -> residue engagement
      * {all_of: [nodes...]}                            -> AllOf
      * {any_of: [nodes...]}                            -> AnyOf

    `interaction_key` (DD-074A, follow-up from project-owner review) is the
    raw YAML leaf key this node spells the interaction-type field with --
    'interaction_type' (the old vocabulary's `eligibility`/`key_contacts`,
    frozen and never touched, per the two-release deprecation policy) or
    'interaction' (every DD-074A+ new-vocabulary section --
    `binding_requirements.essential_residues`, `complex_requirements`,
    `important_residues` -- unified on one spelling, since all three are
    new sections with no prior document ever written in them, so there is
    no backward-compatibility cost to picking one spelling before any user
    vocabulary exists). Propagated through recursive all_of/any_of calls
    so an arbitrarily nested `complex_requirements` tree stays consistent
    throughout, not just at its top level.

    `path` (DD-052B-2) is this node's own dotted/indexed YAML location
    (e.g. 'eligibility.mandatory.all_of[1]') -- threaded into every
    error raised here or by a recursive/child call, so a validation
    failure anywhere in an arbitrarily nested all_of/any_of tree always
    names exactly where it happened.
    """

    node = _require_mapping(path, node)
    allowed = {"residue", interaction_key, "weight", "all_of", "any_of"}
    _reject_unknown(path, node, allowed)

    has_all = "all_of" in node
    has_any = "any_of" in node
    has_residue = "residue" in node

    if sum([has_all, has_any, has_residue]) != 1:
        raise WorkflowConfigError(
            f"{path}: must be exactly one of 'residue', 'all_of', or 'any_of'."
        )

    if has_all:
        children = node["all_of"]
        if not isinstance(children, list) or not children:
            raise WorkflowConfigError(f"{path}.all_of must be a non-empty list.")
        return AllOf(tuple(
            _compile_contact_expression(
                c, residue_index, f"{path}.all_of[{i}]", interaction_key=interaction_key,
            )
            for i, c in enumerate(children)
        ))

    if has_any:
        children = node["any_of"]
        if not isinstance(children, list) or not children:
            raise WorkflowConfigError(f"{path}.any_of must be a non-empty list.")
        return AnyOf(tuple(
            _compile_contact_expression(
                c, residue_index, f"{path}.any_of[{i}]", interaction_key=interaction_key,
            )
            for i, c in enumerate(children)
        ))

    residue_key = _resolve_residue_key(node["residue"], residue_index, f"{path}.residue")
    interaction_type = node.get(interaction_key)
    if interaction_type:
        return ExactFeaturePredicate(f"{residue_key}:{interaction_type}")
    return ResidueEngagementPredicate(residue_key)


def _compile_eligibility(
    eligibility: Any,
    residue_index: dict,
    *,
    section: str = "eligibility",
    interaction_key: str = "interaction_type",
) -> Expression:
    """
    Compile the eligibility/complex_requirements section. A top-level
    'mandatory' key (an all_of by default) or a direct all_of/any_of/residue
    node is accepted.

    `section` (DD-074A) is the YAML section name this document actually
    used -- 'eligibility' (deprecated) or 'complex_requirements' (new
    vocabulary's AND/OR-tree escape hatch, docs/RANKING_REDESIGN_PROPOSAL.md
    §2) -- so every error message names the section the user actually wrote,
    not a hardcoded one. The compiled result is identical either way; this
    is a pure renaming, not a second implementation.

    `interaction_key` (DD-074A follow-up, project-owner review): 'eligibility'
    always passes 'interaction_type' (frozen, old vocabulary, never touched);
    'complex_requirements' passes 'interaction' (unified with every other
    new-vocabulary section's leaf spelling -- see
    `_compile_contact_expression`'s own docstring for the full reasoning).
    """

    eligibility = _require_mapping(section, eligibility)
    allowed = {"mandatory", "all_of", "any_of", "residue", interaction_key}
    _reject_unknown(section, eligibility, allowed)

    if "mandatory" in eligibility:
        node = eligibility["mandatory"]
        if isinstance(node, list):
            return AllOf(tuple(
                _compile_contact_expression(
                    n, residue_index, f"{section}.mandatory[{i}]",
                    interaction_key=interaction_key,
                )
                for i, n in enumerate(node)
            ))
        return _compile_contact_expression(
            node, residue_index, f"{section}.mandatory", interaction_key=interaction_key,
        )

    return _compile_contact_expression(
        eligibility, residue_index, section, interaction_key=interaction_key,
    )


def _compile_essential_residue_predicates(
    binding_requirements: Any, residue_index: dict
) -> tuple[Expression, ...]:
    """
    Compile 'binding_requirements.essential_residues' (DD-074A,
    docs/RANKING_REDESIGN_PROPOSAL.md §2) into its FLAT tuple of individual
    predicates -- the new-vocabulary common-case schema: a flat list of
    residues, with the leaf key 'interaction' instead of 'interaction_type'
    -- §2's/§11's own reviewed, frozen example. AND/OR-tree logic is
    deliberately NOT supported here; 'complex_requirements' (compiled by
    `_compile_eligibility`) is the documented escape hatch for that.

    Returns the flat predicate tuple, not a combined `Expression`, because
    the two `binding_requirements.mode` values (DD-074A/DD-074B) need it in
    two different shapes: `mode: filter` combines it with `AllOf` into a
    single gating `Expression` (unchanged since DD-074A); `mode: penalize`
    needs the individual predicates to build an unweighted `KeyContactSet`
    for `essential_residue_satisfaction` (DD-074B) -- the caller decides
    which, this function stays mode-agnostic.
    """

    raw = binding_requirements.get("essential_residues")
    if not isinstance(raw, list) or not raw:
        raise WorkflowConfigError(
            "'binding_requirements.essential_residues' must be a non-empty "
            "list. Need AND/OR-tree logic instead of a flat list? Use "
            "'complex_requirements' (docs/RANKING_REDESIGN_PROPOSAL.md §2)."
        )

    children = []
    for i, node in enumerate(raw):
        path = f"binding_requirements.essential_residues[{i}]"
        node = _require_mapping(path, node)
        _reject_unknown(path, node, _ESSENTIAL_RESIDUE_KEYS)
        if "residue" not in node:
            raise WorkflowConfigError(f"{path} requires 'residue'.")
        children.append(_compile_contact_expression(
            node, residue_index, path, interaction_key=_NEW_VOCABULARY_INTERACTION_KEY,
        ))

    return tuple(children)


def _compile_binding_site(
    raw_residues: Any, residue_index: dict
) -> tuple[KeyContactSet, str]:
    """
    Compile 'ranking.binding_site.residues' (DD-074C,
    docs/RANKING_REDESIGN_PROPOSAL.md §2) into a `KeyContactSet` -- every
    residue is a plain `ResidueEngagementPredicate` (engaged by ANY
    interaction type, no per-residue interaction specificity, no weight
    field in the schema) with weight fixed at 1.0, reusing the same real
    `KeyContactSet.satisfaction` formula `essential_residue_satisfaction`/
    `important_residue_coverage` already use -- not a new computation.
    """

    if not isinstance(raw_residues, list) or not raw_residues:
        raise WorkflowConfigError(
            "'ranking.binding_site.residues' must be a non-empty list."
        )

    from ..requirement_expression import describe_expression

    contacts = []
    descriptions = []
    seen_predicates: set = set()
    for i, token in enumerate(raw_residues):
        path = f"ranking.binding_site.residues[{i}]"
        if not isinstance(token, str) or not token.strip():
            raise WorkflowConfigError(
                f"{path} must be a non-empty string, got {token!r}."
            )
        canonical = _resolve_residue_key(token, residue_index, path)
        predicate = ResidueEngagementPredicate(canonical)
        if predicate in seen_predicates:
            raise WorkflowConfigError(
                f"{path}: residue '{token}' resolves to '{canonical}', "
                "already declared elsewhere in 'ranking.binding_site.residues' "
                "-- each binding-site residue must be declared exactly once."
            )
        seen_predicates.add(predicate)
        contacts.append(KeyContact(predicate=predicate, weight=1.0))
        descriptions.append(describe_expression(predicate))

    return KeyContactSet(contacts=tuple(contacts)), "; ".join(descriptions)
