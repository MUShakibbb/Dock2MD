"""
reference_resolution.py

DD-179 §7c/§11: turn a validated `ReferenceCompoundSpec` into the
`InteractionFingerprint` that `interaction_similarity` ranks against.

This is the EXECUTION half of the reference. Config loading validated the
shape and the files; everything expensive lives here, and it runs once, when
a workflow actually starts, rather than inside a config parser.

The one rule this module exists to enforce
------------------------------------------
**The reference is analysed exactly the way the candidates are.**

Same receptor -- the workflow's own, never a second one the user names
separately. Same reconstruction (`BuildEngine.reconstruct`, documented as
"the seam a future transient (e.g. PLIP) pipeline hooks into"). Same
serialization (`serialize_complex_for_plip`). Same PLIP call, same
normalization, same `build_query_fingerprint`.

That is the whole reason a pose beats a stored interaction table as the
reference input: not that a CSV is inconvenient, but that only running our
own pipeline guarantees both sides of the comparison mean the same thing.
Feature keys are `chain:resnameresnum:interaction_type`, so a reference
measured against some other receptor -- or by some other tool's conventions
-- produces an overlap that is bounded, plausible, and meaningless.

What this module does NOT do
----------------------------
It does not superpose. The pose is used as supplied, so a co-crystal ligand
lifted from a different PDB entry must already be aligned to the workflow's
receptor. A frame mismatch leaves the ligand in solvent and yields few or no
interactions, which the "reference produced no interactions" refusal below
catches at the extreme; the partial case is documented in the template
rather than silently corrected.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import logging
import tempfile
from pathlib import Path
from typing import Optional

from .exceptions import Dock2MDError
from .fingerprint import InteractionFingerprint
from .plip_runner import (
    PLIPRunner, normalize_interactions, select_ligand_site, serialize_complex_for_plip,
)
from .ranking import fingerprint_from_records
from .utils import BuildConfig, ChemistryBasis

logger = logging.getLogger(__name__)

#: Pose suffixes read by an engine-specific parser rather than the generic
#: one. A docking `.pdbqt` is MODEL-framed and ORDERED by score, so "pose 1"
#: is the file's own convention for its top pose (DD-148) -- not a guess.
_ENGINE_PARSED_SUFFIXES = frozenset({".pdbqt"})


class ReferenceResolutionError(Dock2MDError):
    """The configured reference could not be turned into a fingerprint."""


def ensure_reference_fingerprint(
    reference,
    *,
    receptor: Optional[Path],
    engine: str = "vina",
    ligand_resname: Optional[str] = None,
    chemistry_basis: str = ChemistryBasis.REFERENCE_CHEMISTRY.value,
):
    """
    Resolve-or-pass-through, called by each engine just before ranking.

    The configured reference arrives as one of three things and this is the
    only place that has to know which:

    * `None` -- no reference configured; `interaction_similarity` is not in
      use. Returned unchanged.
    * an `InteractionFingerprint` -- the legacy `interactions_csv` form,
      already resolved during config loading because it is two file reads and
      no analysis. Returned unchanged.
    * a `ReferenceCompoundSpec` -- the `pose:` form, validated but not yet
      analysed. Resolved HERE, at execution, because it needs the receptor, a
      complex build and a PLIP run.

    Keeping one slot rather than two parallel fields follows the loose typing
    the surrounding config objects already use deliberately
    (`RankConfig.reference_fingerprint: object`), and means the engines gain
    one line each rather than a new field to thread.
    """

    if reference is None:
        return None, None
    if isinstance(reference, InteractionFingerprint):
        return reference, None
    if receptor is None:
        raise ReferenceResolutionError(
            "A reference pose was configured, but this entry point has no "
            "receptor to analyse it against. Supply the workflow's receptor, "
            "or use a stored interactions dataset as the reference."
        )
    return resolve_reference_compound(
        reference, receptor=Path(receptor), engine=engine,
        ligand_resname=ligand_resname, chemistry_basis=chemistry_basis,
    )


def resolve_reference_compound(
    spec,
    *,
    receptor: Path,
    engine: str = "vina",
    ligand_resname: Optional[str] = None,
    chemistry_basis: str = ChemistryBasis.REFERENCE_CHEMISTRY.value,
) -> tuple[InteractionFingerprint, str]:
    """
    Build the reference fingerprint for a `pose:`-form spec.

    `receptor` is the WORKFLOW's receptor, passed in rather than read from
    the spec, because the spec deliberately cannot name one (DD-179 §8).

    Returns `(fingerprint, source_description)`.
    """

    if not spec.is_pose_form:  # pragma: no cover - caller checks first
        raise ReferenceResolutionError(
            "resolve_reference_compound expects the pose form; the stored-"
            "dataset form is resolved by workflow_config."
        )

    pose_path = Path(spec.pose_path)
    suffix = pose_path.suffix.lower()
    # `.pdbqt` goes to the engine parser, which understands MODEL-framed
    # multi-pose output and takes pose 1 -- the top pose by that format's own
    # ordering. Everything else goes to the generic reader, which refuses an
    # ambiguous multi-model file rather than picking arbitrarily (DD-102).
    parse_engine = engine if suffix in _ENGINE_PARSED_SUFFIXES else "generic"

    with tempfile.TemporaryDirectory(prefix="dock2md_reference_") as tmp:
        tmp_path = Path(tmp)
        complex_obj = _reconstruct_reference_complex(
            spec, receptor=receptor, parse_engine=parse_engine,
            ligand_resname=ligand_resname, work_dir=tmp_path,
        )
        records = _analyze(complex_obj, tmp_path, spec, chemistry_basis=chemistry_basis)

    if not records:
        raise ReferenceResolutionError(
            f"The reference pose '{pose_path}' produced no interactions with "
            "this workflow's receptor, so there is nothing to compare against.",
            expected="a reference pose bound in the receptor's binding site",
            found="zero detected interactions",
            fix_suggestion=(
                "Check that the pose is in the SAME coordinate frame as the "
                "receptor -- Dock2MD uses it as supplied and does not "
                "superpose it. A pose taken from another structure must be "
                "aligned first."
            ),
        )

    # No score fields: a reference is a known binder, not a candidate, and a
    # fabricated docking score would flow straight into provenance.
    fingerprint = fingerprint_from_records(
        _reference_identifier(spec), 1, records,
        chemistry_basis=chemistry_basis,
    )
    logger.info(
        "Reference '%s': %d interactions against the workflow receptor.",
        pose_path.name, len(records),
    )
    return fingerprint, spec.describe()


def _reference_identifier(spec) -> str:
    """
    DD-190: prefer the config-declared `compound_id` (the identity of this
    pose in the RANKED population, e.g. "REFLIG") when given -- the pose
    file's own stem is never a valid identity for a campaign-docked
    compound named under an unrelated convention, so a config that never
    declares one cannot get `is_reference_compound` marking, only the
    (unchanged, backward-compatible) stem-based description used before
    this existed.
    """
    if spec.ranked_compound_id is not None:
        return spec.ranked_compound_id
    return Path(spec.pose_path).stem


def _reconstruct_reference_complex(
    spec, *, receptor: Path, parse_engine: str,
    ligand_resname: Optional[str], work_dir: Path,
):
    """
    The reference pose + the workflow receptor -> one `Complex`, through the
    same `BuildEngine.reconstruct` the candidate path uses.

    `ligand` carries the optional chemistry companion. Whether it is REQUIRED
    is decided downstream by the parser's own rule (a bond table AND explicit
    hydrogens, DD-082/083) rather than re-implemented here -- so a `.sdf`
    with real chemistry needs nothing, and a coordinates-only `.pdb`/`.pdbqt`
    fails with that parser's own message naming what is missing.
    """

    from .engine import BuildEngine

    build_config = BuildConfig(
        receptor=receptor,
        docking=Path(spec.pose_path),
        ligand=spec.ligand_reference_path,
        output_directory=work_dir,
        poses="1",
        engine=parse_engine,
        generic_ligand_resname=ligand_resname,
        quiet=True,
    )
    try:
        return BuildEngine(build_config).reconstruct(1)
    except Dock2MDError:
        raise
    except Exception as exc:
        raise ReferenceResolutionError(
            f"Could not build a complex from the reference pose "
            f"'{spec.pose_path}' and this workflow's receptor: {exc}"
        ) from exc


def _analyze(
    complex_obj,
    work_dir: Path,
    spec,
    *,
    chemistry_basis: str = ChemistryBasis.REFERENCE_CHEMISTRY.value,
) -> list:
    """PLIP on the reference complex, through the candidates' own path."""

    try:
        pdb_path = serialize_complex_for_plip(complex_obj, work_dir)
        interaction_sets = PLIPRunner(work_dir).analyze(pdb_path)
    except Dock2MDError:
        raise
    except Exception as exc:
        raise ReferenceResolutionError(
            f"PLIP analysis of the reference pose '{spec.pose_path}' failed: {exc}"
        ) from exc

    # DD-276: the reference is scored on its own PLIP site only, exactly as
    # every candidate is -- otherwise a cofactor's or ion's contacts would sit
    # in the reference AND every candidate as shared, pose-independent features.
    return list(normalize_interactions(
        select_ligand_site(
            interaction_sets, complex_obj,
            context=f"reference pose '{spec.pose_path}'",
        ),
        identifier=_reference_identifier(spec),
        pose=1,
        docking_score=None,
        ligand_source="explicit_ligand",
        chemistry_basis=chemistry_basis,
    ))
