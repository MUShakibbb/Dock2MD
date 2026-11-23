"""
taxonomy.py

DD-146 P-5: the ONE place where a detected divergence becomes a
classified finding.

Every comparator returns a description of *what* differs. Nothing else
in `validation/phase1` decides what a difference *means*. That rule
exists because the alternative -- a threshold-to-class decision written
inline at each comparison site -- duplicates the taxonomy across the
codebase and lets the copies drift, so that the same defect is reported
under two different classes depending on which comparator noticed it
first.

Classes are read from `validation/failure_taxonomy.yaml` and verified
against it at import. A class named here that the taxonomy does not
define is a programming error and fails immediately, rather than
producing a report full of labels nothing downstream recognizes.

`UNKNOWN.UNCLASSIFIED` is deliberately reachable. The taxonomy's own
description of it -- "any finding landing here is itself a taxonomy bug
and must be triaged into a real class or motivate a new one" -- is the
behaviour DD-146 P-5 requires: an unmappable divergence is reported as
a taxonomy defect, never silently discarded and never quietly filed as
"other".

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from typing import Optional

_TAXONOMY_PATH = Path(__file__).resolve().parents[1] / "failure_taxonomy.yaml"


@lru_cache(maxsize=1)
def _load_taxonomy() -> dict:
    import yaml

    with _TAXONOMY_PATH.open() as handle:
        return yaml.safe_load(handle)


@lru_cache(maxsize=1)
def _known_classes() -> frozenset[str]:
    """Every `AREA.CLASS` string the taxonomy defines."""

    taxonomy = _load_taxonomy()
    return frozenset(
        f"{area}.{class_name}"
        for area, body in (taxonomy.get("areas") or {}).items()
        for class_name in (body.get("classes") or {})
    )


def severity_for(taxonomy_class: str) -> str:
    """
    The severity the taxonomy assigns to a class, via its area's
    `default_severity`.

    This lives here rather than in the report builder on purpose: a
    severity is a statement about what a class MEANS, and the builder
    serializes findings without interpreting them (DD-146's
    normalize -> compare -> taxonomy -> report direction). A severity
    table copied into the builder would be a second taxonomy, free to
    drift from the first.
    """

    area = taxonomy_class.split(".", 1)[0]
    areas = _load_taxonomy().get("areas") or {}
    if area not in areas:
        raise ValueError(f"'{taxonomy_class}' names no area defined in {_TAXONOMY_PATH.name}.")
    return str(areas[area].get("default_severity", "major"))


def excluded_from_defect_rate(taxonomy_class: str) -> bool:
    """
    Whether this class's area is excluded from defect-rate metrics --
    true for `ENV.*`, which records environment problems rather than
    software defects. Counting a missing binary as a defect would make
    every published rate depend on which machine ran the suite.
    """

    area = taxonomy_class.split(".", 1)[0]
    areas = _load_taxonomy().get("areas") or {}
    return bool(areas.get(area, {}).get("exclude_from_defect_rate", False))


def taxonomy_version() -> str:
    """Recorded in every report, so a finding is interpretable later."""

    return str(_load_taxonomy().get("taxonomy_version", "unknown"))


@dataclass(frozen=True)
class Finding:
    """
    One classified divergence.

    `taxonomy_class` is always a real class -- validated at
    construction -- so a report can never contain a label the taxonomy
    does not define.
    """

    taxonomy_class: str
    oracle: str  # "O1" | "O2" | "O3"
    entry_point: str
    detail: str
    is_taxonomy_gap: bool = False

    def __post_init__(self) -> None:
        if self.taxonomy_class not in _known_classes():
            raise ValueError(
                f"'{self.taxonomy_class}' is not defined in "
                f"{_TAXONOMY_PATH.name}. A finding may only carry a class the "
                "taxonomy declares -- add the class there first."
            )


#
# Field-to-class mapping for the chemistry oracle (O1), most specific
# first. Order matters: a molecule that lost an element also has a
# different canonical SMILES, and reporting `ELEMENT` is far more
# actionable than reporting that two SMILES strings differ.
#
_CHEMISTRY_CLASS_BY_FIELD: tuple[tuple[str, str], ...] = (
    ("element_counts", "CHEM.ELEMENT"),
    ("formal_charge", "CHEM.FORMAL_CHARGE"),
    ("stereocentres", "CHEM.STEREO_CENTER"),
    # DD-152: must precede `canonical_smiles`. A branch that loses only
    # double-bond geometry diverges in NO other field, so without this
    # row it fell through to the catch-all `CHEM.ATOM_IDENTITY` -- the
    # oracle detecting a real defect but misnaming it as an atom-level
    # one, which is what VAL-012's `open_defects` block records.
    ("stereo_bonds", "CHEM.STEREO_BOND"),
    ("bond_order_counts", "CHEM.BOND_ORDER"),
    ("heavy_atom_count", "CHEM.FRAGMENT_LOST"),
    ("explicit_hydrogen_count", "HYDROGEN.MISSING"),
    ("canonical_smiles", "CHEM.ATOM_IDENTITY"),
)


def classify_chemistry_divergence(
    field: str, reference_value, observed_value, *, entry_point: str,
) -> Finding:
    """
    O1. Two refinements over a naive field-to-class table, both because
    the direction of the difference changes what the defect IS:

    * hydrogen count -- fewer than the reference is `HYDROGEN.MISSING`,
      more is `HYDROGEN.EXCESS`; they have different causes and
      different fixes.
    * bond orders -- if only the aromatic count moved, the finding is
      `CHEM.AROMATIC` (a perception difference), not `CHEM.BOND_ORDER`
      (a graph difference).
    """

    taxonomy_class: Optional[str] = None

    if field == "explicit_hydrogen_count":
        taxonomy_class = (
            "HYDROGEN.EXCESS" if observed_value > reference_value else "HYDROGEN.MISSING"
        )
    elif field == "bond_order_counts":
        aromatic_moved = (
            reference_value.get("AROMATIC", 0) != observed_value.get("AROMATIC", 0)
        )
        non_aromatic_moved = any(
            reference_value.get(key, 0) != observed_value.get(key, 0)
            for key in set(reference_value) | set(observed_value)
            if key != "AROMATIC"
        )
        taxonomy_class = "CHEM.AROMATIC" if aromatic_moved and not non_aromatic_moved else "CHEM.BOND_ORDER"
    else:
        for candidate_field, candidate_class in _CHEMISTRY_CLASS_BY_FIELD:
            if candidate_field == field:
                taxonomy_class = candidate_class
                break

    if taxonomy_class is None:
        return Finding(
            taxonomy_class="UNKNOWN.UNCLASSIFIED", oracle="O1", entry_point=entry_point,
            detail=(
                f"chemistry field '{field}' diverged "
                f"(reference={reference_value!r}, observed={observed_value!r}) and has "
                "no mapped taxonomy class"
            ),
            is_taxonomy_gap=True,
        )

    return Finding(
        taxonomy_class=taxonomy_class, oracle="O1", entry_point=entry_point,
        detail=f"{field}: reference={reference_value!r}, observed={observed_value!r}",
    )


def classify_coordinate_divergence(
    kind: str, detail: str, *, entry_point: str,
) -> Finding:
    """
    O2. `ORIGIN_COLLAPSE` is checked ahead of `TRANSFER_MISMATCH`
    because it is a specific, recognizable failure -- the taxonomy
    labels it "(DD-125 class)" -- and reporting it as a generic
    coordinate deviation would hide exactly the defect the class was
    created for.
    """

    mapping = {
        "nonfinite": "COORD.NONFINITE",
        "origin_collapse": "COORD.ORIGIN_COLLAPSE",
        "atom_count": "MAP.PARTIAL",
        "rmsd": "COORD.TRANSFER_MISMATCH",
    }
    taxonomy_class = mapping.get(kind)
    if taxonomy_class is None:
        return Finding(
            taxonomy_class="UNKNOWN.UNCLASSIFIED", oracle="O2", entry_point=entry_point,
            detail=f"coordinate divergence '{kind}': {detail}", is_taxonomy_gap=True,
        )
    return Finding(
        taxonomy_class=taxonomy_class, oracle="O2", entry_point=entry_point, detail=detail,
    )


def classify_topology_divergence(
    field: str, reference_value, observed_value, *, entry_point: str,
) -> Finding:
    """
    O3.

    Note a real taxonomy gap found while writing this: a receptor that
    loses *residues* or *heavy atoms* between entry points has no
    dedicated class. `TOPOLOGY.ATOMCOUNT_MISMATCH` is about
    force-field topology generation, not structural preservation, so
    reusing it would misattribute the defect. `BEHAVIOR.SILENT_DISCARD`
    ("dropped information without reporting it") is the closest honest
    fit and is used here -- but per DD-146 P-5 this is recorded as a
    candidate taxonomy addition (something like `META.RESIDUE_LOST` /
    `META.ATOM_LOST`) rather than treated as settled.
    """

    mapping = {
        "chain_ids": "META.CHAIN_LOST",
        "sequence_by_chain": "META.RESNAME_CHANGED",
        "residue_count": "BEHAVIOR.SILENT_DISCARD",
        "heavy_atom_count": "BEHAVIOR.SILENT_DISCARD",
    }
    taxonomy_class = mapping.get(field)
    if taxonomy_class is None:
        return Finding(
            taxonomy_class="UNKNOWN.UNCLASSIFIED", oracle="O3", entry_point=entry_point,
            detail=(
                f"topology field '{field}' diverged "
                f"(reference={reference_value!r}, observed={observed_value!r}) and has "
                "no mapped taxonomy class"
            ),
            is_taxonomy_gap=True,
        )
    return Finding(
        taxonomy_class=taxonomy_class, oracle="O3", entry_point=entry_point,
        detail=f"{field}: reference={reference_value!r}, observed={observed_value!r}",
    )
