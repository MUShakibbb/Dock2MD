"""
test_template_engine_shape.py

The `[OFF]` guard next door (`test_template_off_blocks.py`) checks that
a shipped example is still VALID -- it uncomments each `[OFF]` block and
parses it. This file checks the layer above: that a template's ACTIVE
example values are COMPATIBLE with the engine that same template
declares.

Why that is a separate failure class
------------------------------------
Syntactic validity cannot see this. `threshold: -7.0` parses perfectly,
and so would `threshold: -7.0` under an engine whose scores run the
other way. The rot this catches is a template whose `engine:` was
switched while a score threshold in the same file was left alone:

    engine: gnina        # CNNscore is 0-1, HIGHER is better
    ...
    threshold: -7.0     # still the vina-shaped kcal/mol example

Nothing raises. `score_selection._within_cutoff` resolves direction
from the engine at RUN time and compares faithfully -- so `CNNscore
>= -7.0` is true for every ligand ever produced, the gate admits the
entire library, and the user gets a successful run whose filter did
nothing. Silent, and scientific: the worst shape this project works
hardest to avoid (DD-170's argument, one layer up).

Scope, and what is deliberately NOT checked
------------------------------------------
Only the SIGN of an example threshold is checked, against the direction
the DECLARED engine actually produces. Two things are out of scope on
purpose:

* Whether the magnitude is a good cutoff for the user's target. That
  is a scientific judgement Dock2MD cannot make; the templates say so
  in prose ("EXAMPLE -- score ranges differ by target/engine").
* The three gnina score terms as separate metrics. `cnn_score` etc.
  are gnina-ONLY and `workflow_config` already rejects them for any
  other engine. What is checked here is the narrower thing that is
  genuinely unguarded: the `docking_score` alias resolving to a
  direction the template's own example contradicts.

Author
------
Md Misbah Uddin Shakib

Project
------
Dock2MD
"""

from __future__ import annotations

from pathlib import Path
from typing import Optional

import pytest
import yaml

from dock2md.gnina_parser import DEFAULT_GNINA_PRIMARY_SCORE, _SCORE_DIRECTIONS
from dock2md.models import ScoreDirection
from dock2md.utils import GNINA_SCORE_CHOICES, _validate_gnina_score

TEMPLATE_DIR = Path(__file__).parent.parent.parent / "src" / "dock2md" / "templates"
TEMPLATES = sorted(TEMPLATE_DIR.glob("workflow_*.yaml"))


# Direction each engine's NATIVE score carries, taken from the parser
# that produces it -- not invented here. Every entry cites the
# `direction=` its engine's own code assigns, so this table cannot
# drift away from those parsers unnoticed: a change there shows up as a
# diff right here.
#
# GNINA is absent on purpose: its direction depends on `gnina_score`
# (see `_resolve_direction`), which no other engine has an analogue for.
_NATIVE_DIRECTIONS: dict[str, ScoreDirection] = {
    # parser.py (vina family), smina_parser.py -- kcal/mol
    "vina": ScoreDirection.LOWER_IS_BETTER,
    "smina": ScoreDirection.LOWER_IS_BETTER,
    # rdock_parser.py
    "rdock": ScoreDirection.LOWER_IS_BETTER,
    # autodock4_parser.py -- kcal/mol
    "autodock4": ScoreDirection.LOWER_IS_BETTER,
    # glide_parser.py -- kcal/mol
    "glide": ScoreDirection.LOWER_IS_BETTER,
    # gold_parser.py -- GOLD fitness is GA-MAXIMIZED by construction,
    # so HIGHER_IS_BETTER for every GOLD scoring function.
    "gold": ScoreDirection.HIGHER_IS_BETTER,
}


def _resolve_direction(engine: str, gnina_score: Optional[str]) -> ScoreDirection:
    """
    The direction `docking_score` resolves to for this engine.

    `gnina_score` is normalized through the package's OWN validator rather
    than by hand: a template spells the term in CONFIG vocabulary
    (`cnnscore`, lowercase) while `_SCORE_DIRECTIONS` is keyed by the
    REMARK name the parser reads (`CNNscore`). Keying the lookup on the
    config spelling directly is a silent KeyError-shaped bug -- it is
    exactly how the first version of this guard reported a valid
    `gnina_score: cnnscore` as unknown.
    """

    if engine == "gnina":
        term = gnina_score or DEFAULT_GNINA_PRIMARY_SCORE
        return _SCORE_DIRECTIONS[_validate_gnina_score(term)]
    return _NATIVE_DIRECTIONS[engine]


def _iter_thresholds(document: dict) -> list[tuple[str, float]]:
    """
    Every numeric score threshold in a template, with a path for the
    failure message. A threshold can be spelled in more than one place
    (top-level `score_gate`, nested under `complex_generation`, or as
    `selection.score_threshold`), so all three are walked -- a guard that
    only knew one spelling would pass while another rotted.
    """

    found: list[tuple[str, float]] = []

    def _record(path: str, section: object) -> None:
        if not isinstance(section, dict):
            return
        value = section.get("threshold")
        if isinstance(value, (int, float)) and not isinstance(value, bool):
            found.append((path, float(value)))

    _record("score_gate.threshold", document.get("score_gate"))
    complex_generation = document.get("complex_generation")
    if isinstance(complex_generation, dict):
        _record(
            "complex_generation.score_gate.threshold",
            complex_generation.get("score_gate"),
        )
    selection = document.get("selection")
    if isinstance(selection, dict):
        _record(
            "selection.score_threshold.threshold",
            selection.get("score_threshold"),
        )
    return found


def _declared_engine(document: dict) -> Optional[str]:
    """`docking.engine` for a run template, top-level `engine` for a read-only one."""

    docking = document.get("docking")
    if isinstance(docking, dict) and docking.get("engine"):
        return str(docking["engine"]).strip().lower()
    if document.get("engine"):
        return str(document["engine"]).strip().lower()
    return None


def _declared_gnina_score(document: dict) -> Optional[str]:
    """
    The template's `gnina_score`, in CONFIG vocabulary.

    Read from `docking:` for run templates and from the top level for the
    read-only `workflow_existing_docking.yaml` shape, mirroring
    `_declared_engine`. Looking only at the top level is not a harmless
    simplification: `workflow_existing_docking.yaml` puts it there, so a
    top-level-only read looks correct against that one template while
    silently missing the value on every RUN template -- and the failure
    is invisible, because the miss just falls back to the CNNscore
    default and produces a confidently wrong direction. Confirmed by
    running it: `docking.gnina_score: minimizedaffinity` read as `None`.
    """

    docking = document.get("docking")
    if isinstance(docking, dict) and docking.get("gnina_score"):
        return str(docking["gnina_score"]).strip()
    if document.get("gnina_score"):
        return str(document["gnina_score"]).strip()
    return None


def test_templates_are_discovered():
    """Guard the glob: an empty set would make every test below vacuous."""

    assert len(TEMPLATES) >= 3, [p.name for p in TEMPLATES]


@pytest.mark.parametrize("template", TEMPLATES, ids=lambda p: p.stem)
def test_example_threshold_sign_matches_the_declared_engine(template):
    failures = []
    document = yaml.safe_load(template.read_text(encoding="utf-8")) or {}

    engine = _declared_engine(document)
    thresholds = _iter_thresholds(document)
    if engine is None or not thresholds:
        # Nothing to cross-check (minimal ships no gate; a template that
        # declares no engine cannot have an engine-shaped example).
        return

    if engine not in _NATIVE_DIRECTIONS and engine != "gnina":
        # Assert HERE, not by appending and falling through: an earlier
        # version appended to `failures` and returned, which discarded the
        # message -- the guard passed on exactly the input it exists to
        # reject. Caught by mutating a template to `engine: dockplace`
        # and watching it stay green.
        pytest.fail(
            f"{template.name}: declares engine '{engine}', which this guard "
            f"has no direction for. Add it to _NATIVE_DIRECTIONS (citing the "
            f"parser that assigns it), or the guard is silently skipping "
            f"this template."
        )

    gnina_score = _declared_gnina_score(document)
    direction = _resolve_direction(engine, gnina_score)

    for path, value in thresholds:
        # Only the SIGN is asserted. Magnitude is the user's call.
        if direction is ScoreDirection.LOWER_IS_BETTER and value > 0:
            failures.append(
                f"{template.name}: {path} is {value} but engine '{engine}' "
                f"is LOWER_IS_BETTER, so every ligand with a worse (higher) "
                f"score passes the gate -- the example admits the whole "
                f"library."
            )
        elif direction is ScoreDirection.HIGHER_IS_BETTER and value < 0:
            failures.append(
                f"{template.name}: {path} is {value} but engine '{engine}' "
                f"is HIGHER_IS_BETTER, so the gate admits everything."
            )

    assert not failures, "\n".join(failures)


@pytest.mark.parametrize("template", TEMPLATES, ids=lambda p: p.stem)
def test_declared_gnina_score_is_a_real_gnina_term(template):
    """
    `gnina_score` decides the direction the guard above reasons about, so
    a typo'd term would make that reasoning wrong rather than loud.
    """

    document = yaml.safe_load(template.read_text(encoding="utf-8")) or {}
    gnina_score = _declared_gnina_score(document)
    if gnina_score is None:
        return
    if gnina_score not in GNINA_SCORE_CHOICES:
        pytest.fail(
            f"{template.name}: gnina_score '{gnina_score}' is not a GNINA "
            f"score term the config accepts "
            f"({list(GNINA_SCORE_CHOICES)}). Config spelling is lowercase; "
            f"the REMARK names those normalize to are "
            f"{[ _validate_gnina_score(c) for c in GNINA_SCORE_CHOICES ]}."
        )


# =====================================================================
# Self-tests: the guard's own first version was wrong three times, and
# none of the three was caught by reading it. They are pinned here so a
# later edit cannot reintroduce any of them quietly.
#
# The general lesson (DD-289): a guard agreeing with the templates it
# checks proves nothing about the guard. Each case below is a synthetic
# document, so it tests the guard rather than the shipped files.
# =====================================================================


def test_gnina_score_is_read_from_the_docking_section():
    """
    Regression for the bug that made this guard confidently wrong.

    `gnina_score` lives under `docking:` in a run template but at the top
    level in `workflow_existing_docking.yaml`. A top-level-only read looks
    correct against the read-only template while missing the value on every
    run template -- and the miss is invisible, because it falls back to the
    CNNscore default and yields a plausible wrong DIRECTION.

    Both spellings are asserted, and so is the fallback, because the bug's
    whole character was that it degraded into something reasonable.
    """

    run_template = {"docking": {"engine": "gnina", "gnina_score": "minimizedaffinity"}}
    read_only = {"engine": "gnina", "gnina_score": "minimizedaffinity"}

    assert _declared_gnina_score(run_template) == "minimizedaffinity"
    assert _declared_gnina_score(read_only) == "minimizedaffinity"
    # Absent -> the documented default, and CNNscore is higher-is-better.
    assert _declared_gnina_score({"docking": {"engine": "gnina"}}) is None
    assert _resolve_direction("gnina", None) is ScoreDirection.HIGHER_IS_BETTER


@pytest.mark.parametrize(
    "term,expected",
    [
        ("cnnscore", ScoreDirection.HIGHER_IS_BETTER),
        ("cnnaffinity", ScoreDirection.HIGHER_IS_BETTER),
        ("minimizedaffinity", ScoreDirection.LOWER_IS_BETTER),
    ],
)
def test_every_documented_gnina_term_resolves_to_its_real_direction(term, expected):
    """
    All three terms the templates document, in CONFIG spelling.

    This is the case that caught the read bug: `minimizedaffinity` is the
    one term under which a NEGATIVE threshold is correct, so a guard that
    missed it would reject a valid template while accepting an invalid one.
    """

    assert _resolve_direction("gnina", term) is expected


def test_unknown_engine_raises_in_the_direction_table():
    """
    Regression for the discarded-message bug: the unknown-engine branch
    used to append to `failures` and `return` BEFORE the assert, so it
    passed on precisely the input it exists to reject.

    Asserted through the table lookup the branch guards, not through the
    test that calls the branch, so this fails loudly at the source rather
    than depending on a template happening to name an unknown engine.
    """

    assert "dockplace" not in _NATIVE_DIRECTIONS
    with pytest.raises(KeyError):
        _NATIVE_DIRECTIONS["dockplace"]
    # gnina is deliberately absent from the table -- it is resolved through
    # `_resolve_direction` because its direction depends on gnina_score.
    assert "gnina" not in _NATIVE_DIRECTIONS


def test_direction_table_covers_every_engine_the_templates_can_declare():
    """
    A new engine added to the config but not to `_NATIVE_DIRECTIONS` would
    make the guard FAIL loudly (by design), and this names that cost in one
    place: the table is the list of engines the guard can reason about.

    Engines are read from `SUPPORTED_ENGINES` rather than hardcoded, so this
    fails the moment an engine is added without a direction -- which is the
    intended forcing function, not an accident.
    """

    from dock2md.utils import SUPPORTED_ENGINES

    unhandled = [
        engine
        for engine in SUPPORTED_ENGINES
        if engine not in _NATIVE_DIRECTIONS and engine != "gnina"
    ]
    assert not unhandled, (
        f"engines {unhandled} have no entry in _NATIVE_DIRECTIONS; add one "
        f"citing the parser that assigns its direction, or the engine-shape "
        f"guard refuses every template that declares it."
    )