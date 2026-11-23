"""
DD-128: binding-site-residue autobox.

Covers the residue-selector grammar, atom selection, the box arithmetic
itself, the failure modes, and the YAML/RunConfig wiring. No docking
engine is invoked anywhere -- box computation is pure geometry over a
small synthetic receptor written per-test.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

from pathlib import Path

import pytest
import yaml

from dock2md.exceptions import DockingRunnerError
from dock2md.reference_box import _parse_residue_token, compute_residue_autobox
from dock2md.utils import RunConfig
from dock2md.workflow_config import WorkflowConfigError, load_workflow_config


def _atom(serial, name, resname, chain, resseq, x, y, z, element="C"):
    return (
        f"ATOM  {serial:>5} {name:<4} {resname:>3} {chain}{resseq:>4}    "
        f"{x:>8.3f}{y:>8.3f}{z:>8.3f}  1.00  0.00          {element:>2}"
    )


@pytest.fixture
def receptor(tmp_path):
    """
    Two chains carrying the SAME residue numbers at very different
    coordinates. Chain B is a decoy: any chain-handling bug pulls its
    atoms in and inflates the box enormously, so it fails loudly rather
    than producing a subtly-wrong answer.
    """

    lines = [
        _atom(1, "CA", "HIS", "A", 41, 0.0, 0.0, 0.0),
        _atom(2, "CB", "HIS", "A", 41, 2.0, 0.0, 0.0),
        _atom(3, "HB1", "HIS", "A", 41, 2.0, 1.0, 0.0, element="H"),
        _atom(4, "CA", "CYS", "A", 145, 4.0, 4.0, 4.0),
        _atom(5, "CA", "GLU", "A", 166, -2.0, -2.0, 6.0),
        _atom(6, "CA", "HIS", "B", 41, 99.0, 99.0, 99.0),
        _atom(7, "CA", "CYS", "B", 145, 99.0, 99.0, 99.0),
    ]
    path = tmp_path / "receptor.pdb"
    path.write_text("\n".join(lines) + "\nEND\n")
    return path


# ---------- selector grammar ----------


@pytest.mark.parametrize(
    "token,expected",
    [
        ("A:41", ("A", None, 41, "")),
        ("A:HIS41", ("A", "HIS", 41, "")),
        ("A:his41", ("A", "HIS", 41, "")),   # name normalized
        ("  A:41  ", ("A", None, 41, "")),   # surrounding whitespace tolerated
        ("A:-5", ("A", None, -5, "")),       # negative numbering is real in some structures
    ],
)
def test_residue_token_parsing(token, expected):
    assert _parse_residue_token(token) == expected


@pytest.mark.parametrize(
    "token,expected",
    [
        ("H:60A", ("H", None, 60, "A")),
        ("H:TRP60D", ("H", "TRP", 60, "D")),
        ("H:trp60d", ("H", "TRP", 60, "D")),
        ("H:LEU60", ("H", "LEU", 60, "")),
    ],
)
def test_dd352_insertion_code_is_part_of_the_selector(token, expected):
    assert _parse_residue_token(token) == expected


def _thrombin_like(tmp_path):
    """Residue 60 plus insertion-coded 60A / 60B, at distinct coordinates."""

    def atom(serial, resname, icode, x):
        return (
            f"ATOM  {serial:>5}  CA  {resname:>3} H{60:>4}{icode}   "
            f"{x:>8.3f}{0.0:>8.3f}{0.0:>8.3f}  1.00  0.00           C"
        )

    lines = [atom(1, "LEU", " ", 0.0), atom(2, "TYR", "A", 10.0), atom(3, "PRO", "B", 20.0)]
    path = tmp_path / "ins.pdb"
    path.write_text("\n".join(lines) + "\nEND\n")
    return path


def test_dd352_bare_number_selects_only_the_blank_insertion_code(tmp_path):
    """Before DD-352 `H:60` enclosed all three residues (x 0..20)."""

    box = compute_residue_autobox(_thrombin_like(tmp_path), ["H:60"], padding=5.0)

    assert box.center[0] == 0.0
    assert box.size[0] == 10.0


def test_dd352_insertion_coded_residue_is_selectable_with_its_name(tmp_path):
    box = compute_residue_autobox(_thrombin_like(tmp_path), ["H:TYR60A"], padding=5.0)

    assert box.center[0] == 10.0
    assert "H:TYR60A" in box.provenance.residues


def test_dd352_name_check_uses_the_coded_residue(tmp_path):
    with pytest.raises(DockingRunnerError, match="does not match"):
        compute_residue_autobox(_thrombin_like(tmp_path), ["H:TRP60A"])


def test_dd352_absent_insertion_code_is_reported_missing(tmp_path):
    with pytest.raises(DockingRunnerError, match="not found"):
        compute_residue_autobox(_thrombin_like(tmp_path), ["H:60Z"])


@pytest.mark.parametrize("token", ["41", "HIS41", "", "   ", "A:", ":41", "A:HIS"])
def test_malformed_residue_token_rejected(token):
    with pytest.raises(DockingRunnerError):
        _parse_residue_token(token)


def test_bare_residue_number_names_the_chain_requirement(receptor):
    """
    The error must say WHY a chain is required, not merely that it is.
    A bare number is the one selector a user is most likely to try.
    """

    with pytest.raises(DockingRunnerError, match="chain is required"):
        compute_residue_autobox(receptor, ["41"])


# ---------- box arithmetic ----------


def test_box_is_per_axis_extrema_plus_padding_not_centroid(receptor):
    """
    The load-bearing test. Heavy atoms of A:41/A:145/A:166 span
    x -2..4, y -2..4, z 0..6, so with padding 5:

        center = (min+max)/2      = (1, 1, 3)
        size   = (max-min) + 2*p  = (16, 16, 16)

    The arithmetic CENTROID of those atoms is (1.0, 0.5, 2.5) in y/z --
    different from the extrema midpoint. A centroid-based construction
    (proposed during review) would therefore place the box off-centre
    and could exclude the very residues that defined it.
    """

    box = compute_residue_autobox(receptor, ["A:41", "A:145", "A:166"], padding=5.0)

    assert box.center == (1.0, 1.0, 3.0)
    assert box.size == (16.0, 16.0, 16.0)


def test_every_named_residue_lies_inside_the_resulting_box(receptor):
    """
    The property that actually matters, asserted directly rather than
    inferred from the formula: a box derived from residues must enclose
    them. This is what a centroid construction silently violates.
    """

    residues = ["A:41", "A:145", "A:166"]
    box = compute_residue_autobox(receptor, residues, padding=4.0)

    lo = [box.center[i] - box.size[i] / 2 for i in range(3)]
    hi = [box.center[i] + box.size[i] / 2 for i in range(3)]
    for point in ((0.0, 0.0, 0.0), (2.0, 0.0, 0.0), (4.0, 4.0, 4.0), (-2.0, -2.0, 6.0)):
        for i, value in enumerate(point):
            assert lo[i] <= value <= hi[i], f"{point} outside axis {i}"


def test_hydrogens_are_excluded_from_the_selection(receptor):
    """
    A:41 carries an H at y=1.0 that would extend the y-extent if
    counted. Heavy-atom-only keeps the box a function of the residues
    named, not of whatever protonation the structure happens to carry.
    """

    box = compute_residue_autobox(receptor, ["A:41"], padding=4.0)

    assert box.provenance.atom_count == 2          # CA + CB, not HB1
    assert box.size[1] == pytest.approx(8.0)       # 0 extent + 2*4, H ignored


def test_other_chains_do_not_leak_into_the_box(receptor):
    """Chain B holds the same residue numbers 99 A away."""

    box = compute_residue_autobox(receptor, ["A:41", "A:145"], padding=4.0)

    assert box.center[0] < 50.0
    assert box.provenance.atom_count == 3


# ---------- failure modes ----------


def test_missing_residue_is_reported_by_name(receptor):
    with pytest.raises(DockingRunnerError, match=r"A:999"):
        compute_residue_autobox(receptor, ["A:41", "A:999"])


def test_residue_name_mismatch_is_reported_with_what_was_found(receptor):
    """
    Naming A:LYS41 when the receptor has HIS41 is a real mistake worth
    catching -- silently ignoring the name would build a box from a
    residue the user did not mean.
    """

    with pytest.raises(DockingRunnerError, match="found HIS"):
        compute_residue_autobox(receptor, ["A:LYS41"])


def test_duplicate_selectors_are_tolerated_not_rejected(receptor):
    """A box is a set operation, so naming a residue twice cannot change it."""

    once = compute_residue_autobox(receptor, ["A:41", "A:145"], padding=4.0)
    twice = compute_residue_autobox(
        receptor, ["A:41", "A:145", "A:41", "A:HIS41"], padding=4.0,
    )

    assert once.center == twice.center
    assert once.size == twice.size
    assert twice.provenance.atom_count == once.provenance.atom_count


def test_empty_residue_list_rejected(receptor):
    with pytest.raises(DockingRunnerError, match="No binding-site residues"):
        compute_residue_autobox(receptor, [])


# ---------- provenance ----------


def test_provenance_records_the_residues_the_box_came_from(receptor):
    """
    The point of the mode: a box must be traceable back to the residues
    that motivated it, which a hand-transcribed centre never was.
    """

    box = compute_residue_autobox(receptor, ["A:41", "A:145"], padding=5.0)

    assert box.provenance.mode == "binding_site_residues"
    assert box.provenance.residues == ("A:41", "A:145")
    assert box.provenance.padding == 5.0
    assert box.provenance.computed_center == box.center
    assert box.provenance.computed_size == box.size


# ---------- RunConfig / YAML wiring ----------


@pytest.mark.parametrize(
    "conflict",
    [
        {"box_center": (1.0, 2.0, 3.0)},
        {"autobox_ligand": Path("ref.sdf")},
        {"autobox_receptor": True},
    ],
)
def test_autobox_residues_is_mutually_exclusive_with_every_other_mode(tmp_path, conflict):
    with pytest.raises(ValueError, match="mutually exclusive"):
        RunConfig(
            receptor=tmp_path / "r.pdb", ligands="l.sdf",
            csv_output=tmp_path / "o.csv", score_threshold=-7.0,
            autobox_residues=("A:41",), **conflict,
        )


def _workflow(tmp_path, receptor, box):
    doc = {
        "receptor": str(receptor),
        "ligands": "l.sdf",
        "output": {"interactions_csv": str(tmp_path / "o.csv")},
        "docking": {"engine": "vina", "box": box},
    }
    path = tmp_path / "wf.yaml"
    path.write_text(yaml.safe_dump(doc))
    return path


def test_yaml_autobox_residues_reaches_run_config(tmp_path, receptor):
    workflow = load_workflow_config(
        _workflow(tmp_path, receptor, {"autobox_residues": ["A:41", "A:145"], "padding": 5.0})
    )

    assert workflow.run_config.autobox_residues == ("A:41", "A:145")
    assert workflow.run_config.box_padding == 5.0


def test_yaml_autobox_residues_resolves_to_a_real_box(tmp_path, receptor):
    """The whole path end to end: YAML -> RunConfig -> resolved DockingBox."""

    from dock2md.run_engine import RunEngine

    workflow = load_workflow_config(
        _workflow(tmp_path, receptor, {"autobox_residues": ["A:41", "A:145", "A:166"], "padding": 5.0})
    )
    box = RunEngine._resolve_box(workflow.run_config)

    assert box.center == (1.0, 1.0, 3.0)
    assert box.provenance.residues == ("A:41", "A:145", "A:166")


def test_yaml_single_string_rejected_with_an_actionable_message(tmp_path, receptor):
    """`autobox_residues: A:41` is the natural typo for a one-residue site."""

    with pytest.raises(WorkflowConfigError, match="must be a LIST"):
        load_workflow_config(_workflow(tmp_path, receptor, {"autobox_residues": "A:41"}))


def test_yaml_conflicting_box_modes_rejected(tmp_path, receptor):
    with pytest.raises(WorkflowConfigError, match="Conflicting box definitions"):
        load_workflow_config(
            _workflow(tmp_path, receptor, {
                "center": [1.0, 2.0, 3.0], "size": [10.0, 10.0, 10.0],
                "autobox_residues": ["A:41"],
            })
        )


def test_yaml_empty_residue_list_rejected(tmp_path, receptor):
    with pytest.raises(WorkflowConfigError, match="empty"):
        load_workflow_config(_workflow(tmp_path, receptor, {"autobox_residues": []}))


# ======================================================================
# DD-128A: chainless residue NAMES resolve against the receptor
# ======================================================================
#
# DD-128 shipped requiring a chain on every selector, which contradicted
# its own rationale. The objection was to a bare NUMBER ("41"), which has
# no self-check -- a mistyped number still resolves to some real residue,
# so the mistake surfaces as a silently misplaced box. A residue NAME
# carries that check, and flexible_docking already accepted chainless
# "ARG132" on exactly that reasoning. Two residue-selection policies in
# one file was the real defect.
#
# Resolution now goes through `_resolve_residue_key`, the same resolver
# flexible_docking/eligibility/important_residues use.


@pytest.fixture
def two_chain_receptor(tmp_path):
    """
    HIS41 exists in BOTH chains (ambiguous); TRP99 only in chain A
    (uniquely resolvable). GLU166 also A-only, to build a real box.
    """

    lines = [
        _atom(1, "CA", "HIS", "A", 41, 0.0, 0.0, 0.0),
        _atom(2, "CA", "TRP", "A", 99, 4.0, 0.0, 0.0),
        _atom(3, "CA", "GLU", "A", 166, 0.0, 4.0, 0.0),
        _atom(4, "CA", "HIS", "B", 41, 50.0, 50.0, 50.0),
    ]
    path = tmp_path / "two_chain.pdb"
    path.write_text("\n".join(lines) + "\nEND\n")
    return path


def test_unique_chainless_residue_name_resolves(tmp_path, two_chain_receptor):
    """TRP99 exists only in chain A, so it needs no explicit chain."""

    workflow = load_workflow_config(
        _workflow(tmp_path, two_chain_receptor, {"autobox_residues": ["TRP99"], "padding": 4.0})
    )

    assert workflow.run_config.autobox_residues == ("A:TRP99",)


def test_ambiguous_chainless_residue_name_reports_every_matching_chain(
    tmp_path, two_chain_receptor
):
    """
    HIS41 exists in A and B. Failing loudly, and naming BOTH chains, is
    the whole point -- silently picking one would place the box 50 A away
    half the time.
    """

    with pytest.raises(WorkflowConfigError) as excinfo:
        load_workflow_config(
            _workflow(tmp_path, two_chain_receptor, {"autobox_residues": ["HIS41"]})
        )

    message = str(excinfo.value)
    assert "ambiguous" in message
    assert "'A'" in message and "'B'" in message


def test_bare_residue_number_still_rejected(tmp_path, two_chain_receptor):
    """
    Unchanged from DD-128, and the reason the rest of this exists: a bare
    number carries no self-check, so it must not be resolvable even when
    it happens to be unique.
    """

    with pytest.raises(WorkflowConfigError, match="malformed"):
        load_workflow_config(
            _workflow(tmp_path, two_chain_receptor, {"autobox_residues": ["99"]})
        )


def test_chain_qualified_number_form_is_unchanged(tmp_path, two_chain_receptor):
    """'A:41' -- the documented primary form -- must pass through untouched."""

    workflow = load_workflow_config(
        _workflow(tmp_path, two_chain_receptor, {"autobox_residues": ["A:41"], "padding": 4.0})
    )

    assert workflow.run_config.autobox_residues == ("A:41",)


def test_chain_qualified_name_form_is_unchanged(tmp_path, two_chain_receptor):
    """'A:HIS41' behaviour is unchanged: explicit chain wins, no resolution."""

    workflow = load_workflow_config(
        _workflow(tmp_path, two_chain_receptor,
                  {"autobox_residues": ["A:HIS41"], "padding": 4.0})
    )

    assert workflow.run_config.autobox_residues == ("A:HIS41",)


def test_resolved_chainless_name_produces_the_same_box_as_the_explicit_form(
    tmp_path, two_chain_receptor
):
    """Resolution must be a pure rewrite -- never a different search space."""

    from dock2md.run_engine import RunEngine

    implicit = load_workflow_config(
        _workflow(tmp_path, two_chain_receptor,
                  {"autobox_residues": ["TRP99", "GLU166"], "padding": 4.0})
    )
    explicit = load_workflow_config(
        _workflow(tmp_path, two_chain_receptor,
                  {"autobox_residues": ["A:TRP99", "A:GLU166"], "padding": 4.0})
    )

    assert RunEngine._resolve_box(implicit.run_config).center == \
        RunEngine._resolve_box(explicit.run_config).center
    assert RunEngine._resolve_box(implicit.run_config).size == \
        RunEngine._resolve_box(explicit.run_config).size


def test_autobox_and_flexible_docking_share_one_chainless_policy(
    tmp_path, two_chain_receptor
):
    """
    The defect DD-128A fixes: the same chainless selector must be
    accepted (or rejected) identically by both keys. Previously
    flexible_docking accepted 'TRP99' while autobox_residues did not.
    """

    box_form = load_workflow_config(
        _workflow(tmp_path, two_chain_receptor, {"autobox_residues": ["TRP99"], "padding": 4.0})
    )
    assert box_form.run_config.autobox_residues == ("A:TRP99",)

    doc = {
        "receptor": str(two_chain_receptor),
        "ligands": "l.sdf",
        "output": {"interactions_csv": str(tmp_path / "o.csv")},
        "docking": {"engine": "vina", "box": {"center": [0, 0, 0], "size": [10, 10, 10]}},
        "flexible_docking": {"enabled": True, "residues": ["TRP99"]},
    }
    path = tmp_path / "flex.yaml"
    path.write_text(yaml.safe_dump(doc))
    flex_form = load_workflow_config(path)

    assert flex_form.run_config.flexible_residues == ("A:TRP99",)


def test_dd352_h60d_passes_the_yaml_and_cli_resolver(tmp_path):
    """The documented `H:60D` spelling must survive the resolver that sits
    in front of `compute_residue_autobox` on every user entry point."""

    from dock2md.workflow_config.residues import resolve_cli_autobox_residues

    receptor = _thrombin_like(tmp_path)
    assert resolve_cli_autobox_residues(receptor, ["H:60A", "H:60d", "H:TYR60A"]) == (
        "H:60A", "H:60d", "H:TYR60A",
    )


@pytest.mark.parametrize(
    "token,expected",
    [
        ("H:1PE301", ("H", "1PE", 301, "")),
        ("H:A2M41", ("H", "A2M", 41, "")),
        ("H:GLY-5A", ("H", "GLY", -5, "A")),
        ("H:-5A", ("H", None, -5, "A")),
    ],
)
def test_dd352_digit_bearing_names_and_negative_coded_numbers(token, expected):
    assert _parse_residue_token(token) == expected
