"""
test_validation_driver.py

DD-145: the whole chain, end to end, on the one materialized system.

    corpus.yaml + assets.yaml -> loader -> entry_points -> normalize
        -> compare -> taxonomy -> report_builder -> a schema-valid report

The tests that matter most here are the ones asserting the oracles can
FAIL. A differential test that cannot detect a divergence passes
forever and proves nothing, and this project has already been bitten by
a property test whose blind spot it inherited from the defect it was
written for. So each oracle is handed a deliberately corrupted branch
and required to classify it.
"""

from __future__ import annotations

import json
import sys
from dataclasses import replace
from pathlib import Path

import pytest

pytest.importorskip("yaml")
pytest.importorskip("jsonschema")
pytest.importorskip("rdkit")

REPO_ROOT = Path(__file__).resolve().parents[2]
VALIDATION = REPO_ROOT / "validation"
for _entry in (str(VALIDATION / "phase1"), str(VALIDATION)):
    if _entry not in sys.path:
        sys.path.insert(0, _entry)

import loader  # noqa: E402
from compare import compare_against_canonical  # noqa: E402
from driver import RUN_TIER, run_system, write_report  # noqa: E402
from entry_points import ENTRY_POINTS, build_canonical_reference  # noqa: E402
from normalize import NormalizedPose  # noqa: E402

REPORT_SCHEMA = json.loads((VALIDATION / "schema" / "report.schema.json").read_text())


@pytest.fixture(scope="module")
def report() -> dict:
    return run_system("VAL-002")


@pytest.fixture(scope="module")
def manifest():
    return loader.load_system("VAL-002")


# ==========================================================
# The report
# ==========================================================


def test_the_run_emits_a_schema_valid_report(report):
    """
    Framework §18b: every number the paper reports must be derivable
    from documents of this shape. A report that does not validate is
    not evidence.
    """

    import jsonschema

    jsonschema.validate(report, REPORT_SCHEMA)


def test_the_report_declares_every_version_needed_to_interpret_it(report):
    """
    Framework §18c. A failure class without its taxonomy version is
    uninterpretable after a taxonomy edit; two reports are comparable
    only when their corpus versions match.
    """

    assert report["report_version"] == "1.0.0"
    assert report["taxonomy_version"] == loader.corpus_versions()["taxonomy_version"]
    assert report["corpus_version"] == loader.corpus_versions()["corpus_version"]


def test_the_run_records_its_tier_and_toolchain(report):
    run = report["run"]
    assert run["system"] == "VAL-002"
    assert run["tier"] == RUN_TIER
    assert "rdkit" in run["environment"]
    assert run["duration_s"] >= 0


# ==========================================================
# Every entry point is accounted for
# ==========================================================


def test_every_registered_entry_point_appears_for_all_three_oracles(report):
    """
    A check absent from a report and a check that passed are
    indistinguishable downstream. Silence is not a status.
    """

    names = {check["name"] for check in report["checks"]}
    for spec in ENTRY_POINTS:
        for prefix in (
            "chemistry_identity", "coordinate_preservation", "receptor_topology_identity",
        ):
            assert f"{prefix}:{spec.entry_point}" in names

    assert len(report["checks"]) == 3 * len(ENTRY_POINTS)


def test_unimplemented_entry_points_skip_with_a_reason_and_never_pass(report):
    unimplemented = {s.entry_point for s in ENTRY_POINTS if not s.implemented}
    assert unimplemented, "if every entry point gained a builder, this test must change"

    for check in report["checks"]:
        entry_point = check["name"].rsplit(":", 1)[1]
        if entry_point in unimplemented:
            assert check["status"] == "skip"
            assert check["skip_reason"]


def test_ep2_runs_and_passes_all_three_oracles(report):
    """
    The one branch with a builder, through Dock2MD's real extraction
    and chemistry-restoration code, against a reference built without
    invoking Dock2MD at all.
    """

    ep2 = [c for c in report["checks"] if c["name"].endswith(":EP-2")]
    assert len(ep2) == 3
    assert {c["status"] for c in ep2} == {"pass"}
    assert report["outcome"]["status"] == "pass"
    assert report["outcome"]["blocking_failures"] == 0


def test_the_reported_chemistry_is_jz4(report):
    assert report["metrics"]["chemistry"]["canonical_smiles"] == "CCCc1ccccc1O"
    assert report["metrics"]["chemistry"]["graph_fidelity"] is True


def test_the_unarchived_package_is_reported_as_a_release_blocker(report):
    assert "DOI" in report["outcome"]["notes"]


# ==========================================================
# The heavy-atom invariant
# ==========================================================


def test_o1_is_defined_on_the_heavy_atom_graph_for_every_branch(manifest):
    """
    The invariant that keeps O1 meaningful while hydrogen semantics
    stay an open question.

    Three entry points reach O1 through three different hydrogen
    conventions -- the CCD's full complement, the restorer's none, and
    smina's polar-only -- and every one of them is normalized to the
    heavy-atom graph before comparison. Without this, each new branch
    would arrive with its own convention and O1's zero-tolerance
    `explicit_hydrogen_count` would fire on correct behaviour.

    Stated as one test over every implemented builder rather than
    repeated per branch, so a NEW entry point that breaks it fails here
    rather than silently widening what O1 means.
    """

    from entry_points import ENTRY_POINTS

    checked = 0
    for spec in ENTRY_POINTS:
        if not spec.implemented:
            continue
        branch = spec.builder(manifest)
        if branch.ligand is None:
            continue
        assert branch.ligand.explicit_hydrogen_count == 0, (
            f"{spec.entry_point} reached O1 carrying explicit hydrogens; O1 is defined "
            "on the heavy-atom graph, and a branch that widens it would report "
            "HYDROGEN.EXCESS against the reference on every correct run"
        )
        checked += 1

    assert checked >= 3, "expected at least EP-2, EP-3 and EP-4 to participate in O1"


def test_the_reference_is_also_on_the_heavy_atom_basis(manifest):
    reference = build_canonical_reference(manifest)
    assert reference.ligand.explicit_hydrogen_count == 0


# ==========================================================
# EP-3 -- externally generated docking output
# ==========================================================


def test_ep3_passes_chemistry_and_skips_the_other_two_oracles(report):
    by_name = {c["name"]: c for c in report["checks"]}
    assert by_name["chemistry_identity:EP-3"]["status"] == "pass"
    assert by_name["coordinate_preservation:EP-3"]["status"] == "skip"
    assert by_name["receptor_topology_identity:EP-3"]["status"] == "skip"


def test_ep3_skips_o2_as_pose_generating_not_as_ligandless(report):
    """
    The two reasons a branch has no pose are different facts, and a
    report that conflated them would describe a docked pose as a
    missing ligand.
    """

    by_name = {c["name"]: c for c in report["checks"]}
    assert "pose-generating" in by_name["coordinate_preservation:EP-3"]["skip_reason"]
    assert "no receptor topology" in by_name["receptor_topology_identity:EP-3"]["skip_reason"]


def test_ep3_recovers_the_reference_chemistry_from_a_real_engine_output(manifest):
    from entry_points import build_ep3_external_docking

    reference = build_canonical_reference(manifest)
    branch = build_ep3_external_docking(manifest)
    assert branch.ligand.divergence_fields(reference.ligand) == ()
    assert branch.pose is None and branch.topology is None


def test_ep3_really_carries_a_docked_pose_not_the_crystal_one(manifest):
    """
    Non-vacuity of a different kind. EP-3's value is that its molecule
    took a genuinely different route; if the fixture were secretly the
    crystal ligand, O1 would still pass and the branch would prove
    nothing about any engine.
    """

    import math

    from rdkit import Chem

    from dock2md.generic_parser import parse_generic_pose

    asset = next(a for a in manifest.assets if a.role == "docking_output")
    docked = Chem.RemoveHs(Chem.Mol(parse_generic_pose(asset.path, 1).chemistry.rdkit_mol))
    conformer = docked.GetConformer()
    docked_coordinates = [
        (conformer.GetAtomPosition(i).x, conformer.GetAtomPosition(i).y,
         conformer.GetAtomPosition(i).z)
        for i in range(docked.GetNumAtoms())
    ]

    crystal = build_canonical_reference(manifest).pose.heavy_atom_coordinates
    assert len(docked_coordinates) == len(crystal)

    displacement = max(
        math.dist(a, b) for a, b in zip(docked_coordinates, crystal)
    )
    assert displacement > 1.0, (
        "the docking output is indistinguishable from the crystal pose; EP-3 would be "
        "validating a copy of the reference rather than an engine's real output"
    )


def test_ep3_records_the_hydrogens_it_stripped(manifest):
    from entry_points import build_ep3_external_docking

    removal = next(
        t for t in build_ep3_external_docking(manifest).transformations
        if t["operation"] == "Chem.RemoveHs"
    )
    # smina emits polar hydrogens only: JZ4's phenol OH, and nothing else.
    assert removal["atoms_removed"] == 1


@pytest.mark.slow
@pytest.mark.requires_docking  # calls shutil.which("smina") directly, no fixture
def test_the_docking_asset_regenerates_bit_identically(manifest, tmp_path):
    """
    §4.2: a generated fixture should be a cache of a recorded run. The
    recorded command is re-run here and required to reproduce the
    declared hash -- which is only true because it pins `--cpu 1`, since
    multithreaded search reorders floating-point accumulation and loses
    reproducibility.

    Marked slow: it needs the real smina binary, which lives in the
    `smina_gnina` environment rather than on the default PATH.
    """

    import hashlib
    import os
    import shutil
    import subprocess

    smina = shutil.which("smina") or shutil.which(
        "smina", path=os.path.expanduser("~/miniconda3/envs/smina_gnina/bin")
    )
    if not smina:
        pytest.skip("smina binary not available on this machine")

    structure = manifest.by_id(manifest.canonical_reference.structure_asset)
    deposit = structure.path.read_text().splitlines(keepends=True)
    receptor = tmp_path / "receptor.pdb"
    crystal = tmp_path / "crystal.pdb"
    receptor.write_text("".join(l for l in deposit if l.startswith("ATOM  ")))
    crystal.write_text(
        "".join(l for l in deposit if l.startswith("HETATM") and l[17:20].strip() == "JZ4")
    )

    produced = tmp_path / "docked.sdf"
    subprocess.run(
        [
            smina, "-r", str(receptor),
            "-l", str(manifest.by_id("ligand_reference_ccd").path),
            "--autobox_ligand", str(crystal), "--autobox_add", "4",
            "--seed", "42", "--exhaustiveness", "8", "--num_modes", "5", "--cpu", "1",
            "-o", str(produced),
        ],
        capture_output=True, check=True, timeout=300,
    )

    asset = next(a for a in manifest.assets if a.role == "docking_output")
    assert hashlib.sha256(produced.read_bytes()).hexdigest() == asset.sha256


# ==========================================================
# EP-4 -- the generic pre-made complex
# ==========================================================


def test_ep4_passes_all_three_oracles(report):
    ep4 = [c for c in report["checks"] if c["name"].endswith(":EP-4")]
    assert len(ep4) == 3
    assert {c["status"] for c in ep4} == {"pass"}


def test_ep4_drives_a_different_code_path_than_ep2(manifest):
    """
    EP-4 only earns its place by exercising code EP-2 does not. EP-2
    hands the restorer a raw deposit; EP-4 hands it a cleaned complex,
    which is the input `select_ligand_lines`' HETATM convention was
    written for -- and the convention has a real failure mode, since
    the same call on the raw deposit selects 244 heteroatoms.
    """

    from entry_points import build_ep2_cocrystal, build_ep4_generic_complex

    ep2_source = build_ep2_cocrystal(manifest)
    ep4_source = build_ep4_generic_complex(manifest)

    # Same molecule, reached through different files and different calls.
    assert ep2_source.ligand == ep4_source.ligand
    assert "Chem.AddHs" in {t["operation"] for t in ep4_source.transformations}
    assert "Chem.AddHs" not in {t["operation"] for t in ep2_source.transformations}


def test_ep4_records_the_hydrogens_it_added(manifest):
    """
    `AddHs` is applied by the real flow and must be visible, not
    silently dropped because the oracles read upstream of it. JZ4 is
    C9H12O, so twelve hydrogens.
    """

    from entry_points import build_ep4_generic_complex

    addhs = next(
        t for t in build_ep4_generic_complex(manifest).transformations
        if t["operation"] == "Chem.AddHs"
    )
    assert addhs["atoms_created"] == 12


def test_normalizing_after_addhs_would_report_a_false_defect(manifest):
    """
    This test PINS A DEFERRED DECISION rather than a behaviour.

    O1 compares `explicit_hydrogen_count` with zero tolerance, so a
    branch normalized after `Chem.AddHs` diverges from the
    hydrogen-free reference and is classified `HYDROGEN.EXCESS` -- a
    defect report about entirely correct behaviour. That is why EP-4
    reads its records upstream of the protonation step.

    The trigger was documented as EP-5; it is really EP-4, and this
    test is the executable form of that correction.

    **When Stream B's hydrogen decision is made, this test should start
    failing.** That is the intended signal, not a regression: delete it
    and compare EP-4 post-`AddHs` instead.
    """

    from rdkit import Chem

    from dock2md.ligand_chemistry_restoration import (
        resolve_ligand_resname,
        restore_ligand_chemistry_from_complex,
    )
    from normalize import normalize_ligand

    complex_asset = next(a for a in manifest.assets if a.role == "complex")
    chemistry = manifest.by_id(manifest.canonical_reference.chemistry_asset)
    resname = resolve_ligand_resname(complex_asset.path, None)
    molecule = restore_ligand_chemistry_from_complex(
        complex_asset.path, chemistry.path, resname,
    )

    reference = build_canonical_reference(manifest)
    hydrogenated = replace(
        reference,
        entry_point="EP-synthetic",
        ligand=normalize_ligand(Chem.AddHs(molecule, addCoords=True)),
    )

    chemistry_result = next(
        r for r in compare_against_canonical(reference, [hydrogenated]) if r.oracle == "O1"
    )
    assert not chemistry_result.passed
    assert "HYDROGEN.EXCESS" in {f.taxonomy_class for f in chemistry_result.findings}


def _filter_val002_complex_bytes(raw: bytes) -> bytes:
    """
    DD-513: byte-equivalent pure-Python implementation of VAL-002's recorded
    `awk` filter (`/^CRYST1/ || /^ATOM  / || /^TER/ || (/^HETATM/ &&
    substr($0,18,3)=="JZ4") || /^END/'`) for clean Windows hosts without `awk`.
    """

    return b"".join(
        line for line in raw.splitlines(keepends=True)
        if line.startswith((b"CRYST1", b"ATOM  ", b"TER", b"END"))
        or (line.startswith(b"HETATM") and line[17:20] == b"JZ4")
    )


def test_the_complex_asset_is_reproducible_from_its_recorded_command(manifest):
    """
    VALIDATION_STRATEGY.md §4.2: a generated fixture should be a cache
    of a recorded operation, not an unreproducible one-off. Here the
    command is re-run and required to reproduce the declared hash.

    DD-513: when `awk` is on PATH (POSIX / MSYS2), execute the recorded
    `awk` command verbatim (normalizing CRLF only if a native `win32` awk
    emits it); when `awk` is absent (clean Windows without MSYS2), run
    `_filter_val002_complex_bytes` so the SHA-256 verification executes
    unconditionally without skipping.
    """

    import hashlib
    import shutil
    import subprocess

    complex_asset = next(a for a in manifest.assets if a.role == "complex")
    structure = manifest.by_id(manifest.canonical_reference.structure_asset)

    if shutil.which("awk") is not None:
        produced = subprocess.run(
            [
                "awk",
                '/^CRYST1/ || /^ATOM  / || /^TER/ || (/^HETATM/ && substr($0,18,3)=="JZ4") || /^END/',
                str(structure.path),
            ],
            capture_output=True, check=True,
        ).stdout
        if sys.platform == "win32":
            produced = produced.replace(b"\r\n", b"\n")
    else:
        produced = _filter_val002_complex_bytes(structure.path.read_bytes())

    assert hashlib.sha256(produced).hexdigest() == complex_asset.sha256


# ==========================================================
# EP-6 -- the apo branch, and the O3-only shape
# ==========================================================


def test_ep6_participates_in_the_topology_oracle_alone(report):
    """
    An apo branch carries no ligand, so O1 and O2 are skipped BY
    CONSTRUCTION rather than failed, and O3 is the one real assertion
    it can make. That is a structural property of the entry point,
    which is why `normalize.py` models absence as `None` instead of
    special-casing EP-6 downstream.
    """

    by_name = {c["name"]: c for c in report["checks"]}
    assert by_name["chemistry_identity:EP-6"]["status"] == "skip"
    assert by_name["coordinate_preservation:EP-6"]["status"] == "skip"
    assert by_name["receptor_topology_identity:EP-6"]["status"] == "pass"

    for oracle in ("chemistry_identity", "coordinate_preservation"):
        assert "no ligand" in by_name[f"{oracle}:EP-6"]["skip_reason"]


def test_ep6_carries_no_ligand_or_pose(manifest):
    from entry_points import build_ep6_apo

    branch = build_ep6_apo(manifest)
    assert branch.ligand is None and branch.pose is None
    assert branch.topology is not None
    assert branch.participates_in_topology_oracle
    assert not branch.participates_in_chemistry_oracle
    assert not branch.participates_in_coordinate_oracle


def test_ep6_preserves_the_deposited_receptor_exactly(manifest):
    """
    Stripping the ligand, the waters, the BME and the two phosphate
    ions must leave every chain, residue and sequence position as
    deposited.
    """

    from entry_points import build_ep6_apo

    reference = build_canonical_reference(manifest)
    apo = build_ep6_apo(manifest)
    assert apo.topology.divergence_fields(reference.topology) == ()


def test_ep6_records_the_transformations_it_applied(manifest):
    """
    Framework §6: a transformation that declares nothing cannot be
    reconciled. These are recorded in the shape the Transformation
    Ledger will absorb, so wiring it later is wiring rather than
    redesign.
    """

    from entry_points import build_ep6_apo

    operations = {t["operation"] for t in build_ep6_apo(manifest).transformations}
    assert "derive_protein_only_receptor" in operations


def test_ep6_would_catch_a_filter_that_took_too_much(manifest, monkeypatch):
    """
    Non-vacuity. O3 passing is only evidence if it could have failed --
    and this branch's whole risk is a filter that removes one residue
    too many along with the heteroatoms.
    """

    #
    # Patched on the source module, not on `entry_points`: the builder
    # imports it inside the function, so the name is resolved at call
    # time and only the origin can be intercepted.
    #
    import dock2md.md_receptor_extraction as extraction

    original = extraction.derive_protein_only_receptor

    def over_stripping(complex_path, output_path, *, ligand_resname=None):
        produced = original(complex_path, output_path, ligand_resname=ligand_resname)
        kept = [
            line for line in produced.read_text().splitlines(keepends=True)
            if not line.startswith("ATOM") or line[22:26].strip() != "1"
        ]
        produced.write_text("".join(kept))
        return produced

    monkeypatch.setattr(extraction, "derive_protein_only_receptor", over_stripping)

    from entry_points import build_ep6_apo

    reference = build_canonical_reference(manifest)
    damaged = build_ep6_apo(manifest)
    assert damaged.topology.divergence_fields(reference.topology) != ()

    topology = next(
        r for r in compare_against_canonical(reference, [damaged]) if r.oracle == "O3"
    )
    assert not topology.passed
    assert topology.findings


# ==========================================================
# The reference is independent of the software under test
# ==========================================================


def test_the_canonical_reference_matches_the_ccd_read_independently(manifest):
    """
    The reference's chemistry must be the wwPDB CCD's, reachable
    without any Dock2MD call. If a defect in Dock2MD could move the
    reference, every oracle would agree for the wrong reason.
    """

    from rdkit import Chem

    reference = build_canonical_reference(manifest)
    template = Chem.RemoveHs(
        next(iter(Chem.SDMolSupplier(str(manifest.by_id("ligand_reference_ccd").path))))
    )
    assert reference.ligand.canonical_smiles == Chem.MolToSmiles(template)
    assert reference.ligand.heavy_atom_count == template.GetNumAtoms()


def test_the_reference_pose_comes_from_the_deposit_not_the_ccd(manifest):
    """
    The CCD's coordinates are idealized, not bound. Using them as the
    O2 reference would make every pose-preserving branch fail against a
    conformer that exists nowhere in nature.
    """

    reference = build_canonical_reference(manifest)
    deposited = manifest.by_id("receptor_cocrystal").path.read_text()
    first = reference.pose.heavy_atom_coordinates[0]
    assert f"{first[0]:8.3f}" in deposited


def test_the_reference_declines_dock2md_ligand_detection(manifest):
    """
    The reference ligand's identity comes from `assets.yaml`, stated
    from the deposit. Ligand detection is what a branch exercises --
    DD-104..DD-110 is a whole defect cluster in it.
    """

    assert manifest.canonical_reference.ligand == {
        "chain": "A", "resname": "JZ4", "resnum": 167,
    }


# ==========================================================
# The oracles can fail
# ==========================================================


def test_o2_detects_a_displaced_pose(manifest):
    """A shifted ligand is DD-125's class: right chemistry, wrong place."""

    reference = build_canonical_reference(manifest)
    displaced = replace(
        reference,
        entry_point="EP-synthetic",
        pose=NormalizedPose(
            heavy_atom_coordinates=tuple(
                (x + 5.0, y, z) for x, y, z in reference.pose.heavy_atom_coordinates
            )
        ),
    )

    results = compare_against_canonical(reference, [displaced])
    coordinate = next(r for r in results if r.oracle == "O2")
    assert not coordinate.passed
    assert coordinate.findings[0].taxonomy_class == "COORD.TRANSFER_MISMATCH"
    assert coordinate.metrics["heavy_atom_rmsd_A"] == pytest.approx(5.0)


def test_o2_detects_a_ligand_collapsed_to_the_origin(manifest):
    """
    The DD-125 signature itself, reported as its own class rather than
    as a large RMSD -- which would hide the specific, recognizable
    defect the class exists for.
    """

    reference = build_canonical_reference(manifest)
    collapsed = replace(
        reference,
        entry_point="EP-synthetic",
        pose=NormalizedPose(
            heavy_atom_coordinates=tuple(
                (0.0, 0.0, 0.0) for _ in reference.pose.heavy_atom_coordinates
            )
        ),
    )

    coordinate = next(
        r for r in compare_against_canonical(reference, [collapsed]) if r.oracle == "O2"
    )
    assert coordinate.findings[0].taxonomy_class == "COORD.ORIGIN_COLLAPSE"


def test_o1_detects_a_changed_molecule(manifest):
    """Zero tolerance: every branch carries the same molecule by construction."""

    from rdkit import Chem

    reference = build_canonical_reference(manifest)
    from normalize import normalize_ligand

    wrong = replace(
        reference,
        entry_point="EP-synthetic",
        ligand=normalize_ligand(Chem.MolFromSmiles("CCCc1ccccc1N")),
    )

    chemistry = next(
        r for r in compare_against_canonical(reference, [wrong]) if r.oracle == "O1"
    )
    assert not chemistry.passed
    assert any(f.taxonomy_class.startswith("CHEM.") for f in chemistry.findings)


def test_o3_detects_a_lost_chain(manifest):
    from normalize import NormalizedTopology

    reference = build_canonical_reference(manifest)
    truncated = replace(
        reference,
        entry_point="EP-synthetic",
        topology=NormalizedTopology(
            chain_ids=(), residue_count=0, heavy_atom_count=0, sequence_by_chain={},
        ),
    )

    topology = next(
        r for r in compare_against_canonical(reference, [truncated]) if r.oracle == "O3"
    )
    assert not topology.passed
    assert "META.CHAIN_LOST" in {f.taxonomy_class for f in topology.findings}


def test_a_failing_branch_reaches_the_report_as_a_classified_failure(manifest):
    """
    The findings must survive all the way into `failures`, with
    `detected_by` naming a check that exists -- otherwise a detected
    defect is lost between the comparator and the document.
    """

    import jsonschema
    from report_builder import ValidationReportBuilder

    reference = build_canonical_reference(manifest)
    displaced = replace(
        reference,
        entry_point="EP-synthetic",
        pose=NormalizedPose(
            heavy_atom_coordinates=tuple(
                (x + 9.0, y, z) for x, y, z in reference.pose.heavy_atom_coordinates
            )
        ),
    )

    builder = ValidationReportBuilder(
        system_id="VAL-002", tier=RUN_TIER, started="2026-08-04T00:00:00Z",
        duration_s=0.1, environment={"python": "3.12.0"},
    )
    builder.add_comparisons(compare_against_canonical(reference, [displaced]))
    document = builder.build()

    jsonschema.validate(document, REPORT_SCHEMA)
    assert document["outcome"]["status"] in ("fail", "pass_with_warnings")

    check_names = {check["name"] for check in document["checks"]}
    assert document["failures"]
    for failure in document["failures"]:
        assert failure["detected_by"] in check_names


# ==========================================================
# Integrity is enforced by the run, not merely available
# ==========================================================


def test_a_corrupted_asset_stops_the_run(tmp_path, monkeypatch):
    """
    A run that proceeded on unverified bytes would produce evidence
    about an unknown input, which is worse than no evidence.
    """

    import shutil

    source = VALIDATION / "systems" / "VAL-002_3HTB_JZ4"
    staged = tmp_path / "VAL-002_3HTB_JZ4"
    shutil.copytree(source, staged)
    target = staged / "inputs" / "3HTB.pdb"
    original = target.read_bytes()
    target.write_bytes(original[:-1] + b"X")

    with pytest.raises(loader.AssetError, match="failed integrity check"):
        run_system("VAL-002", systems_root=tmp_path)


def test_write_report_round_trips(tmp_path, report):
    path = write_report(report, tmp_path)
    assert path.exists()
    assert json.loads(path.read_text())["run"]["system"] == "VAL-002"


# ==========================================================
# Architecture boundaries, guarded at the source
# ==========================================================
#
# DD-145 claims the loader is the ONLY way bytes enter a validation
# run, and that the canonical reference never touches the software
# under test. Both are properties of code that does not exist yet --
# the six unwritten entry-point builders -- so neither can be asserted
# by running anything. A source-level guard is the only kind that
# constrains the next author, and this project has precedent: a
# message-based audit missed a third duplicated implementation that
# only a source-level guard found (DD-132).


ENTRY_POINTS_SOURCE = (VALIDATION / "phase1" / "entry_points.py").read_text()

_STRUCTURE_FILE_SUFFIXES = (".pdb", ".sdf", ".mol2", ".pdbqt", ".xtc", ".top", ".itp")


def _entry_points_ast():
    import ast

    return ast.parse(ENTRY_POINTS_SOURCE)


def test_no_builder_opens_a_file_it_chose_itself():
    """
    Every byte a branch reads must come from an `Asset` the loader
    resolved, hashed and verified. A builder calling `open()` or
    constructing a `Path` from a literal would introduce an unverified,
    undeclared input, and the run's whole claim is that it knows
    exactly what it read.
    """

    import ast

    offenders = []
    for node in ast.walk(_entry_points_ast()):
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
            if node.func.id == "open":
                offenders.append(f"line {node.lineno}: open()")
            if node.func.id == "Path" and any(
                isinstance(arg, ast.Constant) and isinstance(arg.value, str)
                for arg in node.args
            ):
                offenders.append(f"line {node.lineno}: Path(<literal>)")

    assert not offenders, (
        "entry_points.py must resolve every input through the loader "
        f"(manifest.by_id(...).path), but found: {offenders}"
    )


def test_no_structure_filename_is_hardcoded_in_entry_points():
    """
    A filename in the source is a second place a system's layout is
    written down, free to disagree with `assets.yaml`.
    """

    import ast

    offenders = [
        f"line {node.lineno}: {node.value!r}"
        for node in ast.walk(_entry_points_ast())
        if isinstance(node, ast.Constant)
        and isinstance(node.value, str)
        and node.value.lower().endswith(_STRUCTURE_FILE_SUFFIXES)
    ]
    assert not offenders, f"hardcoded structure filenames: {offenders}"


def test_the_canonical_reference_never_touches_the_software_under_test():
    """
    DD-145's central claim, guarded rather than trusted. If
    `build_canonical_reference` ever imported `dock2md`, a defect in
    the software could move the reference and the branch together, and
    every oracle would agree for the wrong reason -- silently, with all
    tests still passing.
    """

    import ast

    reference_fn = next(
        node for node in ast.walk(_entry_points_ast())
        if isinstance(node, ast.FunctionDef) and node.name == "build_canonical_reference"
    )

    mentions = []
    for node in ast.walk(reference_fn):
        if isinstance(node, ast.ImportFrom) and (node.module or "").startswith("dock2md"):
            mentions.append(f"line {node.lineno}: from {node.module}")
        elif isinstance(node, ast.Import):
            mentions += [
                f"line {node.lineno}: import {alias.name}"
                for alias in node.names if alias.name.startswith("dock2md")
            ]

    assert not mentions, (
        "build_canonical_reference must be independent of the software under test, "
        f"but references: {mentions}"
    )


def test_the_loader_is_the_only_module_that_reads_an_asset_manifest():
    """
    One resolver, not several. A second reader would be free to skip
    schema validation, the version check, or the size policy -- each of
    which fails silently when skipped.
    """

    import ast

    def constructs_a_manifest_path(source: str) -> bool:
        #
        # Looks for a manifest path being BUILT (`<something> /
        # "assets.yaml"`, or the name passed to a call), not for the
        # string appearing anywhere -- every module in this package
        # mentions `assets.yaml` in its prose, and a guard that counted
        # documentation as an implementation would be unfixable.
        #
        for node in ast.walk(ast.parse(source)):
            if (
                isinstance(node, ast.BinOp)
                and isinstance(node.op, ast.Div)
                and isinstance(node.right, ast.Constant)
                and node.right.value == "assets.yaml"
            ):
                return True
            if isinstance(node, ast.Call) and any(
                isinstance(arg, ast.Constant) and arg.value == "assets.yaml"
                for arg in node.args
            ):
                return True
        return False

    readers = [
        path.relative_to(VALIDATION)
        for path in VALIDATION.rglob("*.py")
        if "__pycache__" not in path.parts
        and path.name != "loader.py"
        and constructs_a_manifest_path(path.read_text())
    ]
    assert not readers, f"modules resolving assets.yaml outside the loader: {readers}"


def test_the_loader_stays_a_leaf():
    """
    `loader.py` must not import `dock2md` or Stream B. It is the shared
    contract; a contract that depended on the thing it constrains could
    not be trusted by either side.
    """

    import ast

    tree = ast.parse((VALIDATION / "loader.py").read_text())
    imported = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom) and node.module:
            imported.add(node.module.split(".")[0])
        elif isinstance(node, ast.Import):
            imported |= {alias.name.split(".")[0] for alias in node.names}

    assert "dock2md" not in imported
    assert not (imported & {"normalize", "compare", "taxonomy", "report_builder"})


# ==========================================================
# A broken builder must not destroy the run
# ==========================================================


def test_a_builder_that_raises_errors_only_its_own_branch(manifest, monkeypatch):
    """
    Found by the DD-145 audit: before this, any exception other than
    `BranchUnavailable` aborted the whole run, so one unlucky entry
    point discarded the evidence six working ones had produced.
    """

    import jsonschema

    import driver as driver_module
    import entry_points as entry_points_module
    from entry_points import EntryPointSpec

    def exploding(_manifest):
        raise ValueError("an unexpected RDKit condition")

    extended = entry_points_module.ENTRY_POINTS + (
        EntryPointSpec(
            "EP-9", "synthetic failing branch",
            required_asset_roles=("receptor",), builder=exploding,
        ),
    )
    monkeypatch.setattr(driver_module, "ENTRY_POINTS", extended)

    report = driver_module.run_system("VAL-002")
    jsonschema.validate(report, REPORT_SCHEMA)

    errored = [c for c in report["checks"] if c["name"].endswith(":EP-9")]
    assert len(errored) == 3
    assert {c["status"] for c in errored} == {"error"}
    assert "ValueError" in errored[0]["observed"]

    # EP-2's real evidence survives the neighbouring crash.
    ep2 = [c for c in report["checks"] if c["name"].endswith(":EP-2")]
    assert {c["status"] for c in ep2} == {"pass"}

    # ...but the run as a whole is never reported as a clean pass.
    assert report["outcome"]["status"] == "error"


def test_error_and_skip_are_different_statuses(manifest):
    """
    A skip asserts a deliberate decision; an error says a check could
    not run. Labelling a crash as a skip would be a false statement
    about why evidence is missing.
    """

    from report_builder import ValidationReportBuilder

    from driver import _errored_oracles, _skipped_oracles

    builder = ValidationReportBuilder(
        system_id="VAL-002", tier=RUN_TIER, started="2026-08-04T00:00:00Z",
        duration_s=0.1, environment={"python": "3.12.0"},
    )
    builder.add_comparisons(_skipped_oracles("EP-8", "no builder yet"))
    builder.add_comparisons(_errored_oracles("EP-9", "ValueError: boom"))
    document = builder.build()

    statuses = {c["name"]: c["status"] for c in document["checks"]}
    assert statuses["chemistry_identity:EP-8"] == "skip"
    assert statuses["chemistry_identity:EP-9"] == "error"
    assert document["outcome"]["status"] == "error"
