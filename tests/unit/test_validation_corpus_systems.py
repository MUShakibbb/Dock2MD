"""
test_validation_corpus_systems.py

DD-145: the same workflows across every system, rather than one system
through every workflow.

`test_validation_driver.py` proves the four entry-point builders work.
This file proves they are not secretly specific to the system they were
written against — which is a different and, for a validation framework,
more important claim. A corpus that validates one carefully prepared
example is a demonstration; a corpus that runs the same oracles over a
class of systems is evidence.

Every test here is parametrized over the corpus itself, discovered from
`corpus.yaml`'s `assets` pointers rather than from a list written here.
Adding a system with a manifest therefore extends this file's coverage
with no edit at all — and a new system that the existing builders
cannot handle fails here, which is exactly where that should surface.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

yaml = pytest.importorskip("yaml")
pytest.importorskip("jsonschema")
pytest.importorskip("rdkit")

REPO_ROOT = Path(__file__).resolve().parents[2]
VALIDATION = REPO_ROOT / "validation"
for _entry in (str(VALIDATION / "phase1"), str(VALIDATION)):
    if _entry not in sys.path:
        sys.path.insert(0, _entry)

import loader  # noqa: E402
from driver import run_system  # noqa: E402
from entry_points import (  # noqa: E402
    ENTRY_POINTS,
    BranchUnavailable,
    build_canonical_reference,
)

REPORT_SCHEMA = json.loads((VALIDATION / "schema" / "report.schema.json").read_text())


def _systems_with_assets() -> list[str]:
    """
    Corpus entries that declare a materialized asset directory.

    Read from the registry rather than by globbing `systems/`, so a
    directory that exists but is not admitted to the corpus is not
    silently validated as though it were.
    """

    corpus = yaml.safe_load((VALIDATION / "corpus.yaml").read_text())
    return sorted(e["id"] for e in corpus["systems"] if "assets" in e)


def _open_defects() -> dict[str, dict[str, dict]]:
    """
    Declared, diagnosed, UNREPAIRED failures, keyed system -> check.

    A corpus exists to find defects, so "every system passes" cannot be
    the invariant -- it would mean a productive corpus could never be
    committed. The invariant is instead that the failure set is EXACTLY
    what the registry declares, which is a baseline rather than a
    suppression: see `test_no_system_fails_or_errors_any_oracle` and
    `test_no_open_defect_declaration_is_stale` together, because neither
    half is sound without the other.
    """

    corpus = yaml.safe_load((VALIDATION / "corpus.yaml").read_text())
    return {
        entry["id"]: {d["check"]: d for d in entry.get("open_defects", [])}
        for entry in corpus["systems"]
    }


def _ligand_free_systems() -> set[str]:
    """
    Systems the corpus DECLARES to have no ligand at all (VAL-014).

    Declared, never inferred from the absent `canonical_reference`. A
    ligand-bearing system that silently lost its reference presents
    exactly the same way at test time, and inferring the exemption
    would hand that regression a skip instead of a failure -- turning
    these tests into the thing they exist to prevent. The declaration
    is checked against the manifests, in both directions, by
    `test_ligand_free_declaration_matches_the_manifests`.
    """

    corpus = yaml.safe_load((VALIDATION / "corpus.yaml").read_text())
    return {e["id"] for e in corpus["systems"] if e.get("ligand_free")}


SYSTEM_IDS = _systems_with_assets()
OPEN_DEFECTS = _open_defects()
LIGAND_FREE = _ligand_free_systems()

#
# The corpus's ligand-bearing members. Every oracle and branch that
# needs a ligand parametrizes over THIS rather than SYSTEM_IDS: an apo
# system has no ligand for them to be right or wrong about, so running
# them there asserts a defect where none exists (EV-LIMIT-049).
#
LIGAND_BEARING_IDS = [s for s in SYSTEM_IDS if s not in LIGAND_FREE]


@pytest.fixture(scope="module")
def reports() -> dict:
    return {system: run_system(system) for system in SYSTEM_IDS}


def test_the_corpus_has_more_than_one_materialized_system():
    """
    The claim this file exists to support. With one system it would be
    testing a demonstration; the reuse only means something at two.
    """

    assert len(SYSTEM_IDS) >= 2, (
        f"only {SYSTEM_IDS} carry asset manifests -- 'the same workflows across "
        "systems' is not yet demonstrable"
    )


@pytest.mark.parametrize("system", SYSTEM_IDS)
def test_every_system_manifest_loads_and_verifies(system):
    loader.load_system(system).verify_all()


@pytest.mark.parametrize("system", SYSTEM_IDS)
def test_every_system_produces_a_schema_valid_report(system, reports):
    import jsonschema

    jsonschema.validate(reports[system], REPORT_SCHEMA)


@pytest.mark.parametrize("system", SYSTEM_IDS)
def test_ligand_free_declaration_matches_the_manifests(system):
    """
    The half that makes the apo exemption safe rather than a blanket
    skip, and the half that is easy to omit.

    Asserted in BOTH directions. A system declared `ligand_free` must
    genuinely have no canonical reference -- otherwise the declaration
    is excusing tests that could in fact run. And a system NOT so
    declared must genuinely have one -- otherwise a ligand-bearing
    system whose reference went missing would look identical to VAL-014
    and quietly inherit its exemption, which is precisely the
    regression-into-skip conversion the declaration exists to prevent.

    Failing here means corpus and manifests disagree about what a
    system IS, which is more serious than any single oracle result.
    """

    manifest = loader.load_system(system)
    try:
        build_canonical_reference(manifest)
    except BranchUnavailable:
        has_reference = False
    else:
        has_reference = True

    if system in LIGAND_FREE:
        assert not has_reference, (
            f"{system} is declared ligand_free but builds a canonical reference -- "
            "either the declaration is wrong or the system gained a ligand"
        )
    else:
        assert has_reference, (
            f"{system} is not declared ligand_free but has no canonical reference. "
            "This is a missing/broken reference, NOT an apo system -- fix the "
            "manifest, or declare ligand_free if the system really has no ligand"
        )


@pytest.mark.parametrize("system", SYSTEM_IDS)
def test_no_system_fails_or_errors_any_oracle(system, reports):
    """
    Every check is `pass`, `skip`, or a failure the corpus has already
    DECLARED and diagnosed. A `fail` is a real defect in Dock2MD and an
    `error` is a broken branch -- either way the message names the
    system and check, so the corpus reports which system broke rather
    than merely that something did.

    The declared-failure carve-out is deliberately narrow. It does not
    assert the failure is acceptable; `open_defects` in the schema says
    the opposite, that Dock2MD is wrong and unrepaired. What it buys is
    the ability to commit a system that FOUND something -- the whole
    point of the corpus -- without either hiding the finding or leaving
    the suite permanently red for every other session sharing this
    worktree. A new failure on the same system still breaks the build.
    """

    declared = OPEN_DEFECTS.get(system, {})
    offenders = [
        c["name"] for c in reports[system]["checks"] if c["status"] in ("fail", "error")
    ]
    undeclared = [name for name in offenders if name not in declared]
    assert not undeclared, f"{system}: {undeclared}"

    if not declared:
        #
        # A ligand-free system's ligand oracles all skip with a recorded
        # reason, so its overall outcome is `skipped` rather than
        # `pass` -- the corpus says so itself in VAL-014's
        # selection_rationale, and that is the CORRECT result, not a
        # weaker one. `fail`/`error` are still caught above, for every
        # system alike, so this widens the accepted outcome without
        # loosening what counts as a defect.
        #
        expected = ("pass", "skipped") if system in LIGAND_FREE else ("pass",)
        assert reports[system]["outcome"]["status"] in expected


@pytest.mark.parametrize("system", SYSTEM_IDS)
def test_no_open_defect_declaration_is_stale(system, reports):
    """
    The other half, and the half that is easy to omit. A declaration
    that outlives its defect would silently re-arm the carve-out above:
    the check would start passing, nothing would notice, and the next
    genuine regression on that exact check would be waved through.

    Failing here is the SUCCESS signal -- it means a repair landed, and
    the repairing DD's remaining obligation is to delete the
    declaration and let the check be asserted normally again.
    """

    statuses = {c["name"]: c["status"] for c in reports[system]["checks"]}
    for check, defect in OPEN_DEFECTS.get(system, {}).items():
        assert statuses.get(check) in ("fail", "error"), (
            f"{system}: open_defects declares {check} as failing under "
            f"{defect['repairing_dd']}, but it now {statuses.get(check, 'is absent')} -- "
            "if the defect is fixed, remove the declaration"
        )


@pytest.mark.parametrize("system", SYSTEM_IDS)
def test_every_implemented_builder_runs_on_every_system(system):
    """
    The reuse claim, stated directly: a builder written against one
    system must run against all of them. A builder that quietly
    depended on VAL-002 would raise here rather than being noticed as a
    missing check in a report nobody reads.
    """

    manifest = loader.load_system(system)
    ran = []
    for spec in ENTRY_POINTS:
        if not spec.implemented:
            continue
        available_roles = {a.role for a in manifest.assets if a.available}
        if not set(spec.required_asset_roles) <= available_roles:
            continue
        spec.builder(manifest)
        ran.append(spec.entry_point)

    #
    # Three is the floor because a system may legitimately lack an
    # asset -- VAL-006 has no docking output yet, so EP-3 has nothing
    # to read. The stronger claim, that some system drives every
    # builder, is asserted once below rather than demanded of each.
    #
    # A ligand-free system has a lower floor for a structural reason,
    # not a lenient one: every entry point except the receptor-only
    # EP-6 needs a ligand to build anything from, so three is not
    # reachable however correct the code is. One still has to run --
    # an apo system that exercised NOTHING would be a real failure.
    #
    floor = 1 if system in LIGAND_FREE else 3
    assert len(ran) >= floor, f"{system} exercised only {ran}"


def test_some_system_exercises_every_implemented_builder():
    """
    The floor above is per system; this is the ceiling for the corpus.
    Without it, every system could quietly drop the same builder and
    the parametrized test would still pass.
    """

    implemented = {s.entry_point for s in ENTRY_POINTS if s.implemented}
    covered: set[str] = set()
    for system in SYSTEM_IDS:
        manifest = loader.load_system(system)
        available_roles = {a.role for a in manifest.assets if a.available}
        covered |= {
            spec.entry_point for spec in ENTRY_POINTS
            if spec.implemented and set(spec.required_asset_roles) <= available_roles
        }
    assert covered == implemented, f"never exercised: {sorted(implemented - covered)}"


# ==========================================================
# VAL-006 -- what the multi-chain system adds
# ==========================================================


def test_val006_is_the_corpus_multi_chain_system():
    """
    Before 1HXW every system gave O3 a one-element `chain_ids`, so a
    defect that dropped, reordered or merged chains could not have been
    caught by anything in the corpus.
    """

    reference = build_canonical_reference(loader.load_system("VAL-006"))
    assert reference.topology.chain_ids == ("A", "B")
    assert set(reference.topology.sequence_by_chain) == {"A", "B"}
    assert all(len(s) > 90 for s in reference.topology.sequence_by_chain.values())


@pytest.mark.parametrize("entry_point", ["EP-2", "EP-4", "EP-6"])
def test_val006_receptor_branches_preserve_both_chains(entry_point):
    from entry_points import entry_point_spec

    manifest = loader.load_system("VAL-006")
    reference = build_canonical_reference(manifest)
    branch = entry_point_spec(entry_point).builder(manifest)

    assert branch.topology.chain_ids == ("A", "B")
    assert branch.topology.divergence_fields(reference.topology) == ()


def test_val006_o3_detects_a_merged_chain():
    """
    Non-vacuity for the multi-chain claim, and the reason
    `NormalizedTopology` stores sequence PER CHAIN rather than
    concatenated: a branch that merged both chains into one would carry
    every atom and every residue, so only the per-chain view can tell
    that it is describing a different molecule.
    """

    from dataclasses import replace

    from compare import compare_against_canonical
    from normalize import NormalizedTopology

    manifest = loader.load_system("VAL-006")
    reference = build_canonical_reference(manifest)

    merged = NormalizedTopology(
        chain_ids=("A",),
        residue_count=reference.topology.residue_count,
        heavy_atom_count=reference.topology.heavy_atom_count,
        sequence_by_chain={"A": "".join(reference.topology.sequence_by_chain.values())},
    )
    damaged = replace(reference, entry_point="EP-synthetic", topology=merged)

    topology = next(
        r for r in compare_against_canonical(reference, [damaged]) if r.oracle == "O3"
    )
    assert not topology.passed
    assert "META.CHAIN_LOST" in {f.taxonomy_class for f in topology.findings}


def test_val006_recovers_all_four_ritonavir_stereocentres():
    """
    The corpus's strongest chemistry claim: 50 heavy atoms and four
    stereocentres recovered through a PDB round trip, which carries no
    stereo information of its own.
    """

    from entry_points import build_ep2_cocrystal

    manifest = loader.load_system("VAL-006")
    reference = build_canonical_reference(manifest)
    assert reference.ligand.stereocentres == ("S", "S", "S", "S")
    assert reference.ligand.heavy_atom_count == 50
    assert build_ep2_cocrystal(manifest).ligand.stereocentres == reference.ligand.stereocentres


# ==========================================================
# Stereochemistry is compared without reference to atom order
# ==========================================================


def test_stereocentres_are_order_independent_but_still_detect_inversion():
    """
    DD-145, found by VAL-004 and confirmed by VAL-006. The field used to
    hold `(atom_index, label)` pairs, and an atom's index belongs to the
    file rather than the molecule -- so folate and ritonavir both failed
    O1 with `CHEM.STEREO_CENTER` while their isomeric SMILES, atom
    counts and charges matched exactly.

    A multiset of labels is order-independent, and this test is what
    keeps that from silently becoming a weaker oracle: an inversion and
    a LOST ASSIGNMENT must both still be caught.
    """

    from rdkit import Chem

    from normalize import normalize_ligand

    assigned = normalize_ligand(Chem.MolFromSmiles("C[C@H](N)C(=O)O"))
    inverted = normalize_ligand(Chem.MolFromSmiles("C[C@@H](N)C(=O)O"))
    unassigned = normalize_ligand(Chem.MolFromSmiles("CC(N)C(=O)O"))

    assert assigned.stereocentres == ("S",)
    assert inverted.stereocentres == ("R",)
    assert unassigned.stereocentres == ("?",)

    assert "stereocentres" in assigned.divergence_fields(inverted)
    assert "stereocentres" in assigned.divergence_fields(unassigned)


def test_stereocentres_survive_a_shuffled_atom_order():
    """
    The property directly: the same molecule, renumbered, must produce
    the same record. This is what the old index-based field could not
    do.
    """

    from rdkit import Chem

    from normalize import normalize_ligand

    molecule = Chem.MolFromSmiles("C[C@H](N)C(=O)O")
    shuffled = Chem.RenumberAtoms(
        molecule, list(reversed(range(molecule.GetNumAtoms())))
    )
    assert normalize_ligand(molecule).stereocentres == normalize_ligand(shuffled).stereocentres


# ==========================================================
# Double-bond geometry -- the half of stereo DD-152 exposed
# ==========================================================


def test_stereo_bonds_detect_both_inversion_and_loss():
    """
    DD-152. `stereocentres` covers TETRAHEDRAL stereo only, so before
    this field existed a branch could lose every C=C configuration and
    diverge in `canonical_smiles` alone.

    The same two failure modes the stereocentre test pins, for bonds: an
    E/Z INVERSION and a LOST ASSIGNMENT must both be caught, and they
    must be distinguishable from each other -- `Unspecified` is not the
    same finding as `Bond_Cis`.
    """

    from rdkit import Chem

    from normalize import normalize_ligand

    trans = normalize_ligand(Chem.MolFromSmiles(r"C/C=C/C"))
    cis = normalize_ligand(Chem.MolFromSmiles(r"C/C=C\C"))
    unassigned = normalize_ligand(Chem.MolFromSmiles("CC=CC"))

    assert trans.stereo_bonds == ("Specified:Bond_Trans",)
    assert cis.stereo_bonds == ("Specified:Bond_Cis",)
    assert unassigned.stereo_bonds == ("Unspecified:NoValue",)

    assert "stereo_bonds" in trans.divergence_fields(cis)
    assert "stereo_bonds" in trans.divergence_fields(unassigned)


def test_stereo_bonds_survive_a_shuffled_atom_order():
    """
    The same order-independence property `stereocentres` needs, and for
    the same reason: RDKit returns one bond as `(23, 24)` from the CCD
    template and `(24, 23)` from the PDB-extracted copy of the same
    molecule, so any index-bearing key reports a false defect.
    """

    from rdkit import Chem

    from normalize import normalize_ligand

    molecule = Chem.MolFromSmiles(r"C/C=C/C")
    shuffled = Chem.RenumberAtoms(
        molecule, list(reversed(range(molecule.GetNumAtoms())))
    )
    assert normalize_ligand(molecule).stereo_bonds == normalize_ligand(shuffled).stereo_bonds


def test_a_pure_bond_stereo_loss_is_named_and_not_merely_detected():
    """
    The half of DD-152 that does not live in production code.

    O1 always DETECTED this defect -- `canonical_smiles` is isomeric and
    compared with zero tolerance. What it could not do was NAME it: a
    branch losing only double-bond geometry diverges in no other field,
    so the finding fell through to `canonical_smiles`, the last-resort
    row, and was reported as the catch-all `CHEM.ATOM_IDENTITY`. VAL-012
    recorded exactly that split -- observed `CHEM.ATOM_IDENTITY` against
    a true class of `CHEM.STEREO_BOND`.

    So this pins the taxonomy row ORDER, not just its presence. A
    `stereo_bonds` row placed after `canonical_smiles` would leave the
    field computed, the divergence detected, and the report still
    misnaming an atom-level defect -- and every other test here would
    pass.
    """

    from rdkit import Chem

    from normalize import normalize_ligand
    from taxonomy import classify_chemistry_divergence

    reference = normalize_ligand(Chem.MolFromSmiles(r"C/C=C/C"))
    stripped = normalize_ligand(Chem.MolFromSmiles("CC=CC"))

    diverged = reference.divergence_fields(stripped)
    assert diverged == ("canonical_smiles", "stereo_bonds"), (
        "a pure bond-stereo loss must reach the taxonomy through "
        "`stereo_bonds`; if it diverges in canonical_smiles alone the "
        "specific class is unreachable"
    )

    finding = classify_chemistry_divergence(
        "stereo_bonds", reference.stereo_bonds, stripped.stereo_bonds,
        entry_point="EP-2",
    )
    assert finding.taxonomy_class == "CHEM.STEREO_BOND"
    assert not finding.is_taxonomy_gap


@pytest.mark.parametrize("system", LIGAND_BEARING_IDS)
def test_o1_stays_on_the_heavy_atom_basis_for_every_system(system):
    manifest = loader.load_system(system)
    assert build_canonical_reference(manifest).ligand.explicit_hydrogen_count == 0

    for spec in ENTRY_POINTS:
        if not spec.implemented:
            continue
        available_roles = {a.role for a in manifest.assets if a.available}
        if not set(spec.required_asset_roles) <= available_roles:
            continue
        branch = spec.builder(manifest)
        if branch.ligand is not None:
            assert branch.ligand.explicit_hydrogen_count == 0, (
                f"{system}/{spec.entry_point} widened O1 beyond the heavy-atom graph"
            )


@pytest.mark.parametrize("system", LIGAND_BEARING_IDS)
def test_every_systems_reference_agrees_with_its_own_ccd_entry(system):
    """
    The reference is only ground truth if it is the CCD's chemistry,
    reachable without Dock2MD. Checked per system, because "the
    reference is independent" is a property of each manifest's wiring,
    not a property of the code alone.
    """

    from rdkit import Chem

    manifest = loader.load_system(system)
    reference = build_canonical_reference(manifest)
    template = Chem.RemoveHs(
        next(iter(Chem.SDMolSupplier(
            str(manifest.by_id(manifest.canonical_reference.chemistry_asset).path)
        )))
    )
    assert reference.ligand.canonical_smiles == Chem.MolToSmiles(template)


@pytest.mark.parametrize("system", LIGAND_BEARING_IDS)
def test_every_branch_preserves_stereochemistry_for_every_system(system):
    """
    DD-152's structural lesson, and the reason that defect survived a
    green suite.

    The CCD check above IS stereo-sensitive -- `MolToSmiles` is isomeric
    by default -- but it only ever validated the REFERENCE. The
    reference is built from the CCD template directly, so it never
    traverses `ligand_chemistry_restoration`, which is where the stereo
    was being lost. Every branch-level test that existed compared
    `stereocentres`, and tetrahedral stereo was the half that survived.

    So this asserts the stereo fields on the BRANCHES, per system,
    parametrized over the corpus: a new system extends it with no edit
    here, which is what makes it a property of the code rather than of
    the examples it was written against.
    """

    manifest = loader.load_system(system)
    reference = build_canonical_reference(manifest)
    available_roles = {a.role for a in manifest.assets if a.available}

    for spec in ENTRY_POINTS:
        if not spec.implemented:
            continue
        if not set(spec.required_asset_roles) <= available_roles:
            continue
        branch = spec.builder(manifest)
        if branch.ligand is None:
            continue
        where = f"{system}/{spec.entry_point}"
        assert branch.ligand.stereo_bonds == reference.ligand.stereo_bonds, (
            f"{where} changed double-bond geometry"
        )
        assert branch.ligand.stereocentres == reference.ligand.stereocentres, (
            f"{where} changed tetrahedral stereo"
        )
        assert branch.ligand.canonical_smiles == reference.ligand.canonical_smiles, (
            f"{where} changed the isomeric SMILES"
        )


# ==========================================================
# VAL-005 -- what the metal system adds
# ==========================================================


def test_val005_is_in_the_corpus():
    assert "VAL-005" in SYSTEM_IDS


def test_val005_reference_carries_the_catalytic_zinc():
    """
    O3 must be able to SEE the zinc, or "the receptor was preserved"
    would be a claim about the protein only, and a branch that dropped
    the metal would pass. Every HETATM is invisible to a standard-
    residue filter, which is why metal ions are counted explicitly.
    """

    manifest = loader.load_system("VAL-005")
    reference = build_canonical_reference(manifest)

    deposit = manifest.by_id("receptor_cocrystal").path.read_text()
    without_zinc = "".join(
        line for line in deposit.splitlines(keepends=True) if line[17:20].strip() != "ZN"
    )

    from entry_points import _topology_from_pdb_text

    stripped = _topology_from_pdb_text(without_zinc)
    assert reference.topology.residue_count == stripped.residue_count + 1
    assert reference.topology.heavy_atom_count == stripped.heavy_atom_count + 1


def test_val005_o3_would_fail_a_branch_that_lost_the_zinc():
    """
    Non-vacuity for the metal claim. DD-111 exists because the metal
    path was broken once; an oracle that could not detect its return is
    not a regression guard.
    """

    from compare import compare_against_canonical
    from entry_points import _topology_from_pdb_text

    manifest = loader.load_system("VAL-005")
    reference = build_canonical_reference(manifest)

    deposit = manifest.by_id("receptor_cocrystal").path.read_text()
    zinc_free = _topology_from_pdb_text(
        "".join(
            line for line in deposit.splitlines(keepends=True)
            if line[17:20].strip() != "ZN"
        )
    )

    from dataclasses import replace

    damaged = replace(reference, entry_point="EP-synthetic", topology=zinc_free)
    topology = next(
        r for r in compare_against_canonical(reference, [damaged]) if r.oracle == "O3"
    )
    assert not topology.passed
    assert topology.findings


@pytest.mark.parametrize("entry_point", ["EP-2", "EP-4", "EP-6"])
def test_val005_receptor_bearing_branches_preserve_the_zinc(entry_point):
    """
    The three branches that produce a receptor must all keep the metal.
    EP-6 is the interesting one: `derive_protein_only_receptor` strips
    every HETATM except monatomic metals (DD-111), so this is that
    rule's regression guard, reached through the validation corpus
    rather than a unit test of the filter.
    """

    from entry_points import entry_point_spec

    manifest = loader.load_system("VAL-005")
    reference = build_canonical_reference(manifest)
    branch = entry_point_spec(entry_point).builder(manifest)

    assert branch.topology is not None
    assert branch.topology.divergence_fields(reference.topology) == (), (
        f"{entry_point} did not preserve the receptor including its Zn"
    )


def test_val005_recovers_both_stereocentres():
    """
    Genuinely new chemistry coverage. JZ4 has no stereocentre at all,
    so VAL-002 could not have caught a pipeline that silently dropped
    stereo; ETS has two defined centres and a PDB round trip carries no
    stereo information of its own.
    """

    manifest = loader.load_system("VAL-005")
    reference = build_canonical_reference(manifest)
    assert reference.ligand.stereocentres == ("S", "S")

    from entry_points import build_ep2_cocrystal

    assert build_ep2_cocrystal(manifest).ligand.stereocentres == reference.ligand.stereocentres


def test_val005_ligand_is_chemically_harder_than_val002():
    """
    Records why this system was worth adding, as an assertion rather
    than a claim in a comment.
    """

    ets = build_canonical_reference(loader.load_system("VAL-005")).ligand
    jz4 = build_canonical_reference(loader.load_system("VAL-002")).ligand

    assert ets.heavy_atom_count > jz4.heavy_atom_count
    assert len(ets.stereocentres) > len(jz4.stereocentres)
    assert "S" in ets.element_counts and "S" not in jz4.element_counts


# ==========================================================
# VAL-012 -- the system that found DD-152
# ==========================================================


def test_val012_recovers_all_four_rapamycin_double_bonds():
    """
    DD-152's regression, on the molecule that exposed it.

    `AssignBondOrdersFromTemplate` transfers bond ORDERS but not bond
    STEREO. Tetrahedral chirality survived that anyway -- `SanitizeMol`
    perceives it from the pose's own 3D coordinates -- so rapamycin's
    fifteen centres came back intact and made the loss easy to miss.
    Double-bond geometry is perceived nowhere in that path, so all four
    C=C returned `STEREONONE` and were written to SDF as bond-stereo
    flag `3`, "cis or trans -- either": ACTIVELY asserting unknown
    configuration downstream rather than merely omitting it.

    Both halves are asserted deliberately. A regression checking only
    the count would pass against a molecule whose bonds were all
    `Unspecified`, which is the exact state the defect produced.
    """

    from entry_points import build_ep2_cocrystal, build_ep4_generic_complex

    manifest = loader.load_system("VAL-012")
    reference = build_canonical_reference(manifest)

    assert reference.ligand.stereo_bonds == ("Specified:Bond_Trans",) * 4
    assert len(reference.ligand.stereocentres) == 15

    for builder in (build_ep2_cocrystal, build_ep4_generic_complex):
        branch = builder(manifest)
        assert branch.ligand.stereo_bonds == reference.ligand.stereo_bonds, (
            f"{builder.__name__} lost rapamycin's double-bond geometry"
        )
        assert branch.ligand.stereocentres == reference.ligand.stereocentres


def test_val012_is_the_corpus_stereochemically_hardest_ligand():
    """
    Why this system earned a place, as an assertion rather than a claim
    in a comment: no other corpus ligand carries assigned double-bond
    geometry at all, so nothing else in the corpus could have caught a
    pipeline that dropped it.
    """

    rapamycin = build_canonical_reference(loader.load_system("VAL-012")).ligand
    assert len(rapamycin.stereocentres) == 15
    assert len(rapamycin.stereo_bonds) == 4

    others = [
        build_canonical_reference(loader.load_system(system)).ligand
        for system in LIGAND_BEARING_IDS if system != "VAL-012"
    ]
    assert all(len(l.stereocentres) < len(rapamycin.stereocentres) for l in others)
    assert not any(
        any(b.startswith("Specified:") for b in l.stereo_bonds) for l in others
    ), (
        "another system now carries assigned double-bond stereo -- good, but "
        "this test's premise (VAL-012 is the only one) no longer holds"
    )
