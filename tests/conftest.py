"""
conftest.py

Shared pytest fixtures for the Dock2MD regression suite.

Every fixture here points at real, committed files under
tests/fixtures/ -- no fixture regenerates or mutates the source files
themselves; tests that need a writable location use pytest's own
`tmp_path`.
"""

from __future__ import annotations

from pathlib import Path

import pytest

FIXTURES_DIR = Path(__file__).parent / "fixtures"
REPO_ROOT = Path(__file__).parent.parent


# ==========================================================
# The suite never writes to the machine's real temp directory.
#
# Several tests exercise code that creates temporary working directories
# (`dock2md_run_ligand_*`, `dock2md_run_receptor_*`, `dock2md_prep_batch_*`)
# and then replaces or bypasses the step that deletes them -- a stand-in
# for the per-compound pipeline, a direct call to the chunk-preparation
# helper, a deliberate simulated crash. One fast-suite run therefore left
# about 300 of them in /tmp, and `/tmp` filled with thousands (measured:
# 4,700 in a few hours of suite and CI runs on one machine). They looked like
# a product leak and cost real time to run down.
#
# Every temp directory a test (or a process a test starts) asks for now
# lands under ONE per-session folder, removed when the session ends.
# pytest's own `tmp_path` base is deliberately kept where it was, so its
# "keep the last few runs" debugging aid still works.
# ==========================================================


def pytest_configure(config):
    import os
    import tempfile

    os.environ.setdefault("PYTEST_DEBUG_TEMPROOT", tempfile.gettempdir())
    root = tempfile.mkdtemp(prefix="dock2md_pytest_")
    config._dock2md_session_tmp = root
    os.environ["TMPDIR"] = root
    tempfile.tempdir = root


def pytest_unconfigure(config):
    import shutil

    root = getattr(config, "_dock2md_session_tmp", None)
    if root:
        shutil.rmtree(root, ignore_errors=True)


# ==========================================================
# DD-161: 'network' marker -- real ChEMBL live-API tests.
#
# Distinct from the `real_*_bin` fixture pattern above (a real-binary
# test runs by default and self-skips only if the binary is absent):
# a live-network test must NEVER run as part of the default suite,
# even when network access happens to be available, per DD-161's own
# explicit decision (never mandatory for CI; explicitly invoked only).
# `pytest -m "not slow"` alone does not exclude it -- this hook is the
# actual gate.
# ==========================================================


def pytest_addoption(parser):
    parser.addoption(
        "--run-network", action="store_true", default=False,
        help="Run tests marked 'network' (real ChEMBL/API calls). Skipped by default.",
    )


# #119: which binary a test needs, read from the fixtures it requests, so
# the markers cannot drift from what actually gates the skip.
_GROMACS_FIXTURES = frozenset({"real_gmx_bin"})
_DOCKING_FIXTURES = frozenset({
    "real_vina_bin", "real_smina_bin", "real_gnina_bin",
    "real_autodock4_bin", "real_autogrid4_bin", "real_rbcavity_bin", "real_rbdock_bin",
})


def _tag_binary_requirements(items) -> None:
    for item in items:
        names = set(getattr(item, "fixturenames", ()))
        if names & _GROMACS_FIXTURES:
            item.add_marker(pytest.mark.requires_gromacs)
        if names & _DOCKING_FIXTURES:
            item.add_marker(pytest.mark.requires_docking)


def _skip_reason(report) -> str:
    longrepr = report.longrepr
    if isinstance(longrepr, tuple) and len(longrepr) == 3:
        return str(longrepr[2])
    return str(longrepr)


def _skip_class(reason: str) -> str:
    """Why a test skipped, coarsely: the binary, untracked data, or else."""
    text = reason.lower()
    if "binary" in text or "binaries" in text or "on path" in text:
        return "missing binary"
    if any(k in text for k in ("not present", "fixture", "force field", "forcefield",
                                "pdb not available", "script not", ".str", "files n")):
        return "missing untracked data"
    return "other"


def pytest_terminal_summary(terminalreporter, exitstatus, config):
    """
    #119: the nightly reports its binary-gated skips as lines to read, e.g.
    'requires_gromacs: 23 skipped (missing binary 5, missing untracked
    data 18)', instead of leaving them to be inferred from a total.
    """
    skipped = terminalreporter.stats.get("skipped", [])
    if not skipped:
        return
    rows = {}
    for report in skipped:
        keywords = getattr(report, "keywords", {}) or {}
        group = ("requires_gromacs" if "requires_gromacs" in keywords
                 else "requires_docking" if "requires_docking" in keywords
                 else "other skips")
        cls = _skip_class(_skip_reason(report))
        rows.setdefault(group, {}).setdefault(cls, 0)
        rows[group][cls] += 1
    terminalreporter.section("skips by requirement (#119)")
    for group in ("requires_gromacs", "requires_docking", "other skips"):
        if group in rows:
            detail = ", ".join(f"{k} {v}" for k, v in sorted(rows[group].items()))
            terminalreporter.write_line(
                f"{group}: {sum(rows[group].values())} skipped ({detail})")


# Review of 2026-11-12 (F9): the source distribution ships `tests/` but not the
# folders below, so these modules, which read files in them, failed there
# (172 failures and 89 errors measured on a built sdist) although nothing was
# wrong with the install. They are not collected, and the pytest header counts
# them ("requires a git checkout"), whenever any of the folders is absent. In a
# checkout the hooks do nothing. The list was measured by running the fast tier
# on a built sdist; a new test that reads a repo-only file belongs here.
_REPO_ONLY_FOLDERS = ("validation", "benchmark", "experiments", ".github")
REPO_ONLY_TEST_FILES = frozenset({
    "tests/integration/test_dd276_ligand_own_site_real.py",
    "tests/integration/test_dd361_plip_coordinates_real.py",
    "tests/unit/test_benchmark_arm_invariants.py",
    "tests/unit/test_ci_content_key.py",
    "tests/unit/test_ci_docs_paths_cover_test_reads.py",
    "tests/unit/test_ci_scope.py",
    "tests/unit/test_dd181_corpus_interaction_vocabulary.py",
    "tests/unit/test_dd234_observed_receptor.py",
    "tests/unit/test_dd272_metal_sites.py",
    "tests/unit/test_dd281_uox_neutral_ccd_route.py",
    "tests/unit/test_dd322_openmm_protocol_keys.py",
    "tests/unit/test_dd348_dd151_comparator.py",
    "tests/unit/test_dd409_enrichment_script.py",
    "tests/unit/test_dd432_covalent_by_distance.py",
    "tests/unit/test_dd433_chain_linked_hetatm_kept.py",
    "tests/unit/test_dd442_replica_study_manifest.py",
    "tests/unit/test_dd456_unsupported_metal_gate.py",
    "tests/unit/test_independent_stereo_routes.py",
    "tests/unit/test_metal_coordination.py",
    "tests/unit/test_negative_controls.py",
    "tests/unit/test_population_c.py",
    "tests/unit/test_protocol_identity.py",
    "tests/unit/test_protocol_identity_v2.py",
    "tests/unit/test_protocol_v1_archive.py",
    "tests/unit/test_reference_path_check.py",
    "tests/unit/test_run_experiment_a_receptor.py",
    "tests/unit/test_run_experiment_a_targets.py",
    "tests/unit/test_run_experiment_b.py",
    "tests/unit/test_screen_pbc_impact.py",
    "tests/unit/test_stage3_dispatchers.py",
    "tests/unit/test_stage3_execution_harness.py",
    "tests/unit/test_stage3_pipeline.py",
    "tests/unit/test_symmetry_rmsd.py",
    "tests/unit/test_uox_campaign_protocol_identity.py",
    "tests/unit/test_val_g_confirmatory_consistency.py",
    "tests/unit/test_val_g_oracle_rescore.py",
    "tests/unit/test_val_g_param_timeout_rerun.py",
    "tests/unit/test_val_g_pilot_consistency.py",
    "tests/unit/test_val_g_stage3_consistency.py",
    "tests/unit/test_val_g_stage3_coordinate_identity.py",
    "tests/unit/test_val_g_stage3_rerun_analysis.py",
    "tests/unit/test_val_g_template_comparator.py",
    "tests/unit/test_validation_asset_schema.py",
    "tests/unit/test_validation_corpus_systems.py",
    "tests/unit/test_validation_d_2d_similarity_baseline.py",
    "tests/unit/test_validation_d_reference_exclusion.py",
    "tests/unit/test_validation_driver.py",
    "tests/unit/test_validation_f_manifests.py",
    "tests/unit/test_validation_f_pilot_consistency.py",
    "tests/unit/test_validation_f_population_b_consistency.py",
    "tests/unit/test_validation_loader.py",
})


def _in_a_git_checkout() -> bool:
    # Decided by `.git` (a folder, or a file in a worktree), NOT by the four folders: otherwise a
    # checkout that lost one of them would quietly stop collecting 51 modules and stay green. The
    # source distribution has no `.git`.
    return (REPO_ROOT / ".git").exists()


def _is_repo_only_test_file(path) -> bool:
    try:
        relative = Path(str(path)).resolve().relative_to(REPO_ROOT.resolve()).as_posix()
    except ValueError:
        return False
    return relative in REPO_ONLY_TEST_FILES


def pytest_ignore_collect(collection_path, config):
    """
    Without the repo-only folders, do not collect the listed modules at all: many of them read
    those folders at import, so a skip marker would come too late (41 modules raised ImportError
    at collection on a built sdist). `pytest_report_header` says how many were left out.
    """
    if not _in_a_git_checkout() and _is_repo_only_test_file(collection_path):
        return True
    return None


def pytest_report_header(config):
    if _in_a_git_checkout():
        return None
    return (
        f"requires a git checkout: {len(REPO_ONLY_TEST_FILES)} test modules not collected "
        "(this tree has no .git, so it is taken to be the source distribution, which does not "
        "contain validation/, benchmark/, experiments/ or .github/)"
    )


def pytest_collection_modifyitems(config, items):
    _tag_binary_requirements(items)
    if config.getoption("--run-network"):
        return
    skip_network = pytest.mark.skip(
        reason="real network access -- pass --run-network to run this test",
    )
    for item in items:
        if "network" in item.keywords:
            item.add_marker(skip_network)


@pytest.fixture
def repo_root() -> Path:
    """Repository root -- `python -m dock2md ...` subprocess tests run with this as cwd."""
    return REPO_ROOT


# ==========================================================
# CID 3152 fixture set
# ==========================================================


@pytest.fixture
def cid3152_receptor() -> Path:
    return FIXTURES_DIR / "cid3152" / "receptor.pdbqt"


@pytest.fixture
def cid3152_docking() -> Path:
    #
    # The filename itself matters here, not just its content:
    # IdentifierResolver.resolve() derives the compound identifier
    # ("3152") from the docking file's name, which BuildEngine then
    # uses to name its output file (e.g. "3152_pose1_complex.pdb").
    # Renaming this fixture to something generic like "docking.pdbqt"
    # would silently change the resolved identifier and break the
    # established-baseline filename the MD5 regression checks.
    #
    return FIXTURES_DIR / "cid3152" / "cid3152_docking.pdbqt"


@pytest.fixture
def cid3152_ligand() -> Path:
    #
    # Same reasoning as cid3152_docking: DirectoryMatcher indexes
    # ligand files by IdentifierResolver.resolve(filename), so this
    # fixture's name must resolve to "3152" too, or ligand-directory
    # matching (used by the failure-isolation integration test) would
    # silently fail to find it.
    #
    return FIXTURES_DIR / "cid3152" / "cid3152_ligand.sdf"


@pytest.fixture
def cid3152_positioned_reference(tmp_path) -> Path:
    """
    F-20 / DD-256: a reference IN the receptor's frame -- pose 1 of the
    committed real docking output. `cid3152_ligand.sdf` is centred near the
    origin (0 receptor heavy atoms in its autobox) and is only valid for
    box-ARITHMETIC tests, never as an `autobox_ligand` for docking against
    this receptor: DD-256 correctly refuses that box. Shared here because a
    second slow test (test_autobox_receptor_execution.py) missed the DD-256
    fix and broke nightly tests-full (#256).
    """
    text = (FIXTURES_DIR / "cid3152" / "cid3152_docking.pdbqt").read_text()
    first_model = text.split("ENDMDL")[0]
    lines = [l for l in first_model.splitlines() if l.startswith(("ATOM", "HETATM"))]
    out = tmp_path / "cid3152_pose1_reference.pdbqt"
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return out


@pytest.fixture
def cid3152_expected_complex() -> Path:
    """
    The established, MD5-verified reconstruction of CID 3152 pose 1
    (06d664fda4e5bff6f460f9278430237e as first recorded; e51b281a36fe9334015a985654cb6119 since
    2026-09-24, when the 413 receptor records still carrying the AutoDock
    type 'A' in columns 77-78 got the element 'C' that Dock2MD's own
    current build writes for the same atoms -- columns 1-76 unchanged,
    #187) -- a deliberate golden file,
    used only to exercise the `compare`/`LigandComparator` RMSD path
    against a trusted reference, distinct from the exact-byte MD5
    check a fresh build is compared against elsewhere.
    """

    return FIXTURES_DIR / "cid3152" / "expected_complex.pdb"


# ==========================================================
# Docking-score fixture set
# ==========================================================


@pytest.fixture
def six_pose_docking_file() -> Path:
    """
    Real AutoDock Vina docking output for PubChem CID 1771653: 6
    poses, scores -11.1/-10.9/-10.6/-10.2/-10.0/-8.7 (verified against
    the file itself, not assumed) -- receptor-independent and ligand-
    independent, since docking-score parsing only ever reads the
    docking file itself.
    """

    return FIXTURES_DIR / "docking_scores" / "1771653_out.pdbqt"


# ==========================================================
# rDock/rxDock fixture set -- real PDB 1YET (Hsp90 N-terminal domain
# bound to geldanamycin), real rDock 2013.1 (bioconda) self-run via
# `rbcavity`/`rbdock -n 5`, using rDock's own official rxdock test-
# suite receptor/reference-ligand inputs (`R_1YET_protein.mol2`/
# `1YET_c.sd` from github.com/rxdock/rxdock, converted to PDB via
# Open Babel for Dock2MD's receptor parser -- same coordinate frame
# as the docking run, unlike a freshly-fetched RCSB 1YET.pdb, which is
# NOT in the same frame). See the rDock/rxDock architecture-audit
# report and docs/EVIDENCE_LEDGER.md's EV-ADAPT-* rDock entries.
# ==========================================================


@pytest.fixture
def rdock_1yet_docking() -> Path:
    """
    Real, freshly-generated `rbdock -n 5` output (5 independent
    docking runs of geldanamycin against 1YET) -- classic rDock 2013.1
    `SCORE`-family SD tags. Raw record order is confirmed NOT score
    order (record-order scores: -44.3007, -39.5445, -42.7801,
    -30.8032, -42.8395 -- not sorted).
    """

    return FIXTURES_DIR / "rdock" / "1yet_redock.sd"


@pytest.fixture
def rdock_1yet_reference_ligand() -> Path:
    """
    The real reference ligand (geldanamycin, crystal pose) used both
    to define rDock's docking cavity and as the independent chemistry
    ground truth the redocked pose's own native chemistry is compared
    against (canonical SMILES/bond-order/formal-charge/heavy-atom-count
    agreement).
    """

    return FIXTURES_DIR / "rdock" / "1YET_reference_ligand.sd"


@pytest.fixture
def rdock_1yet_receptor() -> Path:
    """Real 1YET receptor, in the same coordinate frame as `rdock_1yet_docking`."""

    return FIXTURES_DIR / "rdock" / "1YET_receptor.pdb"


@pytest.fixture
def rdock_1yet_rxdock_reference_out() -> Path:
    """
    Real, single-record reference output committed by the actively-
    maintained rxDock fork's own test suite (github.com/rxdock/rxdock)
    for the identical 1YET system -- genuine `rxdock.score`-family SD
    tags (namespaced), confirmed different from classic rDock's plain
    `SCORE` family. Used to test rxDock-family score detection against
    real, not synthetic, evidence.
    """

    return FIXTURES_DIR / "rdock" / "1YET_rxdock_reference_out.sd"


# ==========================================================
# Smina/GNINA fixture set -- real Smina 2020.12.10 (conda-forge) and
# real GNINA v1.1 (CPU-only, github.com/gnina/gnina release binary)
# self-run against the established real CID 3152 fixture (receptor +
# reference ligand already committed under tests/fixtures/cid3152/),
# using a docking box centered on CID 3152's own known real docked
# pose (-14.118, -43.794, 27.539). Mode 1's real Smina score (-11.75)
# closely reproduces the fixture's own established Vina score
# (-11.8). See the Smina/GNINA architecture-audit report and
# docs/EVIDENCE_LEDGER.md's EV-ADAPT-* Smina/GNINA entries.
# ==========================================================


@pytest.fixture
def smina_cid3152_docking() -> Path:
    """
    Real, freshly-generated `smina --num_modes 5` output -- confirmed
    empirically that raw MODEL order already is rank order (5 modes:
    -11.75, -11.55, -11.20, -10.56, -10.53, already descending).
    """

    return FIXTURES_DIR / "smina_gnina" / "cid3152_smina_out.pdbqt"


@pytest.fixture
def gnina_cid3152_docking() -> Path:
    """
    Real, freshly-generated `gnina --num_modes 5 --no_gpu` (CPU-only)
    output -- confirmed empirically that raw MODEL order matches
    CNNscore rank (0.957/0.915/0.877/0.849/0.838, descending) but NOT
    minimizedAffinity rank (-11.94/-12.15/-11.26/-11.10/-11.06, not
    sorted at all).
    """

    return FIXTURES_DIR / "smina_gnina" / "cid3152_gnina_out.pdbqt"


# ==========================================================
# Glide fixture set -- a small (11 real ligand-pose blocks + 1 real
# receptor block), byte-faithfully spliced subset of a real, authentic
# Schrodinger Glide HTVS `_pv.maegz` production file (PDB 6WHA target,
# ~490,000 real entries in the original), obtained directly from
# another researcher with no redistribution restriction (acknowledgment
# owed -- see docs/DESIGN_DECISIONS.md DD-037). The full original file
# is NOT committed here -- only this small, real subset. Deliberately
# includes one exact-duplicate pair (ZINCfc000001oqML), the real
# ZINCfh000001o3o9 family (a `.1`-suffixed variant, a 2-entry plain-
# title duplicate pair, a THIRD plain-title entry that is a distinct,
# smaller structure -- the real case that first motivated grouping
# identity by (title, atom_count) rather than title alone -- and a
# `.2`-suffixed variant), AND the real ZINCfh000000hqm0 pair (blocks
# 162/849 of the original file) -- two entries sharing BOTH title AND
# atom_count (25) that are nonetheless genuinely different chemical
# structures (real scores -7.460/-7.004), the real case that proved
# (title, atom_count) alone is ALSO insufficient and motivated the
# RDKit chemistry-signature grouping. Found via a dedicated full-file
# audit (33,839 real (title, atom_count) groups with 2+ entries; 38%
# chemically heterogeneous). So parser/adapter tests exercise the
# real, confirmed ambiguity this file format has, not synthetic
# approximations of it. See the Glide real-fixture-semantics audit
# reports and docs/EVIDENCE_LEDGER.md's EV-ADAPT-01x Glide entries.
# ==========================================================


@pytest.fixture
def glide_receptor() -> Path:
    """
    The real receptor block (PDB 6WHA chain A, 3960 atoms) extracted
    directly from the same real Glide `_pv.maegz` fixture, written to
    PDB via RDKit -- Dock2MD always takes the receptor as a separate
    input (see -r/--receptor), exactly like every other engine; Glide's
    embedded receptor block is never parsed by Dock2MD itself.
    """

    return FIXTURES_DIR / "glide" / "6wha_receptor.pdb"


@pytest.fixture
def glide_pv_subset() -> Path:
    """
    The small, real, byte-faithful `_pv.maegz` subset described above.
    """

    return FIXTURES_DIR / "glide" / "pc1_chunk_subset_pv.maegz"


# ==========================================================
# AutoDock4 fixture set -- real AutoDock4 4.2.6 + AutoGrid4 4.2.6
# (bioconda, genuine compiled binaries, version banner confirmed) self-
# run against the established real CID 3152 receptor fixture (same
# receptor/box center already used for the real Vina/Smina/GNINA
# fixtures), 20 independent GA runs, `rmstol 2.0` clustering enabled.
# Real wall-clock: 3m27s. Raw run order confirmed empirically NOT to
# be rank order (Run 1=-11.67, Run 2=-11.38, Run 3=-11.35, Run
# 4=-11.69 kcal/mol). 3 real clusters found (18/1/1 members) -- the
# real "LOWEST ENERGY DOCKED CONFORMATION from EACH CLUSTER" section
# is present in this fixture too, confirmed to overwrite the atom-type
# column with an RMSD value (never parsed as atoms by
# autodock4_parser.py; only the `DOCKED:`-prefixed section is read).
# See the AutoDock4 real-output audit report and
# docs/EVIDENCE_LEDGER.md's EV-ADAPT-02x AutoDock4 entries.
# ==========================================================


@pytest.fixture
def autodock4_cid3152_docking() -> Path:
    """
    Real, self-generated `autodock4` (20 `ga_run`) output against the
    established real CID 3152 receptor. Real Estimated Free Energy of
    Binding values range -11.71 to -10.60 kcal/mol across the 20 real
    runs; runs 10/11 real-tie at -11.71 kcal/mol.
    """

    return FIXTURES_DIR / "autodock4" / "cid3152_ligand.dlg"


# ==========================================================
# GOLD fixture set (DD-096) -- CCDC GOLD's own real `gold_soln_*.sdf`
# output cannot be committed (licensed tool output), the same
# constraint `tests/unit/test_gold_parser.py` already documents. This
# fixture reuses two already-real, already-committed pieces of data
# instead of synthesizing a pose from scratch: the reference ligand's
# real bond orders/formal charges (`cid3152_ligand.sdf`) and the
# established, MD5-verified real docked-pose COORDINATES
# (`expected_complex.pdb`'s LIG residue) -- confirmed identical,
# atom-for-atom, in element order (57/57 atoms including explicit
# hydrogens) before being relied on here. `Gold.PLP.Fitness` values
# reused verbatim from the real GOLD 5.3.0/ChemPLP self-run described
# in `test_gold_parser.py`'s docstring (same 10-solution real ranking:
# [1, 4, 6, 2, 8, 7, 9, 10, 5, 3] by descending fitness).
#
# Simplification, stated plainly: all 10 synthetic solution files
# share this one real receptor-pocket pose (GOLD's real run produced
# 10 distinct poses; only one is reconstructable without the licensed
# real output) -- sufficient for exercising discovery/ranking/
# reconstruction/PLIP/fingerprint/selection end-to-end genuinely, not
# sufficient as evidence of real pose diversity.
# ==========================================================

_GOLD_REAL_SOLUTION_SCORES = {
    1: 38.8441, 2: 37.2270, 3: 25.3333, 4: 37.4832, 5: 28.0579,
    6: 37.3727, 7: 34.7666, 8: 37.0683, 9: 32.2214, 10: 29.0968,
}


@pytest.fixture
def gold_cid3152_docking(tmp_path) -> Path:
    """
    Real-positioned, real-bond-order GOLD-shaped fixture: one physical
    `gold_soln_*.sdf` file per solution (GOLD's real, novel per-file
    output shape), each carrying the real CID 3152 receptor-pocket
    pose and a real `Gold.PLP.Fitness` value from the actual GOLD
    5.3.0 self-run.
    """

    from rdkit import Chem
    from rdkit.Geometry import Point3D

    template = Chem.MolFromMolFile(str(FIXTURES_DIR / "cid3152" / "cid3152_ligand.sdf"), removeHs=False)
    assert template is not None

    coords: list[tuple[float, float, float]] = []
    with (FIXTURES_DIR / "cid3152" / "expected_complex.pdb").open() as handle:
        for line in handle:
            if line.startswith("HETATM"):
                coords.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
    assert len(coords) == template.GetNumAtoms()

    conformer = template.GetConformer()
    for i, (x, y, z) in enumerate(coords):
        conformer.SetAtomPosition(i, Point3D(x, y, z))

    molblock = Chem.MolToMolBlock(template)

    out_dir = tmp_path / "gold_output"
    out_dir.mkdir()
    for solution, fitness in _GOLD_REAL_SOLUTION_SCORES.items():
        text = (
            molblock.rstrip("\n") + "\n"
            "> <Gold.Version>\n5.3.0\n\n"
            "> <Gold.PLP.Fitness>\n" + repr(fitness) + "\n\n"
            "> <Gold.PLP.PLP>\n" + repr(-fitness - 2.3) + "\n\n"
            "$$$$\n"
        )
        (out_dir / f"gold_soln_Conformer3D_CID_3152_m1_{solution}.sdf").write_text(text)

    return out_dir


# ==========================================================
# Docking-execution (DockingRunner) checkpoint -- real binary
# discovery and the shared CID 3152 docking box (DD-047, EV-RUN-*).
#
# The real engine binaries live in separate conda envs, not on any
# single shared PATH (see EV-PREP-003/012) -- these fixtures locate
# them the same way a real user's environment would (PATH lookup, or
# a known real static-binary location used throughout this project's
# own real-execution audits), and tests that need one real binary
# `pytest.skip()` cleanly when it isn't available rather than failing.
# ==========================================================

import shutil as _shutil

#
# The real engine binaries for this checkpoint's development/testing
# machine live in separate conda envs (autodock4/rdock/smina_gnina),
# never all on one shared PATH at once -- these are searched as a
# fallback ONLY after a plain `shutil.which` lookup, so a real user's
# own PATH-based setup is always tried first.
#
_KNOWN_ENV_BIN_DIRS = [
    Path.home() / "miniconda3" / "envs" / env / "bin"
    for env in ("autodock4", "rdock", "smina_gnina", "dock2md")
]


def _find_binary(*candidates: str) -> Path | None:
    for name in candidates:
        resolved = _shutil.which(name)
        if resolved:
            return Path(resolved)
        for bin_dir in _KNOWN_ENV_BIN_DIRS:
            candidate_path = bin_dir / name
            if candidate_path.is_file():
                return candidate_path
    #
    # DD-211: scoped to vina. This fallback names two real vina install
    # locations on this machine, but it was unconditional on
    # `candidates`, so EVERY `real_*_bin` fixture fell through to it --
    # `real_gmx_bin` on a machine with no GROMACS returned the vina
    # executable, and `test_execution_preferences.py` then parsed
    # `vina --version` looking for a GROMACS "GPU support:" line.
    #
    # The loud failure was the lucky case. These fixtures exist to
    # implement "returns a falsy value if absent, consumer does
    # `pytest.skip`", and an unconditional fallback breaks that contract
    # in the one direction nothing detects: a test that should have
    # SKIPPED instead runs against the WRONG TOOL, and one with loose
    # enough assertions passes while measuring something other than what
    # it names.
    #
    if "vina" in candidates:
        for path in (Path.home() / "E7" / "vina", Path.home() / "dock" / "vina"):
            if path.is_file():
                return path
    return None


@pytest.fixture
def real_vina_bin() -> Path | None:
    return _find_binary("vina")


@pytest.fixture
def real_smina_bin() -> Path | None:
    return _find_binary("smina")


@pytest.fixture
def real_autodock4_bin() -> Path | None:
    return _find_binary("autodock4")


@pytest.fixture
def real_autogrid4_bin() -> Path | None:
    return _find_binary("autogrid4")


@pytest.fixture
def real_rbcavity_bin() -> Path | None:
    return _find_binary("rbcavity")


@pytest.fixture
def real_rbdock_bin() -> Path | None:
    return _find_binary("rbdock")


@pytest.fixture
def real_obabel_bin() -> Path | None:
    return _find_binary("obabel")


@pytest.fixture
def real_acpype_bin() -> Path | None:
    return _find_binary("acpype")


@pytest.fixture
def real_cgenff_ff_dir() -> Path | None:
    """
    The real, untracked CHARMM36+CGenFF 5.0 GROMACS force-field port
    (DD-064C) -- same status as the untracked binaries this file
    already resolves: real project data, not committed to the repo
    (18MB, a `charmm2gmx`-built port, not Dock2MD's own artifact).
    """

    candidate = REPO_ROOT / "charmm36-feb2026_cgenff-5.0.ff"
    return candidate if (candidate / "forcefield.itp").exists() else None


@pytest.fixture
def real_cgenff_charmm2gmx_script() -> Path | None:
    """
    The real, actively-maintained `Lemkul-Lab/cgenff_charmm2gmx`
    per-ligand `.str` -> GROMACS `.itp` converter (DD-064C/DD-064D) --
    a genuinely separate tool from `charmm2gmx` (which built the FF
    port above and explicitly does not do this job itself). Untracked
    at the repo root, same status as the FF port.
    """

    candidate = REPO_ROOT / "cgenff_charmm2gmx" / "cgenff_charmm2gmx.py"
    return candidate if candidate.exists() else None


@pytest.fixture
def real_gmx_bin() -> Path | None:
    return _find_binary("gmx")


@pytest.fixture
def real_openff_available() -> bool:
    """
    DD-081: `openff.toolkit`/`openff.interchange` are real Python
    imports, not PATH-resolved binaries -- `real_*_bin`'s own
    `_find_binary` pattern does not apply. Mirrors the same "returns a
    falsy value if absent, consumer does `if not fixture:
    pytest.skip(...)`" contract every other `real_*` fixture in this
    file already follows.
    """

    try:
        import openff.interchange  # noqa: F401
        import openff.toolkit  # noqa: F401
    except ImportError:
        return False
    return True


@pytest.fixture
def real_receptor_pdb() -> Path | None:
    """
    A real, clean, protein-only receptor (542 residues, chain A, 0
    HETATM -- already suitable for `gmx pdb2gmx` directly). Untracked
    at the repo root (real project data, same status as the CGenFF
    force-field port and script above).
    """

    candidate = REPO_ROOT / "Final_receptor.pdb"
    return candidate if candidate.exists() else None


@pytest.fixture
def real_docked_complex_pdb() -> Path | None:
    """
    A real receptor+ligand docked complex (donepezil/CID 3152, 57
    real HETATM 'LIG' atoms, same receptor as `real_receptor_pdb`) --
    DD-065's real coordinate-injection test input. Explicitly
    gitignored at the repo root (`.gitignore`: `/test_md_3152/`), same
    "real, untracked project data" status as everything else this file
    already resolves gracefully.
    """

    candidate = REPO_ROOT / "test_md_3152" / "3152_pose1_complex.pdb"
    return candidate if candidate.exists() else None


@pytest.fixture
def real_donepezil_cgenff_files() -> dict[str, Path] | None:
    """
    The real donepezil (PubChem CID 3152 -- confirmed identical
    skeleton/formula, DD-064C) `.str`/`.mol2`/`.err` files, obtained by
    the project owner from the real CGenFF web app under an academic
    license. Untracked at the repo root (real, externally-licensed
    CGenFF output; not committed, same status as the FF port and
    `cgenff_charmm2gmx` above -- this is genuinely externally-obtained
    data, not something Dock2MD generated or owns the right to
    redistribute as its own fixture).
    """

    raw_dir = REPO_ROOT / "donapezil_Raw"
    str_path = raw_dir / "donapezil_Raw.str"
    mol2_path = raw_dir / "donapezil_Raw.mol2"
    err_path = raw_dir / "donapezil_Raw.err"
    if not (str_path.exists() and mol2_path.exists()):
        return None
    return {"str_path": str_path, "mol2_path": mol2_path, "err_path": err_path}


@pytest.fixture
def real_charmm_gui_project_dir() -> Path | None:
    """
    A real CHARMM-GUI "PDB Reader & Manipulator" + "Ligand Reader &
    Modeler" job directory (ligand PubChem CID 3152 -- the same real
    compound `real_donepezil_cgenff_files` uses), DD-090's own real
    evidence fixture, reused here for DD-099's GROMACS extension.
    Untracked at the repo root (real CHARMM-GUI output, same
    externally-obtained status as the CGenFF files above).
    """

    candidate = REPO_ROOT / "charmm-gui" / "charmm-gui-8471736604"
    return candidate if (candidate / "step1_pdbreader.pdb").exists() else None


@pytest.fixture
def real_charmm_gui_fresh_resname_ligand_dir() -> Path | None:
    """
    DD-117's own real regression evidence: a genuinely fresh CHARMM-GUI
    "PDB Reader & Manipulator" + "Ligand Reader & Modeler" job for
    VAL-007 (3HTB + JZ4), acquired 2026-07-30 -- unlike
    `real_charmm_gui_project_dir` above, this job's ligand directory is
    named after the real ligand resname (`jz4/jz4.rtf`), not the
    literal `lig/lig.rtf` DD-090 was originally built and tested
    against. Untracked at the repo root, same externally-obtained
    status as the other real CHARMM-GUI fixture.
    """

    candidate = REPO_ROOT / "3HTB_charmm-gui" / "charmm-gui-8539542692"
    return candidate if (candidate / "step1_pdbreader.pdb").exists() else None


@pytest.fixture
def real_gnina_bin() -> Path | None:
    """
    Real GNINA binary, if present -- deliberately NOT bundled with
    Dock2MD or this repo (a real, ~300MB-2GB third-party binary; see
    EV-RUN-009). Only v1.1 (not the current v1.3.3, CUDA-linked-only)
    is confirmed to run without a GPU -- resolved directly from the
    real, real-world, outside-the-repo location this checkpoint's own
    investigation downloaded it to, if present; otherwise None (tests
    depending on this fixture skip cleanly).
    """

    candidate = Path.home() / "gnina_bin" / "gnina.v1.1"
    if candidate.is_file():
        return candidate
    return _find_binary("gnina")


@pytest.fixture
def cid3152_docking_box():
    """
    The real docking-box center used throughout this checkpoint's
    real-execution validation -- the centroid of CID 3152's own real
    docked-pose heavy-atom coordinates in `cid3152_docking.pdbqt`
    (same real receptor/ligand pair every prior real engine checkpoint
    used), 20x20x20 Angstrom, matching the box size convention used
    for the real `Final.pdbqt`/table-derived Vina validation in the
    docking-execution input/preparation audit (EV-PREP-010).
    """

    from dock2md.docking_runner import DockingBox

    return DockingBox(
        center=(-13.856281746031746, -43.586503968253965, 27.946428571428573),
        size=(20.0, 20.0, 20.0),
    )
