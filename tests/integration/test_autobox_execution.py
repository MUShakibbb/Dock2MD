"""
test_autobox_execution.py

Real per-engine execution re-verification with reference-ligand
autobox mode (DD-048), plus a real numeric comparison against Smina's
`--autobox_ligand`/`--autobox_add` and Meeko's `--box_enveloping`
(EV-BOX-002). All tests skip cleanly when their required real binary
is unavailable.
"""

from __future__ import annotations

import shutil
import subprocess
from pathlib import Path

import pytest

from dock2md.docking_runner import external_engine_env
from dock2md.ligand_preparer import LigandCandidate
from dock2md.reference_box import compute_reference_autobox
from dock2md.run_engine import RunEngine
from dock2md.utils import RunConfig
import dock2md.run_engine as run_engine_module

# DD-086: real docking-execution (vina/smina/gnina/autodock4)
# tests -- real wall time, excluded from the fast, every-push CI job.
pytestmark = pytest.mark.slow

FIXTURES_DIR = Path(__file__).parent.parent / "fixtures"


@pytest.fixture
def cid3152_receptor_pdbqt() -> Path:
    return FIXTURES_DIR / "cid3152" / "receptor.pdbqt"


@pytest.fixture
def cid3152_receptor_pdb() -> Path:
    return FIXTURES_DIR / "cid3152" / "receptor.pdb"


@pytest.fixture
def cid3152_reference_sdf() -> Path:
    return FIXTURES_DIR / "cid3152" / "cid3152_ligand.sdf"


def _single_candidate(identifier: str, smiles: str = "CCO"):
    def _fake(*args, **kwargs):
        return [LigandCandidate(
            identifier=identifier, id_source="synthetic_row_index",
            original_format="smiles", smiles=smiles,
        )]
    return _fake


# ==========================================================
# Real numeric comparison: Meeko --box_enveloping (deterministic, exact)
# ==========================================================


def test_real_meeko_box_enveloping_matches_implementation(tmp_path, cid3152_reference_sdf, cid3152_receptor_pdb):
    if shutil.which("mk_prepare_receptor.py") is None:
        pytest.skip("meeko not available")

    result = subprocess.run(
        [
            "mk_prepare_receptor.py", "--read_pdb", str(cid3152_receptor_pdb),
            "-o", str(tmp_path / "receptor"), "-p", "-v",
            "--box_enveloping", str(cid3152_reference_sdf), "--padding", "4.0",
        ],
        capture_output=True, text=True,
    )
    assert result.returncode == 0, result.stderr
    box_txt = (tmp_path / "receptor.box.txt").read_text()

    real_values = {}
    for line in box_txt.splitlines():
        key, value = line.split("=")
        real_values[key.strip()] = float(value.strip())

    box = compute_reference_autobox(cid3152_reference_sdf, padding=4.0)

    assert box.center[0] == pytest.approx(real_values["center_x"], abs=0.01)
    assert box.center[1] == pytest.approx(real_values["center_y"], abs=0.01)
    assert box.center[2] == pytest.approx(real_values["center_z"], abs=0.01)
    assert box.size[0] == pytest.approx(real_values["size_x"], abs=0.01)
    assert box.size[1] == pytest.approx(real_values["size_y"], abs=0.01)
    assert box.size[2] == pytest.approx(real_values["size_z"], abs=0.01)


# ==========================================================
# Real numeric comparison: Smina --autobox_ligand (statistical,
# via --randomize_only ROOT-atom sampling -- Smina does not print its
# computed box directly; see EV-BOX-002 for the full method writeup).
# ==========================================================


def test_real_smina_autobox_ligand_consistent_with_implementation(
    tmp_path, real_smina_bin, cid3152_reference_sdf, cid3152_receptor_pdbqt,
):
    if real_smina_bin is None:
        pytest.skip("real smina binary not available")

    n_trials = 40
    root_xs, root_ys, root_zs = [], [], []
    for seed in range(1, n_trials + 1):
        out_path = tmp_path / f"r{seed}.pdbqt"
        subprocess.run(
            [
                str(real_smina_bin),
                "--receptor", str(cid3152_receptor_pdbqt),
                "--ligand", str(cid3152_reference_sdf),
                "--autobox_ligand", str(cid3152_reference_sdf),
                "--autobox_add", "4.0",
                "--randomize_only", "--seed", str(seed),
                "--out", str(out_path),
            ],
            capture_output=True, text=True, check=True,
            # smina bundles its own Open Babel; an earlier test's
            # `import openbabel` leaves BABEL_LIBDIR pointing at this env's
            # 3.x plugins and smina segfaults on them (issue #172).
            env=external_engine_env(),
        )
        lines = out_path.read_text().splitlines()
        atom_lines = [l for l in lines if l.startswith(("ATOM", "HETATM"))]
        if not atom_lines:
            continue
        x = float(atom_lines[0][30:38])
        y = float(atom_lines[0][38:46])
        z = float(atom_lines[0][46:54])
        root_xs.append(x)
        root_ys.append(y)
        root_zs.append(z)

    box = compute_reference_autobox(cid3152_reference_sdf, padding=4.0)
    half = tuple(s / 2 for s in box.size)
    bounds = [
        (box.center[i] - half[i], box.center[i] + half[i]) for i in range(3)
    ]

    #
    # Real observed ROOT-atom positions across many random placements
    # must fall ENTIRELY within our computed box bounds (smina places
    # the whole rigid ligand within its own internally-computed box;
    # finite-sample min/max will always be a strict subset of the true
    # bounds, never exceed them, if the two boxes genuinely agree).
    #
    for values, (lo, hi) in zip((root_xs, root_ys, root_zs), bounds):
        assert min(values) >= lo - 0.5  # small numerical margin
        assert max(values) <= hi + 0.5


# ==========================================================
# Real per-engine execution with autobox (Vina/Smina/GNINA/AutoDock4/rDock)
# ==========================================================


def test_real_vina_autobox_execution(
    tmp_path, real_vina_bin, cid3152_receptor_pdbqt, cid3152_positioned_reference, monkeypatch,
):
    if real_vina_bin is None:
        pytest.skip("real vina binary not available")

    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", _single_candidate("autobox_vina"))
    config = RunConfig(
        receptor=cid3152_receptor_pdbqt, ligands="unused",
        csv_output=tmp_path / "interactions.csv", score_threshold=0.0,
        autobox_ligand=cid3152_positioned_reference, engine="vina", n_conformers=5,
        runner_kwargs={"vina_bin": str(real_vina_bin), "exhaustiveness": 4},
        overwrite=True,
    )
    engine = RunEngine(config)
    assert engine._box.provenance.mode == "reference_ligand"
    engine.run()

    summary = (tmp_path / "interactions.summary.csv").read_text()
    assert "autobox_vina" in summary
    assert ",failed," not in summary


def test_real_smina_autobox_execution(
    tmp_path, real_smina_bin, cid3152_receptor_pdbqt, cid3152_positioned_reference, monkeypatch,
):
    if real_smina_bin is None:
        pytest.skip("real smina binary not available")

    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", _single_candidate("autobox_smina"))
    config = RunConfig(
        receptor=cid3152_receptor_pdbqt, ligands="unused",
        csv_output=tmp_path / "interactions.csv", score_threshold=0.0,
        autobox_ligand=cid3152_positioned_reference, engine="smina", n_conformers=5,
        runner_kwargs={"smina_bin": str(real_smina_bin), "exhaustiveness": 4},
        overwrite=True,
    )
    RunEngine(config).run()
    summary = (tmp_path / "interactions.summary.csv").read_text()
    assert "autobox_smina" in summary
    assert ",failed," not in summary


def test_real_gnina_autobox_execution(
    tmp_path, real_gnina_bin, cid3152_receptor_pdbqt, cid3152_positioned_reference, monkeypatch,
):
    if real_gnina_bin is None:
        pytest.skip("real GNINA binary not available")

    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", _single_candidate("autobox_gnina"))
    config = RunConfig(
        receptor=cid3152_receptor_pdbqt, ligands="unused",
        csv_output=tmp_path / "interactions.csv", score_threshold=-100.0,
        autobox_ligand=cid3152_positioned_reference, engine="gnina", n_conformers=5,
        runner_kwargs={"gnina_bin": str(real_gnina_bin), "exhaustiveness": 4},
        overwrite=True,
    )
    RunEngine(config).run()
    summary = (tmp_path / "interactions.summary.csv").read_text()
    assert "autobox_gnina" in summary
    assert ",failed," not in summary


def test_real_autodock4_autobox_execution(
    tmp_path, real_autodock4_bin, real_autogrid4_bin, cid3152_receptor_pdb, cid3152_positioned_reference, monkeypatch,
):
    if real_autodock4_bin is None or real_autogrid4_bin is None:
        pytest.skip("real autodock4/autogrid4 binaries not available")

    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", _single_candidate("autobox_ad4"))
    config = RunConfig(
        receptor=cid3152_receptor_pdb, ligands="unused",
        csv_output=tmp_path / "interactions.csv", score_threshold=100.0,
        autobox_ligand=cid3152_positioned_reference, engine="autodock4", n_conformers=5,
        runner_kwargs={
            "autodock4_bin": str(real_autodock4_bin), "autogrid4_bin": str(real_autogrid4_bin),
            "ga_run": 2, "ga_num_evals": 100_000,
        },
        overwrite=True,
    )
    RunEngine(config).run()
    summary = (tmp_path / "interactions.summary.csv").read_text()
    assert "autobox_ad4" in summary
    #
    # The real bug this checkpoint found and fixed: AutoDock4's grid
    # maps live in a SEPARATE receptor workspace from each ligand's
    # own workspace -- confirm the fix holds (no "can't find or open"
    # failure).
    #
    assert "can't find or open" not in summary
    assert ",failed," not in summary


def test_real_rdock_native_site_mapper_autobox_execution(
    tmp_path, real_rbcavity_bin, real_rbdock_bin, real_obabel_bin, monkeypatch,
):
    if real_rbcavity_bin is None or real_rbdock_bin is None or real_obabel_bin is None:
        pytest.skip("real rbcavity/rbdock/obabel binaries not available")

    from dock2md.docking_engine_adapter import get_engine_adapter
    from dock2md.models import DockingUnit
    from dock2md.rdock_runner import RDockRunner
    from dock2md.ligand_preparer import LigandPreparer

    reference = FIXTURES_DIR / "rdock" / "1YET_reference_ligand.sd"
    box = compute_reference_autobox(reference, padding=4.0)
    assert box.provenance.mode == "reference_ligand"

    runner = RDockRunner(
        rbcavity_bin=str(real_rbcavity_bin), rbdock_bin=str(real_rbdock_bin),
        obabel_bin=str(real_obabel_bin), n_runs=3,
    )
    # Separate receptor and ligand folders, as the real pipeline uses (F-30).
    receptor_ws, ligand_ws = tmp_path / "receptor_ws", tmp_path / "ligand_ws"
    receptor_ws.mkdir()
    ligand_ws.mkdir()
    receptor = runner.prepare_receptor(FIXTURES_DIR / "rdock" / "1YET_receptor.pdb", receptor_ws, box)
    #
    # The real, evidence-backed native mechanism -- NOT converted back
    # to RbtSphereSiteMapper.
    #
    assert receptor.site_mapper == "RbtLigandSiteMapper"

    prepared = LigandPreparer(n_conformers=5).prepare(LigandCandidate(
        identifier="native_autobox", id_source="synthetic_row_index",
        original_format="smiles", smiles="CCO",
    ))
    ligand_path = runner.prepare_ligand(prepared, ligand_ws)
    raw_output = runner.execute(receptor, ligand_path, box, ligand_ws)
    assert raw_output.exists()

    adapter = get_engine_adapter("rdock")
    records, failures = adapter.scan_scores([DockingUnit(path=raw_output)])
    assert not failures
    assert len(records) == 3


def test_rdock_explicit_box_still_uses_sphere_site_mapper_unchanged(
    tmp_path, real_rbcavity_bin, real_rbdock_bin, real_obabel_bin,
):
    """Zero regression: explicit-box mode is completely untouched by DD-048."""

    if real_rbcavity_bin is None or real_rbdock_bin is None or real_obabel_bin is None:
        pytest.skip("real rbcavity/rbdock/obabel binaries not available")

    from dock2md.docking_runner import DockingBox
    from dock2md.rdock_runner import RDockRunner

    box = DockingBox(center=(34.477225, 7.817525, 24.367625), size=(20.0, 20.0, 20.0))
    assert box.provenance is None

    runner = RDockRunner(
        rbcavity_bin=str(real_rbcavity_bin), rbdock_bin=str(real_rbdock_bin),
        obabel_bin=str(real_obabel_bin), n_runs=3,
    )
    receptor = runner.prepare_receptor(FIXTURES_DIR / "rdock" / "1YET_receptor.pdb", tmp_path, box)
    assert receptor.site_mapper == "RbtSphereSiteMapper"
