"""
test_dd346_water_site_real.py

DD-346 / DD-224 / DD-344: real, end-to-end GROMACS verification of the
opt-in `water_site` analysis capability from a workflow YAML file through
`load_md_workflow_config` -> `run_md_workflow` -> GROMACS EM/NVT/NPT/
production -> `prepare_water_trajectory` -> `WaterSiteAnalyzer` ->
`water_site.csv` / `report.md` / `run_manifest.json` / `PROVENANCE.md` /
`CITATION.txt`.

Nothing is mocked at the GROMACS or MDAnalysis boundary. Uses the bundled
public-domain T4 lysozyme apo receptor (`examples/protein-only-apo/
receptor.pdb`) with a compact dodecahedron box and a short real protocol
(1 ps NVT, 1 ps NPT, 2 ps production at 0.2 ps stride -> 11 frames) so the
full end-to-end run finishes in under a minute on 4 CPUs.

Also verifies, on the same completed production trajectory (without running
a second simulation), that:
- `AnalysisEngine.run(..., capabilities=frozenset({"water_site"}))` without
  `site_atoms` exercises default protein auto-anchoring (within 0.50 nm in
  frame 0), returns a populated in-memory `AnalysisResult.water_site`
  (closing DD-344's behavioral verification gap), and records MDAnalysis in
  `dependency_tracking` even when `water_site` is the only capability run.
"""

from __future__ import annotations

import csv
import json
import math
from pathlib import Path
from types import SimpleNamespace

import pytest
import yaml

from dock2md.analysis_engine import AnalysisEngine
from dock2md.dependency_tracking import get_used_dependencies, reset_dependency_tracking
from dock2md.md_run_orchestrator import run_md_workflow
from dock2md.md_workflow_config import load_md_workflow_config
from dock2md.water_analysis import DEFAULT_SITE_CUTOFF_NM, WaterSiteSeries

pytestmark = pytest.mark.slow

REPO_ROOT = Path(__file__).resolve().parents[2]
APO_RECEPTOR_PDB = REPO_ROOT / "examples" / "protein-only-apo" / "receptor.pdb"

_EXPECTED_CSV_COLUMNS = [
    "time_ps",
    "site_occupied",
    "occupant_resid",
    "occupant_distance_nm",
    "reference_present",
    "reference_distance_nm",
]


def _skip_if_missing(real_gmx_bin: Path | None) -> None:
    if real_gmx_bin is None:
        pytest.skip("real gmx binary not available")
    if not APO_RECEPTOR_PDB.exists():
        pytest.skip(f"shipped apo example receptor not found at {APO_RECEPTOR_PDB}")


def test_water_site_yaml_end_to_end_real_gromacs(tmp_path: Path, real_gmx_bin: Path | None):
    """Real YAML -> GROMACS MD -> water_site trajectory, CSV, report, manifest & default anchor."""

    _skip_if_missing(real_gmx_bin)
    mda = pytest.importorskip("MDAnalysis")
    np = pytest.importorskip("numpy")
    from MDAnalysis.lib.distances import distance_array

    workspace = tmp_path / "run_output"
    cutoff_nm = 0.45
    config_doc = {
        "system": {"mode": "apo", "identifier": "3HTB_water_site_e2e"},
        "receptor": str(APO_RECEPTOR_PDB),
        "force_field": {"family": "GAFF2"},
        "solvation": {"box": {"type": "dodecahedron", "distance_nm": 0.9}},
        "protocol": {
            "temperature_k": 300.0,
            "pressure_bar": 1.0,
            "timestep_fs": 2.0,
            "constraints": "h-bonds",
            "tcoupl": "v-rescale",
            "pcoupl": "c-rescale",
            "pcoupltype": "isotropic",
            "em_nsteps": 5000,
            "nvt_length_ps": 1.0,
            "npt_length_ps": 1.0,
            "production_length_ns": 0.002,
            "trajectory_interval_ps": 0.2,
        },
        "analysis": {
            "capabilities": ["rmsd", "water_site"],
            "water_site": {
                # `gmx genion` renumbers surviving SOL residues contiguously
                # right after the 163-residue 3HTB receptor, so resid 164 is
                # guaranteed to exist as one unique water residue.
                "reference": "resname SOL and resid 164",
                "site_atoms": "protein and resid 1 and name N CA C O",
                "cutoff_nm": cutoff_nm,
            },
        },
        "output": {"workspace": str(workspace)},
        "execution": {"resume": False, "gmx_bin": str(real_gmx_bin)},
    }
    config_path = tmp_path / "water_site.yaml"
    config_path.write_text(yaml.safe_dump(config_doc), encoding="utf-8")

    # 1. Load real YAML through the DD-346 config loader and execute full MD workflow.
    config = load_md_workflow_config(config_path)
    assert "water_site" in config.analysis_capabilities
    assert config.analysis_water_site_reference == "resname SOL and resid 164"
    assert config.analysis_water_site_atoms == "protein and resid 1 and name N CA C O"
    assert config.analysis_water_site_cutoff_nm == pytest.approx(cutoff_nm)

    reset_dependency_tracking()
    manifest = run_md_workflow(config)

    # 2. Verify real solvent-retaining companion trajectory vs solute-only trajectory.
    analysis_dir = workspace / "analysis"
    solute_gro = analysis_dir / "trajectory" / "whole.gro"
    solute_xtc = analysis_dir / "trajectory" / "whole.xtc"
    water_gro = analysis_dir / "water_trajectory" / "water_whole.gro"
    water_xtc = analysis_dir / "water_trajectory" / "water_whole.xtc"

    assert solute_gro.exists() and solute_xtc.exists()
    assert water_gro.exists() and water_xtc.exists()

    u_solute = mda.Universe(str(solute_gro), str(solute_xtc))
    u_water = mda.Universe(str(water_gro), str(water_xtc))
    assert len(u_solute.select_atoms("name OW")) == 0, (
        "standard prepared trajectory must remain solvent-stripped (DD-224)"
    )
    water_oxygens = u_water.select_atoms("name OW")
    assert len(water_oxygens) > 1000
    assert len(u_water.atoms) > len(u_solute.atoms)
    assert len(u_water.trajectory) == 11
    assert len(u_solute.trajectory) == 11

    # 3. Verify real `water_site.csv` schema, values, finiteness, and occupancy bounds.
    csv_path = analysis_dir / "water_site.csv"
    assert csv_path.exists()
    with csv_path.open("r", newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        assert reader.fieldnames == _EXPECTED_CSV_COLUMNS
        rows = list(reader)

    assert len(rows) == 11
    times: list[float] = []
    occupied_flags: list[int] = []
    ref_flags: list[int] = []
    for row in rows:
        t_ps = float(row["time_ps"])
        occ = int(row["site_occupied"])
        ref = int(row["reference_present"])
        occ_dist = float(row["occupant_distance_nm"])
        ref_dist = float(row["reference_distance_nm"])

        assert math.isfinite(t_ps) and t_ps >= 0.0
        assert occ in (0, 1)
        assert ref in (0, 1)
        assert math.isfinite(occ_dist) and occ_dist >= 0.0
        assert math.isfinite(ref_dist) and ref_dist >= 0.0

        if occ == 1:
            assert row["occupant_resid"] != ""
            assert int(row["occupant_resid"]) >= 164
            assert occ_dist <= cutoff_nm + 1e-4
        else:
            assert row["occupant_resid"] == ""
            assert occ_dist >= cutoff_nm - 1e-4

        if ref == 1:
            assert ref_dist <= cutoff_nm + 1e-4
        else:
            assert ref_dist >= cutoff_nm - 1e-4

        times.append(t_ps)
        occupied_flags.append(occ)
        ref_flags.append(ref)

    assert times == sorted(times)
    assert times[0] == pytest.approx(0.0, abs=1e-4)
    assert times[-1] == pytest.approx(2.0, abs=1e-4)

    occ_fraction = sum(occupied_flags) / len(occupied_flags)
    ref_fraction = sum(ref_flags) / len(ref_flags)
    assert math.isfinite(occ_fraction) and 0.0 <= occ_fraction <= 1.0
    assert math.isfinite(ref_fraction) and 0.0 <= ref_fraction <= 1.0

    # 4. Verify `report.md` includes both summary bullet and Structured Water Site section.
    report_path = analysis_dir / "report.md"
    assert report_path.exists()
    report_text = report_path.read_text(encoding="utf-8")
    assert "## Summary" in report_text
    assert "## Structured Water Site (DD-224)" in report_text
    assert "4 anchor atom(s)" in report_text
    assert f"{cutoff_nm:.3f} nm" in report_text
    assert "n=11 frames" in report_text
    assert f"{occ_fraction * 100:.1f}%" in report_text
    assert f"{ref_fraction * 100:.1f}%" in report_text

    # 5. Verify manifest, ledger, and provenance artifacts.
    manifest_path = workspace / "run_manifest.json"
    provenance_path = workspace / "PROVENANCE.md"
    citation_path = workspace / "CITATION.txt"
    ledger_path = workspace / "md.ledger.csv"

    for artifact in (manifest_path, provenance_path, citation_path, ledger_path):
        assert artifact.exists() and artifact.stat().st_size > 0

    payload = json.loads(manifest_path.read_text(encoding="utf-8"))
    assert payload["command"] == "md_run"
    assert payload["md_stage"]["stage_status"] == {
        "em": "completed",
        "nvt": "completed",
        "npt": "completed",
        "production": "completed",
    }
    assert payload["md_stage"]["gromacs_version"] not in (None, "", "unknown")
    assert payload["md_stage"]["system_composition"]["water_molecules"] > 1000
    assert "mdanalysis" in payload["provenance"]["dependency_versions"]
    assert manifest.md_stage is not None

    provenance_text = provenance_path.read_text(encoding="utf-8")
    citation_text = citation_path.read_text(encoding="utf-8")
    assert "## Molecular Dynamics" in provenance_text
    assert "GROMACS" in citation_text
    assert "MDAnalysis" in citation_text

    # 6. Reuse the SAME completed production trajectory (~1s, no second MD run) to verify:
    #    - default protein auto-anchoring (`site_atoms` omitted -> within 0.50 nm in frame 0),
    #    - populated in-memory `AnalysisResult.water_site` (DD-344),
    #    - standalone `water_site` records MDAnalysis usage (DD-172/DD-173).
    u_water.trajectory[0]
    prot_heavy = u_water.select_atoms("protein and not name H*")
    min_dists = distance_array(water_oxygens.positions, prot_heavy.positions).min(axis=1)
    nearest_water = water_oxygens[int(np.argmin(min_dists))]
    assert float(min_dists.min()) < 5.0  # < 0.50 nm so default anchor succeeds

    prepared_stub = SimpleNamespace(
        has_ligand=False,
        provenance=SimpleNamespace(receptor_source_path=APO_RECEPTOR_PDB),
    )
    sim_run_stub = SimpleNamespace(
        stage_status={"production": "completed"},
        authoritative_state=SimpleNamespace(coordinate_path=workspace / "sim" / "production.gro"),
    )

    reset_dependency_tracking()
    standalone_dir = tmp_path / "analysis_water_only"
    standalone_result = AnalysisEngine(gmx_bin=str(real_gmx_bin), timeout=300.0).run(
        prepared_stub,
        sim_run_stub,
        standalone_dir,
        identifier="3HTB_water_only",
        capabilities=frozenset({"water_site"}),
        water_site_reference=f"resname {nearest_water.resname} and resid {int(nearest_water.resid)}",
    )

    assert isinstance(standalone_result.water_site, WaterSiteSeries)
    ws = standalone_result.water_site
    assert ws.anchor_atom_count > 0
    assert ws.cutoff_nm == pytest.approx(DEFAULT_SITE_CUTOFF_NM)
    assert len(ws.times_ps) == 11
    assert math.isfinite(ws.site_occupancy_fraction) and 0.0 <= ws.site_occupancy_fraction <= 1.0
    assert math.isfinite(ws.reference_retention_fraction) and 0.0 <= ws.reference_retention_fraction <= 1.0
    assert ws.distinct_occupants >= 1
    assert (standalone_dir / "water_site.csv").exists()
    assert "mdanalysis" in get_used_dependencies()
