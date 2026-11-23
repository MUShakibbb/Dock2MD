"""
test_protocol_v2_real_execution.py

Real, end-to-end proof that Protocol v2 (DD-151/DD-157) actually works
through the REAL public entry point -- `python -m dock2md md run ...`,
exactly mirroring `test_md_cli_contract.py`'s own established style
for v1. This is the exact boundary the DD-151 campaign's first real
run found broken three separate times before any of the existing test
suite caught it:

  1. `GROMACSSimulationBackend` (the DD-079 adapter the real CLI
     dispatch path actually uses) never got a `run_all_stages_v2`
     method -- every existing v2 test called `SimulationEngine`
     directly, never through `md_run_orchestrator.py` ->
     `_build_simulation_backend()` -> the adapter, so nothing exercised
     the real dispatch call site itself (11b9bbe).
  2. `generate_posres_ligand()`'s real `gmx make_ndx`/`genrestr`
     subprocess sequence was deliberately left untested (see
     `test_restraint_generation.py`'s own docstring) -- a real
     `grompp` pass is the only thing that can catch atom-numbering
     defects in a `#include`d moleculetype-scoped restraint file
     (caa34da).
  3. The same real `grompp` pass is the only thing that can catch a
     missing `-r` flag, which GROMACS accepts as a CLI argument with
     no way to validate its absence from Python before invoking it
     (caa34da).

None of those three would have been caught by a test that stops at
`SimulationEngine.run_all_stages_v2` in isolation, or that mocks
`subprocess` -- this file goes all the way through the real CLI
subprocess, the real adapter, real restraint generation, real
`grompp`, and a real (short) `mdrun` for every one of v2's eight
stage/window invocations.

Stage durations are deliberately short (`protocol.v2.*_length_ps`,
`protocol.production_length_ns` -- all real, documented, existing
config keys, the same mechanism `test_execution_policy_grompp.py`'s
`_PROTOCOL` dict already uses for v1's `nvt_length_ps`/`npt_length_ps`).
Purely a test-speed choice now (full DD-157 default lengths --
solvent_relax alone is 250 ps -- would make this test minutes-to-hours
slower for no additional wiring coverage): `solvent_relax` originally
needed to stay under ~0.46 ps here specifically to avoid a real LINCS
instability under the ORIGINAL `gen-vel = no` cold-start recipe
(DD-151's campaign, diagnosed 2026-08-10). The DD-157 amendment
(`solvent_relax` now generates initial velocities, same date -- see
`docs/DESIGN_DECISIONS.md`) fixed that at the shipped-default level;
full-duration stability itself was independently confirmed by real
250 ps diagnostics on both VAL-002 (the system that originally failed)
and VAL-005 (a chemically/topologically distinct system that was
already stable), never by widening this wiring test. This file still
tests WIRING (does the real path execute correctly end to end), not
STABILITY -- those remain deliberately different questions with
different evidence, so there is no need to widen these durations for
either purpose.

Skipped automatically if `gmx`/`acpype` aren't on PATH, exactly like
every other real-binary integration test in this project.
"""

from __future__ import annotations

import json
import shutil
import subprocess
import sys

import pytest
import yaml

pytestmark = pytest.mark.slow


def _run_cli(repo_root, args: list[str], cwd=None) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, "-m", "dock2md", *args],
        cwd=cwd or repo_root, capture_output=True, text=True,
    )


def _skip_unless_real_gromacs_stack(real_gmx_bin, real_acpype_bin):
    if real_gmx_bin is None:
        pytest.skip("real gmx binary not available")
    if real_acpype_bin is None:
        pytest.skip("real acpype binary not available")


_V2_STAGES = (
    "minimize", "solvent_relax", "thermalize", "density_relax",
    "restraint_release_w1", "restraint_release_w2", "restraint_release_w3",
    "production_v2",
)


def test_md_run_real_protocol_v2_end_to_end(repo_root, real_gmx_bin, real_acpype_bin, tmp_path):
    """
    Same bundled system `test_md_run_real_gaff2_example_end_to_end`
    uses for v1 (VAL-002 / 3HTB / JZ4, GAFF2/ACPYPE) -- direct,
    deliberate reuse so a v1/v2 comparison on this exact system is
    already proven to work through the real CLI on both sides, not
    just in the DD-151 campaign's own hand-generated configs.
    """

    _skip_unless_real_gromacs_stack(real_gmx_bin, real_acpype_bin)

    src = repo_root / "examples" / "protein-ligand-basic"
    dst = tmp_path / "protein-ligand-basic"
    shutil.copytree(src, dst, ignore=shutil.ignore_patterns("run_output"))

    base_config = yaml.safe_load((dst / "amber" / "project.yaml").read_text())
    v2_config = dict(base_config)
    v2_config["protocol"] = {
        **base_config["protocol"],
        "version": "v2",
        # Deliberately short -- see module docstring. Never widen
        # solvent_relax_length_ps without first confirming the DD-157
        # amendment (gen-vel fix) has landed.
        "production_length_ns": 0.005,
        "v2": {
            "solvent_relax_length_ps": 0.05,
            "thermalize_length_ps": 0.1,
            "density_relax_length_ps": 0.1,
            "restraint_release_window_ps": 0.1,
        },
    }
    v2_config["output"] = {"workspace": "run_output_v2"}
    config_path = dst / "amber" / "project_v2.yaml"
    config_path.write_text(yaml.safe_dump(v2_config, sort_keys=False, default_flow_style=False))

    result = _run_cli(repo_root, ["md", "run", "project_v2.yaml", "--nt", "8"], cwd=dst / "amber")
    assert result.returncode == 0, result.stdout[-4000:] + "\n" + result.stderr[-4000:]

    workspace = dst / "amber" / "run_output_v2"
    manifest_path = workspace / "run_manifest.json"
    assert manifest_path.exists()
    manifest = json.loads(manifest_path.read_text())
    assert manifest["command"] == "md_run"

    md_stage = manifest["md_stage"]
    # DD-153: protocol version lives in the type -- this field's mere
    # presence with value "v2" is what distinguishes a v2 manifest from
    # a v1 one; the real regression this whole file exists to prevent
    # would have shown "v1"-shaped output (or crashed before writing
    # any manifest at all) if the backend dispatch defect were still
    # present.
    assert md_stage["protocol_version"] == "v2"
    assert md_stage["stage_status"] == {stage: "completed" for stage in _V2_STAGES}

    # Real restraint generation ran (bug 2/3's exact failure surface):
    # every non-production stage carries a non-empty `define`, and the
    # ligand's own restraint was applied wherever DD-157 says it should
    # be (every stage except production_v2).
    define_per_stage = md_stage["define_per_stage"]
    for stage in _V2_STAGES:
        if stage == "production_v2":
            assert define_per_stage[stage] == ""
        else:
            assert "-DPOSRES" in define_per_stage[stage]
            assert "-DPOSRES_LIG" in define_per_stage[stage]

    restraint_k = md_stage["restraint_k_per_stage"]
    assert restraint_k["minimize"] == pytest.approx(4000.0)
    assert restraint_k["restraint_release_w3"] == pytest.approx(0.0)

    assert md_stage["posres_lig"] is True

    sim_dir = workspace / "sim"
    assert (sim_dir / "posre.itp").exists()
    assert (sim_dir / "posre_Ligand.itp").exists()
    posres_lig_text = (sim_dir / "posre_Ligand.itp").read_text()
    assert "[ position_restraints ]" in posres_lig_text
    # Real DD-151 campaign defect (caa34da): a broken extraction wrote
    # global complex atom indices (thousands) into this file instead of
    # indices local to the ligand's own moleculetype (here, small:
    # JZ4 has 10 heavy atoms). A regression would fail grompp long
    # before this assertion runs, but pin the actual index range too.
    restrained_indices = [
        int(line.split()[0])
        for line in posres_lig_text.splitlines()
        if line.strip()[:1].isdigit()
    ]
    assert restrained_indices, "posre_Ligand.itp has no restraint rows"
    assert max(restrained_indices) <= 22  # JZ4's total atom count

    # DD-157 amendment (2026-08-10): the real, real-CLI-generated
    # solvent_relax.mdp must carry gen-vel=yes -- not just the
    # pure-Python resolve_stage_settings_v2 output the unit tests check
    # (test_protocol_v2_shape.py), but what actually reached real
    # grompp for this real run.
    solvent_relax_mdp_text = (sim_dir / "solvent_relax.mdp").read_text()
    assert "gen-vel                 = yes" in solvent_relax_mdp_text
    # thermalize unaffected by the amendment (already gen-vel=yes);
    # every restrained NPT stage stays gen-vel=no (inherits velocities
    # from the prior stage), confirming the amendment's scope didn't
    # drift beyond solvent_relax through the real path either.
    thermalize_mdp_text = (sim_dir / "thermalize.mdp").read_text()
    assert "gen-vel                 = yes" in thermalize_mdp_text
    density_relax_mdp_text = (sim_dir / "density_relax.mdp").read_text()
    assert "gen-vel                 = yes" not in density_relax_mdp_text

    # DD-157 amendment: the real, real-CLI-generated density_relax.mdp
    # and restraint_release_w*.mdp must all carry refcoord-scaling=com --
    # not just the pure-Python resolve_stage_settings_v2 output the unit
    # tests check (test_protocol_v2_shape.py), but what actually reached
    # real grompp for this real run. That distinction is the whole point
    # of this assertion: the DD-157 correction exists because a stage was
    # once assumed restrained from its `define` line while the compiled
    # artifact said otherwise. solvent_relax/thermalize stay NVT-only
    # (no pcoupl yet), so they never had this line to begin with.
    assert "refcoord-scaling        = com" in density_relax_mdp_text
    for window in ("w1", "w2", "w3"):
        window_mdp_text = (sim_dir / f"restraint_release_{window}.mdp").read_text()
        assert "refcoord-scaling        = com" in window_mdp_text
    assert "refcoord-scaling" not in solvent_relax_mdp_text
    assert "refcoord-scaling" not in thermalize_mdp_text

    # DD-151's mechanistic endpoint (edr_reader.py) -- key presence
    # proves the real `gmx energy` subprocess path executed without
    # raising; a short production may or may not yield a populated
    # value (see simulation_engine.py's own try/except), so only
    # presence is asserted, not content.
    assert "density_temperature_at_production_start" in md_stage
