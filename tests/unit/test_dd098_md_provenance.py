"""
test_dd098_md_provenance.py

DD-098: `PROVENANCE.md`/`CITATION.txt` generalized from DD-062B's
docking-only `run` wiring to also cover `dock2md md run`.
Real `md_stage` data is loaded from this project's own committed,
real-GROMACS-run example manifests (`examples/protein-ligand-basic/
amber/run_output/run_manifest.json`, `examples/protein-only-apo/
run_output/run_manifest.json`) rather than fabricated -- these are the
same real outputs `feedback_md_run_reuse_vs_smoke_test` says to reuse,
not re-run, for exactly this kind of test.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from dock2md.md_run_orchestrator import _md_system_description
from dock2md.md_workflow_config import MDWorkflowConfig
from dock2md.publication_provenance import write_citation_file, write_provenance_markdown
from dock2md.run_manifest import MDStageDetail, RunManifest, RunProvenanceDetail, RunStageDetail

REPO_ROOT = Path(__file__).parent.parent.parent
COMPLEX_MANIFEST = (
    REPO_ROOT / "examples" / "protein-ligand-basic" / "amber" / "run_output" / "run_manifest.json"
)
APO_MANIFEST = REPO_ROOT / "examples" / "protein-only-apo" / "run_output" / "run_manifest.json"


def _load_real_md_manifest(path: Path) -> RunManifest:
    """
    Loads a real, committed run_manifest.json and adds `dock2md_version`/
    `provenance` synthetically -- both fields are genuinely absent from
    these pre-DD-098 fixture files (confirmed by inspection: this run
    predates the fix that wires `capture_run_provenance()` into
    `run_md_workflow`), so a fresh test manifest is built the same way
    `_sample_manifest()` already does in test_dd062b_publication_provenance.py
    (real md_stage data + a synthetic wrapper), not a live MD run.
    """

    payload = json.loads(path.read_text())
    manifest = RunManifest.from_dict(payload)
    manifest.dock2md_version = "0.1.0"
    manifest.provenance = RunProvenanceDetail(
        python_version="3.12.0", platform="TestOS", machine="x86_64", cpu_count=8,
        dependency_versions={"rdkit": "2025.9.5", "mdanalysis": "2.10.0"},
        command_line="dock2md md run config.yaml", working_directory="/home/user/project",
    )
    return manifest


@pytest.fixture(scope="module")
def complex_manifest() -> RunManifest:
    if not COMPLEX_MANIFEST.exists():
        pytest.skip(f"Real example manifest not present: {COMPLEX_MANIFEST}")
    return _load_real_md_manifest(COMPLEX_MANIFEST)


@pytest.fixture(scope="module")
def apo_manifest() -> RunManifest:
    if not APO_MANIFEST.exists():
        pytest.skip(f"Real example manifest not present: {APO_MANIFEST}")
    return _load_real_md_manifest(APO_MANIFEST)


# ==========================================================
# write_citation_file: MD engine listed
# ==========================================================


def test_citation_file_lists_gromacs_for_md_run(complex_manifest, tmp_path):
    path = tmp_path / "CITATION.txt"
    write_citation_file(path, complex_manifest)
    text = path.read_text()

    assert "GROMACS" in text
    assert "gromacs.org" in text
    assert "RDKit 2025.9.5" in text


def test_citation_file_gromacs_version_included_when_known(complex_manifest, tmp_path):
    path = tmp_path / "CITATION.txt"
    write_citation_file(path, complex_manifest)
    text = path.read_text()

    gromacs_version = complex_manifest.md_stage.gromacs_version
    assert gromacs_version
    assert f"GROMACS {gromacs_version}" in text


# ==========================================================
# write_provenance_markdown: MD-only "## Run" section
# ==========================================================


def test_provenance_markdown_md_run_section_uses_identifier_and_system(complex_manifest, tmp_path):
    path = tmp_path / "PROVENANCE.md"
    write_provenance_markdown(
        path, complex_manifest,
        identifier="jz4", system_description="complex `docked_complex.pdb`",
        citation_path=tmp_path / "CITATION.txt", run_manifest_path=tmp_path / "run_manifest.json",
    )
    text = path.read_text()

    run_section = text.split("## Run")[1].split("## Environment")[0]
    assert "Identifier: jz4" in run_section
    assert "System: complex `docked_complex.pdb`" in run_section
    assert "GROMACS" in run_section
    # Docking-only fields must never leak into an MD-only "## Run" section.
    assert "Docking engine" not in run_section
    assert "Receptor:" not in run_section
    assert "Ligands:" not in run_section


def test_provenance_markdown_md_run_omits_receptor_ligands_lines_when_not_given(complex_manifest, tmp_path):
    # Regression guard: previously `receptor`/`ligands` were required
    # positional-keyword args -- an MD-only call with neither must not
    # raise and must not fabricate placeholder "None" values.
    path = tmp_path / "PROVENANCE.md"
    write_provenance_markdown(
        path, complex_manifest,
        citation_path=tmp_path / "CITATION.txt", run_manifest_path=tmp_path / "run_manifest.json",
    )
    text = path.read_text()
    assert "Receptor: `None`" not in text
    assert "Ligands: `None`" not in text


# ==========================================================
# write_provenance_markdown: Methods summary, MD branch
# ==========================================================


def test_methods_summary_mentions_md_engine_and_force_field(complex_manifest, tmp_path):
    path = tmp_path / "PROVENANCE.md"
    write_provenance_markdown(
        path, complex_manifest,
        identifier="jz4", system_description="complex `docked_complex.pdb`",
        citation_path=tmp_path / "CITATION.txt", run_manifest_path=tmp_path / "run_manifest.json",
    )
    summary = path.read_text().split("## Methods summary")[1]

    # These committed fixtures predate DD-137, so they carry no
    # effective_mdp/system_composition and correctly take DD-140's
    # single-sentence fallback. That is the behaviour under test here;
    # the full paragraph is covered separately below.
    assert "Molecular dynamics simulations were performed with GROMACS" in summary
    assert complex_manifest.md_stage.force_field_family in summary


def test_methods_summary_includes_real_production_protocol_values(complex_manifest, tmp_path):
    """
    Verified against this project's own real, committed GROMACS output
    (0.05 ns production, 2.0 fs timestep, 300.0 K/v-rescale, 1.0 bar/
    c-rescale -- read directly from the fixture, not hardcoded here as
    an independent assumption).
    """

    production = complex_manifest.md_stage.derived_parameters["production"]["user_declared"]

    path = tmp_path / "PROVENANCE.md"
    write_provenance_markdown(
        path, complex_manifest,
        identifier="jz4", system_description="complex",
        citation_path=tmp_path / "CITATION.txt", run_manifest_path=tmp_path / "run_manifest.json",
    )
    summary = path.read_text().split("## Methods summary")[1]

    # Fixture predates DD-137, so this is the fallback sentence. The
    # VALUES are what this test protects, read from the fixture rather
    # than hardcoded.
    assert f"{production['production_length_ns']} ns of production MD" in summary
    assert f"{production['timestep_fs']} fs timestep" in summary
    assert f"{production['temperature_k']} K" in summary
    assert f"{production['tcoupl']} thermostat" in summary
    assert f"{production['pressure_bar']} bar" in summary
    assert f"{production['pcoupl']} barostat" in summary


def test_methods_summary_includes_ligand_parameterization_and_solvation(complex_manifest, tmp_path):
    lig_param = complex_manifest.md_stage.ligand_parameterization
    solvation = complex_manifest.md_stage.solvation

    path = tmp_path / "PROVENANCE.md"
    write_provenance_markdown(
        path, complex_manifest,
        identifier="jz4", system_description="complex",
        citation_path=tmp_path / "CITATION.txt", run_manifest_path=tmp_path / "run_manifest.json",
    )
    summary = path.read_text().split("## Methods summary")[1]

    assert lig_param["backend_identity"] in summary
    assert lig_param["charge_method"] in summary
    assert solvation["water_model"] in summary
    assert solvation["box_type"] in summary


def test_methods_summary_handles_apo_run_with_no_ligand_parameterization(apo_manifest, tmp_path):
    # Real apo fixture: no ligand_parameterization, no solvation --
    # must render a valid, non-crashing sentence, never a "None"/
    # placeholder value for the missing pieces.
    assert apo_manifest.md_stage.ligand_parameterization is None

    path = tmp_path / "PROVENANCE.md"
    write_provenance_markdown(
        path, apo_manifest,
        identifier="apo_receptor", system_description="`receptor.pdb` (apo, no ligand)",
        citation_path=tmp_path / "CITATION.txt", run_manifest_path=tmp_path / "run_manifest.json",
    )
    summary = path.read_text().split("## Methods summary")[1]

    assert "Molecular dynamics simulations were performed with GROMACS" in summary
    assert "None" not in summary


def test_methods_summary_handles_missing_derived_parameters_gracefully(tmp_path):
    # The OpenMM path leaves derived_parameters=None entirely (see
    # md_run_orchestrator._build_openmm_stage_detail's own docstring) --
    # must not raise, must not print a "None" production sentence.
    from dock2md.run_manifest import MDStageDetail

    manifest = RunManifest(
        command="md_run", dock2md_version="0.1.0",
        md_stage=MDStageDetail(
            # As `_build_openmm_stage_detail` writes them (DD-321): the OpenMM
            # version string in `gromacs_version`, the engine in `execution`.
            force_field_family="GAFF2", gromacs_version="openmm 8.5.2",
            execution={"engine": "openmm", "platform": "CPU"}, derived_parameters=None,
        ),
    )
    path = tmp_path / "PROVENANCE.md"
    write_provenance_markdown(
        path, manifest,
        identifier="lig", system_description="complex",
        citation_path=tmp_path / "CITATION.txt", run_manifest_path=tmp_path / "run_manifest.json",
    )
    summary = path.read_text().split("## Methods summary")[1]

    # DD-140: with nothing captured there is no paragraph to build, so
    # this falls back to the original single sentence rather than
    # emitting a paragraph with every clause missing.
    assert "Molecular dynamics simulations were performed with OpenMM" in summary
    assert "Production simulations were run for" not in summary


# ==========================================================
# Docking + MD combined manifest (not reachable via any single command
# today, but the renderer must not assume the two are mutually exclusive)
# ==========================================================


def test_methods_summary_combines_docking_and_md_sentences(complex_manifest, tmp_path):
    combined = RunManifest(
        command="run", dock2md_version="0.1.0",
        run_stage=RunStageDetail(engine="vina", engine_version="AutoDock Vina v1.2.7"),
        md_stage=complex_manifest.md_stage,
        provenance=complex_manifest.provenance,
    )
    path = tmp_path / "PROVENANCE.md"
    write_provenance_markdown(
        path, combined,
        receptor=tmp_path / "receptor.pdb", ligands="ligands.csv",
        citation_path=tmp_path / "CITATION.txt", run_manifest_path=tmp_path / "run_manifest.json",
    )
    summary = path.read_text().split("## Methods summary")[1]

    assert "Compounds were docked against the supplied receptor with AutoDock Vina" in summary
    assert "Molecular dynamics simulations were performed with GROMACS" in summary
    # The "edit this paragraph" trailer must appear exactly once, not
    # once per sentence.
    assert summary.count("edit this paragraph") == 1


# ==========================================================
# _md_system_description (md_run_orchestrator.py)
# ==========================================================


def _base_config_kwargs() -> dict:
    return dict(
        engine="gromacs", mode="complex", receptor_path=None, identifier="lig",
        docked_complex_path=None, reference_ligand_path=None, chemistry_basis=None,
        ligand_source=None, force_field_family="GAFF2", acpype_bin=None,
        cgenff_str_path=None, cgenff_mol2_path=None, cgenff_resname=None, cgenff_ff_dir=None,
        cgenff_charmm2gmx_script=None, cgenff_err_path=None, openff_offxml=None,
        protocol={}, solvation={}, analysis_capabilities=frozenset(), workspace=Path("/tmp/ws"),
        resume=False, gmx_bin=None, nt=None,
    )


def test_md_system_description_complex_only_input():
    config = MDWorkflowConfig(
        **{**_base_config_kwargs(), "docked_complex_path": Path("docked_complex.pdb")}
    )
    assert _md_system_description(config) == "complex `docked_complex.pdb`"


def test_md_system_description_apo_mode():
    config = MDWorkflowConfig(
        **{**_base_config_kwargs(), "mode": "apo", "receptor_path": Path("receptor.pdb")}
    )
    assert _md_system_description(config) == "`receptor.pdb` (apo, no ligand)"


def test_md_system_description_separate_receptor_and_ligand():
    config = MDWorkflowConfig(**{
        **_base_config_kwargs(),
        "receptor_path": Path("receptor.pdb"),
        "reference_ligand_path": Path("reference.sdf"),
    })
    assert _md_system_description(config) == "receptor `receptor.pdb` + ligand `reference.sdf`"


# ==========================================================
# DD-137: automatically captured run facts
# ==========================================================


def _provenance_text(tmp_path, md_stage) -> str:
    manifest = RunManifest()
    manifest.dock2md_version = "0.1.0"
    manifest.md_stage = md_stage
    path = tmp_path / "PROVENANCE.md"
    write_provenance_markdown(
        path, manifest,
        run_manifest_path=tmp_path / "run_manifest.json",
        citation_path=tmp_path / "CITATION.txt",
    )
    return path.read_text()


def test_system_composition_is_rendered_as_a_table(tmp_path):
    """
    The reproducibility checklists ask for system setup as a table
    specifically -- box dimensions, total atoms, waters, and salt --
    because reviewers compare systems by reading down a column.
    """

    text = _provenance_text(tmp_path, MDStageDetail(
        force_field_family="GAFF2",
        system_composition={
            "total_atoms": 51234, "box_vectors_nm": [7.5, 7.5, 7.5],
            "box_volume_nm3": 421.875, "box_is_triclinic": False,
            "water_molecules": 16794,
            "solute_molecules": {"Protein_chain_A": 1, "ligand": 1, "CL": 1},
        },
    ))
    assert "### System composition" in text
    assert "| Total atoms | 51234 |" in text
    assert "7.500 x 7.500 x 7.500 (rectangular)" in text
    assert "| Box volume (nm³) | 421.88 |" in text
    assert "| Water molecules | 16794 |" in text
    assert "| ligand | 1 |" in text


def test_effective_mdp_table_reports_defaults_dock2md_never_wrote(tmp_path):
    """
    The gap DD-137 exists to close: these values governed every run and
    appeared in no generated `.mdp`, so no Methods section written from
    Dock2MD's output could state them.
    """

    text = _provenance_text(tmp_path, MDStageDetail(
        force_field_family="CGenFF",
        effective_mdp={
            "nvt": {"rvdw": "1.2", "fourierspacing": "0.12", "pme-order": "4"},
            "production": {"rvdw": "1.2", "fourierspacing": "0.12", "pme-order": "4"},
        },
    ))
    assert "### Effective simulation parameters" in text
    assert "| Parameter | nvt | production |" in text
    assert "| `fourierspacing` | 0.12 | 0.12 |" in text


def test_effective_mdp_table_keeps_stage_specific_keys(tmp_path):
    """
    `emtol` exists only at EM and pressure coupling only from NPT on. A
    union-of-keys table must show them blank elsewhere rather than drop
    them for not being universal -- dropping is the failure mode a
    naive intersection would produce.
    """

    text = _provenance_text(tmp_path, MDStageDetail(
        force_field_family="GAFF2",
        effective_mdp={
            "em": {"integrator": "steep", "emtol": "1000.0"},
            "production": {"integrator": "md", "tau-p": "2"},
        },
    ))
    assert "| `emtol` | 1000.0 |  |" in text
    assert "| `tau-p` |  | 2 |" in text


def test_sections_are_omitted_entirely_when_nothing_was_captured(tmp_path):
    """
    An OpenMM run captures neither block today. Absent data must
    produce no heading at all, never an empty table or a placeholder
    row that reads like a measurement.
    """

    text = _provenance_text(tmp_path, MDStageDetail(force_field_family="GAFF2"))
    assert "### System composition" not in text
    assert "### Effective simulation parameters" not in text


def test_starting_structure_section_records_path_hash_and_force_field(tmp_path):
    text = _provenance_text(tmp_path, MDStageDetail(
        force_field_family="GAFF2",
        input_provenance={
            "receptor_source_path": "/data/1CIL/prepared_complex.pdb",
            "receptor_source_sha256": "a" * 64,
            "receptor_force_field": "amber14sb",
        },
    ))
    assert "### Starting structure" in text
    assert "`/data/1CIL/prepared_complex.pdb`" in text
    assert "a" * 64 in text
    assert "amber14sb" in text


def test_equilibration_production_split_is_stated_together(tmp_path):
    """
    Comms Biol item 1b asks how a run was split into equilibration and
    production and how much production data was analyzed. Those numbers
    already existed per stage; the defect was that no single place
    stated them.
    """

    text = _provenance_text(tmp_path, MDStageDetail(
        force_field_family="GAFF2",
        derived_parameters={
            "em": {"user_declared": {"em_nsteps": 50000}},
            "nvt": {"user_declared": {"nvt_length_ps": 100.0}},
            "npt": {"user_declared": {"npt_length_ps": 100.0}},
            "production": {"user_declared": {
                "production_length_ns": 1.0, "trajectory_interval_ps": 10.0,
            }},
        },
    ))
    assert "### Equilibration and production" in text
    assert "NVT equilibration: 100.0 ps" in text
    assert "NPT equilibration: 100.0 ps" in text
    # 1 ns / 10 ps = 100 intervals, plus the t=0 frame.
    assert "101 frames" in text
    assert "production trajectory only" in text


def test_equilibration_summary_omits_stages_that_did_not_run(tmp_path):
    """
    An apo or partially-completed run must not have absent stages
    rendered as zero-length ones.
    """

    text = _provenance_text(tmp_path, MDStageDetail(
        force_field_family="GAFF2",
        derived_parameters={"production": {"user_declared": {"production_length_ns": 5.0}}},
    ))
    assert "Production: 5.0 ns" in text
    assert "NVT equilibration" not in text
    assert "frames" not in text


# ==========================================================
# DD-139: replicas
# ==========================================================


def test_replica_table_discloses_every_seed(tmp_path):
    """
    The seed column is the reason this table exists. JCIM asks for
    replicas AND for seeds to be disclosed; a replica set whose seeds
    nobody recorded is not reproducible, only plural.
    """

    text = _provenance_text(tmp_path, MDStageDetail(
        force_field_family="GAFF2",
        replicas=[
            {"index": 1, "label": "replica_01", "seed": 42,
             "workspace": "/runs/out/replica_01",
             "stage_status": {"em": "completed", "nvt": "completed",
                              "npt": "completed", "production": "completed"}},
            {"index": 2, "label": "replica_02", "seed": 43,
             "workspace": "/runs/out/replica_02",
             "stage_status": {"em": "completed", "nvt": "completed",
                              "npt": "completed", "production": "completed"}},
        ],
    ))
    assert "### Replicas" in text
    assert "2 independent simulations" in text
    assert "| replica_01 | 42 | 4/4 |" in text
    assert "| replica_02 | 43 | 4/4 |" in text
    assert "first replica" in text


def test_no_replica_section_for_a_single_replica_run(tmp_path):
    """
    A single-replica run must render exactly as it always did -- no
    table of one, which would imply a replica study that was not done.
    """

    text = _provenance_text(tmp_path, MDStageDetail(force_field_family="GAFF2"))
    assert "### Replicas" not in text


# ==========================================================
# DD-140: the full Methods paragraph
# ==========================================================


def _fully_captured_md_stage(**overrides):
    """An md_stage carrying everything DD-136/137/138/139 record."""

    stage = MDStageDetail(
        force_field_family="GAFF2", gromacs_version="2026.3",
        ligand_parameterization={
            "backend_identity": "acpype_gaff2", "backend_tool_version": "24.8",
            "charge_method": "AM1-BCC",
        },
        solvation={"box_type": "cubic", "box_distance_nm": 1.2, "water_model": "tip3p",
                   "ion_concentration_m": 0.0, "ions_added": {"CL": 1}},
        system_composition={"total_atoms": 54452, "box_vectors_nm": [8.1, 8.1, 8.1],
                            "box_volume_nm3": 531.4, "box_is_triclinic": False,
                            "water_molecules": 16794,
                            "solute_molecules": {"Protein_chain_A": 1, "ligand": 1, "CL": 1}},
        input_provenance={"receptor_force_field": "amber14sb"},
        effective_mdp={
            "em": {"emtol": "1000.0"},
            "production": {
                "coulombtype": "PME", "rcoulomb": "1.0", "fourierspacing": "0.12",
                "pme-order": "4", "rvdw": "1.0", "vdw-modifier": "Potential-shift-Verlet",
                "DispCorr": "EnerPres", "constraints": "h-bonds",
                "constraint-algorithm": "Lincs", "lincs-order": "4", "lincs-iter": "1",
                "tc-grps": "Protein non-Protein",
            },
        },
        derived_parameters={
            "em": {"user_declared": {"em_nsteps": 50000}, "dock2md_derived": {}},
            "nvt": {"user_declared": {"nvt_length_ps": 100.0}, "dock2md_derived": {}},
            "npt": {"user_declared": {"npt_length_ps": 100.0}, "dock2md_derived": {}},
            "production": {"user_declared": {
                "production_length_ns": 1.0, "timestep_fs": 2.0, "temperature_k": 300.0,
                "tcoupl": "v-rescale", "tau_t_ps": 0.1, "pressure_bar": 1.0,
                "pcoupl": "c-rescale", "tau_p_ps": 2.0, "constraints": "h-bonds",
                "trajectory_interval_ps": 10.0,
            # 1.0 nm here is an arbitrary fixture literal matching the
            # `rvdw`/`rcoulomb` above so the rendered Methods text can be
            # asserted against it. It is NOT any family's policy default
            # (GAFF2's is 1.2 nm -- see `force_field_policy.py`); this
            # test exercises the generator, which must report whatever
            # the run actually used.
            }, "dock2md_derived": {"cutoff_nm": 1.0}},
        },
    )
    for key, value in overrides.items():
        setattr(stage, key, value)
    return stage


def test_methods_paragraph_states_every_essential_checklist_item(tmp_path):
    """
    The checklist items the reporting literature calls Essential, in
    one paragraph. Each is asserted individually so a regression names
    the item it dropped rather than failing on an opaque string diff.
    """

    text = _provenance_text(tmp_path, _fully_captured_md_stage())
    summary = text.split("## Methods summary")[1]

    for expected in [
        "cubic box", "1.2 nm solute-to-edge margin",      # box
        "16794 TIP3P water molecules",                     # water model + count
        "1 CL ion",                                        # ions
        "54452 atoms", "531.4 nm³",                        # system size
        "amber14sb", "GAFF2",                              # force fields
        "acpype_gaff2 v24.8", "AM1-BCC",                   # ligand parameterization
        "PME", "1.0 nm real-space cutoff",                 # electrostatics
        "0.12 nm grid spacing", "order 4",                 # PME detail
        "van der Waals interactions used a 1.0 nm cutoff",  # vdW
        "EnerPres",                                        # dispersion correction
        "LINCS", "expansion order 4, 1 iteration",         # constraints
        "50000 steps", "1000.0 kJ",                        # minimization
        "100.0 ps in the NVT", "100.0 ps in NPT",          # equilibration
        "1.0 ns", "2.0 fs timestep",                       # production
        "300.0 K", "v-rescale thermostat", "0.1 ps",       # thermostat
        "Protein and non-Protein groups",                  # DD-136 coupling groups
        "1.0 bar", "c-rescale barostat", "2.0 ps",         # barostat
        "every 10.0 ps", "101 frames",                     # sampling
        "GROMACS 2026.3",                                  # software
    ]:
        assert expected in summary, f"Methods paragraph is missing: {expected}"


def test_methods_paragraph_reports_replicas_and_their_seeds(tmp_path):
    stage = _fully_captured_md_stage(replicas=[
        {"index": 1, "label": "replica_01", "seed": 42},
        {"index": 2, "label": "replica_02", "seed": 43},
        {"index": 3, "label": "replica_03", "seed": 44},
    ])
    summary = _provenance_text(tmp_path, stage).split("## Methods summary")[1]
    assert "3 independent production simulations of 1.0 ns each" in summary
    assert "random seeds 42, 43, 44" in summary


def test_methods_paragraph_never_emits_a_placeholder_for_missing_data(tmp_path):
    """
    A Methods section is a factual claim about what was run. An omitted
    clause is honest; "unknown" or a plausible-looking default is not.
    """

    stage = _fully_captured_md_stage(
        ligand_parameterization=None, solvation=None, input_provenance=None,
    )
    summary = _provenance_text(tmp_path, stage).split("## Methods summary")[1]
    assert "None" not in summary
    assert "unknown" not in summary.lower()
    # The clauses that DO have data must survive their neighbours' absence.
    assert "GROMACS 2026.3" in summary
    assert "1.0 ns" in summary


def test_methods_paragraph_falls_back_when_nothing_was_captured(tmp_path):
    """
    An OpenMM run, or any run recorded before DD-137, captures neither
    the effective `.mdp` nor the system composition. The fallback keys
    off those capture markers rather than off "did any clause succeed",
    so one stray force-field clause cannot suppress it.
    """

    stage = MDStageDetail(
        force_field_family="GAFF2", gromacs_version="openmm 8.5.2",
        execution={"engine": "openmm", "platform": "CPU"},
    )
    summary = _provenance_text(tmp_path, stage).split("## Methods summary")[1]
    assert "Molecular dynamics simulations were performed with OpenMM" in summary
    assert "The system was solvated" not in summary


def test_a_failed_version_probe_never_renders_as_a_version(tmp_path):
    """
    DD-140 addendum. `backend_tool_version` is typed `str`, so a failed
    probe records the WORD "unknown", which passes every truthiness
    check. A real corpus run rendered "acpype_gaff2 (vunknown)" into
    its Methods section -- a string that looks like a version and is
    not one. No test caught it because every fixture carried a real
    version.
    """

    stage = _fully_captured_md_stage(ligand_parameterization={
        "backend_identity": "acpype_gaff2",
        "backend_tool_version": "unknown",
        "charge_method": "AM1-BCC",
    })
    summary = _provenance_text(tmp_path, stage).split("## Methods summary")[1]
    assert "vunknown" not in summary
    assert "unknown" not in summary.lower()
    # The backend and charge model are real and must survive.
    assert "acpype_gaff2" in summary
    assert "AM1-BCC" in summary


# ---------------------------------------------------------------------------
# DD-210: input structure triage
# ---------------------------------------------------------------------------


def test_stripped_cofactor_is_reported_in_provenance(tmp_path):
    """
    DD-210: a stripped cofactor leaves NO trace in the built system, so
    if `PROVENANCE.md` does not carry it, no reader can recover it.
    """

    text = _provenance_text(tmp_path, MDStageDetail(
        force_field_family="GAFF2",
        structure_triage={
            "metals_preserved": [
                {"residue": "ZN", "chain": "A", "resnum": "262",
                 "isolated": False, "nearby_residues": ["HIS94", "HIS119"]},
            ],
            "metals_dropped_unsupported": [],
            "heteroatoms_stripped": [
                {"residue": "HEM", "chain": "A", "resnum": "401",
                 "atom_count": 43, "classification": "cofactor"},
                {"residue": "HOH", "chain": "A", "resnum": "501",
                 "atom_count": 1, "classification": "water"},
            ],
            "heteroatoms_stripped_counts": {"water": 1, "cofactor": 1, "other": 0},
            "metal_site_policy": "refuse",
            "coordination_sites_acknowledged": [],
        },
    ))

    assert "### Input structure triage" in text
    assert "| Recognized cofactors stripped | 1 |" in text
    assert "HEM A:401" in text
    assert "does NOT" in text and "holo" in text
    assert "ZN A:262" in text
    assert "HIS94" in text


def test_acknowledged_coordination_override_is_reported_in_provenance(tmp_path):
    """
    G3: under `acknowledge` this run proceeded past an uninterpretable
    coordination. Before DD-210 the report was silent and the run looked
    like one that never had a coordinating metal at all.
    """

    text = _provenance_text(tmp_path, MDStageDetail(
        force_field_family="GAFF2",
        structure_triage={
            "metals_preserved": [],
            "metals_dropped_unsupported": [],
            "heteroatoms_stripped": [],
            "heteroatoms_stripped_counts": {"water": 0, "cofactor": 0, "other": 0},
            "metal_site_policy": "acknowledge",
            "coordination_sites_acknowledged": [
                {"residue": "ZN", "chain": "A", "resnum": "262", "element": "ZN",
                 "ligand_donor_count": 2, "link_declared": True,
                 "description": "ZN A:262 -- 2 ligand donors"},
            ],
        },
    ))

    assert "Coordination gate overridden" in text
    assert "acknowledge" in text
    assert "ZN A:262" in text
    assert "2 ligand donor atom(s)" in text
    assert "not" in text and "interpretable" in text


def test_a_run_with_no_triage_gets_no_triage_section(tmp_path):
    """Absent is not the same as empty -- an apo or CHARMM-GUI run derives no receptor."""

    text = _provenance_text(tmp_path, MDStageDetail(force_field_family="GAFF2"))
    assert "### Input structure triage" not in text
