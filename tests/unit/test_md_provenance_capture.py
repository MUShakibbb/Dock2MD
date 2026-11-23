"""
test_md_provenance_capture.py

DD-137: the capture layer is pure parsing over files GROMACS already
wrote, so it is tested against literal file fixtures with no GROMACS
install and no subprocess -- the same separation
`test_mdp_generator.py` maintains for generation.

The fixtures below are trimmed from real Dock2MD run workspaces
(`mdout.mdp` as written by `gmx grompp`, a solvated `.gro` box line,
and a `.top` `[ molecules ]` section), not invented formats.
"""

from __future__ import annotations

import pytest

import json

from dock2md.metal_coordination import detect_coordination_sites
from dock2md.run_manifest import MDStageDetail, RunManifest
from dock2md.md_provenance_capture import (
    build_structure_triage,
    build_system_composition,
    parse_gro_system_metrics,
    parse_mdp,
    parse_top_molecule_counts,
    recorded_mdp_parameters,
)

_MDOUT_SNIPPET = """\
; VARIOUS PREPROCESSING OPTIONS
integrator               = md
dt                       = 0.002
nsteps                   = 500000
; NEIGHBORSEARCHING PARAMETERS
cutoff-scheme            = Verlet
nstlist                  = 20
verlet-buffer-tolerance  = 0.005
rlist                    = 1.035
; OPTIONS FOR ELECTROSTATICS AND VDW
coulombtype              = PME
rcoulomb                 = 1.2
vdw-modifier             = Force-switch
rvdw-switch              = 1
rvdw                     = 1.2
DispCorr                 = no
fourierspacing           = 0.12
fourier-nx               = 60
pme-order                = 4
ewald-rtol               = 1e-05
; OPTIONS FOR WEAK COUPLING ALGORITHMS
tcoupl                   = V-rescale
tc-grps                  = Protein non-Protein
tau-t                    = 0.1 0.1
ref-t                    = 300 300
pcoupl                   = C-rescale
tau-p                    = 2
compressibility          = 4.5e-05
; OPTIONS FOR BONDS
constraints              = h-bonds
constraint-algorithm     = Lincs
lincs-order              = 4
lincs-iter               = 1
; CENTER OF MASS MOTION
comm-mode                = Linear
nstcomm                  = 100
; OUTPUT CONTROL
nstlog                   = 1000
nstenergy                = 1000
nstcalcenergy            = 100
nstxout-compressed       = 5000
; a key Dock2MD has no interest in reporting
free-energy              = no
"""

# Two solute molecules, water, and one ion -- the shape every real
# Dock2MD complex run produces.
_TOP_SNIPPET = """\
#include "amber14sb.ff/forcefield.itp"

[ molecules ]
; Compound        #mols
Protein_chain_A     1
ligand              1
SOL             16794
CL                  1
"""


def _write(tmp_path, name, text):
    path = tmp_path / name
    path.write_text(text)
    return path


# ==========================================================
# .mdp parsing
# ==========================================================


def test_parse_mdp_drops_comments_and_blank_lines(tmp_path):
    parsed = parse_mdp(_write(tmp_path, "mdout.mdp", _MDOUT_SNIPPET))
    assert "; VARIOUS PREPROCESSING OPTIONS" not in parsed
    assert parsed["integrator"] == "md"
    assert parsed["nsteps"] == "500000"


def test_parse_mdp_normalizes_underscore_and_hyphen_key_forms(tmp_path):
    """
    GROMACS accepts both and echoes whichever the input used, so a
    literal-matching parser would find `tau_t` in one run's file and
    `tau-t` in the next. Normalization is what makes the recorded key
    set stable.
    """

    path = _write(tmp_path, "mixed.mdp", "tau_t = 0.1 0.1\nref-t = 300 300\n")
    parsed = parse_mdp(path)
    assert parsed["tau-t"] == "0.1 0.1"
    assert parsed["ref-t"] == "300 300"
    assert "tau_t" not in parsed


def test_multi_valued_settings_keep_their_literal_text(tmp_path):
    """
    `tc-grps`/`tau-t`/`ref-t` are genuinely multi-valued since DD-136.
    Reporting GROMACS's own formatting verbatim avoids inventing a
    representation for something the engine already stated clearly.
    """

    parsed = parse_mdp(_write(tmp_path, "mdout.mdp", _MDOUT_SNIPPET))
    assert parsed["tc-grps"] == "Protein non-Protein"
    assert parsed["tau-t"] == "0.1 0.1"


def test_recorded_parameters_capture_defaults_dock2md_never_wrote(tmp_path):
    """
    The whole point of DD-137's `mdout.mdp` capture: these keys are in
    force for every run and appear in no `.mdp` Dock2MD generates, so
    before this they could not be reported at all.
    """

    recorded = recorded_mdp_parameters(_write(tmp_path, "mdout.mdp", _MDOUT_SNIPPET))
    for key in ("fourierspacing", "pme-order", "lincs-order", "lincs-iter",
                "nstcomm", "nstenergy", "nstcalcenergy", "ewald-rtol"):
        assert key in recorded, f"{key} must be captured -- it is applied but never written"


def test_recorded_parameters_exclude_irrelevant_keys(tmp_path):
    """
    `mdout.mdp` expands ~300 keys. Recording all of them would bury the
    dozen a reviewer asks about, so the curated set is asserted to be a
    filter, not a passthrough.
    """

    recorded = recorded_mdp_parameters(_write(tmp_path, "mdout.mdp", _MDOUT_SNIPPET))
    assert "free-energy" not in recorded
    assert "rvdw" in recorded


def test_recorded_parameters_preserve_declared_order(tmp_path):
    recorded = recorded_mdp_parameters(_write(tmp_path, "mdout.mdp", _MDOUT_SNIPPET))
    keys = list(recorded)
    assert keys.index("integrator") < keys.index("rvdw") < keys.index("nstenergy")


def test_absent_key_is_omitted_not_rendered_unknown(tmp_path):
    """
    Absence in `mdout.mdp` is version-specific and meaningful; a
    placeholder would misreport it as a value that was set.
    """

    path = _write(tmp_path, "mdout.mdp", "integrator = steep\nemtol = 1000.0\n")
    recorded = recorded_mdp_parameters(path)
    assert set(recorded) == {"integrator", "emtol"}


# ==========================================================
# .gro / .top parsing
# ==========================================================


def test_gro_metrics_read_atom_count_and_rectangular_box(tmp_path):
    gro = "title\n 3\n" + "atomline\n" * 3 + "   7.50000   7.50000   7.50000\n"
    metrics = parse_gro_system_metrics(_write(tmp_path, "system.gro", gro))
    assert metrics["total_atoms"] == 3
    assert metrics["box_vectors_nm"] == [7.5, 7.5, 7.5]
    assert metrics["box_volume_nm3"] == pytest.approx(421.875)
    assert metrics["box_is_triclinic"] is False


def test_gro_metrics_handle_a_nine_field_triclinic_box(tmp_path):
    """
    A dodecahedral/octahedral box (both offered by `solvation.box.type`)
    writes nine fields. GROMACS always writes a triangular matrix, so
    the volume is still the product of the three diagonal entries --
    asserted here so the shortcut is a tested property, not a silent
    assumption.
    """

    gro = "title\n 1\natomline\n   6.0   6.0   4.0   0.0   0.0   3.0   0.0   3.0   3.0\n"
    metrics = parse_gro_system_metrics(_write(tmp_path, "system.gro", gro))
    assert metrics["box_is_triclinic"] is True
    assert metrics["box_volume_nm3"] == pytest.approx(144.0)


def test_gro_metrics_reject_a_file_that_is_not_a_gro(tmp_path):
    with pytest.raises(ValueError):
        parse_gro_system_metrics(_write(tmp_path, "bad.gro", "not\na gro\nfile at all\n"))


def test_top_molecule_counts_read_the_molecules_section(tmp_path):
    counts = parse_top_molecule_counts(_write(tmp_path, "system.top", _TOP_SNIPPET))
    assert counts == {"Protein_chain_A": 1, "ligand": 1, "SOL": 16794, "CL": 1}


def test_top_molecule_counts_honour_the_last_molecules_section(tmp_path):
    """
    A topology may carry the directive more than once through
    `#include`s, and GROMACS uses the last. Matching the first would
    report a pre-solvation composition for every solvated system --
    exactly the number that must not appear in a Methods table.
    """

    text = (
        "[ molecules ]\nProtein_chain_A 1\n\n"
        "[ atomtypes ]\nsomething else\n\n"
        "[ molecules ]\nProtein_chain_A 1\nSOL 500\n"
    )
    counts = parse_top_molecule_counts(_write(tmp_path, "system.top", text))
    assert counts == {"Protein_chain_A": 1, "SOL": 500}


# ==========================================================
# composition assembly
# ==========================================================


def test_build_system_composition_splits_water_from_solute(tmp_path):
    gro = "title\n 51000\n" + "atomline\n" * 2 + "   7.5   7.5   7.5\n"
    composition = build_system_composition(
        _write(tmp_path, "system.gro", gro),
        _write(tmp_path, "system.top", _TOP_SNIPPET),
    )
    assert composition["total_atoms"] == 51000
    assert composition["water_molecules"] == 16794
    assert composition["solute_molecules"] == {"Protein_chain_A": 1, "ligand": 1, "CL": 1}
    assert composition["box_volume_nm3"] == pytest.approx(421.875)


def test_build_system_composition_returns_none_rather_than_raising(tmp_path):
    """
    Provenance enrichment must never turn a successful simulation into
    a failed one. A malformed or missing file yields no composition
    block, not an exception.
    """

    assert build_system_composition(tmp_path / "missing.gro", tmp_path / "missing.top") is None
    bad = _write(tmp_path, "bad.gro", "junk\n")
    assert build_system_composition(bad, _write(tmp_path, "t.top", _TOP_SNIPPET)) is None


# ---------------------------------------------------------------------------
# DD-210: input-structure triage
# ---------------------------------------------------------------------------

_TRIAGE_COMPLEX = (
    "ATOM      1  NE2 HIS A  94      -6.500  -1.000  15.000  1.00 16.19           N  \n"
    "ATOM      2  ND1 HIS A 119      -7.000  -2.000  15.500  1.00 16.19           N  \n"
    "HETATM    3  FE  HEM A 401       0.000   0.000   0.000  1.00  0.00          FE  \n"
    "HETATM    4  NA  HEM A 401       1.000   0.000   0.000  1.00  0.00           N  \n"
    "HETATM    5 ZN    ZN A 262      -6.757  -1.555  15.370  1.00  5.59          ZN  \n"
    "HETATM    6  O   HOH A 501       9.000   9.000   9.000  1.00  0.00           O  \n"
    "END\n"
)


def test_build_structure_triage_records_what_was_kept_and_removed(tmp_path):
    """DD-210: the strip, the keep and the gate result in one record -- all three were discarded before."""

    path = tmp_path / "complex.pdb"
    path.write_text(_TRIAGE_COMPLEX, encoding="utf-8")

    triage = build_structure_triage(path, metal_site_policy="refuse")

    assert [m["residue"] for m in triage["metals_preserved"]] == ["ZN"]
    assert triage["heteroatoms_stripped_counts"] == {"water": 1, "cofactor": 1, "other": 0}
    assert [h["residue"] for h in triage["heteroatoms_stripped"] if h["classification"] == "cofactor"] == ["HEM"]
    assert triage["metal_site_policy"] == "refuse"
    # No sites acknowledged is NOT the same as no triage taken.
    assert triage["coordination_sites_acknowledged"] == []


def test_build_structure_triage_preserves_an_acknowledged_override(tmp_path):
    """G3: under `acknowledge` the sites were returned and dropped, leaving stderr as the only trace."""

    path = tmp_path / "complex.pdb"
    path.write_text(_TRIAGE_COMPLEX, encoding="utf-8")

    sites = detect_coordination_sites(
        _TRIAGE_COMPLEX.splitlines(keepends=True), ligand_resname=None,
    )
    triage = build_structure_triage(
        path, acknowledged_sites=sites, metal_site_policy="acknowledge",
    )

    assert triage["metal_site_policy"] == "acknowledge"
    assert len(triage["coordination_sites_acknowledged"]) == len(sites)
    for recorded, site in zip(triage["coordination_sites_acknowledged"], sites):
        assert recorded["residue"] == site.residue
        assert recorded["resnum"] == site.resnum


def test_build_structure_triage_returns_none_rather_than_raising(tmp_path):
    """Provenance enrichment never turns a completed run into a failed one."""

    assert build_structure_triage(tmp_path / "missing.pdb") is None


def test_structure_triage_survives_a_manifest_round_trip(tmp_path):
    """A field that `asdict` drops or `from_dict` cannot rebuild is not provenance."""

    path = tmp_path / "complex.pdb"
    path.write_text(_TRIAGE_COMPLEX, encoding="utf-8")
    triage = build_structure_triage(path, metal_site_policy="refuse")

    manifest_path = tmp_path / "run_manifest.json"
    RunManifest(
        command="md_run", md_stage=MDStageDetail(structure_triage=triage),
    ).write(manifest_path)

    payload = json.loads(manifest_path.read_text(encoding="utf-8"))
    assert payload["md_stage"]["structure_triage"]["heteroatoms_stripped_counts"]["cofactor"] == 1

    restored = RunManifest.from_dict(payload)
    assert restored.md_stage.structure_triage == triage
