"""
test_preparation_engine.py

Real end-to-end `PreparationEngine` validation (DD-065) -- the first
real consumer of both implemented `ParameterizationBackend` conformers
(`ACPYPEBackend`, DD-064A-R; `CGenFFBackend`, DD-064D). Nothing mocked
at the subprocess boundary: real `gmx pdb2gmx`/`editconf`/`solvate`/
`genion`/`grompp`, real receptor, real docked-pose chemistry.

`docked_ligand_mol` is built fresh in each test from
`real_docked_complex_pdb`'s real `LIG` HETATM block (raw coordinates,
no bond-order info -- PDB HETATM records never carry it) with bond
orders assigned from the canonical CID 3152 SDF fixture as a template
(`AllChem.AssignBondOrdersFromTemplate`) -- this is what DD-065's own
manual verification used to discover the ligand-coordinate problem
`topology_merge.py` fixes; the same construction is reused here rather
than a different one invented for testing.

Both backend paths are exercised against the SAME real receptor
(`real_receptor_pdb`) and the SAME real docked pose, so the two tests'
`PreparedSystem` results are directly, meaningfully comparable (same
receptor net charge, same expected ion count) -- not just two
unrelated smoke tests.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from dock2md.acpype_backend import ACPYPEBackend
from dock2md.cgenff_backend import CGenFFBackend
from dock2md.exceptions import PreparationError
from dock2md.preparation_engine import PreparationEngine, PreparedSystem
from dock2md.solvation import SolvationConfig

FIXTURES_DIR = Path(__file__).parent.parent / "fixtures"


@pytest.fixture
def docked_ligand_mol(real_docked_complex_pdb):
    if real_docked_complex_pdb is None:
        pytest.skip("real docked complex PDB not available")

    template = next(iter(Chem.SDMolSupplier(
        str(FIXTURES_DIR / "cid3152" / "cid3152_ligand.sdf"), removeHs=False,
    )))

    het_lines = [
        line for line in open(real_docked_complex_pdb)
        if line.startswith("HETATM")
    ]
    raw_mol = Chem.MolFromPDBBlock("".join(het_lines), sanitize=False, removeHs=False)
    assert raw_mol is not None
    assert raw_mol.GetNumAtoms() == 57  # real, known atom count for this ligand

    mol = AllChem.AssignBondOrdersFromTemplate(template, raw_mol)
    Chem.SanitizeMol(mol)
    return mol


def _skip_if_missing(real_gmx_bin, real_receptor_pdb):
    if real_gmx_bin is None:
        pytest.skip("real gmx binary not available")
    if real_receptor_pdb is None:
        pytest.skip("real receptor PDB not available")


# ==========================================================
# ACPYPEBackend -> PreparationEngine
# ==========================================================


@pytest.mark.slow
def test_real_acpype_to_prepared_system_end_to_end(
    tmp_path, docked_ligand_mol, real_gmx_bin, real_receptor_pdb, real_acpype_bin,
):
    _skip_if_missing(real_gmx_bin, real_receptor_pdb)
    if real_acpype_bin is None:
        pytest.skip("real acpype binary not available")

    backend = ACPYPEBackend(acpype_bin=str(real_acpype_bin), timeout=300.0)
    native = backend.parameterize(docked_ligand_mol, tmp_path / "param")
    ligand_topology = backend.to_gromacs_topology(native)

    engine = PreparationEngine(gmx_bin=str(real_gmx_bin), timeout=300.0)
    prepared = engine.prepare(
        real_receptor_pdb, ligand_topology, docked_ligand_mol, tmp_path / "prep",
    )

    assert isinstance(prepared, PreparedSystem)
    assert prepared.topology_path.exists()
    assert prepared.coordinate_path.exists()
    assert prepared.force_field_family == "GAFF2"
    assert prepared.water_model == "tip3p"

    # Real, known receptor net charge (confirmed via direct pdb2gmx
    # inspection during manual verification): -9 e. Ligand is neutral.
    assert prepared.declared_net_charge == -9.0
    # DD-063B Invariant 6 (charge integrity): fully neutralized.
    assert prepared.actual_net_charge == 0.0

    assert prepared.provenance.receptor_force_field == "amber14sb"
    assert prepared.provenance.ligand_topology.native_parameters.backend_identity == "acpype_gaff2"
    assert prepared.provenance.ions_added["NA"] == 9
    assert prepared.provenance.ions_added["CL"] == 0


@pytest.mark.slow
def test_real_acpype_with_non_default_solvation_config(
    tmp_path, docked_ligand_mol, real_gmx_bin, real_receptor_pdb, real_acpype_bin,
):
    """
    Real `gmx editconf -bt dodecahedron`/`genion -conc 0.15` -- the
    exact new capability solvation configurability adds, verified
    against real GROMACS output, not just that `resolve_solvation_config`
    accepts these values in isolation (already covered by
    tests/unit/test_solvation.py).
    """

    _skip_if_missing(real_gmx_bin, real_receptor_pdb)
    if real_acpype_bin is None:
        pytest.skip("real acpype binary not available")

    backend = ACPYPEBackend(acpype_bin=str(real_acpype_bin), timeout=300.0)
    native = backend.parameterize(docked_ligand_mol, tmp_path / "param")
    ligand_topology = backend.to_gromacs_topology(native)

    solvation_config = SolvationConfig(
        box_type="dodecahedron", box_distance_nm=1.4,
        ion_concentration_m=0.15, ion_positive="NA", ion_negative="CL",
    )
    engine = PreparationEngine(gmx_bin=str(real_gmx_bin), timeout=300.0)
    prepared = engine.prepare(
        real_receptor_pdb, ligand_topology, docked_ligand_mol, tmp_path / "prep",
        solvation_config=solvation_config,
    )

    assert isinstance(prepared, PreparedSystem)
    # DD-063B Invariant 6, still holds under a non-default solvation config.
    assert prepared.actual_net_charge == 0.0
    assert prepared.provenance.resolved_solvation == {
        "box_type": "dodecahedron", "box_distance_nm": 1.4, "water_model": "tip3p",
        "ion_concentration_m": 0.15, "ion_positive": "NA", "ion_negative": "CL",
    }
    # -conc 0.15 adds real bulk ions ON TOP OF neutralization -- strictly
    # more than the plain-neutralize default test's own real 9 NA ions.
    assert prepared.provenance.ions_added["NA"] > 9

    # Real, confirmed GROMACS `.gro` box-vector-line shape (confirmed
    # directly against this real run's own output, not assumed): a
    # dodecahedron box writes all 9 vector components, unlike a cubic
    # box's 3-value line -- GROMACS's real rhombic-dodecahedron
    # construction keeps v1x==v2y by design, so the genuinely
    # distinguishing evidence of a non-cubic box is a nonzero
    # off-diagonal (triclinic-tilt) component, not the diagonal values.
    box_line = prepared.coordinate_path.read_text().splitlines()[-1]
    box_values = [float(v) for v in box_line.split()]
    assert len(box_values) == 9  # triclinic (dodecahedron) box, not the 3-value cubic shape
    assert any(v != 0.0 for v in box_values[3:])  # a genuine off-diagonal tilt -- not cubic


@pytest.mark.slow
def test_prepared_system_ligand_coordinates_are_the_real_docked_pose_not_the_parameterization_conformer(
    tmp_path, docked_ligand_mol, real_gmx_bin, real_receptor_pdb, real_acpype_bin,
):
    """
    The decisive, real regression this checkpoint exists to prevent:
    without `topology_merge.inject_ligand_coordinates`, the merged
    system's ligand would sit at ACPYPE's own arbitrary parameterization
    conformer -- an independently-embedded structure with no relation
    to the receptor's own coordinate frame -- rather than the real
    docked pose. `gmx editconf -c` recenters the whole system (a real,
    confirmed translation of every atom's absolute coordinates), so
    this checks the translation-invariant, scientifically meaningful
    property instead: the ligand's nearest atom-to-atom distance to the
    receptor is small (consistent with actually being docked), not the
    absolute coordinate value.
    """

    _skip_if_missing(real_gmx_bin, real_receptor_pdb)
    if real_acpype_bin is None:
        pytest.skip("real acpype binary not available")

    backend = ACPYPEBackend(acpype_bin=str(real_acpype_bin), timeout=300.0)
    native = backend.parameterize(docked_ligand_mol, tmp_path / "param")
    ligand_topology = backend.to_gromacs_topology(native)

    engine = PreparationEngine(gmx_bin=str(real_gmx_bin), timeout=300.0)
    prepared = engine.prepare(
        real_receptor_pdb, ligand_topology, docked_ligand_mol, tmp_path / "prep",
    )

    # ACPYPE's own real, confirmed .gro residue name is "MOL" (distinct
    # from its .itp moleculetype name, "ligand") -- found by direct
    # inspection during manual verification, used here to locate the
    # ligand robustly rather than assuming a fixed atom-index offset.
    all_lines = prepared.coordinate_path.read_text().splitlines()
    total_atoms = int(all_lines[1].strip())
    atom_lines = all_lines[2:2 + total_atoms]

    ligand_coords = [
        tuple(float(line[20 + 8 * i:28 + 8 * i]) for i in range(3))
        for line in atom_lines if line[5:10].strip() == "MOL"
    ]
    receptor_coords = [
        tuple(float(line[20 + 8 * i:28 + 8 * i]) for i in range(3))
        for line in atom_lines if line[5:10].strip() not in ("MOL", "SOL", "NA", "CL")
    ]
    assert len(ligand_coords) == 57  # real, known atom count for this ligand
    assert len(receptor_coords) == 8155  # real, known receptor atom count

    def _dist(a, b):
        return sum((a[i] - b[i]) ** 2 for i in range(3)) ** 0.5

    min_dist = min(_dist(l, r) for l in ligand_coords for r in receptor_coords)
    # A real docked pose sits within/against the binding pocket -- a
    # generic surface-vs-surface contact distance is well under 1 nm;
    # an unrelated, independently-embedded conformer (the bug this
    # test guards against) would essentially never land this close by
    # chance in a multi-nanometer box.
    assert min_dist < 1.0


# ==========================================================
# CGenFFBackend -> PreparationEngine
# ==========================================================


@pytest.mark.slow
def test_real_cgenff_to_prepared_system_end_to_end(
    tmp_path, docked_ligand_mol, real_gmx_bin, real_receptor_pdb,
    real_donepezil_cgenff_files, real_cgenff_ff_dir, real_cgenff_charmm2gmx_script,
):
    _skip_if_missing(real_gmx_bin, real_receptor_pdb)
    if real_donepezil_cgenff_files is None:
        pytest.skip("real donepezil CGenFF .str/.mol2 files not available")
    if real_cgenff_ff_dir is None:
        pytest.skip("real charmm36-feb2026_cgenff-5.0.ff force-field port not available")
    if real_cgenff_charmm2gmx_script is None:
        pytest.skip("real cgenff_charmm2gmx.py script not available")

    backend = CGenFFBackend(
        str_path=real_donepezil_cgenff_files["str_path"],
        mol2_path=real_donepezil_cgenff_files["mol2_path"],
        resname="DPZ",
        ff_dir=real_cgenff_ff_dir,
        cgenff_charmm2gmx_script=real_cgenff_charmm2gmx_script,
        err_path=real_donepezil_cgenff_files["err_path"],
        timeout=120.0,
    )
    native = backend.parameterize(docked_ligand_mol, tmp_path / "param")
    ligand_topology = backend.to_gromacs_topology(native)

    engine = PreparationEngine(
        gmx_bin=str(real_gmx_bin), timeout=300.0,
        ff_dir_overrides={"CGenFF": real_cgenff_ff_dir},
    )
    prepared = engine.prepare(
        real_receptor_pdb, ligand_topology, docked_ligand_mol, tmp_path / "prep",
    )

    assert isinstance(prepared, PreparedSystem)
    assert prepared.topology_path.exists()
    assert prepared.coordinate_path.exists()
    assert prepared.force_field_family == "CGenFF"
    assert prepared.water_model == "tip3p"

    assert prepared.declared_net_charge == -9.0
    assert prepared.actual_net_charge == 0.0

    assert prepared.provenance.receptor_force_field == "charmm36-feb2026_cgenff-5.0"
    assert prepared.provenance.ligand_topology.native_parameters.backend_identity == "cgenff_charmm36"
    assert prepared.provenance.ions_added["NA"] == 9
    assert prepared.provenance.ions_added["CL"] == 0


@pytest.mark.slow
def test_real_cgenff_with_non_default_solvation_config(
    tmp_path, docked_ligand_mol, real_gmx_bin, real_receptor_pdb,
    real_donepezil_cgenff_files, real_cgenff_ff_dir, real_cgenff_charmm2gmx_script,
):
    """Same real, non-default box/ion-concentration verification as the GAFF2 test above, CHARMM36/CGenFF side."""

    _skip_if_missing(real_gmx_bin, real_receptor_pdb)
    if real_donepezil_cgenff_files is None:
        pytest.skip("real donepezil CGenFF .str/.mol2 files not available")
    if real_cgenff_ff_dir is None:
        pytest.skip("real charmm36-feb2026_cgenff-5.0.ff force-field port not available")
    if real_cgenff_charmm2gmx_script is None:
        pytest.skip("real cgenff_charmm2gmx.py script not available")

    backend = CGenFFBackend(
        str_path=real_donepezil_cgenff_files["str_path"],
        mol2_path=real_donepezil_cgenff_files["mol2_path"],
        resname="DPZ",
        ff_dir=real_cgenff_ff_dir,
        cgenff_charmm2gmx_script=real_cgenff_charmm2gmx_script,
        err_path=real_donepezil_cgenff_files["err_path"],
        timeout=120.0,
    )
    native = backend.parameterize(docked_ligand_mol, tmp_path / "param")
    ligand_topology = backend.to_gromacs_topology(native)

    solvation_config = SolvationConfig(
        box_type="dodecahedron", box_distance_nm=1.4,
        ion_concentration_m=0.15, ion_positive="NA", ion_negative="CL",
    )
    engine = PreparationEngine(
        gmx_bin=str(real_gmx_bin), timeout=300.0,
        ff_dir_overrides={"CGenFF": real_cgenff_ff_dir},
    )
    prepared = engine.prepare(
        real_receptor_pdb, ligand_topology, docked_ligand_mol, tmp_path / "prep",
        solvation_config=solvation_config,
    )

    assert isinstance(prepared, PreparedSystem)
    assert prepared.actual_net_charge == 0.0
    assert prepared.provenance.resolved_solvation == {
        "box_type": "dodecahedron", "box_distance_nm": 1.4, "water_model": "tip3p",
        "ion_concentration_m": 0.15, "ion_positive": "NA", "ion_negative": "CL",
    }
    assert prepared.provenance.ions_added["NA"] > 9


@pytest.mark.slow
def test_cgenff_requires_explicit_ff_dir_override(
    tmp_path, docked_ligand_mol, real_gmx_bin, real_receptor_pdb,
    real_donepezil_cgenff_files, real_cgenff_ff_dir, real_cgenff_charmm2gmx_script,
):
    """
    DD-065's own real design decision: `force_field_policy.py` never
    guesses a path for a family requiring an explicit local force-field
    directory (CGenFF) -- confirmed here by omitting `ff_dir_overrides`
    entirely and expecting a clear, actionable `PreparationError`.
    """

    _skip_if_missing(real_gmx_bin, real_receptor_pdb)
    if real_donepezil_cgenff_files is None:
        pytest.skip("real donepezil CGenFF .str/.mol2 files not available")
    if real_cgenff_ff_dir is None:
        pytest.skip("real charmm36-feb2026_cgenff-5.0.ff force-field port not available")
    if real_cgenff_charmm2gmx_script is None:
        pytest.skip("real cgenff_charmm2gmx.py script not available")

    backend = CGenFFBackend(
        str_path=real_donepezil_cgenff_files["str_path"],
        mol2_path=real_donepezil_cgenff_files["mol2_path"],
        resname="DPZ",
        ff_dir=real_cgenff_ff_dir,
        cgenff_charmm2gmx_script=real_cgenff_charmm2gmx_script,
        err_path=real_donepezil_cgenff_files["err_path"],
        timeout=120.0,
    )
    native = backend.parameterize(docked_ligand_mol, tmp_path / "param")
    ligand_topology = backend.to_gromacs_topology(native)

    engine = PreparationEngine(gmx_bin=str(real_gmx_bin), timeout=300.0)  # no ff_dir_overrides
    with pytest.raises(PreparationError, match="requires an explicit local force-field directory"):
        engine.prepare(real_receptor_pdb, ligand_topology, docked_ligand_mol, tmp_path / "prep")


# ==========================================================
# Backend-neutrality contract check (Phase 2's success criterion)
# ==========================================================


def test_preparation_engine_source_has_no_backend_identity_branching():
    """
    Real, structural (AST-based, not a fragile substring match against
    the whole file including its own explanatory docstring)
    confirmation of Phase 2's success criterion: no `if`/comparison
    node in `preparation_engine.py`'s actual code branches on
    `backend_identity` -- the only per-family behavior is a single
    dictionary lookup keyed by `force_field_family`
    (`force_field_policy.get_receptor_policy`), which is data-driven,
    not a control-flow branch on which backend produced the topology.
    """

    import ast

    import dock2md.preparation_engine as mod

    tree = ast.parse(Path(mod.__file__).read_text())
    offending = [
        node for node in ast.walk(tree)
        if isinstance(node, ast.Attribute) and node.attr == "backend_identity"
    ]
    assert not offending, "preparation_engine.py must never reference .backend_identity"
