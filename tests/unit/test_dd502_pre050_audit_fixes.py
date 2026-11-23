"""DD-502: regression tests for pre-v0.5.0 codebase audit fixes."""
from __future__ import annotations

from pathlib import Path
from unittest.mock import patch

import pytest
import yaml
from rdkit import Chem
from rdkit.Chem import AllChem

from dock2md.analysis_engine import DEFAULT_OPENMM_CAPABILITIES
from dock2md.analysis_workflow_config import (
    AnalysisWorkflowConfigError,
    load_existing_docking_config,
)
from dock2md.cli import CLI
from dock2md.complex_preparation import (
    ComplexPreparationError,
    _restore_ligand_pdb_residue_info,
    reconstruct_ligand,
)
from dock2md.docking_reliability import (
    FLAG_BROKEN_BOND,
    DockingReliability,
    with_pose_check,
)
from dock2md.engine import BuildEngine
from dock2md.exceptions import (
    BuildConfigError,
    Dock2MDError,
    FileParsingError,
    InteractionsConfigError,
    LigandPreparationError,
)
from dock2md.fingerprint_dataset import FingerprintDatasetError, build_fingerprints
from dock2md.glide_parser import discover_glide_entries
from dock2md.gnina_parser import scan_gnina_scores
from dock2md.library_filter import LibraryFilterError, _write_survivors
from dock2md.ligand_preparer import (
    LigandCandidate,
    LigandPreparer,
    load_mol2_ligand_library,
    load_smi_ligand_library,
)
from dock2md.md_quick_config import QuickMDInputs, build_quick_md_config
from dock2md.md_receptor_extraction import scan_metal_ions
from dock2md.md_workflow_config import MDWorkflowConfigError, load_md_workflow_config
from dock2md.metal_coordination import (
    MetalCoordinationError,
    UnsupportedMetalError,
    detect_coordination_sites,
    gate_structure,
)
from dock2md.rank_engine import load_rank_config
from dock2md.utils import BuildConfig, BuildMode, InteractionsConfig
from dock2md.validate_config import validate_config_file, validate_workflow_config
from dock2md.workflow_config import WorkflowConfigError, load_workflow_config

_REPO = Path(__file__).resolve().parents[2]


# ---------------------------------------------------------------------------
# Core-B1: MOL2 library loader preserves UNITY_ATOM_ATTR charges & O.co2
# ---------------------------------------------------------------------------

_PHOSPHATE_DIANION_MOL2 = """\
@<TRIPOS>MOLECULE
METHYL_PHOSPHATE_2M
 9 8 1 0 0
SMALL
GASTEIGER

@<TRIPOS>ATOM
      1 C1         -2.2000    0.0000    0.0000 C.3     1  UNL1       0.0000
      2 O1         -0.8000    0.0000    0.0000 O.3     1  UNL1       0.0000
      3 P1          0.7000    0.0000    0.0000 P.3     1  UNL1       0.0000
      4 O2          1.3000    1.3000    0.0000 O.2     1  UNL1       0.0000
      5 O3          1.3000   -1.3000    0.2000 O.co2   1  UNL1      -1.0000
      6 O4          1.3000    0.0000   -1.3000 O.co2   1  UNL1      -1.0000
      7 H1         -2.5500    0.9000    0.4000 H       1  UNL1       0.0000
      8 H2         -2.5500   -0.9000    0.4000 H       1  UNL1       0.0000
      9 H3         -2.5500    0.0000   -1.0000 H       1  UNL1       0.0000
@<TRIPOS>UNITY_ATOM_ATTR
5 1
charge -1
6 1
charge -1
@<TRIPOS>BOND
     1     1     2    1
     2     2     3    1
     3     3     4    2
     4     3     5    1
     5     3     6    1
     6     1     7    1
     7     1     8    1
     8     1     9    1
"""

_PYRIDINIUM_CARBOXYLATE_MOL2 = """\
@<TRIPOS>MOLECULE
PYR_ZWIT
 14 14 1 0 0
SMALL
GASTEIGER

@<TRIPOS>ATOM
      1 C1          1.2100    0.0000    0.0000 C.ar    1  UNL1       0.0000
      2 C2          0.6050    1.0480    0.0000 C.ar    1  UNL1       0.0000
      3 N1         -0.6050    1.0480    0.0000 N.ar    1  UNL1       1.0000
      4 C3         -1.2100    0.0000    0.0000 C.ar    1  UNL1       0.0000
      5 C4         -0.6050   -1.0480    0.0000 C.ar    1  UNL1       0.0000
      6 C5          0.6050   -1.0480    0.0000 C.ar    1  UNL1       0.0000
      7 C6         -1.3500    2.3200    0.2500 C.3     1  UNL1       0.0000
      8 C7          2.7100    0.0000    0.1500 C.2     1  UNL1       0.0000
      9 O1          3.3300    1.0800    0.4500 O.co2   1  UNL1       0.0000
     10 O2          3.3300   -1.0800   -0.2500 O.co2   1  UNL1      -1.0000
     11 H1          1.0800    1.9500    0.0000 H       1  UNL1       0.0000
     12 H2         -2.2800    0.0000    0.0000 H       1  UNL1       0.0000
     13 H3         -1.0800   -1.9500    0.0000 H       1  UNL1       0.0000
     14 H4          1.0800   -1.9500    0.0000 H       1  UNL1       0.0000
@<TRIPOS>UNITY_ATOM_ATTR
3 1
charge 1
10 1
charge -1
@<TRIPOS>BOND
     1     1     2   ar
     2     2     3   ar
     3     3     4   ar
     4     4     5   ar
     5     5     6   ar
     6     6     1   ar
     7     3     7    1
     8     1     8    1
     9     8     9   ar
    10     8    10   ar
    11     2    11    1
    12     4    12    1
    13     5    13    1
    14     6    14    1
"""


def test_core_b1_mol2_library_preserves_unity_charges_and_oco2(tmp_path):
    phos_path = tmp_path / "phosphate.mol2"
    phos_path.write_text(_PHOSPHATE_DIANION_MOL2, encoding="utf-8")
    candidates = load_mol2_ligand_library(phos_path)
    assert len(candidates) == 1
    assert candidates[0].identifier == "METHYL_PHOSPHATE_2M"
    prepared = LigandPreparer().prepare(candidates[0])
    assert Chem.GetFormalCharge(prepared.rdkit_mol) == -2
    assert sum(a.GetNumRadicalElectrons() for a in prepared.rdkit_mol.GetAtoms()) == 0

    multi_path = tmp_path / "multi_unity.mol2"
    multi_path.write_text(_PHOSPHATE_DIANION_MOL2 + "\n" + _PYRIDINIUM_CARBOXYLATE_MOL2, encoding="utf-8")
    multi = load_mol2_ligand_library(multi_path)
    assert [c.identifier for c in multi] == ["METHYL_PHOSPHATE_2M", "PYR_ZWIT"]
    p0 = LigandPreparer().prepare(multi[0])
    p1 = LigandPreparer().prepare(multi[1])
    assert Chem.GetFormalCharge(p0.rdkit_mol) == -2
    assert Chem.GetFormalCharge(p1.rdkit_mol) == 0
    assert any(a.GetAtomicNum() == 7 and a.GetFormalCharge() == 1 for a in p1.rdkit_mol.GetAtoms())
    assert any(a.GetAtomicNum() == 8 and a.GetFormalCharge() == -1 for a in p1.rdkit_mol.GetAtoms())


# ---------------------------------------------------------------------------
# Core-B2: Blank SMILES never shifts identifier into SMILES column
# ---------------------------------------------------------------------------

def test_core_b2_blank_smiles_refused_for_smi_and_not_shifted_on_load(tmp_path):
    blank_cand = LigandCandidate(
        identifier="CNC",
        id_source="user_supplied",
        original_format="smiles",
        smiles=" ",
    )
    with pytest.raises(LibraryFilterError, match="blank or unconvertible SMILES"):
        _write_survivors([blank_cand], tmp_path / "out.smi", "smi")

    csv_out = tmp_path / "out.csv"
    assert _write_survivors([blank_cand], csv_out, "csv") == 1
    assert csv_out.read_text(encoding="utf-8").splitlines() == ["identifier,smiles", "CNC,"]

    # Defense in depth on reader side: a tab-prefixed blank-SMILES row never turns "CNC" into SMILES.
    smi = tmp_path / "bad.smi"
    smi.write_text(" \tCNC\nCCO\tETHANOL\n", encoding="utf-8")
    loaded = load_smi_ligand_library(smi)
    assert len(loaded) == 2
    assert loaded[0].identifier == "CNC"
    assert loaded[0].smiles.strip() == ""
    with pytest.raises(LigandPreparationError, match="missing/blank SMILES"):
        LigandPreparer().prepare(loaded[0])
    assert loaded[1].identifier == "ETHANOL"
    assert loaded[1].smiles == "CCO"


# ---------------------------------------------------------------------------
# Core-B3: reconstruct_ligand & prepare-complex --write-ligand guards
# ---------------------------------------------------------------------------

def _ethanol_sdf(path: Path) -> Path:
    mol = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    params = AllChem.ETKDGv3()
    params.randomSeed = 7
    assert AllChem.EmbedMolecule(mol, params) == 0
    Chem.MolToMolFile(mol, str(path))
    return path


def test_core_b3_reconstruct_ligand_missing_file_solvated_and_covalent(tmp_path, monkeypatch):
    ref = _ethanol_sdf(tmp_path / "ref.sdf")

    with pytest.raises(ComplexPreparationError, match="not found"):
        reconstruct_ligand(tmp_path / "missing.pdb", ref)

    # Solvated complex with HOH and no explicit --ligand-resname must auto-detect LIG cleanly
    mol = Chem.RemoveHs(Chem.MolFromMolFile(str(ref), removeHs=False))
    conf = mol.GetConformer()
    lig_lines = []
    for idx, atom in enumerate(mol.GetAtoms(), start=1):
        pos = conf.GetAtomPosition(idx - 1)
        sym = atom.GetSymbol()
        lig_lines.append(
            f"HETATM{idx:5d}  {sym}{idx:<2d} LIG A 200    "
            f"{pos.x:8.3f}{pos.y:8.3f}{pos.z:8.3f}  1.00 20.00          {sym:>2s}\n"
        )
    protein_line = "ATOM      1  CA  ALA A   1      20.000  20.000  20.000  1.00 20.00           C\n"
    water_line = "HETATM  100  O   HOH A 500      15.000  15.000  15.000  1.00 20.00           O\n"

    solvated = tmp_path / "solvated.pdb"
    solvated.write_text(protein_line + "".join(lig_lines) + water_line + "END\n", encoding="utf-8")
    reconstructed = reconstruct_ligand(solvated, ref, ligand_resname=None)
    assert sum(1 for a in reconstructed.GetAtoms() if a.GetAtomicNum() != 1) == 3

    # Covalent adduct (CYS SG 1.80 A from first ligand carbon, no LINK): DD-432 must refuse
    p0 = conf.GetAtomPosition(0)
    cys_sg = (
        f"ATOM      1  SG  CYS A  10    "
        f"{p0.x + 1.80:8.3f}{p0.y:8.3f}{p0.z:8.3f}  1.00 20.00           S\n"
    )
    covalent = tmp_path / "covalent.pdb"
    covalent.write_text(cys_sg + "".join(lig_lines) + "END\n", encoding="utf-8")
    with pytest.raises(Dock2MDError, match="covalent|bonded|1.80|SG"):
        reconstruct_ligand(covalent, ref, ligand_resname="LIG")

    # prepare-complex --write-ligand invalid suffix refuses BEFORE writing complex output
    out_complex = tmp_path / "out_complex.pdb"
    monkeypatch.setattr(
        "sys.argv",
        [
            "dock2md", "prepare-complex",
            "-c", str(solvated),
            "-l", str(ref),
            "-o", str(out_complex),
            "--write-ligand", str(tmp_path / "bad.xyz"),
        ],
    )
    with pytest.raises(ComplexPreparationError, match="unsupported extension"):
        CLI().run()
    assert not out_complex.exists()


# ---------------------------------------------------------------------------
# Core-B4: Flat z=0 MOL2 and 3D-tagged flat SDF cannot bypass 3D embedding / DD-500
# ---------------------------------------------------------------------------

def test_core_b4_flat_z0_3d_tagged_sdf_and_mol2_trigger_embedding_and_dd500(tmp_path):
    mol = Chem.MolFromSmiles("CC(F)Cl")
    AllChem.Compute2DCoords(mol)
    flat_3d_block = Chem.MolToMolBlock(mol, kekulize=False).replace("2D", "3D", 1)
    flat_cand = LigandCandidate(
        identifier="FLAT_3D_TAG",
        id_source="user_supplied",
        original_format="sdf",
        sdf_block=flat_3d_block,
    )

    refuser = LigandPreparer(n_conformers=1, seed=42, undefined_stereo="refuse")
    with pytest.raises(LigandPreparationError) as exc_info:
        refuser.prepare(flat_cand)
    assert exc_info.value.undefined_stereo_rejection is True

    warner = LigandPreparer(n_conformers=1, seed=42, undefined_stereo="warn")
    prepared = warner.prepare(flat_cand)
    assert prepared.provenance.source_3d == "etkdg_generated"
    assert prepared.provenance.stereochemistry_source == "arbitrarily_assigned_during_embedding"
    conf = prepared.rdkit_mol.GetConformer()
    assert max(abs(conf.GetAtomPosition(i).z) for i in range(prepared.rdkit_mol.GetNumAtoms())) > 0.1


# ---------------------------------------------------------------------------
# Core-M1: altLoc monatomic metal ions caught by scan_metal_ions & metal_coordination
# ---------------------------------------------------------------------------

def test_core_m1_altloc_monatomic_metals_detected_and_gated(tmp_path):
    altloc_mo = tmp_path / "altloc_mo.pdb"
    altloc_mo.write_text(
        "ATOM      1  CA  ALA A   1      10.000  10.000  10.000  1.00 20.00           C\n"
        "HETATM   10  MO AMO  A 301       0.000   0.000   0.000  0.50 20.00          MO\n"
        "HETATM   11  MO BMO  A 301       0.300   0.000   0.000  0.50 20.00          MO\n"
        "END\n",
        encoding="utf-8",
    )
    preserved, unsupported = scan_metal_ions(altloc_mo.read_text(encoding="utf-8").splitlines())
    assert preserved == []
    assert len(unsupported) == 1 and unsupported[0]["element"] == "MO"
    with pytest.raises(UnsupportedMetalError):
        gate_structure(altloc_mo)

    altloc_zn = tmp_path / "altloc_zn.pdb"
    altloc_zn.write_text(
        "ATOM      1  NE2 HIS A  94       0.000   2.050   0.000  1.00 20.00           N\n"
        "HETATM   10 ZN  AZN  A 301       0.000   0.000   0.000  0.50 20.00          ZN\n"
        "HETATM   11 ZN  BZN  A 301       0.200   0.000   0.000  0.50 20.00          ZN\n"
        "HETATM   20  N1  LIG A 401       0.000  -2.050   0.000  1.00 20.00           N\n"
        "HETATM   21  C1  LIG A 401       0.000  -3.500   0.000  1.00 20.00           C\n"
        "END\n",
        encoding="utf-8",
    )
    sites = detect_coordination_sites(altloc_zn.read_text(encoding="utf-8").splitlines(), ligand_resname="LIG")
    assert len(sites) == 1 and sites[0].ligand_coordinating
    with pytest.raises(MetalCoordinationError):
        gate_structure(altloc_zn, ligand_resname="LIG")


# ---------------------------------------------------------------------------
# Core-M2: GNINA score-reordered models checked against physical MODEL number
# ---------------------------------------------------------------------------

def test_core_m2_gnina_reliability_checks_winning_physical_model(tmp_path):
    pdbqt = tmp_path / "gnina_reordered.pdbqt"
    pdbqt.write_text(
        "MODEL 1\n"
        "REMARK minimizedAffinity -6.0\n"
        "REMARK CNNscore 0.20\n"
        "REMARK CNNaffinity 5.0\n"
        "REMARK SMILES CC\n"
        "REMARK SMILES IDX 1 1 2 2\n"
        "ATOM      1  C1  LIG A   1       0.000   0.000   0.000  1.00  0.00     0.000 C \n"
        "ATOM      2  C2  LIG A   1       1.500   0.000   0.000  1.00  0.00     0.000 C \n"
        "ENDMDL\n"
        "MODEL 2\n"
        "REMARK minimizedAffinity -7.0\n"
        "REMARK CNNscore 0.95\n"
        "REMARK CNNaffinity 7.5\n"
        "REMARK SMILES CC\n"
        "REMARK SMILES IDX 1 1 2 2\n"
        "ATOM      1  C1  LIG A   1       0.000   0.000   0.000  1.00  0.00     0.000 C \n"
        "ATOM      2  C2  LIG A   1      18.500   0.000   0.000  1.00  0.00     0.000 C \n"
        "ENDMDL\n",
        encoding="utf-8",
    )
    records, failures = scan_gnina_scores([pdbqt], primary_score="CNNscore")
    assert not failures
    best = next(r for r in records if r.pose == 1)
    assert best.model_number == 2

    base = DockingReliability(torsdof=0, ligand_span_a=1.5, flags=())
    checked, longest = with_pose_check(base, pdbqt, best.model_number)
    assert longest == pytest.approx(18.5)
    assert FLAG_BROKEN_BOND in checked.flags

    # Conversely, if CNNscore favored intact MODEL 1, checking model_number=1 does NOT flag.
    checked_m1, longest_m1 = with_pose_check(base, pdbqt, 1)
    assert longest_m1 == pytest.approx(1.5)
    assert FLAG_BROKEN_BOND not in checked_m1.flags


# ---------------------------------------------------------------------------
# Core-M3: >100-atom ligand gets unique 4-char PDB hydrogen names
# ---------------------------------------------------------------------------

def test_core_m3_large_ligand_pdb_hydrogen_names_unique_and_4char():
    mol = Chem.MolFromSmiles("C" * 55)  # 55 carbons -> 112 hydrogens -> 167 total atoms
    for idx, atom in enumerate(mol.GetAtoms(), start=1):
        atom.SetMonomerInfo(
            Chem.AtomPDBResidueInfo(
                atomName=f"C{idx:<3d}"[:4],
                residueName="LIG",
                residueNumber=1,
                chainId="A",
                isHeteroAtom=True,
            )
        )
    mol_h = Chem.AddHs(mol, addCoords=False)
    _restore_ligand_pdb_residue_info(mol_h)
    names = []
    for atom in mol_h.GetAtoms():
        info = atom.GetPDBResidueInfo()
        assert info is not None
        raw = info.GetName()
        assert len(raw) == 4
        names.append(raw.strip())
    assert len(names) == len(set(names))


# ---------------------------------------------------------------------------
# Core-M4: Typed errors in BuildEngine and corrupt Glide .maegz
# ---------------------------------------------------------------------------

def test_core_m4_build_engine_and_corrupt_glide_raise_typed_errors(tmp_path):
    dummy_rec = tmp_path / "rec.pdb"
    dummy_rec.write_text("ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 20.00           C\n", encoding="utf-8")
    bad_maegz = tmp_path / "bad_pv.maegz"
    bad_maegz.write_bytes(b"not a gzip stream at all")

    with pytest.raises(FileParsingError):
        discover_glide_entries(bad_maegz)

    build = BuildEngine(BuildConfig(
        receptor=dummy_rec,
        docking=bad_maegz,
        ligand=None,
        poses="1",
        mode=BuildMode.MD,
        engine="glide",
        output_directory=tmp_path / "out",
    ))
    with pytest.raises(BuildConfigError) as exc_info:
        build.run()
    assert isinstance(exc_info.value, Dock2MDError)
    assert isinstance(exc_info.value, ValueError)


# ---------------------------------------------------------------------------
# CLI-B1: Quick MD OpenMM strips GROMACS-only capabilities
# ---------------------------------------------------------------------------

def test_cli_b1_quick_md_openmm_omits_gromacs_only_capabilities(tmp_path):
    cpx = tmp_path / "cpx.pdb"
    cpx.write_text("END\n", encoding="utf-8")
    lig = tmp_path / "lig.sdf"
    lig.write_text("$$$$\n", encoding="utf-8")

    cfg = build_quick_md_config(QuickMDInputs(
        complex_path=cpx, ligand_path=lig,
        str_path=None, mol2_path=None, ff_dir=None, offxml=None,
        forcefield="gaff2", identifier="LIG", ligand_resname=None,
        time_ns=1.0, temperature_k=300.0, workspace=tmp_path / "ws",
        resume=False, gmx_bin=None, nt=None, engine="openmm",
    ))
    assert cfg.engine == "openmm"
    assert cfg.analysis_capabilities == DEFAULT_OPENMM_CAPABILITIES
    assert "sasa" not in cfg.analysis_capabilities
    assert "thermodynamics" not in cfg.analysis_capabilities


# ---------------------------------------------------------------------------
# CLI-B2: rank --config supports workflow YAMLs, ranking.enabled: false, ranking: []
# ---------------------------------------------------------------------------

def test_cli_b2_rank_config_handles_workflow_yaml_and_invalid_ranking(tmp_path, monkeypatch):
    # ranking: [] -> clean WorkflowConfigError (not AttributeError)
    with pytest.raises(WorkflowConfigError, match="mapping"):
        load_rank_config(
            interactions_csv=tmp_path / "i.csv",
            final_ranking_csv=tmp_path / "r.csv",
            ranking_dict=[],
            engine="vina",
        )

    # ranking.enabled: false -> clean WorkflowConfigError
    with pytest.raises(WorkflowConfigError, match="enabled"):
        load_rank_config(
            interactions_csv=tmp_path / "i.csv",
            final_ranking_csv=tmp_path / "r.csv",
            ranking_dict={"enabled": False, "strategy": "single", "metrics": {"docking_score": {}}},
            engine="vina",
        )

    # Shipped workflow_existing_docking.yaml shape (`interactions_csv: {enabled: false, path: ...}` + `output.*`)
    cfg_path = tmp_path / "existing.yaml"
    cfg_path.write_text(
        yaml.safe_dump({
            "interactions_csv": {"enabled": False, "path": "prior/interactions.csv"},
            "output": {
                "interactions_csv": str(tmp_path / "missing_interactions.csv"),
                "final_ranking_csv": str(tmp_path / "final.csv"),
            },
            "docking": {"engine": "vina"},
            "ranking": {
                "enabled": True,
                "strategy": "single",
                "metrics": {"docking_score": {}},
            },
        }),
        encoding="utf-8",
    )
    # Must NOT crash with TypeError on dict interactions_csv; reaches normal file-not-found on output.interactions_csv
    monkeypatch.setattr("sys.argv", ["dock2md", "rank", "--config", str(cfg_path)])
    with pytest.raises(Dock2MDError, match="missing_interactions.csv"):
        CLI().run()

    # Disabled docking block (with placeholder receptor) + disabled metric with residues must not read receptor
    cfg_disabled_dock = tmp_path / "existing_disabled_dock.yaml"
    cfg_disabled_dock.write_text(
        yaml.safe_dump({
            "docking": {"enabled": False, "receptor": "nonexistent_receptor.pdbqt", "path": "dock/"},
            "interactions_csv": {"enabled": True, "path": str(tmp_path / "still_missing_in.csv")},
            "output": {
                "interactions_csv": str(tmp_path / "out_interactions.csv"),
                "final_ranking_csv": str(tmp_path / "final.csv"),
            },
            "ranking": {
                "enabled": True,
                "strategy": "single",
                "metrics": {
                    "docking_score": {"enabled": True},
                    "important_residue_coverage": {"enabled": False, "residues": ["A:GLU166"]},
                },
            },
        }),
        encoding="utf-8",
    )
    monkeypatch.setattr("sys.argv", ["dock2md", "rank", "--config", str(cfg_disabled_dock)])
    with pytest.raises(Dock2MDError, match="still_missing_in.csv"):
        CLI().run()

    # ranking: [] via CLI exits cleanly via parser.error (SystemExit(2)), never AttributeError
    bad_rank = tmp_path / "bad_rank.yaml"
    bad_rank.write_text("ranking: []\ninteractions_csv: a.csv\nfinal_ranking_csv: b.csv\n", encoding="utf-8")
    monkeypatch.setattr("sys.argv", ["dock2md", "rank", "--config", str(bad_rank)])
    with pytest.raises(SystemExit) as sys_exc:
        CLI().run()
    assert sys_exc.value.code == 2


# ---------------------------------------------------------------------------
# CLI-M1: MD config refuses deferred mmpbsa and reference_interactions w/o persistence
# ---------------------------------------------------------------------------

def test_cli_m1_md_config_refuses_deferred_mmpbsa_and_missing_interaction_persistence(tmp_path):
    cpx = tmp_path / "cpx.pdb"
    cpx.write_text("END\n", encoding="utf-8")
    lig = tmp_path / "lig.sdf"
    lig.write_text("$$$$\n", encoding="utf-8")
    exp = tmp_path / "expected.yaml"
    exp.write_text("interactions: []\n", encoding="utf-8")

    def _write_md(caps, extra_analysis=None):
        doc = {
            "engine": "gromacs",
            "complex": str(cpx),
            "system": {"mode": "complex"},
            "ligand": {"identifier": "LIG", "reference": str(lig)},
            "force_field": {"family": "GAFF2"},
            "protocol": {"production_length_ns": 1.0},
            "analysis": {"capabilities": caps, **(extra_analysis or {})},
            "output": {"workspace": str(tmp_path / "ws")},
        }
        p = tmp_path / f"md_{'_'.join(caps)}.yaml"
        p.write_text(yaml.safe_dump(doc), encoding="utf-8")
        return p

    with pytest.raises(MDWorkflowConfigError, match="deferred"):
        load_md_workflow_config(_write_md(["rmsd", "mmpbsa"]))

    with pytest.raises(MDWorkflowConfigError, match="interaction_persistence"):
        load_md_workflow_config(
            _write_md(["rmsd", "reference_interactions"], {"expected_interactions": str(exp)})
        )


# ---------------------------------------------------------------------------
# CLI-M2: Auto-detected ligand, receptor+pose, and apo metal gating
# ---------------------------------------------------------------------------

def test_cli_m2_metal_gate_ligand_resname_receptor_and_pose_and_apo(tmp_path):
    # Complex with LIG (away from ZN) and SO4 (coordinating ZN):
    # passing resolved ligand_resname="LIG" must NOT falsely refuse SO4 as ligand!
    cpx = tmp_path / "zn_so4_lig.pdb"
    cpx.write_text(
        "ATOM      1  NE2 HIS A  94       0.000   2.050   0.000  1.00 20.00           N\n"
        "HETATM   10 ZN   ZN  A 301       0.000   0.000   0.000  1.00 20.00          ZN\n"
        "HETATM   11  O1  SO4 A 302       0.000  -2.050   0.000  1.00 20.00           O\n"
        "HETATM   12  S   SO4 A 302       0.000  -3.500   0.000  1.00 20.00           S\n"
        "HETATM   20  C1  LIG A 401      20.000  20.000  20.000  1.00 20.00           C\n"
        "HETATM   21  N1  LIG A 401      21.400  20.000  20.000  1.00 20.00           N\n"
        "END\n",
        encoding="utf-8",
    )
    assert gate_structure(cpx, ligand_resname="LIG") == []

    # receptor_and_pose mode: metal sits in receptor_path, ligand sits in pose_path
    rec_zn = tmp_path / "rec_zn.pdb"
    rec_zn.write_text(
        "ATOM      1  NE2 HIS A  94       0.000   2.050   0.000  1.00 20.00           N\n"
        "HETATM   10 ZN   ZN  A 301       0.000   0.000   0.000  1.00 20.00          ZN\n"
        "END\n",
        encoding="utf-8",
    )
    pose = tmp_path / "pose.pdb"
    pose.write_text(
        "HETATM   20  N1  LIG A 401       0.000  -2.050   0.000  1.00 20.00           N\n"
        "HETATM   21  C1  LIG A 401       0.000  -3.500   0.000  1.00 20.00           C\n"
        "END\n",
        encoding="utf-8",
    )
    with pytest.raises(MetalCoordinationError):
        gate_structure(pose, ligand_resname="LIG", receptor_path=rec_zn)

    # apo mode: refuses unsupported MO, allows ZN+SO4 without false ligand refusal
    apo_mo = tmp_path / "apo_mo.pdb"
    apo_mo.write_text(
        "ATOM      1  CA  ALA A   1      10.000  10.000  10.000  1.00 20.00           C\n"
        "HETATM   10  MO  MO  A 301       0.000   0.000   0.000  1.00 20.00          MO\n"
        "END\n",
        encoding="utf-8",
    )
    with pytest.raises(UnsupportedMetalError):
        gate_structure(apo_mo, apo=True)
    assert gate_structure(cpx, apo=True) == []


# ---------------------------------------------------------------------------
# CLI-M3: Typed refusals instead of raw FileNotFoundError/IsADirectoryError/ValueError/KeyError
# ---------------------------------------------------------------------------

def test_cli_m3_typed_refusals_across_cli_loader_utils_and_fingerprints(tmp_path, monkeypatch):
    monkeypatch.setattr(
        "sys.argv",
        ["dock2md", "profile-template", "--complex", str(tmp_path / "missing.pdb"), "-o", str(tmp_path / "out.csv")],
    )
    with pytest.raises(ComplexPreparationError, match="not found"):
        CLI().run()

    _kind, report = validate_config_file(tmp_path, kind="auto")
    assert report.ok is False and any("directory" in e.lower() for e in report.errors)

    with pytest.raises(WorkflowConfigError, match="directory"):
        load_workflow_config(tmp_path)

    bad_types = tmp_path / "bad_types.yaml"
    bad_types.write_text("receptor: 123\nligands: CCO\noutput: {interactions_csv: out.csv}\n", encoding="utf-8")
    with pytest.raises(WorkflowConfigError, match="path string"):
        load_workflow_config(bad_types)

    with pytest.raises(InteractionsConfigError) as ic_exc:
        InteractionsConfig(
            csv_output=tmp_path / "i.csv",
            interactions_csv_input=tmp_path / "in.csv",
            top_percent=150.0,
        )
    assert isinstance(ic_exc.value, Dock2MDError) and isinstance(ic_exc.value, ValueError)

    with pytest.raises(FingerprintDatasetError, match="missing required column"):
        build_fingerprints(interaction_rows=[], summary_rows=[{"identifier": "A"}])


# ---------------------------------------------------------------------------
# CLI-M4: Strict YAML booleans in analysis_workflow_config & validate_config preflight
# ---------------------------------------------------------------------------

def test_cli_m4_strict_booleans_and_validate_config_preflight(tmp_path):
    cfg = tmp_path / "bad_bool.yaml"
    cfg.write_text(
        yaml.safe_dump({
            "docking": {"enabled": "false", "receptor": "rec.pdb", "path": "dock/"},
            "output": {"interactions_csv": "out.csv"},
        }),
        encoding="utf-8",
    )
    with pytest.raises(AnalysisWorkflowConfigError, match="boolean"):
        load_existing_docking_config(cfg)

    # validate_workflow_config catches FingerprintDatasetError inside ValidationReport
    wf = tmp_path / "wf.yaml"
    wf.write_text("receptor: r.pdb\nligands: CCO\n", encoding="utf-8")
    with patch("dock2md.validate_config.load_workflow_config", side_effect=FingerprintDatasetError("corrupt fp")):
        rep = validate_workflow_config(wf)
    assert rep.ok is False and "corrupt fp" in rep.errors[0]

    # validate_config_file(kind="interactions") runs resolve_reference_preflight
    inter_cfg = tmp_path / "inter.yaml"
    inter_cfg.write_text(
        yaml.safe_dump({
            "interactions_csv": {"enabled": True, "path": str(tmp_path / "in.csv")},
            "output": {"interactions_csv": str(tmp_path / "out.csv")},
        }),
        encoding="utf-8",
    )
    with patch("dock2md.validate_config.resolve_reference_preflight", side_effect=Dock2MDError("bad ref")):
        _k, rep2 = validate_config_file(inter_cfg, kind="interactions")
    assert rep2.ok is False and "bad ref" in rep2.errors[0]


# ---------------------------------------------------------------------------
# Release-M1..M4: packaging & documentation alignment
# ---------------------------------------------------------------------------

def test_release_m3_manifest_includes_locks_and_colab_envs():
    manifest_lines = [
        ln.strip()
        for ln in (_REPO / "MANIFEST.in").read_text(encoding="utf-8").splitlines()
        if ln.strip() and not ln.lstrip().startswith("#")
    ]
    assert "graft locks" in manifest_lines
    assert "include colab/environment-colab-*.yml" in manifest_lines
    assert not any(ln.startswith(("graft colab", "recursive-include colab")) for ln in manifest_lines)


# ---------------------------------------------------------------------------
# Dual-review follow-up regressions (Carbon B1, M2-M4; Opus M2, L4, L6, L9)
# ---------------------------------------------------------------------------

_SULFONATE_NO_UNITY_MOL2 = """\
@<TRIPOS>MOLECULE
METHANESULFONATE
 8 7 1 0 0
SMALL
NO_CHARGES

@<TRIPOS>ATOM
      1 C1         -1.8000    0.0000    0.0000 C.3     1  LIG        0.0000
      2 S1          0.0000    0.0000    0.0000 S.o2    1  LIG        0.0000
      3 O1          0.5000    1.4000    0.0000 O.co2   1  LIG        0.0000
      4 O2          0.5000   -0.7000    1.2000 O.co2   1  LIG        0.0000
      5 O3          0.5000   -0.7000   -1.2000 O.co2   1  LIG        0.0000
      6 H1         -2.1500    0.9000    0.4000 H       1  LIG        0.0000
      7 H2         -2.1500   -0.9000    0.4000 H       1  LIG        0.0000
      8 H3         -2.1500    0.0000   -1.0000 H       1  LIG        0.0000
@<TRIPOS>BOND
     1     1     2    1
     2     2     3   ar
     3     2     4   ar
     4     2     5   ar
     5     1     6    1
     6     1     7    1
     7     1     8    1
"""


def test_review_b1_multi_record_sulfonate_mol2_without_unity_preserves_charge(tmp_path):
    multi = tmp_path / "sulfonate_multi.mol2"
    multi.write_text(_SULFONATE_NO_UNITY_MOL2 + "\n" + _SULFONATE_NO_UNITY_MOL2, encoding="utf-8")
    candidates = load_mol2_ligand_library(multi)
    assert len(candidates) == 2
    for cand in candidates:
        prep = LigandPreparer().prepare(cand)
        assert Chem.GetFormalCharge(prep.rdkit_mol) == -1
        assert sum(a.GetNumRadicalElectrons() for a in prep.rdkit_mol.GetAtoms()) == 0


def test_review_core_b4_flat_z0_mol2_refused_under_dd500(tmp_path):
    flat_mol2 = tmp_path / "flat_chiral.mol2"
    flat_mol2.write_text(
        "@<TRIPOS>MOLECULE\n"
        "FLAT_CHIRAL\n"
        " 5 4 1 0 0\n"
        "SMALL\n"
        "NO_CHARGES\n\n"
        "@<TRIPOS>ATOM\n"
        "      1 C1          0.0000    0.0000    0.0000 C.3     1  LIG        0.0000\n"
        "      2 C2          1.5000    0.0000    0.0000 C.3     1  LIG        0.0000\n"
        "      3 F1         -0.7500    1.2000    0.0000 F       1  LIG        0.0000\n"
        "      4 Cl1        -0.7500   -1.2000    0.0000 Cl      1  LIG        0.0000\n"
        "      5 H1          0.0000    0.5000    0.0000 H       1  LIG        0.0000\n"
        "@<TRIPOS>BOND\n"
        "     1     1     2    1\n"
        "     2     1     3    1\n"
        "     3     1     4    1\n"
        "     4     1     5    1\n",
        encoding="utf-8",
    )
    cands = load_mol2_ligand_library(flat_mol2)
    refuser = LigandPreparer(n_conformers=1, seed=42, undefined_stereo="refuse")
    with pytest.raises(LigandPreparationError) as exc_info:
        refuser.prepare(cands[0])
    assert exc_info.value.undefined_stereo_rejection is True


def test_review_opus_m2_pipeline_gnina_model_number_and_representative_recheck(tmp_path, monkeypatch):
    from types import SimpleNamespace
    from unittest.mock import MagicMock

    from dock2md import run_engine
    from dock2md.docking_engine_adapter import get_engine_adapter
    from dock2md.run_engine import pipeline as pipeline_module

    raw_output = tmp_path / "lig_out.pdbqt"
    raw_output.write_text(
        "MODEL 1\n"
        "REMARK minimizedAffinity -6.0\n"
        "REMARK CNNscore 0.20\n"
        "REMARK CNNaffinity 9.0\n"
        "REMARK SMILES CC\n"
        "REMARK SMILES IDX 1 1 2 2\n"
        "ATOM      1  C1  LIG A   1       0.000   0.000   0.000  1.00  0.00     0.000 C \n"
        "ATOM      2  C2  LIG A   1       1.500   0.000   0.000  1.00  0.00     0.000 C \n"
        "ENDMDL\n"
        "MODEL 2\n"
        "REMARK minimizedAffinity -7.0\n"
        "REMARK CNNscore 0.95\n"
        "REMARK CNNaffinity 5.0\n"
        "REMARK SMILES CC\n"
        "REMARK SMILES IDX 1 1 2 2\n"
        "ATOM      1  C1  LIG A   1       0.000   0.000   0.000  1.00  0.00     0.000 C \n"
        "ATOM      2  C2  LIG A   1      18.500   0.000   0.000  1.00  0.00     0.000 C \n"
        "ENDMDL\n",
        encoding="utf-8",
    )
    native_ligand = tmp_path / "lig.pdbqt"
    native_ligand.write_text(
        "ATOM      1  C1  LIG A   1       0.000   0.000   0.000  1.00  0.00     0.000 C \n"
        "ATOM      2  C2  LIG A   1       1.500   0.000   0.000  1.00  0.00     0.000 C \n"
        "TORSDOF 0\n",
        encoding="utf-8",
    )

    ligand_preparer = MagicMock()
    prepared = MagicMock()
    prepared.write_sdf.return_value = tmp_path / "ref.sdf"
    ligand_preparer.prepare.return_value = prepared
    runner = MagicMock()
    runner.prepare_ligand.return_value = native_ligand
    runner.execute.return_value = raw_output
    build_engine = MagicMock()
    build_engine.config = SimpleNamespace(docking=None, ligand=None, container_entry=None)
    monkeypatch.setattr(pipeline_module, "_retain_ligand_files", lambda **kw: None)
    adapter = get_engine_adapter("gnina", gnina_score="CNNscore")
    candidate = SimpleNamespace(identifier="LIG1", docking_ready_pdbqt=None)

    # Case 1: primary metric is docking_score (CNNscore) -> best=pose 1 (MODEL 2, broken 18.5 A)
    res_broken = run_engine._execute_candidate_pipeline(
        candidate_index=0, candidate=candidate,
        receptor=tmp_path / "rec.pdb", box=SimpleNamespace(size=(20.0, 20.0, 20.0)),
        ligand_preparer=ligand_preparer, runner=runner,
        engine_adapter=adapter, build_engine=build_engine,
        score_threshold=0.0, ranking_active=False, ranking_primary_metric=None,
        eligibility_expression=None, engine_name="gnina", gnina_score="cnnscore",
        keep_complexes=None, keep_raw_docking_output=tmp_path / "poses",
        keep_prepared_inputs=None, dock_only=True,
    )
    assert res_broken.summary_record.pose == 1
    assert FLAG_BROKEN_BOND in (res_broken.summary_record.docking_reliability_flags or "")

    # Case 2: ranking selects CNNaffinity -> representative=pose 2 (MODEL 1, intact 1.5 A);
    # re-checking from base_reliability must clear the broken_bond_pose flag!
    res_intact = run_engine._execute_candidate_pipeline(
        candidate_index=0, candidate=candidate,
        receptor=tmp_path / "rec.pdb", box=SimpleNamespace(size=(20.0, 20.0, 20.0)),
        ligand_preparer=ligand_preparer, runner=runner,
        engine_adapter=adapter, build_engine=build_engine,
        score_threshold=0.0, ranking_active=True, ranking_primary_metric="cnn_affinity",
        eligibility_expression=None, engine_name="gnina", gnina_score="cnnscore",
        keep_complexes=None, keep_raw_docking_output=tmp_path / "poses",
        keep_prepared_inputs=None, dock_only=True,
    )
    assert res_intact.summary_record.pose == 2
    assert FLAG_BROKEN_BOND not in (res_intact.summary_record.docking_reliability_flags or "")


def test_review_m4_dirs_cgenff_openmm_and_bounded_h_names(tmp_path):
    from dock2md.complex_preparation import _MAX_PDB_HYDROGEN_COUNTER, _format_pdb_hydrogen_name
    from dock2md.docking_reliability import _pose_block

    with pytest.raises(AnalysisWorkflowConfigError, match="directory"):
        load_existing_docking_config(tmp_path)

    with pytest.raises(MDWorkflowConfigError, match="directory"):
        load_md_workflow_config(tmp_path)

    cpx = tmp_path / "cpx.pdb"
    cpx.write_text("END\n", encoding="utf-8")
    lig = tmp_path / "lig.sdf"
    lig.write_text("$$$$\n", encoding="utf-8")
    str_f = tmp_path / "lig.str"
    str_f.write_text("* str\n", encoding="utf-8")
    mol2_f = tmp_path / "lig.mol2"
    mol2_f.write_text("@<TRIPOS>MOLECULE\n", encoding="utf-8")
    ff_dir = tmp_path / "charmm36.ff"
    ff_dir.mkdir()

    # Quick MD rejects directory passed to --complex and rejects charmm36 + openmm
    with pytest.raises(MDWorkflowConfigError, match="directory"):
        build_quick_md_config(QuickMDInputs(
            complex_path=tmp_path, ligand_path=lig,
            str_path=None, mol2_path=None, ff_dir=None, offxml=None,
            forcefield="gaff2", identifier="LIG", ligand_resname=None,
            time_ns=1.0, temperature_k=300.0, workspace=tmp_path / "ws",
            resume=False, gmx_bin=None, nt=None, engine="gromacs",
        ))
    with pytest.raises(MDWorkflowConfigError, match="GROMACS-only"):
        build_quick_md_config(QuickMDInputs(
            complex_path=cpx, ligand_path=lig,
            str_path=str_f, mol2_path=mol2_f, ff_dir=ff_dir, offxml=None,
            forcefield="charmm36", identifier="LIG", ligand_resname=None,
            time_ns=1.0, temperature_k=300.0, workspace=tmp_path / "ws",
            resume=False, gmx_bin=None, nt=None, engine="openmm",
        ))

    # Bounded PDB H-name space + base-36 formatting
    assert _format_pdb_hydrogen_name(1000) == "H000"
    assert _format_pdb_hydrogen_name(_MAX_PDB_HYDROGEN_COUNTER) == "HZZZ"
    with pytest.raises(ComplexPreparationError, match="maximum number"):
        _format_pdb_hydrogen_name(_MAX_PDB_HYDROGEN_COUNTER + 1)

    # _pose_block unnumbered MODEL fallback
    _hdr, blk2 = _pose_block("MODEL\nATOM 1\nENDMDL\nMODEL\nATOM 2\nENDMDL\n", 2)
    assert "ATOM 2" in blk2 and "ATOM 1" not in blk2

