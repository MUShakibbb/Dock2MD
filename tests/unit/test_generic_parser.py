"""
Unit tests for generic_parser.py / GenericPoseEngineAdapter (DD-102).

Covers the two real correctness findings made while implementing this
against real files (see docs/DESIGN_DECISIONS.md DD-102):

* a `.pdb` pose is always treated as coordinates-only (no bond-order
  representation exists in PDB at all).
* a `.sdf`/`.mol2` pose needs BOTH a non-empty bond table AND at least
  one explicit hydrogen atom before its own chemistry is trusted
  directly -- a real heavy-atom-only ligand SDF (e.g. one extracted
  from a PDB's own HETATM records) has bonds but no hydrogens, and
  trusting it directly would silently reintroduce the exact
  heavy-atom-only defect class DD-082/083 already fixed elsewhere.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from dock2md.docking_engine_adapter import GenericPoseEngineAdapter, get_engine_adapter
from dock2md.exceptions import FileParsingError
from dock2md.generic_parser import (
    discover_generic_files,
    identify_generic_file,
    parse_generic_pose,
    scan_generic_scores,
)
from dock2md.models import DockingUnit
from dock2md.utils import BuildConfig, InteractionsConfig

# A real, RDKit-embedded, fully hydrogenated ethanol molecule -- used
# to build both a "chemistry-defined" fixture (with H's) and a
# "coordinates-only" one (H's stripped before writing), from the same
# real chemistry.
_MOL_WITH_H = Chem.AddHs(Chem.MolFromSmiles("CCO"))
AllChem.EmbedMolecule(_MOL_WITH_H, randomSeed=1)


def _write_sdf(path: Path, mol) -> None:
    path.write_text(Chem.MolToMolBlock(mol) + "$$$$\n", encoding="utf-8")


def _write_pdb_complex(path: Path) -> None:
    """
    A minimal real-shaped complex PDB: one protein residue plus one
    non-standard HETATM ligand residue ('LIG') -- exactly the shape
    `ComplexLigandParser` (reused by the generic PDB pose path)
    already auto-detects for the `compare` command.
    """

    path.write_text(
        "ATOM      1  N   ALA A   1      11.104  13.207   2.100  1.00 20.00           N\n"
        "ATOM      2  CA  ALA A   1      12.560  13.207   2.100  1.00 20.00           C\n"
        "HETATM    3  C1  LIG A 200      20.000  20.000   2.000  1.00 20.00           C\n"
        "HETATM    4  C2  LIG A 200      21.500  20.000   2.000  1.00 20.00           C\n"
        "HETATM    5  O1  LIG A 200      22.200  21.300   2.000  1.00 20.00           O\n"
        "END\n",
        encoding="utf-8",
    )


class TestDiscoverGenericFiles:
    def test_discovers_every_supported_extension_sorted(self, tmp_path: Path):
        (tmp_path / "b.mol2").write_text("", encoding="utf-8")
        (tmp_path / "a.pdb").write_text("", encoding="utf-8")
        (tmp_path / "c.sdf").write_text("", encoding="utf-8")
        (tmp_path / "ignored.pdbqt").write_text("", encoding="utf-8")
        (tmp_path / "ignored.txt").write_text("", encoding="utf-8")

        found = discover_generic_files(tmp_path)

        assert [p.name for p in found] == ["a.pdb", "b.mol2", "c.sdf"]

    def test_single_file_path_accepted_directly(self, tmp_path: Path):
        target = tmp_path / "pose.pdb"
        target.write_text("", encoding="utf-8")

        assert discover_generic_files(target) == [target]

    def test_single_file_path_rejects_unsupported_extension(self, tmp_path: Path):
        target = tmp_path / "pose.pdbqt"
        target.write_text("", encoding="utf-8")

        assert discover_generic_files(target) == []


class TestIdentifyGenericFile:
    def test_matches_existing_compound_identity_convention(self, tmp_path: Path):
        target = tmp_path / "cid3152_pose.sdf"
        target.write_text("", encoding="utf-8")

        assert identify_generic_file(target) == "3152"


class TestScanGenericScores:
    def test_always_empty(self, tmp_path: Path):
        records, failures = scan_generic_scores([tmp_path / "a.sdf", tmp_path / "b.pdb"])

        assert records == []
        assert failures == []


class TestParsePdbPose:
    def test_extracts_ligand_heteroatoms_as_coordinates_only(self, tmp_path: Path):
        target = tmp_path / "complex.pdb"
        _write_pdb_complex(target)

        pose = parse_generic_pose(target, 1)

        assert pose.chemistry is None
        assert pose.pose_number == 1
        assert {atom.name for atom in pose.atoms} == {"C1", "C2", "O1"}
        assert all(atom.element in ("C", "O") for atom in pose.atoms)

    def test_pose_other_than_one_raises(self, tmp_path: Path):
        target = tmp_path / "complex.pdb"
        _write_pdb_complex(target)

        with pytest.raises(FileParsingError, match="only supports pose 1"):
            parse_generic_pose(target, 2)

    def test_no_ligand_like_hetatm_raises(self, tmp_path: Path):
        target = tmp_path / "apo.pdb"
        target.write_text(
            "ATOM      1  N   ALA A   1      11.104  13.207   2.100  1.00 20.00           N\nEND\n",
            encoding="utf-8",
        )

        with pytest.raises(FileParsingError):
            parse_generic_pose(target, 1)

    def test_common_crystallization_additive_excluded_not_picked(self, tmp_path: Path):
        """
        DD-108: detection now delegates to `identify_receptor_bound_
        ligand` (DD-054D/DD-107), which knows SO4 is a common
        crystallization artifact (PLIP's `biolip_list`) -- unlike the
        old `ComplexLigandParser`-based selection (largest HETATM group
        wins), which had no such awareness and could have silently
        picked the wrong residue if it happened to be the biggest one.
        """
        target = tmp_path / "complex.pdb"
        target.write_text(
            "ATOM      1  N   ALA A   1      11.104  13.207   2.100  1.00 20.00           N\n"
            "HETATM    2  C1  LIG A 200      20.000  20.000   2.000  1.00 20.00           C\n"
            "HETATM    3  C2  LIG A 200      21.500  20.000   2.000  1.00 20.00           C\n"
            "HETATM    4  O1  LIG A 200      22.200  21.300   2.000  1.00 20.00           O\n"
            "HETATM    5  S   SO4 A 300       5.000   5.000   5.000  1.00 20.00           S\n"
            "HETATM    6  O1  SO4 A 300       6.000   5.000   5.000  1.00 20.00           O\n"
            "HETATM    7  O2  SO4 A 300       5.000   6.000   5.000  1.00 20.00           O\n"
            "HETATM    8  O3  SO4 A 300       5.000   5.000   6.000  1.00 20.00           O\n"
            "END\n",
            encoding="utf-8",
        )

        pose = parse_generic_pose(target, 1)

        assert {atom.residue_name for atom in pose.atoms} == {"LIG"}
        assert len(pose.atoms) == 3

    def test_ambiguous_complex_raises_rather_than_silently_picking_largest(self, tmp_path: Path):
        """
        Two genuine, non-artifact HETATM candidates (neither in PLIP's
        biolip_list) -- must refuse, not silently pick one, unlike the
        old `ComplexLigandParser` behavior this replaced.
        """
        target = tmp_path / "complex.pdb"
        target.write_text(
            "ATOM      1  N   ALA A   1      11.104  13.207   2.100  1.00 20.00           N\n"
            "HETATM    2  C1  LIG A 200      20.000  20.000   2.000  1.00 20.00           C\n"
            "HETATM    3  C1  ZZZ A 300       5.000   5.000   5.000  1.00 20.00           C\n"
            "END\n",
            encoding="utf-8",
        )

        with pytest.raises(FileParsingError, match="Multiple possible ligand candidates found"):
            parse_generic_pose(target, 1)

    def test_biolip_listed_target_ligand_needs_qualified_override(self, tmp_path: Path):
        """
        A real regression this test guards against: a ligand that IS
        the deliberate target can also be a PLIP `biolip_list` entry
        (e.g. folic acid, VAL-004's real 1RA2 validation case -- it is
        both a common crystallization/cryoprotection additive elsewhere
        AND a genuine ligand here). Auto-detection correctly excludes
        it and finds no candidate; a BARE resname override still can't
        find it either (bare overrides only match already-surviving
        candidates); the fully-qualified CHAIN:RESNAME:RESNUM form is
        required to bypass the exclusion as a deliberate override.
        """
        target = tmp_path / "complex.pdb"
        target.write_text(
            "ATOM      1  N   ALA A   1      11.104  13.207   2.100  1.00 20.00           N\n"
            "HETATM    2  S   SO4 A 300       5.000   5.000   5.000  1.00 20.00           S\n"
            "END\n",
            encoding="utf-8",
        )

        with pytest.raises(FileParsingError, match="No automatic ligand candidate found"):
            parse_generic_pose(target, 1)

        with pytest.raises(FileParsingError, match="does not match any automatically-detected"):
            parse_generic_pose(target, 1, ligand_resname="SO4")

        pose = parse_generic_pose(target, 1, ligand_resname="A:SO4:300")
        assert {atom.residue_name for atom in pose.atoms} == {"SO4"}


class TestParseChemistryPose:
    def test_bonds_and_hydrogens_present_uses_chemistry_directly(self, tmp_path: Path):
        target = tmp_path / "pose.sdf"
        _write_sdf(target, _MOL_WITH_H)

        pose = parse_generic_pose(target, 1)

        assert pose.chemistry is not None
        assert pose.chemistry.bonds
        assert pose.chemistry.total_atom_count > pose.chemistry.heavy_atom_count
        assert len(pose.atoms) == _MOL_WITH_H.GetNumAtoms()

    def test_bonds_present_but_no_hydrogens_falls_back_to_coordinates_only(self, tmp_path: Path):
        """
        The real correctness finding this DD-102 implementation made
        against a genuine heavy-atom-only ligand SDF: a bond table
        alone is not sufficient evidence of trustworthy chemistry.
        """

        heavy_only = Chem.RemoveHs(_MOL_WITH_H)
        target = tmp_path / "pose.sdf"
        _write_sdf(target, heavy_only)

        pose = parse_generic_pose(target, 1)

        assert pose.chemistry is None
        assert len(pose.atoms) == heavy_only.GetNumAtoms()

    def test_pose_other_than_one_raises(self, tmp_path: Path):
        target = tmp_path / "pose.sdf"
        _write_sdf(target, _MOL_WITH_H)

        with pytest.raises(FileParsingError, match="only supports pose 1"):
            parse_generic_pose(target, 2)


class TestGenericPoseEngineAdapter:
    def test_registered_under_generic(self):
        adapter = get_engine_adapter("generic")

        assert isinstance(adapter, GenericPoseEngineAdapter)
        assert adapter.engine_name == "generic"
        assert adapter.container_backed is False
        assert adapter.identity_shared_across_units is False

    def test_full_adapter_roundtrip_for_pdb_pose(self, tmp_path: Path):
        target = tmp_path / "complex.pdb"
        _write_pdb_complex(target)
        adapter = GenericPoseEngineAdapter()

        units = adapter.discover(tmp_path)
        assert units == [DockingUnit(path=target)]
        assert adapter.identify(units[0]) == "complex"

        records, failures = adapter.scan_scores(units)
        assert records == [] and failures == []

        pose = adapter.parse_pose(units[0], 1)
        assert pose.chemistry is None
        assert len(pose.atoms) == 3

    def test_ligand_resname_override_threaded_through_get_engine_adapter(self, tmp_path: Path):
        target = tmp_path / "complex.pdb"
        target.write_text(
            "ATOM      1  N   ALA A   1      11.104  13.207   2.100  1.00 20.00           N\n"
            "HETATM    2  S   SO4 A 300       5.000   5.000   5.000  1.00 20.00           S\n"
            "END\n",
            encoding="utf-8",
        )
        adapter = get_engine_adapter("generic", generic_ligand_resname="A:SO4:300")
        assert isinstance(adapter, GenericPoseEngineAdapter)
        assert adapter.ligand_resname == "A:SO4:300"

        pose = adapter.parse_pose(DockingUnit(path=target), 1)
        assert {atom.residue_name for atom in pose.atoms} == {"SO4"}


class TestEngineScopeBoundary:
    """
    DD-102's frozen scope boundary: `--engine generic` is valid for
    `build`/`batch` (both construct `BuildConfig`) only. Every command
    that ranks or gates on score (`interactions`/`screen`/`rank`/
    `dock`) keeps the plain `SUPPORTED_ENGINES` choice list and must
    reject it -- confirmed here at the config-validation layer (the
    CLI's own `--engine` argparse `choices` list provides the same
    rejection one layer up, confirmed manually against a real `dock2md
    interactions --engine generic` invocation).
    """

    def test_build_config_accepts_generic(self):
        config = BuildConfig(receptor=Path("r.pdb"), docking=Path("d.sdf"), engine="generic")

        assert config.engine == "generic"

    def test_interactions_config_rejects_generic(self):
        with pytest.raises(ValueError, match="generic"):
            InteractionsConfig(
                receptor=Path("r.pdb"), docking=Path("d.sdf"),
                csv_output=Path("out.csv"), engine="generic",
            )
