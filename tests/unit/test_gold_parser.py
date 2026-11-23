"""
Unit tests for gold_parser.py / GoldEngineAdapter (DD-096).

Real fixture-audited FACTS this module's parser encodes (confirmed
directly against a real GOLD 5.3.0 self-run, PubChem CID 3152,
`gold_fitfunc_path = plp`, before this test module was written -- see
docs/DESIGN_DECISIONS.md DD-096):

* real ranked order for the 10 real solution files was
  [1, 4, 6, 2, 8, 7, 9, 10, 5, 3] (by descending `Gold.PLP.Fitness`),
  NOT numeric filename order -- reproduced here with a synthetic
  fixture using the exact real score values from that run, mirroring
  the same disagreement between filename order and rank order.
* the real `Gold.PLP.Fitness` value for solution 1 was 38.8441, its
  `Gold.PLP.PLP` decomposition term was -40.4470, `Gold.Version` was
  "5.3.0" -- all reused verbatim as synthetic-fixture values here.

GOLD's own real SDF output is not committed verbatim (CCDC-licensed
tool output) -- synthetic fixtures below reproduce the real property-
tag STRUCTURE and real score VALUES confirmed above, matching this
project's existing `test_charmm_gui_project.py` placeholder-content
convention for licensing-sensitive real tool output.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from dock2md.docking_engine_adapter import GoldEngineAdapter, get_engine_adapter
from dock2md.docking_scores import ScoreScanFailure
from dock2md.exceptions import DockingScoreError, FileParsingError
from dock2md.gold_parser import (
    discover_gold_files,
    identify_gold_file,
    parse_gold_pose,
    scan_gold_scores,
)
from dock2md.models import DockingUnit, ScoreDirection

# Real molblock text (ethanol, ETKDG-embedded) -- the actual chemistry
# is irrelevant to score/discovery/ranking mechanics; used purely as a
# real, RDKit-parseable 3D molblock body.
_MOL = Chem.AddHs(Chem.MolFromSmiles("CCO"))
AllChem.EmbedMolecule(_MOL, randomSeed=1)
_MOLBLOCK = Chem.MolToMolBlock(_MOL)


def _sdf_text(*, fitness: dict[str, float], version: str | None = "5.3.0", extra_props: dict[str, str] | None = None) -> str:
    """One real-shaped GOLD solution SDF: a molblock plus `Gold.*` SD
    tags, exactly the property-block shape confirmed on the real
    fixture (`> <Gold.PLP.Fitness>\\nvalue\\n\\n`, etc.)."""

    lines = [_MOLBLOCK.rstrip("\n"), ""]
    if version is not None:
        lines += [f"> <Gold.Version>", version, ""]
    for name, value in fitness.items():
        lines += [f"> <Gold.{name}.Fitness>", str(value), ""]
    for tag, value in (extra_props or {}).items():
        lines += [f"> <{tag}>", value, ""]
    lines.append("$$$$")
    lines.append("")
    return "\n".join(lines)


def _write(path: Path, **kwargs) -> Path:
    path.write_text(_sdf_text(**kwargs))
    return path


# ==========================================================
# Discovery
# ==========================================================


def test_discover_finds_gold_soln_files_only(tmp_path):
    _write(tmp_path / "gold_soln_lig_m1_1.sdf", fitness={"PLP": 38.8441})
    (tmp_path / "gold_soln_lig_m1_1.sdf.lnk").write_bytes(b"\x00not a real sdf")
    (tmp_path / "gold.conf").write_text("gold_fitfunc_path = plp\n")
    (tmp_path / "bestranking.lst").write_text("# not a pose file\n")

    discovered = discover_gold_files(tmp_path)
    assert discovered == [tmp_path / "gold_soln_lig_m1_1.sdf"]


def test_discover_sorted_deterministic(tmp_path):
    for n in (10, 2, 1):
        _write(tmp_path / f"gold_soln_lig_m1_{n}.sdf", fitness={"PLP": 30.0})
    discovered = discover_gold_files(tmp_path)
    assert [p.name for p in discovered] == sorted(p.name for p in discovered)


# ==========================================================
# Identity
# ==========================================================


def test_identify_strips_gold_solution_suffix(tmp_path):
    """gold_soln_/_m<N>_<solution> stripped; CID-style detection is CompoundIdentity.from_docking_filename's
    own existing behavior, unchanged/reused here, not reimplemented."""
    path = _write(tmp_path / "gold_soln_Conformer3D_CID_3152_m1_7.sdf", fitness={"PLP": 30.0})
    assert identify_gold_file(path) == "Conformer3D_CID_3152"


def test_identify_non_cid_stem(tmp_path):
    path = _write(tmp_path / "gold_soln_my_ligand_m1_1.sdf", fitness={"PLP": 30.0})
    assert identify_gold_file(path) == "my_ligand"


def test_malformed_filename_raises(tmp_path):
    path = _write(tmp_path / "not_a_gold_file.sdf", fitness={"PLP": 30.0})
    with pytest.raises(DockingScoreError, match="does not match"):
        identify_gold_file(path)


# ==========================================================
# Real-value regression: ranking is not filename order
# ==========================================================

# Real values from the actual GOLD 5.3.0/ChemPLP run this module's
# docstring describes -- solution index -> real Gold.PLP.Fitness.
_REAL_SOLUTION_SCORES = {
    1: 38.8441, 2: 37.2270, 3: 25.3333, 4: 37.4832, 5: 28.0579,
    6: 37.3727, 7: 34.7666, 8: 37.0683, 9: 32.2214, 10: 29.0968,
}
_REAL_RANK_ORDER_SOLUTIONS = [1, 4, 6, 2, 8, 7, 9, 10, 5, 3]


@pytest.fixture
def real_valued_gold_dir(tmp_path):
    for solution, score in _REAL_SOLUTION_SCORES.items():
        _write(
            tmp_path / f"gold_soln_Conformer3D_CID_3152_m1_{solution}.sdf",
            fitness={"PLP": score},
            extra_props={
                "Gold.PLP.PLP": str(-score - 2.3),
                "Gold.PLP.part.hbond": "0.0000",
                "Gold.Id.Protein": "ID|ID_protein|mol2",
            },
        )
    return tmp_path


def test_rank_matches_real_run_order(real_valued_gold_dir):
    files = discover_gold_files(real_valued_gold_dir)
    records, failures = scan_gold_scores(files)
    assert failures == []
    assert len(records) == 10

    ranked = sorted(records, key=lambda r: r.pose)
    solution_by_rank = [
        int(r.docking_file.stem.rsplit("_", 1)[1]) for r in ranked
    ]
    assert solution_by_rank == _REAL_RANK_ORDER_SOLUTIONS


def test_filename_solution_index_is_not_rank(real_valued_gold_dir):
    """Real evidence: solution 4 is rank 2, not rank 4 -- filename order != rank order."""

    files = discover_gold_files(real_valued_gold_dir)
    records, _ = scan_gold_scores(files)
    solution4 = next(r for r in records if r.docking_file.name.endswith("_4.sdf"))
    assert solution4.pose == 2


def test_all_records_share_identity_and_engine_metadata(real_valued_gold_dir):
    files = discover_gold_files(real_valued_gold_dir)
    records, _ = scan_gold_scores(files)
    assert {r.identifier for r in records} == {"Conformer3D_CID_3152"}
    assert {r.score.name for r in records} == {"PLP"}
    assert {r.score_property for r in records} == {"Gold.PLP.Fitness"}
    assert {r.engine_version for r in records} == {"5.3.0"}
    assert all(r.score.direction == ScoreDirection.HIGHER_IS_BETTER for r in records)
    assert all(r.score.units is None for r in records)


def test_decomposition_terms_land_in_raw_scores(real_valued_gold_dir):
    files = discover_gold_files(real_valued_gold_dir)
    records, _ = scan_gold_scores(files)
    top = next(r for r in records if r.pose == 1)
    assert "PLP.PLP" in top.raw_scores
    assert "PLP.part.hbond" in top.raw_scores
    # The primary's own "<name>.Fitness" entry is never duplicated into raw_scores.
    assert "PLP.Fitness" not in top.raw_scores


# ==========================================================
# Score discovery is generic -- not hardcoded to PLP
# ==========================================================


def test_non_plp_scoring_function_discovered_generically(tmp_path):
    """The whole DD-096 point: a scoring function Dock2MD has never
    seen before still works, with zero code changes, as long as it
    follows the same Gold.<X>.Fitness convention."""

    path = _write(
        tmp_path / "gold_soln_lig_m1_1.sdf",
        fitness={"GoldScore": 61.42},
        extra_props={"Gold.Goldscore.Internal.Vdw": "-12.0"},
    )
    records, failures = scan_gold_scores([path])
    assert failures == []
    assert records[0].score.name == "GoldScore"
    assert records[0].score_property == "Gold.GoldScore.Fitness"
    assert records[0].score.value == 61.42


def test_no_hardcoded_scoring_function_list():
    """Static guard: the module must never enumerate known GOLD
    scoring-function names (DD-096's frozen invariant)."""

    import dock2md.gold_parser as mod

    source = Path(mod.__file__).read_text()
    for forbidden in ("GoldScore\", \"ChemScore", "\"PLP\", \"GoldScore\""):
        assert forbidden not in source


# ==========================================================
# Edge cases
# ==========================================================


def test_missing_fitness_tag_raises_actionable_error(tmp_path):
    path = _write(tmp_path / "gold_soln_lig_m1_1.sdf", fitness={})
    records, failures = scan_gold_scores([path])
    assert records == []
    assert len(failures) == 1
    assert isinstance(failures[0], ScoreScanFailure)
    assert "save_score_in_file" in failures[0].message


def test_multiple_fitness_tags_without_explicit_choice_raises(tmp_path):
    """Real GOLD rescoring feature, no real sample yet -- ambiguous by
    construction, must not silently guess a primary."""

    path = _write(
        tmp_path / "gold_soln_lig_m1_1.sdf",
        fitness={"PLP": 38.84, "GoldScore": 61.4},
    )
    records, failures = scan_gold_scores([path])
    assert records == []
    assert "more than one" in failures[0].message


def test_multiple_fitness_tags_with_explicit_primary_resolves(tmp_path):
    path = _write(
        tmp_path / "gold_soln_lig_m1_1.sdf",
        fitness={"PLP": 38.84, "GoldScore": 61.4},
    )
    records, failures = scan_gold_scores([path], primary_score="GoldScore")
    assert failures == []
    assert records[0].score.name == "GoldScore"
    assert records[0].score.value == 61.4
    assert records[0].raw_scores["alt_score:PLP"] == 38.84


def test_mol_index_other_than_one_rejected(tmp_path):
    path = _write(tmp_path / "gold_soln_lig_m2_1.sdf", fitness={"PLP": 30.0})
    records, failures = scan_gold_scores([path])
    assert records == []
    assert "multi-molecule" in failures[0].message


def test_one_malformed_file_does_not_stop_the_batch(tmp_path):
    good = _write(tmp_path / "gold_soln_lig_m1_1.sdf", fitness={"PLP": 38.0})
    bad = tmp_path / "gold_soln_lig_m1_2.sdf"
    bad.write_text("not a real sdf at all\n$$$$\n")

    records, failures = scan_gold_scores([good, bad])
    assert len(records) == 1
    assert len(failures) == 1
    assert failures[0].docking_file == bad


def test_inconsistent_primary_within_group_fails_both_members(tmp_path):
    """Two sibling files for the same compound disagreeing on scoring
    function is refused, not silently resolved by picking one."""

    a = _write(tmp_path / "gold_soln_lig_m1_1.sdf", fitness={"PLP": 38.0})
    b = _write(tmp_path / "gold_soln_lig_m1_2.sdf", fitness={"GoldScore": 60.0})

    records, failures = scan_gold_scores([a, b])
    assert records == []
    assert len(failures) == 2


# ==========================================================
# Pose parsing / chemistry
# ==========================================================


def test_parse_pose_returns_native_chemistry(tmp_path):
    path = _write(tmp_path / "gold_soln_lig_m1_1.sdf", fitness={"PLP": 38.84})
    pose = parse_gold_pose(path, pose_number=1)
    assert pose.atom_count == _MOL.GetNumAtoms()
    assert pose.chemistry is not None
    assert pose.chemistry.heavy_atom_count == _MOL.GetNumHeavyAtoms()
    assert pose.score.name == "PLP"
    assert pose.score.value == 38.84


def test_parse_pose_wrong_molecule_count_raises(tmp_path):
    path = tmp_path / "gold_soln_lig_m1_1.sdf"
    path.write_text("")
    with pytest.raises((FileParsingError, DockingScoreError)):
        parse_gold_pose(path, pose_number=1)


# ==========================================================
# Adapter / registry wiring
# ==========================================================


def test_gold_registered_in_supported_engines():
    from dock2md.utils import EXECUTION_ENGINES, SUPPORTED_ENGINES

    assert "gold" in SUPPORTED_ENGINES
    assert "gold" not in EXECUTION_ENGINES, "GOLD must never be directly executable (DD-096 non-goal)"


def test_get_engine_adapter_returns_gold_adapter():
    adapter = get_engine_adapter("gold")
    assert isinstance(adapter, GoldEngineAdapter)
    assert adapter.engine_name == "gold"
    assert adapter.provides_native_chemistry is True
    assert adapter.container_backed is False


def test_adapter_discover_identify_scan_parse_roundtrip(real_valued_gold_dir):
    adapter = GoldEngineAdapter()
    units = adapter.discover(real_valued_gold_dir)
    assert len(units) == 10
    assert all(isinstance(u, DockingUnit) for u in units)

    identifiers = {adapter.identify(u) for u in units}
    assert identifiers == {"Conformer3D_CID_3152"}

    records, failures = adapter.scan_scores(units)
    assert failures == []
    best = next(r for r in records if r.pose == 1)
    unit = DockingUnit(path=best.docking_file)
    pose = adapter.parse_pose(unit, best.pose)
    assert pose.score.value == best.score.value


# ==========================================================
# Issue #566: a malformed Gold.<X>.Fitness tag is a refusal, not a silent drop
# ==========================================================


def test_malformed_fitness_tag_is_refused_and_names_the_tag(tmp_path):
    """Dropping it would leave ChemScore as the only fitness tag and rank by the wrong function."""

    path = _write(tmp_path / "gold_soln_lig_m1_1.sdf", fitness={"PLP": "not_a_number", "ChemScore": 21.5})
    records, failures = scan_gold_scores([path])
    assert records == []
    assert len(failures) == 1
    assert "Gold.PLP.Fitness" in failures[0].message and "not a number" in failures[0].message


def test_non_numeric_decomposition_tags_are_still_excluded_silently(tmp_path):
    path = _write(
        tmp_path / "gold_soln_lig_m1_1.sdf", fitness={"PLP": 38.8441},
        extra_props={"Gold.Id.Protein": "1abc", "Gold.Protein.RotatedTorsions": "A:1 B:2"},
    )
    records, failures = scan_gold_scores([path])
    assert failures == []
    assert records[0].score.value == 38.8441
