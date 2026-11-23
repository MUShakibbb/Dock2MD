"""
Unit tests for `DockingUnit` (models.py) -- the abstraction that lets a
single physical file represent MANY compounds (a container-backed
engine, e.g. a future Glide `_pv.maegz` adapter) while every currently
implemented (file-backed) engine keeps its exact pre-existing
behavior.

`FakeContainerAdapter` below is a minimal, Protocol-conforming stand-in
for a container-backed engine -- it does not read any real file; it
exists purely to prove the plumbing (discover -> identify ->
scan_scores -> parse_pose -> reconstruction) correctly threads
`entry_index` end to end, without requiring a real Glide fixture or
adapter (neither exists in the codebase yet).
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.docking_engine_adapter import _as_unit, _as_units
from dock2md.docking_scores import DockingScoreRecord, ScoreScanFailure
from dock2md.exceptions import DuplicateCompoundIdentityError
from dock2md.models import DockingPose, DockingScore, DockingUnit, ScoreDirection, Atom
from dock2md.parser import BatchLoader, StructureLoader, check_no_duplicate_docking_identities
from dock2md.utils import BuildMode


# ==========================================================
# DockingUnit basics
# ==========================================================


def test_docking_unit_defaults_entry_index_to_none(tmp_path):
    unit = DockingUnit(path=tmp_path / "a.pdbqt")
    assert unit.entry_index is None


def test_docking_unit_is_frozen_and_hashable(tmp_path):
    path = tmp_path / "a.pdbqt"
    unit_a = DockingUnit(path=path, entry_index=3)
    unit_b = DockingUnit(path=path, entry_index=3)
    unit_c = DockingUnit(path=path, entry_index=4)

    assert unit_a == unit_b
    assert unit_a != unit_c
    assert {unit_a, unit_b, unit_c} == {unit_a, unit_c}  # hashable, dedupes equal units

    with pytest.raises(Exception):
        unit_a.entry_index = 9  # frozen


# ==========================================================
# _as_unit / _as_units normalization (docking_engine_adapter.py)
# ==========================================================


def test_as_unit_wraps_bare_path(tmp_path):
    path = tmp_path / "a.pdbqt"
    unit = _as_unit(path)
    assert unit == DockingUnit(path=path, entry_index=None)


def test_as_unit_passes_through_existing_unit(tmp_path):
    unit = DockingUnit(path=tmp_path / "a.pdbqt", entry_index=7)
    assert _as_unit(unit) is unit  # no re-wrapping


def test_as_units_normalizes_a_mixed_list(tmp_path):
    path = tmp_path / "a.pdbqt"
    unit = DockingUnit(path=path, entry_index=2)
    normalized = _as_units([path, unit])
    assert normalized == [DockingUnit(path=path, entry_index=None), unit]


# ==========================================================
# Fake container-backed adapter -- two compounds, one physical file
# ==========================================================


class FakeContainerAdapter:
    """
    Simulates the exact shape a future Glide adapter would need:
    `discover()` returns MANY units sharing ONE physical `path`,
    distinguished only by `entry_index`. Never reads the path from
    disk -- entry_index alone determines the fake compound/score/pose
    returned, so these tests need no real container fixture.
    """

    engine_name = "fake_container"
    provides_native_chemistry = False

    def __init__(self, container_path: Path, entry_count: int = 2):
        self.container_path = container_path
        self.entry_count = entry_count

    def discover(self, path: Path) -> list[DockingUnit]:
        return [
            DockingUnit(path=self.container_path, entry_index=i)
            for i in range(self.entry_count)
        ]

    def identify(self, unit: DockingUnit) -> str:
        return f"compound_{unit.entry_index}"

    def scan_scores(self, units: list[DockingUnit]):
        records = [
            DockingScoreRecord(
                identifier=self.identify(unit),
                docking_file=unit.path,
                pose=1,
                score=DockingScore(
                    engine=self.engine_name, name="fake_score",
                    value=float(unit.entry_index), direction=ScoreDirection.HIGHER_IS_BETTER,
                ),
                score_source="fake_container",
                container_entry=unit.entry_index,
            )
            for unit in units
        ]
        return records, []

    def parse_pose(self, unit: DockingUnit, pose: int) -> DockingPose:
        #
        # One distinguishing atom per entry_index -- proves the
        # correct entry (not just the correct physical file) was
        # actually resolved.
        #
        atom = Atom(
            index=1, name="C1", element="C", residue_name="LIG",
            residue_index=1, chain_id="A",
            x=float(unit.entry_index), y=0.0, z=0.0,
        )
        return DockingPose(
            pose_number=pose, atoms=[atom],
            score=DockingScore(
                engine=self.engine_name, name="fake_score",
                value=float(unit.entry_index), direction=ScoreDirection.HIGHER_IS_BETTER,
            ),
            filename=str(unit.path),
        )


def test_structure_loader_resolves_correct_container_entry(cid3152_receptor, tmp_path):
    container_path = tmp_path / "container_pv.fake"
    adapter = FakeContainerAdapter(container_path)

    unit_0 = DockingUnit(path=container_path, entry_index=0)
    unit_1 = DockingUnit(path=container_path, entry_index=1)

    result_0 = StructureLoader().load(
        cid3152_receptor, unit_0, None, 1, mode=BuildMode.VISUALIZATION, adapter=adapter,
    )
    result_1 = StructureLoader().load(
        cid3152_receptor, unit_1, None, 1, mode=BuildMode.VISUALIZATION, adapter=adapter,
    )

    # Same physical container file for both...
    assert result_0.docking_file == container_path
    assert result_1.docking_file == container_path
    # ...but distinct entries, identities, and resolved pose data.
    assert result_0.container_entry == 0
    assert result_1.container_entry == 1
    assert result_0.identifier == "compound_0"
    assert result_1.identifier == "compound_1"
    assert result_0.docking_pose.atoms[0].x == 0.0
    assert result_1.docking_pose.atoms[0].x == 1.0


def test_structure_loader_normalizes_bare_path_to_entry_index_none(cid3152_receptor, tmp_path):
    """A plain Path (no DockingUnit) still works -- the exact pre-DockingUnit
    calling convention every existing caller/test used."""

    dock_file = tmp_path / "plain_vina_out.pdbqt"

    class FakeFileAdapter:
        engine_name = "fake_file"
        provides_native_chemistry = False

        def identify(self, unit: DockingUnit) -> str:
            return "plain_compound"

        def parse_pose(self, unit: DockingUnit, pose: int) -> DockingPose:
            assert unit.entry_index is None  # bare Path normalized correctly
            atom = Atom(
                index=1, name="C1", element="C", residue_name="LIG",
                residue_index=1, chain_id="A", x=0.0, y=0.0, z=0.0,
            )
            return DockingPose(pose_number=pose, atoms=[atom], filename=str(unit.path))

    result = StructureLoader().load(
        cid3152_receptor, dock_file, None, 1,
        mode=BuildMode.VISUALIZATION, adapter=FakeFileAdapter(),
    )

    assert result.container_entry is None
    assert result.docking_file == dock_file


def test_batch_loader_yields_one_job_per_container_entry(cid3152_receptor, tmp_path):
    """
    The core proof that a container-backed engine is NOT forced through
    a split-to-many-files workaround: BatchLoader.jobs() yields TWO
    ParserResults from adapter.discover() returning two units that
    share ONE physical path.
    """

    container_path = tmp_path / "container_pv.fake"
    adapter = FakeContainerAdapter(container_path, entry_count=3)

    batch = BatchLoader(
        rec=cid3152_receptor, dock_dir=tmp_path, lig_dir=None, pose=1,
        mode=BuildMode.VISUALIZATION, adapter=adapter,
    )

    jobs = list(batch.jobs())

    assert len(jobs) == 3
    assert {j.identifier for j in jobs} == {"compound_0", "compound_1", "compound_2"}
    assert {j.container_entry for j in jobs} == {0, 1, 2}
    assert all(j.docking_file == container_path for j in jobs)  # one shared physical file


def test_dedup_check_does_not_confuse_distinct_container_entries(tmp_path):
    """
    Two DockingUnits sharing one physical `path` but distinct
    `entry_index`/identity must NOT be flagged as a duplicate --
    mirrors the pre-existing "multiple poses inside one file is not a
    duplicate" guarantee, extended to container entries.
    """

    container_path = tmp_path / "container_pv.fake"
    units = [DockingUnit(path=container_path, entry_index=i) for i in range(3)]

    check_no_duplicate_docking_identities(
        units, identify=lambda u: f"compound_{u.entry_index}",
    )  # must not raise


def test_dedup_check_still_catches_a_genuine_container_identity_collision(tmp_path):
    """A real anomaly (two distinct entries resolving to the SAME
    identity) must still be rejected, exactly as for file-backed engines."""

    container_path = tmp_path / "container_pv.fake"
    units = [DockingUnit(path=container_path, entry_index=i) for i in range(2)]

    with pytest.raises(DuplicateCompoundIdentityError, match="same_compound"):
        check_no_duplicate_docking_identities(
            units, identify=lambda u: "same_compound",
        )
