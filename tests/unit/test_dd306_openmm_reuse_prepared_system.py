"""
DD-306 (campaign F-9): a prepared OpenMM system that already exists for identical inputs
is reused, never regenerated.

`Modeller` is not deterministic (hydrogen placement and solvation both draw random
numbers), so every preparation of one receptor gave a different system. `md run --resume`
re-runs preparation, so it replaced `prep/system.pdb` and `system.xml` under a finished
trajectory, and the analysis then refused the pair: "The topology and DCD trajectory files
don't have the same number of atoms" (50,914 versus 51,394 on VAL-004).
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pytest

from dock2md.openmm_backend import OpenMMPreparationBackend
from dock2md.solvation import resolve_solvation_config

RECEPTOR = Path(__file__).parent.parent / "fixtures" / "rdock" / "1YET_receptor.pdb"


def _digest(path) -> str:
    return hashlib.md5(Path(path).read_bytes()).hexdigest()


def _prepare(workspace: Path, receptor: Path = RECEPTOR, distance_nm: float = 0.5):
    config = resolve_solvation_config({"box": {"type": "cubic", "distance_nm": distance_nm}})
    return OpenMMPreparationBackend().prepare_apo(receptor, "GAFF2", workspace, solvation_config=config)


def test_the_premise_two_fresh_preparations_differ(tmp_path):
    """If OpenMM ever becomes deterministic this guard is moot, so skip rather than fail."""

    first, second = _prepare(tmp_path / "a"), _prepare(tmp_path / "b")
    if _digest(first.coordinate_path) == _digest(second.coordinate_path):
        pytest.skip("OpenMM preparation is deterministic here; reuse is then merely an optimisation")


def test_identical_inputs_reuse_the_same_system_instead_of_rebuilding(tmp_path):
    """Fails on main: the second call rewrote system.pdb/system.xml to a different system."""

    workspace = tmp_path / "prep"
    first = _prepare(workspace)
    pdb_before, xml_before = _digest(first.coordinate_path), _digest(first.topology_path)

    second = _prepare(workspace)

    assert (_digest(second.coordinate_path), _digest(second.topology_path)) == (pdb_before, xml_before)
    assert second.topology_path == first.topology_path and second.coordinate_path == first.coordinate_path
    assert second.provenance.ions_added == first.provenance.ions_added
    assert second.provenance.resolved_solvation == first.provenance.resolved_solvation
    assert second.declared_net_charge == first.declared_net_charge
    assert second.water_model == first.water_model and second.force_field_family == first.force_field_family


def test_changed_solvation_rebuilds(tmp_path):
    workspace = tmp_path / "prep"
    first_digest = _digest(_prepare(workspace, distance_nm=0.5).coordinate_path)  # both calls share one path
    before = (workspace / "prepared.json").read_text(encoding="utf-8")

    second = _prepare(workspace, distance_nm=0.6)

    assert _digest(second.coordinate_path) != first_digest
    assert (workspace / "prepared.json").read_text(encoding="utf-8") != before


def test_a_changed_receptor_rebuilds(tmp_path):
    workspace = tmp_path / "prep"
    first_digest = _digest(_prepare(workspace).coordinate_path)
    edited = tmp_path / "receptor_edited.pdb"
    edited.write_text("REMARK edited after the first preparation\n" + RECEPTOR.read_text(encoding="utf-8"),
                      encoding="utf-8")

    second = _prepare(workspace, edited)

    assert _digest(second.coordinate_path) != first_digest
    assert second.provenance.receptor_source_path == edited


@pytest.mark.parametrize("damage", ["record_missing", "record_corrupt", "system_missing"])
def test_an_incomplete_or_damaged_earlier_preparation_is_not_trusted(tmp_path, damage):
    workspace = tmp_path / "prep"
    first_digest = _digest(_prepare(workspace).coordinate_path)
    if damage == "record_missing":
        (workspace / "prepared.json").unlink()
    elif damage == "record_corrupt":
        (workspace / "prepared.json").write_text("{not json", encoding="utf-8")
    else:
        (workspace / "system.pdb").unlink()

    second = _prepare(workspace)

    assert Path(second.coordinate_path).exists()
    assert json.loads((workspace / "prepared.json").read_text(encoding="utf-8"))["input_fingerprint"]
    assert _digest(second.coordinate_path) != first_digest  # genuinely rebuilt


def test_the_stale_record_is_removed_before_a_rebuild_starts(tmp_path):
    """An interruption must not leave an old record vouching for half-written new files."""

    workspace = tmp_path / "prep"
    _prepare(workspace)
    backend = OpenMMPreparationBackend()
    assert backend._reuse_prepared_system(workspace, "a-different-fingerprint", receptor_path=RECEPTOR) is None
    assert not (workspace / "prepared.json").exists()


def test_reuse_reattaches_the_ligand_topology_the_caller_passes(tmp_path):
    """The complex route's ligand parameters are not stored; the caller supplies them again."""

    workspace = tmp_path / "prep"
    first = _prepare(workspace)
    fingerprint = json.loads((workspace / "prepared.json").read_text(encoding="utf-8"))["input_fingerprint"]
    sentinel = object()

    reused = OpenMMPreparationBackend()._reuse_prepared_system(
        workspace, fingerprint, receptor_path=RECEPTOR, ligand_topology=sentinel,
    )

    assert reused.provenance.ligand_topology is sentinel and reused.has_ligand
    assert reused.topology_path == first.topology_path
