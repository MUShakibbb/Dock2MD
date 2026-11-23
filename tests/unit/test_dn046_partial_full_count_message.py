"""DN-046: a Step 2 `partial` that covers every atom must not be reported as
unplaced atoms, and must still be refused by `AtomMapper.map()`."""

import pytest

from dock2md.chemistry import AtomMapper
from dock2md.exceptions import MissingHeavyAtomError
from dock2md.models import Atom, MappingResult


def _atom(i: int) -> Atom:
    return Atom(
        index=i, name=f"C{i}", element="C", residue_name="LIG",
        residue_index=1, chain_id="A", x=float(i), y=0.0, z=0.0,
    )


def _mapper_returning(result: MappingResult, n_pose: int) -> AtomMapper:
    mapper = object.__new__(AtomMapper)
    mapper.pose = type("P", (), {"atoms": [_atom(i) for i in range(n_pose)]})()
    mapper.map_with_status = lambda: result  # type: ignore[method-assign]
    return mapper


def test_full_count_partial_is_refused_without_claiming_unplaced_atoms():
    result = MappingResult(
        mapping_status="partial", reference_heavy_count=4, matched_count=4,
        unmatched_reference_atoms=[],
    )
    with pytest.raises(MissingHeavyAtomError) as exc:
        _mapper_returning(result, 4).map()
    text = str(exc.value)
    assert "0 reference atom(s) could not be placed" not in text
    assert "every atom can be paired" in text
    assert result.match_fraction == 1.0


def test_genuinely_unmatched_atoms_are_still_named():
    missing = _atom(9)
    result = MappingResult(
        mapping_status="partial", reference_heavy_count=4, matched_count=3,
        unmatched_reference_atoms=[missing],
    )
    with pytest.raises(MissingHeavyAtomError) as exc:
        _mapper_returning(result, 4).map()
    assert "1 reference atom(s) could not be placed: C9" in str(exc.value)
