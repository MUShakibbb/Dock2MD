"""DD-454: two-letter elements reach RDKit upper-cased ("CL", "BR") and must be re-cased.

RDKit's ``Chem.Atom("CL")`` aborts with ``Element 'CL' not found`` (``Failed Expression: anum > -1``).
The MCS partial-match fallback uppercases every element before building its molecules, so any ligand
containing chlorine or bromine crashed it (found on Population C entry 9ZUZ_A1C32).
"""
from __future__ import annotations

import pytest

pytest.importorskip("rdkit")

from dock2md.chemistry import ConnectivityMatcher
from dock2md.models import Atom
from dock2md.rdkit_utils import rdkit_element_symbol


def _atom(i: int, element: str, x: float) -> Atom:
    return Atom(index=i, name=f"{element}{i}", element=element, residue_name="LIG", residue_index=1,
                chain_id="L", x=x, y=0.0, z=0.0)


@pytest.mark.parametrize("raw, expected", [
    ("CL", "Cl"), ("Cl", "Cl"), ("cl", "Cl"), (" br ", "Br"), ("BR", "Br"), ("FE", "Fe"),
    ("C", "C"), ("c", "C"), ("H", "H"), ("N", "N"),
])
def test_rdkit_element_symbol_recases_to_the_form_rdkit_accepts(raw, expected):
    assert rdkit_element_symbol(raw) == expected


def test_perceive_adjacency_accepts_uppercase_two_letter_elements():
    atoms = [_atom(1, "C", 0.0), _atom(2, "CL", 1.78), _atom(3, "BR", -1.94)]
    adj = ConnectivityMatcher.perceive_adjacency(atoms)
    assert adj is not None
    assert 1 in adj[0] and 0 in adj[1] and 0 in adj[2]


def test_mcs_partial_match_does_not_crash_on_chlorine_or_bromine():
    # reference: Cl-C-C-Br chain; pose: the same chain; elements arrive upper-cased as in _mcs_partial_fallback
    adj = {0: {1}, 1: {0, 2}, 2: {1, 3}, 3: {2}}
    elements = ["CL", "C", "C", "BR"]
    assignment = ConnectivityMatcher.partial_match_mcs(adj, elements, adj, elements)
    assert assignment is not None
    assert len(assignment) == 4
    assert {assignment[i] for i in range(4)} == {0, 1, 2, 3}
