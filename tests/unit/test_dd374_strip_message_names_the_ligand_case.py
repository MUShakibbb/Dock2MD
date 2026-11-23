"""
test_dd374_strip_message_names_the_ligand_case.py

DD-374 (finding F-K5 of the 0142946 qualification): the receptor-side strip logged "Stripping heteroatom
residue JZ4 ... not parameterized" for the docked ligand, which is re-added from the pose, so a reader
took it for the ligand being dropped. The message now says it is the receptor being derived and what
happens if the residue is the docked ligand.
"""

from __future__ import annotations

import logging

from dock2md.md_receptor_extraction import _report_stripped_heteroatoms


def test_the_message_says_receptor_and_that_a_docked_ligand_is_re_added(caplog):
    with caplog.at_level(logging.INFO, logger="dock2md.md_receptor_extraction"):
        _report_stripped_heteroatoms([
            {"residue": "JZ4", "chain": "A", "resnum": "167", "atom_count": 30, "classification": "other"},
        ])
    text = caplog.text
    assert "JZ4" in text and "from the receptor" in text and "re-added from the pose" in text
