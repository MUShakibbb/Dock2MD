"""
Issue #591: the run manifest records the residues Meeko built a template for.

Meeko downloads the chemical definition of a residue it has no stored template
for from rcsb.org at run time and does not keep it, so a receptor's
preparation depends on a remote file. `receptor_preparation.meeko_templates`
names those residues and carries the SHA-256 of the receptor PDBQT they
produced. It is record-only, and absent for a receptor whose residues Meeko
already knows.
"""

from __future__ import annotations

import hashlib

from dock2md.docking_runner import _meeko_template_residues, receptor_template_record

WARNING = (
    "Input residues {'A:434': 'FAD', 'B:433': 'FAD', 'A:500': 'SO4'} not in residue_templates. "
    "Trying to resolve unknown residues by building chemical templates"
)


def test_residue_names_are_read_from_meekos_warning_once_each_and_sorted():
    assert _meeko_template_residues(WARNING) == ["FAD", "SO4"]


def test_no_warning_means_no_residues():
    assert _meeko_template_residues("") == []
    assert _meeko_template_residues(None) == []
    assert _meeko_template_residues("some other Meeko output") == []


def test_record_names_the_residues_and_hashes_the_prepared_receptor(tmp_path):
    pdbqt = tmp_path / "receptor.pdbqt"
    pdbqt.write_bytes(b"ATOM  receptor\n")
    record = receptor_template_record(pdbqt, {"template_residues": ["FAD"]}, None)
    assert record == {"meeko_templates": {
        "residues_built_from_rcsb": ["FAD"],
        "prepared_receptor_sha256": hashlib.sha256(b"ATOM  receptor\n").hexdigest(),
    }}


def test_record_keeps_the_altloc_record(tmp_path):
    pdbqt = tmp_path / "receptor.pdbqt"
    pdbqt.write_bytes(b"x")
    altloc = {"altloc": {"code": "A"}}
    record = receptor_template_record(pdbqt, {"template_residues": ["FAD"]}, altloc)
    assert record["altloc"] == {"code": "A"}
    assert "meeko_templates" in record
    assert "meeko_templates" not in altloc  # the input is not modified


def test_nothing_is_added_when_meeko_built_no_template(tmp_path):
    pdbqt = tmp_path / "receptor.pdbqt"
    pdbqt.write_bytes(b"x")
    assert receptor_template_record(pdbqt, {"template_residues": []}, None) is None
    assert receptor_template_record(pdbqt, {}, None) is None
    altloc = {"altloc": {"code": "B"}}
    assert receptor_template_record(pdbqt, {}, altloc) is altloc
