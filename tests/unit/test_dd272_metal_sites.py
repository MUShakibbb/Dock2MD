"""
test_dd272_metal_sites.py

DD-272 option A: a receptor's own metal coordination is a fact about the
receptor, recorded in `metal_sites`, never a `known_interactions` entry.

VAL-005 declared its Zn's His94/96/119 first shell as three `metal_complex`
`known_interactions`. PLIP 3.0.0 reports those rows from the Zn's own site,
so `interactions --complex-dir` on 1CIL with the drug deleted returns the
same three rows, and no pose could ever fail them. These tests keep that
shape from coming back and pin the re-declared fact to an oracle that does
not come from Dock2MD: 1CIL's own deposited LINK records.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import json
import re
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parent.parent.parent
CORPUS = ROOT / "validation" / "corpus.yaml"
SCHEMA = ROOT / "validation" / "schema" / "system.schema.json"
DEPOSIT_1CIL = ROOT / "validation" / "systems" / "VAL-005_1CIL_ETS" / "inputs" / "1CIL.pdb"


def _systems() -> list[dict]:
    return yaml.safe_load(CORPUS.read_text())["systems"]


def _resname_resnum(selector: str) -> str:
    """'A:HIS:94' or 'A:HIS94' or 'HIS94' -> 'HIS94'."""
    parts = selector.split(":")
    return "".join(parts[-2:]) if len(parts) == 3 else parts[-1]


def test_no_system_declares_a_metal_first_shell_residue_as_a_ligand_contact():
    offenders = []
    for system in _systems():
        shell = {
            _resname_resnum(atom["residue"])
            for site in system.get("metal_sites") or []
            for atom in site["coordinating_atoms"]
        }
        for entry in system.get("known_interactions") or []:
            if entry["type"] == "metal_complex" and _resname_resnum(entry["residue"]) in shell:
                offenders.append((system["id"], entry["residue"]))
    assert not offenders, (
        f"receptor-metal first shell declared as ligand contacts (DD-272): {offenders}"
    )


def test_val005_declares_no_metal_complex_ligand_contact():
    val005 = next(s for s in _systems() if s["id"] == "VAL-005")
    kinds = [e["type"] for e in val005.get("known_interactions") or []]
    assert "metal_complex" not in kinds


def test_val005_metal_sites_are_exactly_the_deposited_zn_his_links():
    """Oracle: 1CIL's LINK records, receptor-atom-to-Zn only (the ETS N13 link is excluded)."""
    link = re.compile(
        r"^LINK\s+(\S+)\s+(\w{3}) (\w)\s*(\d+)\s+(\S+)\s+(\w+) (\w)\s*(\d+)\s+\S+\s+\S+\s+([\d.]+)"
    )
    deposited = set()
    for line in DEPOSIT_1CIL.read_text().splitlines():
        match = link.match(line)
        if not match:
            continue
        atom, resname, chain, resnum, _m_atom, m_res, m_chain, m_num, dist = match.groups()
        if resname == "HIS" and m_res == "ZN":
            deposited.add((f"{m_chain}:{m_res}:{m_num}", f"{chain}:{resname}:{resnum}", atom, float(dist)))
    assert len(deposited) == 3, deposited

    val005 = next(s for s in _systems() if s["id"] == "VAL-005")
    declared = {
        (site["metal"], a["residue"], a["atom"], a["distance_A"])
        for site in val005["metal_sites"]
        for a in site["coordinating_atoms"]
    }
    assert declared == deposited
    assert all(site["source"] == "crystal_contact" for site in val005["metal_sites"])


def test_metal_sites_admit_no_own_run_source():
    """A measured MD first shell describes our run, not the receptor."""
    schema = json.loads(SCHEMA.read_text())
    sources = schema["properties"]["metal_sites"]["items"]["properties"]["source"]["enum"]
    assert "md_v1_own_run" not in sources
