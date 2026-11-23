"""Meeko receptor-preparation refusals name the cause first (issue #568).

The samples are shortened copies of real stderr captured in the 2026-11-12 external-set
redocking study (EV-BENCH-300) and, for FAD_THEN_HYDROGEN_ERROR, in a direct repetition of
Meeko on 1SG0_STL on 2026-11-13 (issue #585)."""

from __future__ import annotations

import logging

from dock2md.docking_runner import _explain_meeko_receptor_failure

HEM = (
    "/env/lib/python3.12/site-packages/meeko/polymer.py:856: RuntimeWarning: Input residues "
    "{'A:143': 'HEM', 'B:1200': 'SO4', 'B:348': 'HEM', 'C:543': 'HEM'} not in residue_templates\n\n"
    "  warnings.warn(err, RuntimeWarning)\n"
    "/env/lib/python3.12/site-packages/meeko/polymer.py:857: RuntimeWarning: Trying to resolve unknown "
    "residues by building chemical templates... \n  warnings.warn(\"Trying ...\", RuntimeWarning)\n"
    "Failed building template from CCD for resname='HEM'\n"
)
ELEMENT = (
    "Traceback (most recent call last):\n  File \"/env/bin/mk_prepare_receptor.py\", line 6, in <module>\n"
    "RuntimeError: Element Hg doesn't have an implemented covalent radius, which was required for the "
    "perception of intermolecular bonds.\n"
)
HYDROGENS = (
    "Traceback (most recent call last):\n  File \"/env/lib/meeko/polymer.py\", line 454, in update_H_positions\n"
    "RuntimeError: Updated 30 H positions but deleted 31\n"
)


# Meeko prints the "not in residue_templates" warning whenever it builds a template, successful runs
# included; here the run then failed with the intermittent hydrogen-placement error (1 of 20 runs).
FAD_THEN_HYDROGEN_ERROR = (
    "/env/lib/python3.12/site-packages/meeko/polymer.py:856: RuntimeWarning: Input residues "
    "{'A:434': 'FAD', 'B:433': 'FAD'} not in residue_templates\n\n"
    "  warnings.warn(err, RuntimeWarning)\n"
    "/env/lib/python3.12/site-packages/meeko/polymer.py:857: RuntimeWarning: Trying to resolve unknown "
    "residues by building chemical templates... \n  warnings.warn(\"Trying ...\", RuntimeWarning)\n"
    "Traceback (most recent call last):\n"
    "  File \"/env/lib/python3.12/site-packages/meeko/polymer.py\", line 1400, in _build_rdkit_mol\n"
    "    update_H_positions(rdkit_mol, idxs)\n"
    "RuntimeError: Updated 28 H positions but deleted 31\n"
)
FAD_THEN_OTHER_ERROR = (
    "/env/lib/python3.12/site-packages/meeko/polymer.py:856: RuntimeWarning: Input residues "
    "{'A:434': 'FAD'} not in residue_templates\n\n"
    "Traceback (most recent call last):\n  File \"/env/bin/mk_prepare_receptor.py\", line 6, in <module>\n"
    "ValueError: something Meeko did not expect\n"
)


def test_template_warning_does_not_hide_the_hydrogen_placement_error():
    cause, remedy = _explain_meeko_receptor_failure(FAD_THEN_HYDROGEN_ERROR)
    assert "placing hydrogens" in cause and "intermittent" in cause
    assert "FAD (A:434, B:433)" in cause  # named as the residue it was building a template for
    assert "has no template for" not in cause
    assert remedy and "again" in remedy


# 1HVY_D16 (modified cysteines BME and CME), captured 2026-11-12: a traceback from template building.
BME_CME_ADJACENT = (
    "/env/lib/python3.12/site-packages/meeko/polymer.py:856: RuntimeWarning: Input residues "
    "{'A:77': 'CME', 'B:97': 'BME'} not in residue_templates\n\n"
    "Traceback (most recent call last):\n  File \"/env/lib/python3.12/site-packages/meeko/polymer.py\", line 1682, "
    "in _get_monomers\n"
    "RuntimeError: adjacent_mol doesn't contain the mapped atoms in adjacent_smartsmol.\n"
)
OTHER_ERROR_NO_TEMPLATE_WARNING = (
    "Traceback (most recent call last):\n  File \"/env/bin/mk_prepare_receptor.py\", line 6, in <module>\n"
    "ValueError: something Meeko did not expect\n"
)


def test_template_warning_with_another_exception_keeps_both_and_claims_neither_as_the_cause():
    for sample, residue in ((FAD_THEN_OTHER_ERROR, "FAD (A:434)"), (BME_CME_ADJACENT, "BME (B:97)")):
        cause, remedy = _explain_meeko_receptor_failure(sample)
        assert residue in cause  # the residues Meeko was building templates for
        assert "has no template for" not in cause  # not claimed as the whole cause
        assert "Error:" in cause  # the actual exception is kept
        assert remedy and "repeats" in remedy


def test_an_exception_without_a_template_warning_is_reported_as_it_is():
    cause, remedy = _explain_meeko_receptor_failure(OTHER_ERROR_NO_TEMPLATE_WARNING)
    assert cause == "ValueError: something Meeko did not expect"
    assert remedy is None


def test_unknown_residues_are_named_with_ids_and_a_remedy():
    cause, remedy = _explain_meeko_receptor_failure(HEM)
    assert "HEM (A:143, B:348, C:543)" in cause
    assert "SO4 (B:1200)" in cause
    assert "no template for" in cause
    assert "could not build a template for HEM" in cause
    assert "site-packages" not in cause and "warnings.warn" not in cause
    assert remedy and "Remove those residues" in remedy and "scientific grounds" in remedy


def test_element_without_covalent_radius_is_named():
    cause, remedy = _explain_meeko_receptor_failure(ELEMENT)
    assert "element Hg" in cause and "covalent radius" in cause
    assert remedy and "Hg" in remedy


def test_hydrogen_placement_error_is_called_intermittent():
    cause, remedy = _explain_meeko_receptor_failure(HYDROGENS)
    assert "intermittent" in cause
    assert remedy and "again" in remedy


def test_unrecognised_output_keeps_the_last_meaningful_line():
    cause, remedy = _explain_meeko_receptor_failure(
        "  warnings.warn('x')\nsomething unexpected happened in Meeko\n"
    )
    assert cause == "something unexpected happened in Meeko"
    assert remedy is None


def test_empty_output_is_handled():
    assert _explain_meeko_receptor_failure("")[0] == "Meeko gave no message."


def test_raw_output_goes_to_the_debug_log(caplog):
    with caplog.at_level(logging.DEBUG, logger="dock2md.docking_runner"):
        _explain_meeko_receptor_failure(HEM)
    assert "Input residues" in caplog.text


# ---- issue #591: Meeko downloads residue templates from rcsb.org at run time
# Captured 2026-11-13 by running mk_prepare_receptor.py on 1SG0_STL with the proxy pointing at a dead port.
OFFLINE_FAD = (
    "/env/lib/python3.12/site-packages/meeko/polymer.py:856: RuntimeWarning: Input residues "
    "{'A:434': 'FAD', 'B:433': 'FAD'} not in residue_templates\n\n"
    "Error: Creation of data structure for receptor failed.\n"
    "Traceback (most recent call last):\n"
    "  File \"/env/lib/python3.12/site-packages/meeko/chemtempgen.py\", line 880, in fetch_from_pdb\n"
    "    with urllib.request.urlopen(url) as response:\n"
    "ConnectionRefusedError: [Errno 111] Connection refused\n"
    "RuntimeError: Max retries reached. Could not download CIF file for FAD. "
    "Error: <urlopen error [Errno 111] Connection refused>\n"
)
# The 404 branch of meeko/chemtempgen.py fetch_from_pdb (message taken from the source, not captured).
NOT_AT_RCSB = (
    "Input residues {'A:7': 'ZZZ'} not in residue_templates\n"
    "Traceback (most recent call last):\n  File \"/env/bin/mk_prepare_receptor.py\", line 6, in <module>\n"
    "RuntimeError: Ligand ZZZ not available from rcsb.org\n"
)


def test_a_failed_template_download_is_reported_as_a_network_problem_not_a_residue_problem():
    cause, remedy = _explain_meeko_receptor_failure(OFFLINE_FAD)
    assert "FAD" in cause and "rcsb.org" in cause and "network problem" in cause
    assert "Connection refused" in cause  # the underlying error is kept
    assert "has no template for" not in cause
    assert remedy and "files.rcsb.org" in remedy and "--cache_templates" in remedy
    assert "Remove those residues" not in remedy  # removing the cofactor is not the remedy


def test_a_residue_code_unknown_to_rcsb_is_named_as_such():
    cause, remedy = _explain_meeko_receptor_failure(NOT_AT_RCSB)
    assert "ZZZ" in cause and "does not know that residue code" in cause
    assert "network" not in cause
    assert remedy and "--add_templates" in remedy
