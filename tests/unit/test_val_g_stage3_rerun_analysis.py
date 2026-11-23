"""The DD-244 re-run analysis applies the freeze's mechanical rules (§3.2, §3.4) exactly."""
from validation.analyze_val_g_stage3_rerun_dd244 import exclusion_cause, in_e


def _triad(statuses, details):
    return {a: {"param_status": s, "detail": d} for a, s, d in zip(("arm1", "arm2", "arm3"), statuses, details)}


def test_shared_step_tool_limit_in_all_three_arms_is_outside_e():
    d = "Receptor preparation failed: Meeko exited with status 1"
    assert not in_e(_triad(["TOOL_LIMIT"] * 3, [d] * 3))


def test_arm_specific_failures_stay_in_e():
    d = "Receptor preparation failed: x"
    # one arm differs -> not a shared-step failure
    assert in_e(_triad(["TOOL_LIMIT", "TOOL_LIMIT", "PARAM_FAIL"], [d, d, "ACPYPE timed out"]))
    # identical TOOL_LIMIT, but not a shared-step message (e.g. a Meeko ligand atom drop)
    assert in_e(_triad(["TOOL_LIMIT"] * 3, ["Meeko dropped ligand atoms"] * 3))
    # details differ between arms
    assert in_e(_triad(["TOOL_LIMIT"] * 3, [d, d, d + " (arm3)"]))


def test_cause_is_the_first_matching_rule():
    assert exclusion_cause("Failed to resolve CCD ideal template for X") == "MMCIF_OR_CCD_RETRIEVAL"
    assert exclusion_cause("Failed to extract crystallographic ligand X from mmCIF") == "LIGAND_EXTRACTION"
    # a HIS tie outranks the template-matching warning Meeko also prints
    tie = "Receptor preparation failed\nHIE HID HIP tie\nTemplate matching failed"
    assert exclusion_cause(tie) == "HIS_TAUTOMER_TIE"
    # the three names on separate lines are not a tie
    assert exclusion_cause("Receptor preparation failed\nHIE\nHID\nHIP") == "OTHER"
    assert exclusion_cause("... specify wanted_altloc ...") == "ALTLOC_PER_RESIDUE"
    assert exclusion_cause("Generation of chemical templates failed") == "UNKNOWN_RESIDUE"
    assert exclusion_cause("x\nTemplate matching failed") == "TEMPLATE_MATCH"
    assert exclusion_cause("something new") == "OTHER"
