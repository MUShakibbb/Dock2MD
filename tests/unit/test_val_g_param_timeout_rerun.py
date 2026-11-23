"""Fast checks for the Validation G ACPYPE timeout supplement (DD-453): which arm-systems it re-runs and
how the supplement changes T1 without touching T2 or the recorded results."""
from __future__ import annotations

import json
from collections import Counter

from validation.rerun_val_g_param_timeouts import REPORTS, candidates, main

R208 = REPORTS / "val_g_stage3_rerun_208_report.json"
RCMP = REPORTS / "val_g_template_comparator_report.json"


def test_candidates_are_exactly_the_49_recorded_param_fail_arm_systems():
    c = candidates(R208, RCMP)
    assert len(c) == 49
    assert Counter((x["tree"], x["arm"]) for x in c) == {
        ("208", "arm1"): 3, ("208", "arm2"): 4, ("208", "arm3"): 3,
        ("cmp", "arm2"): 15, ("cmp", "arm4"): 14, ("cmp", "arm5"): 10}
    assert len({x["sid"] for x in c}) == 21
    assert all(isinstance(x["net_charge"], int) for x in c)


def test_candidates_contain_only_recorded_param_fail():
    recorded = {}
    for t in json.loads(R208.read_text())["triads"]:
        for a in ("arm1", "arm2", "arm3"):
            if t.get(a):
                recorded[("208", f"{t['pdb_id']}_{t['ccd_id']}", a)] = t[a]["param_status"]
    for x in candidates(R208, RCMP):
        if x["tree"] == "208":
            assert recorded[("208", x["sid"], x["arm"])] == "PARAM_FAIL"


def test_analyze_changes_only_t1_for_rerun_systems(tmp_path):
    rescore = {"systems": [
        {"id": "S1", "arms": {"arm1": {"t1": False, "scored": True, "v0": True, "v1": True, "v2a": True, "v2b": True},
                               "arm2": {"t1": True, "scored": True, "v0": True, "v1": True, "v2a": True, "v2b": True},
                               "arm3": {"t1": True, "scored": True, "v0": False, "v1": True, "v2a": False, "v2b": False},
                               "cmp_arm2": {"t1": True, "scored": True, "v0": True, "v1": True, "v2a": True, "v2b": True},
                               "cmp_arm4": {"t1": True, "scored": True, "v0": True, "v1": True, "v2a": True, "v2b": True},
                               "cmp_arm5": {"t1": True, "scored": True, "v0": True, "v1": True, "v2a": True, "v2b": True}}}]}
    resc = tmp_path / "rescore.json"
    resc.write_text(json.dumps(rescore))
    # No stored rerun results: the supplement must equal the recorded counts.
    out = tmp_path / "out.json"
    main(["analyze", "--out-dir", str(tmp_path), "--rescore", str(resc), "--out-json", str(out)])
    data = json.loads(out.read_text())
    assert data["summary"]["n_rerun_done"] == 0
    v0 = data["summary"]["variants"]["v0"]["counts"]
    assert v0["supplement"] == v0["recorded"]
    assert v0["recorded"]["arm1"] == 0 and v0["recorded"]["arm2"] == 1
