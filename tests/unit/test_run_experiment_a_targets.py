"""
test_run_experiment_a_targets.py

Regression test for a real trap in `benchmark/run_experiment_a.py`:
`DEFAULT_TARGETS` was hard-coded to the original 3 pilot targets
(thrombin/p38-alpha/cox2) from before the DEKOIS corpus expanded to 21. Run
the script bare against the current corpus and it silently ran only 3 of 21
targets while reporting success.

The fix makes the default target list come from
`<campaign-root>/EXPANDED_CANDIDATE_POOL.json`'s `full_screen_pool` key --
the same authoritative source `campaign.py` / `build_library.py` already
read -- instead of a second, driftable copy of the list.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

REPO = Path(__file__).parent.parent.parent


def _module():
    if "run_experiment_a" in sys.modules:
        return sys.modules["run_experiment_a"]
    spec = importlib.util.spec_from_file_location(
        "run_experiment_a", REPO / "benchmark" / "run_experiment_a.py")
    mod = importlib.util.module_from_spec(spec)
    sys.modules["run_experiment_a"] = mod
    spec.loader.exec_module(mod)
    return mod


def _write_pool(tmp_path, targets):
    pool = {"full_screen_pool": list(targets)}
    (tmp_path / "EXPANDED_CANDIDATE_POOL.json").write_text(json.dumps(pool))


def test_default_targets_are_no_longer_hardcoded():
    """The old 3-target constant must not still be the discovery source."""
    mod = _module()
    assert not hasattr(mod, "DEFAULT_TARGETS"), (
        "DEFAULT_TARGETS reintroduces a second, driftable copy of the "
        "target list; the pool JSON must be the only source."
    )


def test_load_default_targets_reads_full_screen_pool(tmp_path):
    mod = _module()
    targets = ["thrombin", "p38-alpha", "cox2", "alr2", "bcl2"]
    _write_pool(tmp_path, targets)
    assert mod.load_default_targets(tmp_path) == targets


def test_load_default_targets_is_not_pinned_to_three(tmp_path):
    """The concrete regression: a 21-entry pool must yield all 21, not 3."""
    mod = _module()
    targets = [f"target{i}" for i in range(21)]
    _write_pool(tmp_path, targets)
    result = mod.load_default_targets(tmp_path)
    assert len(result) == 21
    assert result == targets


def test_main_refuses_cleanly_when_pool_json_is_absent(tmp_path, capsys):
    """No --targets and no pool JSON must refuse, not silently fall back."""
    mod = _module()
    campaign_root = tmp_path / "campaign"
    campaign_root.mkdir()
    out_dir = tmp_path / "out"
    rc = mod.main(["--campaign-root", str(campaign_root), "--out", str(out_dir)])
    assert rc == 2
    assert "REFUSED" in capsys.readouterr().err
