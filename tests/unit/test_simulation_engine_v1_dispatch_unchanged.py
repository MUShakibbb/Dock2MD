"""
test_simulation_engine_v1_dispatch_unchanged.py

Characterization pin (per the implementation plan's isolation
mandate): asserts v1's own stage-order constant and `run_all_stages`
signature are unaffected by the Protocol v2 additions in this same
module. A change here would mean the v2 work touched v1's dispatch
surface, not just added alongside it.
"""

from __future__ import annotations

import inspect

from dock2md.simulation_engine import SimulationEngine, _STAGE_ORDER


def test_v1_stage_order_is_unchanged():
    assert _STAGE_ORDER == ("em", "nvt", "npt", "production")


def test_run_all_stages_signature_is_unchanged():
    params = list(inspect.signature(SimulationEngine.run_all_stages).parameters)
    assert params == [
        "self", "prepared_system", "plan", "workspace",
        "compound_id", "ledger", "resume_from",
    ]


def test_v2_stage_order_is_the_documented_eight_stage_canonical_chain():
    from dock2md.simulation_engine import _STAGE_ORDER_V2

    assert _STAGE_ORDER_V2 == (
        "minimize", "solvent_relax", "thermalize", "density_relax",
        "restraint_release_w1", "restraint_release_w2", "restraint_release_w3",
        "production_v2",
    )
