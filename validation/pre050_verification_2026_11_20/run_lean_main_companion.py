#!/usr/bin/env python3
"""Companion runner for Lean C4 Main: runs Blocks 6, 5, and 4 in parallel alongside Block 1–3."""
from __future__ import annotations

import sys
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from run_lean_main import MAIN_ROOT, run_trial  # noqa: E402


def main() -> int:
    phase_a = [(6, "arm_b"), (6, "arm_a"), (5, "arm_a"), (5, "arm_b")]
    print(f"=== Companion Phase A (4 parallel trials): {phase_a} ===", flush=True)
    with ThreadPoolExecutor(max_workers=4) as ex:
        futs = [ex.submit(run_trial, b, a) for b, a in phase_a]
        for fut in as_completed(futs):
            fut.result()

    b4a = MAIN_ROOT / "trials" / "block_04_arm_a"
    b4b = MAIN_ROOT / "trials" / "block_04_arm_b"
    if not b4a.exists() and not b4b.exists():
        phase_b = [(4, "arm_b"), (4, "arm_a")]
        print(f"=== Companion Phase B (2 parallel trials): {phase_b} ===", flush=True)
        with ThreadPoolExecutor(max_workers=2) as ex:
            futs = [ex.submit(run_trial, b, a) for b, a in phase_b]
            for fut in as_completed(futs):
                fut.result()
    else:
        print("=== Skipping Block 4 (already claimed by primary runner) ===", flush=True)

    print("=== Companion finished cleanly ===", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
