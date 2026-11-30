"""
DD-497 (#596): With `workers > 1`, `RunEngine._run_candidates_parallel` must submit
only a bounded window of chunks (`<= workers`) and abort cleanly on `Ctrl-C`
(`SIGINT`) without draining queued chunks or leaving worker/engine orphans.
"""

from __future__ import annotations

import os
import signal
import subprocess
import sys
import textwrap
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import pytest

import dock2md.run_engine as run_engine_module
from dock2md.run_engine import RunEngine
from tests.unit.test_dd126_chunk_scheduling import (
    _base_config,
    _candidates,
    _fake_ok_result,
    _patch_receptor_prep,
)

_SRC = str(Path(__file__).resolve().parents[2] / "src")


def _slow_worker(items):
    return [_fake_ok_result(index, candidate) for index, candidate in items]


def test_parallel_loop_submits_at_most_workers_chunks_in_flight(monkeypatch, tmp_path: Path):
    monkeypatch.setattr(
        "dock2md.run_engine.coordinator.require_box_encloses_receptor",
        lambda *a, **k: 0,
    )
    monkeypatch.setattr(
        run_engine_module, "discover_ligand_candidates", lambda *a, **k: _candidates(16),
    )
    monkeypatch.setattr(run_engine_module, "_worker_execute_chunk", _slow_worker)
    _patch_receptor_prep(monkeypatch)

    in_flight_peak = 0
    active_futures = set()
    real_submit = ProcessPoolExecutor.submit

    def tracking_submit(self, fn, *args, **kwargs):
        nonlocal in_flight_peak
        active_futures_prune = {f for f in active_futures if not f.done()}
        active_futures.clear()
        active_futures.update(active_futures_prune)
        fut = real_submit(self, fn, *args, **kwargs)
        active_futures.add(fut)
        in_flight_peak = max(in_flight_peak, len(active_futures))
        return fut

    monkeypatch.setattr(ProcessPoolExecutor, "submit", tracking_submit)
    RunEngine(_base_config(tmp_path, workers=2, prepare_batch_size=2)).run()

    assert in_flight_peak <= 2
    rows = [ln for ln in (tmp_path / "out.summary.csv").read_text().splitlines() if ln.strip()][1:]
    assert [ln.split(",", 1)[0] for ln in rows] == [f"CMPD{i}" for i in range(16)]


_SIGINT_SCRIPT = textwrap.dedent("""
    import os, subprocess, sys, time
    from pathlib import Path
    sys.path.insert(0, {src!r})

    import dock2md.run_engine as run_engine_module
    from dock2md.docking_runner import PreparedReceptor
    from dock2md.interaction_dataset import ProcessingSummaryRecord
    from dock2md.ligand_preparer import LigandCandidate
    from dock2md.run_engine import CompoundResult, RunEngine
    from dock2md.utils import RunConfig
    from dock2md.vina_runner import VinaRunner

    tmp = Path({workdir!r})
    started_dir = tmp / "started"
    started_dir.mkdir(exist_ok=True)
    child_pids_file = tmp / "child_pids.txt"

    def cands(*a, **k):
        return [
            LigandCandidate(
                identifier=f"CMPD{{i}}", id_source="synthetic_row_index",
                original_format="smiles", smiles="CCO",
            )
            for i in range(12)
        ]

    def worker(items):
        p = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(30)"])
        with open(child_pids_file, "a", encoding="utf-8") as h:
            h.write(f"{{p.pid}}\\n")
        (started_dir / f"{{items[0][0]}}.flag").write_text(str(os.getpid()), encoding="utf-8")
        p.wait()
        return [
            CompoundResult(
                candidate_index=idx, identifier=cand.identifier,
                summary_record=ProcessingSummaryRecord(
                    identifier=cand.identifier, pose=1, cid=None,
                    ligand_source="explicit_ligand", status="ok", interaction_count=0,
                    chemistry_basis="reference_chemistry",
                ),
                interaction_records=(), ranking_row=None,
                funnel_deltas={{"selected_compound_count": 1}},
            )
            for idx, cand in items
        ]

    run_engine_module.discover_ligand_candidates = cands
    run_engine_module._worker_execute_chunk = worker
    import dock2md.run_engine.coordinator as coord_mod
    coord_mod.require_box_encloses_receptor = lambda *a, **k: 0
    VinaRunner.prepare_receptor = lambda self, r, w, b, flexible_residues=(): PreparedReceptor(
        path=w / "receptor.pdbqt"
    )

    if __name__ == "__main__":
        cfg = RunConfig(
            receptor=tmp / "receptor.pdb", ligands="unused.sdf",
            csv_output=tmp / "out.csv", score_threshold=-7.0,
            box_center=(0.0, 0.0, 0.0), engine="vina", overwrite=True,
            workers=2, prepare_batch_size=1,
            runner_kwargs={{"vina_bin": sys.executable}},
        )
        try:
            RunEngine(cfg).run()
        except KeyboardInterrupt:
            print("INTERRUPTED", flush=True)
            raise SystemExit(130)
""")


def _pid_is_non_zombie(pid: int) -> bool:
    try:
        os.kill(pid, 0)
    except (ProcessLookupError, OSError):
        return False
    proc_stat = Path(f"/proc/{pid}/stat")
    if proc_stat.is_file():
        try:
            state = proc_stat.read_text(encoding="utf-8", errors="replace").split(")")[-1].split()[0]
            return state != "Z"
        except OSError:
            return False
    try:
        out = subprocess.run(
            ["ps", "-o", "stat=", "-p", str(pid)], capture_output=True, text=True, timeout=5, check=False,
        ).stdout.strip()
        return bool(out) and not out.startswith("Z")
    except OSError:
        return True


@pytest.mark.skipif(sys.platform == "win32", reason="POSIX SIGINT required")
def test_sigint_with_multiple_workers_aborts_promptly_without_draining_queue(tmp_path: Path):
    driver = tmp_path / "sigint_driver.py"
    driver.write_text(_SIGINT_SCRIPT.format(src=_SRC, workdir=str(tmp_path)), encoding="utf-8")
    proc = subprocess.Popen(
        [sys.executable, str(driver)],
        stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
    )
    started_dir = tmp_path / "started"
    deadline = time.monotonic() + 20.0
    while time.monotonic() < deadline:
        if started_dir.exists() and len(list(started_dir.glob("*.flag"))) >= 2:
            break
        time.sleep(0.05)
    assert len(list(started_dir.glob("*.flag"))) >= 2, "workers never became active"

    t_sig = time.monotonic()
    proc.send_signal(signal.SIGINT)
    rc = proc.wait(timeout=10.0)
    elapsed = time.monotonic() - t_sig

    assert rc == 130, proc.stderr.read()
    assert elapsed < 5.0, f"SIGINT waited too long ({elapsed:.2f}s)"

    # Only the in-flight window (<= 2 chunks) should ever have started.
    assert len(list(started_dir.glob("*.flag"))) <= 2

    time.sleep(0.2)
    pids = [int(x) for x in (tmp_path / "child_pids.txt").read_text(encoding="utf-8").split() if x.strip()]
    for pid in pids:
        assert not _pid_is_non_zombie(pid), f"grandchild pid {pid} still alive after SIGINT"
