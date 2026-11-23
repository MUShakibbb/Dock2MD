"""
progress.py

DD-069: a small, honest stage-progress reporter for long-running,
multi-stage commands (today: `dock2md md run`). Reports real stage
transitions and real elapsed wall time only -- deliberately never a
fabricated percentage bar. GROMACS itself is the only real source of
intra-stage progress (`mdrun`'s own step-count/remaining-time output);
tail-parsing that live, per-version-varying text to synthesize a
percentage was considered and explicitly rejected (project-owner
decision) as a new class of subprocess-output-scraping fragility this
project has otherwise avoided (see `plip_runner.py`'s own stated
aversion to scraping human-readable tool output instead of using a
tool's structured API/exit status).

No new dependency: this is plain `print`, not `tqdm`/`click.progressbar`.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import sys
import time
from typing import Optional, TextIO

#
# DD-338: whether stage announcements are suppressed for this process.
#
# `md run` and `md prepare` are the longest-running and most verbose
# commands in the package and were the two with no `--quiet`, which is
# exactly backwards: they are the ones a user tees to a file for a
# multi-day job. The flag now exists on both, and `cli/__init__.py`'s
# generic handler already raises the root logger to WARNING for any
# command carrying it -- but these stage lines are `print`, deliberately
# (see this module's docstring), so the logging switch cannot reach them
# and they need their own.
#
# A module-level switch rather than a constructor argument because every
# `StageProgress` is built inside `md_run_orchestrator` /
# `md_prepare_orchestrator`, which `CLAUDE.md` section 5 freezes. Threading a
# parameter through them would be an infrastructure edit for a purely
# presentational change; setting a flag in this small reporter module is
# not. The orchestrators are untouched.
#
# Deliberately NOT suppressed by this: warnings, errors, and the result
# lines a run ends with (manifest, report and provenance paths). `--quiet`
# means "drop the progress narration", never "hide the outcome" -- the
# same contract DD-335 settled for `validate-config`.
#
_QUIET = False


def set_quiet(quiet: bool) -> None:
    """DD-338: suppress stage announcements for the rest of this process."""

    global _QUIET
    _QUIET = bool(quiet)


def is_quiet() -> bool:
    """DD-338: the current suppression state (used by tests)."""

    return _QUIET


class StageProgress:
    """
    One stage's real start/finish announcement.

        with StageProgress(f"[{i}/{n}] {label}") as stage:
            ... do the real work ...

    Prints "{label}..." on entry, and "{label}... done ({elapsed}s)" (or
    "... failed ({elapsed}s)" if the body raised) on exit -- both lines
    carry only real, measured wall-clock time, never an estimate.
    """

    def __init__(self, label: str, *, stream: Optional[TextIO] = None):
        self.label = label
        self.stream = stream if stream is not None else sys.stderr
        self._start: Optional[float] = None

    def __enter__(self) -> "StageProgress":
        self._start = time.monotonic()
        if not _QUIET:
            print(f"{self.label}...", file=self.stream, flush=True)
        return self

    def __exit__(self, exc_type, exc, tb) -> None:
        elapsed = time.monotonic() - self._start
        outcome = "failed" if exc_type is not None else "done"
        #
        # DD-338: the timing is still measured while quiet -- only the
        # announcement is withheld -- so nothing downstream that reads a
        # stage's elapsed time changes behaviour with the flag set.
        #
        if _QUIET:
            return
        print(f"{self.label}... {outcome} ({elapsed:.1f}s)", file=self.stream, flush=True)
