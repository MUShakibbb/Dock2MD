"""
F-R2: a `SIGTERM` to `dock2md run` / `dock` must not leave its workers and their engine processes running.

`kill <pid>`, a process supervisor and a wrapper that signals only the main process all send `SIGTERM` to
the one process. Python then exits at once (143) without running any cleanup, so the `ProcessPoolExecutor`
workers, and the `vina` / `smina` / `gnina` / `obabel` processes those workers started, keep running with
the main process gone (the 0142946 qualification found them still running 20 minutes later, re-parented to
`init`). `Ctrl-C` is unaffected, since the terminal sends `SIGINT` to the whole foreground process group, and
a cgroup-based scheduler kills everything it started; this is for the rest.

The handler terminates every process this run started, waits briefly, kills what is left, and exits 143, so
the `finally` blocks of the run (flushing the result writer, stopping the log listener) still run. It is
installed only for the duration of a run and only in the main thread, and the previous handler is restored.

Four properties the first version lacked, found by review of PR #406:

* **It acts only in the process that installed it.** Pool workers are forked and inherit a Python-level
  handler. When a worker dies abruptly the standard library `SIGTERM`s the surviving workers while it
  recovers the pool (DD-058C); a worker running this handler swallowed the signal, ignored every later one
  and blocked the recovery forever. In any other process the handler now restores the default action and
  re-delivers the signal, so a worker dies as it always did.
* **The signal cannot be swallowed by a broad `except`.** The handler raises `RunTerminated`, a
  `BaseException` that is neither an `Exception` nor a `SystemExit` (`plip_runner` catches both), and the
  context manager turns it into `SystemExit(143)`.
* **Only what the run started is killed.** The descendants present when the run began (a background job a
  notebook cell started earlier, in an in-process use) are left alone.
* **A handler it cannot restore is not replaced.** `signal.getsignal` returns `None` for a handler that was
  not installed from Python, and `signal.signal(SIGTERM, None)` raises; in that case nothing is installed.

Descendants are found with `ps` (the same on Linux and macOS), or `/proc` where `ps` is missing, rather than
a new dependency: `psutil` is not a declared dependency of Dock2MD.
"""

from __future__ import annotations

import contextlib
import ctypes
import logging
import os
import signal
import subprocess
import sys
import threading
import time
from pathlib import Path
from typing import Iterator

logger = logging.getLogger(__name__)

_EXIT_CODE_SIGTERM = 128 + int(signal.SIGTERM)
_FORCE_KILL_SIGNAL = getattr(signal, "SIGKILL", signal.SIGTERM)

# Win32 constants for stdlib-only process-tree enumeration and liveness checks.
_TH32CS_SNAPPROCESS = 0x00000002
_INVALID_HANDLE_VALUE = ctypes.c_void_p(-1).value
_PROCESS_QUERY_LIMITED_INFORMATION = 0x1000
_STILL_ACTIVE = 259
_ERROR_ACCESS_DENIED = 5


def _win32_process_table() -> dict[int, list[int]]:
    """`{parent pid: [child pids]}` via Win32 Toolhelp snapshot (stdlib ctypes only)."""

    windll = getattr(ctypes, "WinDLL", None)
    if windll is None:
        return {}
    kernel32 = windll("kernel32", use_last_error=True)

    class _ProcessEntry32W(ctypes.Structure):
        _fields_ = [
            ("dwSize", ctypes.c_uint32),
            ("cntUsage", ctypes.c_uint32),
            ("th32ProcessID", ctypes.c_uint32),
            ("th32DefaultHeapID", ctypes.c_size_t),
            ("th32ModuleID", ctypes.c_uint32),
            ("cntThreads", ctypes.c_uint32),
            ("th32ParentProcessID", ctypes.c_uint32),
            ("pcPriClassBase", ctypes.c_int32),
            ("dwFlags", ctypes.c_uint32),
            ("szExeFile", ctypes.c_wchar * 260),
        ]

    kernel32.CreateToolhelp32Snapshot.argtypes = [ctypes.c_uint32, ctypes.c_uint32]
    kernel32.CreateToolhelp32Snapshot.restype = ctypes.c_void_p
    kernel32.Process32FirstW.argtypes = [ctypes.c_void_p, ctypes.POINTER(_ProcessEntry32W)]
    kernel32.Process32FirstW.restype = ctypes.c_int
    kernel32.Process32NextW.argtypes = [ctypes.c_void_p, ctypes.POINTER(_ProcessEntry32W)]
    kernel32.Process32NextW.restype = ctypes.c_int
    kernel32.CloseHandle.argtypes = [ctypes.c_void_p]
    kernel32.CloseHandle.restype = ctypes.c_int

    snapshot = kernel32.CreateToolhelp32Snapshot(_TH32CS_SNAPPROCESS, 0)
    if not snapshot or snapshot == _INVALID_HANDLE_VALUE:
        return {}
    table: dict[int, list[int]] = {}
    try:
        entry = _ProcessEntry32W()
        entry.dwSize = ctypes.sizeof(_ProcessEntry32W)
        ok = kernel32.Process32FirstW(snapshot, ctypes.byref(entry))
        while ok:
            table.setdefault(int(entry.th32ParentProcessID), []).append(int(entry.th32ProcessID))
            ok = kernel32.Process32NextW(snapshot, ctypes.byref(entry))
    finally:
        kernel32.CloseHandle(snapshot)
    return table


def _win32_is_alive(pid: int) -> bool:
    if pid <= 0:
        return False
    windll = getattr(ctypes, "WinDLL", None)
    if windll is None:
        return False
    kernel32 = windll("kernel32", use_last_error=True)
    kernel32.OpenProcess.argtypes = [ctypes.c_uint32, ctypes.c_int, ctypes.c_uint32]
    kernel32.OpenProcess.restype = ctypes.c_void_p
    kernel32.GetExitCodeProcess.argtypes = [ctypes.c_void_p, ctypes.POINTER(ctypes.c_uint32)]
    kernel32.GetExitCodeProcess.restype = ctypes.c_int
    kernel32.CloseHandle.argtypes = [ctypes.c_void_p]
    kernel32.CloseHandle.restype = ctypes.c_int

    handle = kernel32.OpenProcess(_PROCESS_QUERY_LIMITED_INFORMATION, 0, pid)
    if not handle:
        return ctypes.get_last_error() == _ERROR_ACCESS_DENIED
    try:
        exit_code = ctypes.c_uint32()
        if not kernel32.GetExitCodeProcess(handle, ctypes.byref(exit_code)):
            return False
        return exit_code.value == _STILL_ACTIVE
    finally:
        kernel32.CloseHandle(handle)


class RunTerminated(BaseException):
    """Raised by the SIGTERM handler. Not an `Exception` and not a `SystemExit`, so no `except (Exception,
    SystemExit)` in the run can mistake it for a failed compound and carry on."""


def _process_table() -> dict[int, list[int]]:
    """`{parent pid: [child pids]}` for every process: Toolhelp on Windows, else `ps`, else `/proc`, else empty."""

    if sys.platform == "win32":
        return _win32_process_table()
    pairs: list[tuple[int, int]] = []
    try:
        listing = subprocess.run(
            ["ps", "-A", "-o", "pid=,ppid="], capture_output=True, text=True,
            encoding="utf-8", errors="replace", timeout=10, check=False,
        ).stdout
        for line in listing.splitlines():
            parts = line.split()
            if len(parts) == 2 and parts[0].isdigit() and parts[1].isdigit():
                pairs.append((int(parts[0]), int(parts[1])))
    except (OSError, subprocess.SubprocessError):
        pairs = []
    if not pairs and Path("/proc").is_dir():
        for entry in Path("/proc").iterdir():
            if not entry.name.isdigit():
                continue
            try:
                stat = (entry / "stat").read_text(encoding="utf-8", errors="replace")
                ppid = int(stat.rsplit(")", 1)[1].split()[1])
            except (OSError, ValueError, IndexError):
                continue
            pairs.append((int(entry.name), ppid))
    table: dict[int, list[int]] = {}
    for pid, ppid in pairs:
        table.setdefault(ppid, []).append(pid)
    return table


def descendant_pids(root: int | None = None) -> list[int]:
    """Every process below `root` (default: this process), not `root` itself."""

    root = os.getpid() if root is None else root
    table = _process_table()
    found: list[int] = []
    seen: set[int] = {root}
    stack = list(table.get(root, []))
    while stack:
        pid = stack.pop()
        if pid in seen:
            continue
        seen.add(pid)
        found.append(pid)
        stack.extend(table.get(pid, []))
    return found


def _alive(pid: int) -> bool:
    if sys.platform == "win32":
        return _win32_is_alive(pid)
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        return True
    return True


def terminate_descendants(grace_seconds: float = 5.0, *, keep: frozenset[int] = frozenset()) -> int:
    """SIGTERM every descendant not in `keep`, wait up to `grace_seconds`, SIGKILL the survivors. Returns how many."""

    pids = [pid for pid in descendant_pids() if pid not in keep]
    for pid in pids:
        with contextlib.suppress(ProcessLookupError, PermissionError, OSError):
            os.kill(pid, signal.SIGTERM)
    deadline = time.monotonic() + grace_seconds
    while time.monotonic() < deadline and any(_alive(pid) for pid in pids):
        time.sleep(0.1)
    for pid in pids:
        if _alive(pid):
            with contextlib.suppress(ProcessLookupError, PermissionError, OSError):
                os.kill(pid, _FORCE_KILL_SIGNAL)
    return len(pids)


@contextlib.contextmanager
def terminate_children_on_sigterm(grace_seconds: float = 5.0) -> Iterator[None]:
    """For the duration of the block, a SIGTERM to this process ends what the block started and exits 143."""

    if threading.current_thread() is not threading.main_thread() or not hasattr(signal, "SIGTERM"):
        yield
        return
    if signal.getsignal(signal.SIGTERM) is None:
        # A handler installed outside Python cannot be put back from here; leave it alone.
        yield
        return

    owner = os.getpid()
    already_there = frozenset(descendant_pids())

    def handler(signum, frame):  # noqa: ARG001
        if os.getpid() != owner:
            # A forked worker inherited this handler. Act as the default would have.
            signal.signal(signal.SIGTERM, signal.SIG_DFL)
            os.kill(os.getpid(), signal.SIGTERM)
            return
        # Ignore further SIGTERMs while cleaning up, so a supervisor that repeats the signal cannot
        # interrupt the clean-up half way.
        signal.signal(signal.SIGTERM, signal.SIG_IGN)
        terminate_descendants(grace_seconds, keep=already_there)
        raise RunTerminated()

    previous = signal.signal(signal.SIGTERM, handler)
    try:
        yield
    except RunTerminated:
        raise SystemExit(_EXIT_CODE_SIGTERM) from None
    finally:
        if os.getpid() == owner:
            signal.signal(signal.SIGTERM, previous)
