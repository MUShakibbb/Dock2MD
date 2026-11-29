"""
test_docking_runner.py

Unit tests for the `DockingRunner` protocol's shared building blocks:
`DockingBox`, `resolve_binary`, and the shared Meeko ligand/receptor
preparation helpers (DD-042/DD-047).
"""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

import pytest

import dock2md.docking_runner as docking_runner_module
from dock2md.docking_runner import (
    DockingBox,
    _launcher_name_candidates,
    _meeko_prepare_flexible_receptor_pdbqt,
    _meeko_prepare_ligand_pdbqt,
    _meeko_prepare_receptor_pdbqt,
    resolve_binary,
)
from dock2md.exceptions import DockingRunnerError

FIXTURES_DIR = Path(__file__).parent.parent / "fixtures"


def test_docking_box_valid():
    box = DockingBox(center=(1.0, 2.0, 3.0), size=(20.0, 20.0, 20.0))
    assert box.center == (1.0, 2.0, 3.0)


def test_docking_box_default_size():
    box = DockingBox(center=(0.0, 0.0, 0.0))
    assert box.size == (20.0, 20.0, 20.0)


def test_docking_box_rejects_nonpositive_size():
    with pytest.raises(DockingRunnerError, match="positive"):
        DockingBox(center=(0.0, 0.0, 0.0), size=(20.0, 0.0, 20.0))


def test_docking_box_rejects_malformed_center():
    with pytest.raises(DockingRunnerError):
        DockingBox(center=(0.0, 0.0))  # type: ignore[arg-type]


def test_resolve_binary_not_found_raises_actionable_error():
    with pytest.raises(DockingRunnerError, match="PATH"):
        resolve_binary("definitely_not_a_real_binary_xyz")


def test_resolve_binary_finds_real_python():
    import sys

    resolved = resolve_binary("python3", override=sys.executable)
    assert Path(resolved).is_file()


def test_resolve_binary_bad_override_raises():
    with pytest.raises(DockingRunnerError):
        resolve_binary("vina", override="/definitely/not/a/real/path")


def test_resolve_binary_caches_by_name_and_override(monkeypatch):
    """
    DD-058H: DD-058G's audit measured ~32ms per real shutil.which()
    call, extrapolating to ~9 hours of pure PATH-rescan overhead over
    a real 1,000,000-compound run (every runner's execute() called
    this fresh, once per compound). resolve_binary is now cached by
    (name, override) -- proven here by counting real shutil.which
    invocations, not just asserting the decorator is present.
    """

    resolve_binary.cache_clear()
    calls = {"n": 0}
    real_which = __import__("shutil").which

    def _counting_which(name):
        calls["n"] += 1
        return real_which(name)

    monkeypatch.setattr("shutil.which", _counting_which)
    python_name = "python" if sys.platform == "win32" else "python3"
    try:
        first = resolve_binary(python_name)
        second = resolve_binary(python_name)
        third = resolve_binary(python_name)
    finally:
        resolve_binary.cache_clear()

    assert first == second == third
    assert calls["n"] == 1  # only the FIRST call actually scanned PATH


def test_resolve_binary_cache_distinguishes_different_overrides():
    resolve_binary.cache_clear()
    try:
        import sys

        good = resolve_binary("python3", override=sys.executable)
        assert Path(good).is_file()
        # A different (bad) override for the SAME name must not
        # silently return the first override's cached resolution --
        # confirms the cache key is (name, override), not name alone.
        with pytest.raises(DockingRunnerError):
            resolve_binary("python3", override="/definitely/not/a/real/path")
    finally:
        resolve_binary.cache_clear()


@pytest.mark.skipif(sys.platform == "win32", reason="POSIX execute permission bits")
def test_resolve_binary_override_exists_but_not_executable_raises_clean_error(tmp_path):
    """
    DD-060B: a real bug -- `shutil.which(override)` correctly returns
    None for a file that exists but lacks the execute bit, but the OLD
    fallback (`Path(override).is_file()`) never checked executability,
    silently "resolving" successfully anyway. The real failure then
    only surfaced later as a raw `PermissionError` deep inside
    `subprocess.run`, never a clean error at resolution time.
    """

    fake_bin = tmp_path / "fake_vina"
    fake_bin.write_text("#!/bin/sh\necho hi\n")
    fake_bin.chmod(0o644)  # NOT executable

    resolve_binary.cache_clear()
    try:
        with pytest.raises(DockingRunnerError, match="not executable"):
            resolve_binary("vina", override=str(fake_bin))
    finally:
        resolve_binary.cache_clear()


# ==========================================================
# DD-073: require_executable=False -- the real, evidenced exception
# for a third-party SCRIPT invoked via an explicit interpreter prefix
# (cgenff_charmm2gmx.py), never independently executed.
# ==========================================================


def test_resolve_binary_require_executable_false_accepts_non_executable_override(tmp_path):
    """
    The exact real scenario this parameter exists for: a real script
    file (not chmod +x -- the common state of a fresh `git clone`)
    still resolves successfully when `require_executable=False`.
    """

    script = tmp_path / "cgenff_charmm2gmx.py"
    script.write_text("#!/usr/bin/env python3\nprint('hi')\n")
    script.chmod(0o644)  # NOT executable -- the real, common case

    resolve_binary.cache_clear()
    try:
        resolved = resolve_binary("cgenff_charmm2gmx.py", override=str(script), require_executable=False)
        assert resolved == str(script)
    finally:
        resolve_binary.cache_clear()


@pytest.mark.skipif(sys.platform == "win32", reason="POSIX execute permission bits")
def test_resolve_binary_require_executable_true_still_rejects_non_executable_override(tmp_path):
    """The default (`require_executable=True`, every pre-existing caller) must be completely unaffected by this parameter's existence."""

    script = tmp_path / "not_really_a_binary"
    script.write_text("just text\n")
    script.chmod(0o644)

    resolve_binary.cache_clear()
    try:
        with pytest.raises(DockingRunnerError, match="not executable"):
            resolve_binary("not_really_a_binary", override=str(script))
    finally:
        resolve_binary.cache_clear()


def test_resolve_binary_require_executable_false_still_raises_on_genuinely_missing_override():
    """A missing override is still a missing override, regardless of `require_executable` -- never silently swallowed."""

    resolve_binary.cache_clear()
    try:
        with pytest.raises(DockingRunnerError, match="not.*found"):
            resolve_binary(
                "cgenff_charmm2gmx.py", override="/definitely/not/a/real/script.py", require_executable=False,
            )
    finally:
        resolve_binary.cache_clear()


def test_resolve_binary_require_executable_false_path_search_still_requires_executable():
    """
    `require_executable=False` only relaxes the OVERRIDE branch's own
    check -- a bare PATH search (no override) for a name that isn't a
    real, independently-executable PATH entry must still fail cleanly,
    exactly like the default behavior (see this parameter's own
    docstring: PATH-found tools are executable by Unix convention
    regardless of which tool they are).
    """

    resolve_binary.cache_clear()
    try:
        with pytest.raises(DockingRunnerError, match="PATH"):
            resolve_binary("definitely_not_a_real_script_on_path.py", require_executable=False)
    finally:
        resolve_binary.cache_clear()


def _make_executable_stub(path: Path) -> Path:
    if sys.platform == "win32":
        win_path = path.with_suffix(".cmd")
        win_path.write_text("@echo off\r\necho hi\r\n", encoding="utf-8")
        return win_path
    path.write_text("#!/bin/sh\necho hi\n", encoding="utf-8")
    path.chmod(0o755)
    return path


def test_resolve_binary_override_executable_still_resolves(tmp_path):
    """The fix must not regress the legitimate executable-override case."""

    fake_bin = _make_executable_stub(tmp_path / "fake_vina")

    resolve_binary.cache_clear()
    try:
        resolved = resolve_binary("vina", override=str(fake_bin))
        assert resolved == str(fake_bin)
    finally:
        resolve_binary.cache_clear()


def test_resolve_binary_override_with_spaces_in_path(tmp_path):
    """DD-060B: a YAML string with embedded spaces needs no special quoting -- PyYAML/pathlib handle it natively."""

    fake_bin = _make_executable_stub(tmp_path / "my vina binary")

    resolve_binary.cache_clear()
    try:
        assert resolve_binary("vina", override=str(fake_bin)) == str(fake_bin)
    finally:
        resolve_binary.cache_clear()


def test_resolve_binary_override_via_symlink(tmp_path):
    """DD-060B: a symlinked override resolves transparently, same as any other executable file."""

    real_bin = _make_executable_stub(tmp_path / "real_vina")
    link = tmp_path / ("vina_link.cmd" if sys.platform == "win32" else "vina_link")
    try:
        link.symlink_to(real_bin)
    except OSError:
        pytest.skip("symlinks require elevated privileges or Developer Mode on Windows")

    resolve_binary.cache_clear()
    try:
        assert resolve_binary("vina", override=str(link)) == str(link)
    finally:
        resolve_binary.cache_clear()


def test_resolve_binary_override_relative_path(tmp_path, monkeypatch):
    """DD-060B: a relative override path resolves relative to the current working directory."""

    real_bin = _make_executable_stub(tmp_path / "real_vina")
    monkeypatch.chdir(tmp_path)
    rel_override = f".{os.sep}{real_bin.name}" if hasattr(__import__("os"), "sep") else f"./{real_bin.name}"

    resolve_binary.cache_clear()
    try:
        assert resolve_binary("vina", override=rel_override) == rel_override
    finally:
        resolve_binary.cache_clear()


@pytest.mark.skipif(
    __import__("shutil").which("mk_prepare_ligand.py") is None,
    reason="meeko not installed in this environment",
)
def test_meeko_prepare_ligand_pdbqt_real(tmp_path):
    out = tmp_path / "lig.pdbqt"
    result = _meeko_prepare_ligand_pdbqt(
        FIXTURES_DIR / "cid3152" / "cid3152_ligand.sdf", out,
    )
    assert result == out
    assert out.exists()
    assert "REMARK SMILES" in out.read_text()


@pytest.mark.skipif(
    __import__("shutil").which("mk_prepare_receptor.py") is None,
    reason="meeko not installed in this environment",
)
def test_meeko_prepare_receptor_pdbqt_shortcircuits_existing_pdbqt(tmp_path):
    receptor = FIXTURES_DIR / "cid3152" / "receptor.pdbqt"
    result = _meeko_prepare_receptor_pdbqt(receptor, tmp_path / "unused")
    assert result == receptor


def _receptor_with_altloc_residue(tmp_path):
    """
    A real receptor fixture with one residue's side-chain atoms
    duplicated as altLoc 'A'/'B' conformers -- the same real-world
    situation `mk_prepare_receptor.py --read_pdb` refuses to resolve on
    its own (DD-114), reproduced synthetically here so the test doesn't
    need the full real 3HTB fixture.
    """

    lines = (FIXTURES_DIR / "cid3152" / "receptor.pdb").read_text().splitlines(keepends=True)
    altloc_lines = []
    for line in lines:
        if line.startswith("ATOM") and line[17:20] == "GLU" and line[22:26].strip() == "4":
            atom_name = line[12:16]
            if atom_name.strip() in ("CB", "CG", "CD", "OE1", "OE2"):
                line_a = line[:16] + "A" + line[17:]
                line_b = line[:16] + "B" + line[17:]
                altloc_lines.append(line_a)
                altloc_lines.append(line_b)
                continue
        altloc_lines.append(line)

    receptor_path = tmp_path / "receptor_with_altloc.pdb"
    receptor_path.write_text("".join(altloc_lines))
    return receptor_path


@pytest.mark.skipif(
    __import__("shutil").which("mk_prepare_receptor.py") is None,
    reason="meeko not installed in this environment",
)
class TestMeekoPrepareReceptorAltloc:
    """
    DD-114: `--default-altloc` passthrough to Meeko's own
    `--default_altloc`. DD-121: when it's NOT given, Meeko's own hard
    "alternate location" error is no longer reached at all -- a real
    altloc-bearing receptor is auto-defaulted to `'A'` instead (real
    occupancy data on real structures showed these conformer pairs are
    overwhelmingly recorded at tied 50/50 occupancy, so there is
    typically no scientifically-preferable choice being silently
    skipped), logged via a real `logger.warning`, never silent.
    """

    def test_altloc_receptor_auto_defaults_and_succeeds(self, tmp_path, caplog):
        import logging

        receptor_path = _receptor_with_altloc_residue(tmp_path)
        with caplog.at_level(logging.WARNING, logger="dock2md.docking_runner"):
            result = _meeko_prepare_receptor_pdbqt(receptor_path, tmp_path / "out")
        assert result.exists()
        warnings = [r.getMessage() for r in caplog.records if "alternate-location" in r.getMessage()]
        assert len(warnings) == 1
        assert "auto-defaulting to altloc 'A'" in warnings[0]
        assert "GLU4" in warnings[0]

    def test_altloc_receptor_succeeds_with_explicit_default_altloc(self, tmp_path, caplog):
        """An explicit --default-altloc is used as given -- no auto-default warning."""

        import logging

        receptor_path = _receptor_with_altloc_residue(tmp_path)
        with caplog.at_level(logging.WARNING, logger="dock2md.docking_runner"):
            result = _meeko_prepare_receptor_pdbqt(
                receptor_path, tmp_path / "out", default_altloc="B",
            )
        assert result.exists()
        assert not [r for r in caplog.records if "auto-defaulting" in r.getMessage()]


class TestReceptorAltlocRecord:
    """#504: the altloc choice is recorded for the run manifest, from the same chooser Meeko is given."""

    @staticmethod
    def _with_occupancies(tmp_path, occ_a, occ_b):
        path = _receptor_with_altloc_residue(tmp_path)
        lines = []
        for line in path.read_text().splitlines(keepends=True):
            if line.startswith("ATOM") and line[17:20] == "GLU" and line[16] in "AB":
                occ = occ_a if line[16] == "A" else occ_b
                line = line[:54] + f"{occ:6.2f}" + line[60:]
            lines.append(line)
        path.write_text("".join(lines))
        return path

    def test_automatic_choice_is_recorded_with_occupancies(self, tmp_path):
        from dock2md.docking_runner import receptor_altloc_record

        receptor = self._with_occupancies(tmp_path, 0.43, 0.57)
        record = receptor_altloc_record(receptor)["altloc"]
        assert record["code"] == "A"
        assert record["selection"] == "automatic"
        assert record["residues"] == ["A:GLU4"]
        assert record["codes_present"] == ["A", "B"]
        # The case DD-121's "tied occupancy" premise does not cover.
        assert record["occupancies"] == {"A:GLU4": {"A": 0.43, "B": 0.57}}

    def test_explicit_choice_is_recorded_as_explicit(self, tmp_path):
        from dock2md.docking_runner import receptor_altloc_record

        record = receptor_altloc_record(_receptor_with_altloc_residue(tmp_path), "B")["altloc"]
        assert (record["code"], record["selection"]) == ("B", "explicit")

    def test_no_record_without_altlocs_or_for_a_pdbqt(self):
        from dock2md.docking_runner import receptor_altloc_record

        assert receptor_altloc_record(FIXTURES_DIR / "cid3152" / "receptor.pdb") is None
        assert receptor_altloc_record(FIXTURES_DIR / "cid3152" / "receptor.pdbqt") is None

    def test_chooser_matches_the_code_the_warning_names(self, tmp_path, caplog):
        """The recorded code and the code Meeko receives come from one function."""

        import logging

        from dock2md.docking_runner import _choose_default_altloc

        receptor = _receptor_with_altloc_residue(tmp_path)
        code, residues, _ = _choose_default_altloc(receptor, None)
        assert (code, residues) == ("A", ["A:GLU4"])
        assert _choose_default_altloc(receptor, "B")[0] == "B"

    def test_warning_does_not_offer_a_flag_run_lacks(self):
        """`run`/`dock` accept no --default-altloc; only validate-docking does."""

        import inspect

        from dock2md import docking_runner

        source = inspect.getsource(docking_runner._meeko_prepare_receptor_pdbqt)
        assert "Pass --default-altloc" not in source
        assert "run_stage.receptor_preparation" in source

    def test_manifest_stage_detail_carries_and_drops_the_field(self):
        from dock2md.run_manifest import RunStageDetail

        record = {"altloc": {"code": "A", "selection": "automatic"}}
        assert RunStageDetail(receptor_preparation=record).receptor_preparation == record
        assert RunStageDetail().receptor_preparation is None


# ---------- DD-054B: flexible-receptor preparation (Meeko --flex) ----------


@pytest.mark.skipif(
    __import__("shutil").which("mk_prepare_receptor.py") is None,
    reason="meeko not installed in this environment",
)
def test_meeko_prepare_flexible_receptor_pdbqt_real(tmp_path):
    """Real Meeko `-p -f` invocation: produces a rigid/flex PDBQT pair, never a single file."""
    receptor = FIXTURES_DIR / "cid3152" / "receptor.pdb"
    rigid, flex = _meeko_prepare_flexible_receptor_pdbqt(
        receptor, tmp_path / "receptor", ("A:ARG13",),
    )
    assert rigid == tmp_path / "receptor_rigid.pdbqt"
    assert flex == tmp_path / "receptor_flex.pdbqt"
    assert rigid.exists() and flex.exists()
    assert "BEGIN_RES ARG A 13" in flex.read_text()


def test_meeko_prepare_flexible_receptor_pdbqt_rejects_pdbqt_input(tmp_path):
    """Meeko's --read_pdb path cannot re-split an already-prepared .pdbqt receptor."""
    receptor = FIXTURES_DIR / "cid3152" / "receptor.pdbqt"
    with pytest.raises(DockingRunnerError, match=r"\.pdb.*receptor input"):
        _meeko_prepare_flexible_receptor_pdbqt(receptor, tmp_path / "receptor", ("A:ARG13",))


def test_meeko_prepare_flexible_receptor_pdbqt_missing_meeko_raises_clean_error(monkeypatch, tmp_path):
    """
    DD-054B verification: when Meeko's mk_prepare_receptor.py is not on
    PATH, this must raise a clean, actionable DockingRunnerError --
    never a bare FileNotFoundError/traceback. Same shared `resolve_binary`
    gate every other engine binary already goes through.
    """
    import shutil as shutil_module

    #
    # DD-058H: resolve_binary is now cached (functools.lru_cache) --
    # an earlier test in this same process (e.g.
    # test_meeko_prepare_flexible_receptor_pdbqt_real) may have already
    # cached a REAL successful resolution for "mk_prepare_receptor.py",
    # which would silently bypass this test's shutil.which monkeypatch
    # entirely. Clear the cache first so this test genuinely exercises
    # a fresh resolution attempt, restored after so later tests aren't
    # left starting cold.
    #
    from dock2md.docking_runner import resolve_binary

    resolve_binary.cache_clear()
    monkeypatch.setattr(shutil_module, "which", lambda name: None)
    receptor = tmp_path / "receptor.pdb"
    receptor.write_text("END\n")
    try:
        with pytest.raises(DockingRunnerError, match="mk_prepare_receptor.py.*not found on PATH"):
            _meeko_prepare_flexible_receptor_pdbqt(receptor, tmp_path / "receptor", ("A:ARG13",))
    finally:
        resolve_binary.cache_clear()


def test_meeko_prepare_flexible_receptor_pdbqt_command_strips_resname(monkeypatch, tmp_path):
    """
    The canonical residue key ('A:ARG132') is stripped to Meeko's bare
    'chain:resnum' --flexres grammar -- never passed through with the
    resname, which mk_prepare_receptor.py's -f/--flexres rejects.
    """
    captured: dict = {}

    def fake_run(cmd, **kwargs):
        captured["cmd"] = cmd
        rigid = tmp_path / "receptor_rigid.pdbqt"
        flex = tmp_path / "receptor_flex.pdbqt"
        rigid.write_text("rigid")
        flex.write_text("flex")
        return subprocess.CompletedProcess(cmd, 0, stdout="", stderr="")

    monkeypatch.setattr(docking_runner_module, "resolve_binary", lambda name, override=None: name)
    monkeypatch.setattr(subprocess, "run", fake_run)

    receptor = tmp_path / "receptor.pdb"
    receptor.write_text("END\n")
    _meeko_prepare_flexible_receptor_pdbqt(
        receptor, tmp_path / "receptor", ("A:ARG132", "B:PRO146"),
    )

    cmd = captured["cmd"]
    assert "-f" in cmd
    flexres_arg = cmd[cmd.index("-f") + 1]
    assert flexres_arg == "A:132,B:146"


def test_meeko_prepare_flexible_receptor_pdbqt_missing_output_raises(monkeypatch, tmp_path):
    def fake_run(cmd, **kwargs):
        return subprocess.CompletedProcess(cmd, 0, stdout="", stderr="")

    monkeypatch.setattr(docking_runner_module, "resolve_binary", lambda name, override=None: name)
    monkeypatch.setattr(subprocess, "run", fake_run)

    receptor = tmp_path / "receptor.pdb"
    receptor.write_text("END\n")
    with pytest.raises(DockingRunnerError, match="flexible-receptor preparation failed"):
        _meeko_prepare_flexible_receptor_pdbqt(receptor, tmp_path / "receptor", ("A:ARG132",))


# ---------- Windows launcher-name resolution (Meeko entry points) ----------


def test_launcher_name_candidates_posix_is_the_literal_name():
    assert _launcher_name_candidates("mk_prepare_ligand.py", windows=False) == ["mk_prepare_ligand.py"]
    assert _launcher_name_candidates("vina", windows=False) == ["vina"]


def test_launcher_name_candidates_windows_appends_the_py_stripped_stem_second():
    # The literal name stays first: a conda install (literal `.py` on
    # PATH) must keep resolving to exactly what it always resolved to.
    assert _launcher_name_candidates("mk_prepare_ligand.py", windows=True) == [
        "mk_prepare_ligand.py", "mk_prepare_ligand",
    ]
    assert _launcher_name_candidates("mk_prepare_receptor.py", windows=True) == [
        "mk_prepare_receptor.py", "mk_prepare_receptor",
    ]


def test_launcher_name_candidates_windows_leaves_other_names_alone():
    assert _launcher_name_candidates("vina", windows=True) == ["vina"]
    assert _launcher_name_candidates("gmx", windows=True) == ["gmx"]


def test_resolve_binary_finds_the_pip_windows_stem_for_a_dotted_name(monkeypatch):
    #
    # Measured on a real pip-based Windows environment, not assumed: the
    # literal `mk_prepare_ligand.py` resolves to nothing there (pip
    # installs the launcher as `mk_prepare_ligand.EXE`), while the
    # extension-less stem is found because `shutil.which` appends PATHEXT
    # variants itself. Simulated here by forcing the Windows branch and a
    # which() with exactly that pip-installed behavior.
    #
    resolve_binary.cache_clear()
    monkeypatch.setattr(docking_runner_module, "_IS_WINDOWS", True)

    def _windows_pip_which(name):
        if name == "mk_prepare_ligand":
            return r"C:\env\Scripts\mk_prepare_ligand.EXE"
        return None

    monkeypatch.setattr("shutil.which", _windows_pip_which)
    try:
        resolved = resolve_binary("mk_prepare_ligand.py")
        assert resolved == r"C:\env\Scripts\mk_prepare_ligand.EXE"
    finally:
        resolve_binary.cache_clear()


def test_resolve_binary_prefers_the_literal_conda_name_over_the_windows_stem(monkeypatch):
    """A conda/mamba install exposes the literal `.py` name -- it must win, unchanged."""

    resolve_binary.cache_clear()
    monkeypatch.setattr(docking_runner_module, "_IS_WINDOWS", True)

    def _which(name):
        return {
            "mk_prepare_ligand.py": r"C:\env\Scripts\mk_prepare_ligand.py",
            "mk_prepare_ligand": r"C:\env\Scripts\mk_prepare_ligand.EXE",
        }.get(name)

    monkeypatch.setattr("shutil.which", _which)
    try:
        assert resolve_binary("mk_prepare_ligand.py") == r"C:\env\Scripts\mk_prepare_ligand.py"
    finally:
        resolve_binary.cache_clear()
