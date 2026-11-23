"""F-P5: `doctor` names the optional tools a single feature needs, without failing on them."""

from __future__ import annotations

from dock2md.cli import doctor


def _all_present(monkeypatch):
    monkeypatch.setattr(doctor, "_is_available", lambda kind, name: True)


def test_the_optional_tools_are_listed(monkeypatch, capsys):
    _all_present(monkeypatch)
    assert doctor.run_doctor() == 0
    out = capsys.readouterr().out
    for name in ("scipy", "matplotlib", "parmed", "admet_ai", "pymol2", "ssh", "sbatch"):
        assert f": {name} (optional:" in out, name


def test_a_missing_optional_tool_never_changes_the_exit_code(monkeypatch, capsys):
    optional = {name for _l, _k, name, _f, _h in doctor._OPTIONAL_CHECKS}
    monkeypatch.setattr(doctor, "_is_available", lambda kind, name: name not in optional)
    for profile in doctor.PROFILES:
        assert doctor.run_doctor(profile=profile) == 0, profile
    out = capsys.readouterr().out
    assert "[OFF    ] python: scipy (optional: trajectory clustering)" in out
    assert "MISSING" not in out


def test_the_admet_hint_keeps_the_chemprop_cap():
    hint = next(h for _l, _k, n, _f, h in doctor._OPTIONAL_CHECKS if n == "admet_ai")
    assert "chemprop>=2.2.2,<2.3" in hint


def test_every_optional_name_is_used_by_the_package():
    """A row for a tool nothing imports or runs would send users to install it for nothing."""
    from pathlib import Path

    src = Path(doctor.__file__).resolve().parents[1]
    text = "\n".join(p.read_text(encoding="utf-8") for p in src.rglob("*.py") if p.name != "doctor.py")
    for _label, kind, name, _feature, _hint in doctor._OPTIONAL_CHECKS:
        needle = f"import {name}" if kind == "python" else f'"{name}"'
        assert needle in text or f"from {name}" in text, name
