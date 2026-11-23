"""
Unit tests for the `dock2md box` / `dock2md detect-ligand` CLI wiring
(micro-feature audit item 1/2 -- see
D:/Research_works/Dock2MD/Publication/MICRO_FEATURE_AUDIT.md). Both run
the real detector/box math against real fixtures; no mocking needed
since neither command touches a docking engine.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from dock2md.cli import CLI
from dock2md.exceptions import Dock2MDError

FIXTURE = Path(__file__).parent.parent / "fixtures" / "cid3152" / "receptor_with_ligand.pdb"

# Same synthetic-PDB pattern as test_receptor_ligand_extraction.py, so a
# fixture with a REAL exclusion audit trail (water + a BioLiP artifact
# alongside the actual ligand) exercises the case the flat fixture above
# cannot: `_run_box`/`_run_detect_ligand` printing "excluded: ..." lines
# for every non-selected HETATM group.
_HETATM_TEMPLATE = "HETATM{serial:>5} {name:<4} {resname:>3} {chain}{resnum:>4}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {element:>2}"
_ATOM_TEMPLATE = "ATOM  {serial:>5} {name:<4} {resname:>3} {chain}{resnum:>4}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {element:>2}"


def _hetatm(serial, name, resname, chain, resnum, x, y, z, element="C"):
    return _HETATM_TEMPLATE.format(
        serial=serial, name=name, resname=resname, chain=chain, resnum=resnum,
        x=x, y=y, z=z, element=element,
    )


def _ligand_atoms(resname, chain, resnum, n_atoms=4):
    return [
        _hetatm(100 + i, f"C{i+1}", resname, chain, resnum, 10.0 + i * 1.4, 10.0, 10.0, "C")
        for i in range(n_atoms)
    ]


def _write_receptor_with_exclusions(tmp_path):
    lines = [
        f"ATOM      1 N    ALA A   1       0.000   0.000   0.000  1.00  0.00           N",
        f"ATOM      2 CA   ALA A   1       1.500   0.000   0.000  1.00  0.00           C",
    ]
    lines.extend(_ligand_atoms("ZZZ", "L", 1))
    lines.append(_hetatm(200, "O", "HOH", "A", 500, 20.0, 20.0, 20.0, "O"))
    lines.append(_hetatm(201, "C1", "GOL", "A", 501, 30.0, 30.0, 30.0, "C"))
    path = tmp_path / "receptor_with_exclusions.pdb"
    path.write_text("\n".join(lines) + "\n")
    return path


def _parse(args):
    return CLI().parser.parse_args(args)


def test_box_is_registered():
    args = _parse(["box", "--complex", str(FIXTURE)])
    assert args.command == "box"
    assert args.complex_path == FIXTURE
    assert args.padding == pytest.approx(4.0)
    assert args.format == "plain"


def test_detect_ligand_is_registered():
    args = _parse(["detect-ligand", str(FIXTURE)])
    assert args.command == "detect-ligand"
    assert args.complex_path == FIXTURE


def test_detect_ligand_finds_real_candidate(capsys):
    args = _parse(["detect-ligand", str(FIXTURE)])
    result = CLI()._run_detect_ligand(args)
    assert result == 0
    out = capsys.readouterr().out
    assert "L:ZZZ:1" in out
    assert "4 heavy atoms" in out


def test_box_plain_format_matches_shared_math(capsys):
    args = _parse(["box", "--complex", str(FIXTURE)])
    result = CLI()._run_box(args)
    assert result == 0
    out = capsys.readouterr().out
    assert "L:ZZZ:1" in out
    assert "center:" in out
    assert "size:" in out
    assert "padding 4.0" in out


def test_box_json_format_is_well_formed(capsys):
    args = _parse(["box", "--complex", str(FIXTURE), "--format", "json"])
    CLI()._run_box(args)
    out = capsys.readouterr().out
    payload = json.loads(out)
    assert payload["receptor_ligand_id"] == "L:ZZZ:1"
    assert payload["heavy_atom_count"] == 4
    assert set(payload["center"]) == {"x", "y", "z"}
    assert set(payload["size"]) == {"x", "y", "z"}
    assert payload["audit"] == []


def test_box_json_stays_parseable_with_real_exclusions(tmp_path, capsys):
    """
    Regression test for the PR #30 review finding: the audit trail was
    previously printed as unconditional "excluded: ..." lines AFTER the
    JSON object, which broke `json.loads` on any real structure with
    excluded HETATM groups (water/BioLiP artifacts/etc) -- exactly the
    case this command exists to handle. The flat cid3152 fixture has no
    exclusions, so it could not catch this; this fixture deliberately
    has two.
    """
    receptor = _write_receptor_with_exclusions(tmp_path)
    args = _parse(["box", "--complex", str(receptor), "--format", "json"])
    CLI()._run_box(args)
    captured = capsys.readouterr()

    payload = json.loads(captured.out)
    assert payload["receptor_ligand_id"] == "L:ZZZ:1"
    assert len(payload["audit"]) == 2
    assert any("water" in line for line in payload["audit"])
    assert any("GOL" in line and "BioLiP" in line for line in payload["audit"])
    # Nothing extra on stdout after the JSON document, and no audit
    # lines leaked to stderr for --format json (they're inline instead).
    assert captured.err == ""


def test_box_vina_format_is_pasteable_config_syntax(tmp_path, capsys):
    """
    Regression test for the PR #30 review finding: 'vina' previously
    emitted `--center_x`-style CLI flags while claiming to produce a
    pasteable Vina config, and interleaved "excluded: ..." lines into
    stdout even when they existed. Vina config files use `key = value`
    syntax; the audit trail now goes to stderr so stdout stays a clean,
    directly-pasteable config regardless of how many exclusions exist.
    """
    receptor = _write_receptor_with_exclusions(tmp_path)
    args = _parse(["box", "--complex", str(receptor), "--format", "vina"])
    CLI()._run_box(args)
    captured = capsys.readouterr()

    for key in ("center_x", "center_y", "center_z", "size_x", "size_y", "size_z"):
        assert f"{key} = " in captured.out
    assert "--center_x" not in captured.out
    assert "excluded" not in captured.out
    assert "excluded: " in captured.err
    assert "water" in captured.err
    assert "GOL" in captured.err


def test_detect_ligand_prints_full_audit_trail_with_real_exclusions(tmp_path, capsys):
    receptor = _write_receptor_with_exclusions(tmp_path)
    args = _parse(["detect-ligand", str(receptor)])
    result = CLI()._run_detect_ligand(args)
    assert result == 0
    out = capsys.readouterr().out
    assert "L:ZZZ:1" in out
    assert "water" in out
    assert "GOL" in out
    assert "BioLiP" in out


def test_box_and_detect_ligand_agree_on_the_selected_candidate(capsys):
    CLI()._run_detect_ligand(_parse(["detect-ligand", str(FIXTURE)]))
    detect_out = capsys.readouterr().out

    CLI()._run_box(_parse(["box", "--complex", str(FIXTURE), "--format", "json"]))
    box_out = capsys.readouterr().out
    box_payload = json.loads(box_out)

    assert box_payload["receptor_ligand_id"] in detect_out


def test_box_missing_file_raises_dock2md_error():
    args = _parse(["box", "--complex", "/nonexistent/complex.pdb"])
    with pytest.raises(Dock2MDError):
        CLI()._run_box(args)


def test_detect_ligand_missing_file_raises_dock2md_error():
    args = _parse(["detect-ligand", "/nonexistent/complex.pdb"])
    with pytest.raises(Dock2MDError):
        CLI()._run_detect_ligand(args)


def test_box_custom_padding_changes_size(capsys):
    CLI()._run_box(_parse(["box", "--complex", str(FIXTURE), "--format", "json"]))
    default_payload = json.loads(capsys.readouterr().out)

    CLI()._run_box(_parse(["box", "--complex", str(FIXTURE), "--format", "json", "--padding", "10"]))
    padded_payload = json.loads(capsys.readouterr().out)

    for axis in ("x", "y", "z"):
        assert padded_payload["size"][axis] > default_payload["size"][axis]
