"""
test_dd276_ligand_own_site.py

DD-276: the non-MD PLIP callers score only the ligand's own PLIP site.

PLIP makes a site of every non-standard residue -- metal ions, cofactors, a
co-crystal ligand left in the receptor -- and `normalize_interactions` walks
every site it is handed, so a cofactor's or ion's contacts used to be recorded
as the compound's. These tests pin the selection rules and, above all, that no
path falls back to "every site" when the ligand cannot be identified: that
fallback is exactly how DD-238's MD-only helper would restore the leak.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace

import pytest

from dock2md.exceptions import PLIPSiteSelectionError
from dock2md.plip_runner import select_ligand_site, select_site
from dock2md.utils import InteractionsConfig


SITES = {"ZN:A:262": "zn", "ETS:A:263": "ets", "HOH:A:300": "water"}


# ---------------------------------------------------------------- select_site


def test_select_site_keeps_exactly_the_named_residue():
    assert select_site(SITES, resname="ETS", chain="A", resnum=263, context="t") == {"ETS:A:263": "ets"}


def test_select_site_matches_plips_z_for_a_blank_chain():
    assert select_site({"LIG:Z:1": "x", "ZN:A:9": "y"}, resname="LIG", chain=" ", resnum=1,
                       context="t") == {"LIG:Z:1": "x"}


def test_select_site_does_not_match_z_for_a_named_chain():
    with pytest.raises(PLIPSiteSelectionError):
        select_site({"LIG:Z:1": "x"}, resname="LIG", chain="L", resnum=1, context="t")


@pytest.mark.parametrize("resname,resnum", [("ETS", 999), ("XYZ", 263)])
def test_select_site_refuses_when_nothing_matches(resname, resnum):
    with pytest.raises(PLIPSiteSelectionError, match="found 0"):
        select_site(SITES, resname=resname, chain="A", resnum=resnum, context="t")


def test_select_site_refuses_an_empty_site_set_rather_than_returning_it():
    with pytest.raises(PLIPSiteSelectionError):
        select_site({}, resname="ETS", chain="A", resnum=263, context="t")


# --------------------------------------------------------- select_ligand_site


def _complex(*identities):
    atoms = [SimpleNamespace(residue_name=n, chain_id=c, residue_index=i) for n, c, i in identities]
    return SimpleNamespace(ligand=SimpleNamespace(atoms=atoms))


def test_select_ligand_site_reads_the_identity_the_serializer_writes():
    sets = {"LIG:L:1": "pose", "ETS:A:263": "crystal", "ZN:A:262": "zn"}
    assert select_ligand_site(sets, _complex(("LIG", "L", 1), ("LIG", "L", 1)), context="t") == {
        "LIG:L:1": "pose"
    }


def test_select_ligand_site_refuses_a_ligand_with_two_residue_identities():
    with pytest.raises(PLIPSiteSelectionError, match="2 residue"):
        select_ligand_site({"LIG:L:1": "x"}, _complex(("LIG", "L", 1), ("LIG", "L", 2)), context="t")


# ------------------------------------------- complex_directory site selection


def _engine(override=None):
    from dock2md.interactions_engine import InteractionsEngine

    engine = object.__new__(InteractionsEngine)
    engine.config = SimpleNamespace(complex_ligand_resname=override)
    return engine


def _no_detector(monkeypatch):
    def boom(_path):
        raise AssertionError("detector must not run here")
    monkeypatch.setattr("dock2md.ligand_chemistry_restoration.detect_ligand_residue", boom)


def test_complex_dir_single_site_is_kept_without_detection(monkeypatch):
    """A file with one site is unchanged -- even one the detector would reject (VAL-004's FOL)."""
    _no_detector(monkeypatch)
    only = {"FOL:A:161": "fol"}
    assert _engine()._complex_file_ligand_site(Path("f.pdb"), only) == only


def test_complex_dir_no_site_is_refused_not_zero_interactions(monkeypatch):
    _no_detector(monkeypatch)
    with pytest.raises(PLIPSiteSelectionError, match="no ligand site"):
        _engine()._complex_file_ligand_site(Path("apo.pdb"), {})


def test_complex_dir_several_sites_use_the_shared_detector(monkeypatch):
    monkeypatch.setattr(
        "dock2md.ligand_chemistry_restoration.detect_ligand_residue",
        lambda _path: ("ETS", "A", 263),
    )
    assert _engine()._complex_file_ligand_site(Path("f.pdb"), SITES) == {"ETS:A:263": "ets"}


def test_complex_dir_ambiguous_detection_refuses_and_names_the_override(monkeypatch):
    from dock2md.ligand_chemistry_restoration import LigandDetectionError

    def ambiguous(_path):
        raise LigandDetectionError("Multiple possible ligand candidates found")

    monkeypatch.setattr("dock2md.ligand_chemistry_restoration.detect_ligand_residue", ambiguous)
    with pytest.raises(PLIPSiteSelectionError) as info:
        _engine()._complex_file_ligand_site(Path("f.pdb"), {"NAP:A:500": 1, "STR:A:501": 2})
    assert "--ligand-resname" in (info.value.fix_suggestion or "")


def test_complex_dir_override_wins_over_detection(monkeypatch):
    _no_detector(monkeypatch)
    sets = {"NAP:A:500": "nap", "STR:A:501": "str"}
    assert _engine("STR")._complex_file_ligand_site(Path("f.pdb"), sets) == {"STR:A:501": "str"}


@pytest.mark.parametrize("sets", [{"NAP:A:500": 1}, {"STR:A:1": 1, "STR:B:1": 2}])
def test_complex_dir_override_needs_exactly_one_match(monkeypatch, sets):
    _no_detector(monkeypatch)
    with pytest.raises(PLIPSiteSelectionError, match="exactly one"):
        _engine("STR")._complex_file_ligand_site(Path("f.pdb"), sets)


# ------------------------------------------------------------ config plumbing


def test_config_rejects_the_override_outside_complex_directory(tmp_path):
    with pytest.raises(ValueError, match="complex_directory"):
        InteractionsConfig(csv_output=tmp_path / "o.csv", receptor=tmp_path / "r.pdb",
                           docking=tmp_path / "d.pdbqt", complex_ligand_resname="STR")


def test_config_rejects_an_empty_override(tmp_path):
    with pytest.raises(ValueError, match="empty"):
        InteractionsConfig(csv_output=tmp_path / "o.csv", complex_directory=tmp_path,
                           complex_ligand_resname="  ")


def test_yaml_complexes_block_carries_ligand_resname(tmp_path):
    from dock2md.analysis_workflow_config import load_existing_docking_config

    complexes = tmp_path / "complexes"
    complexes.mkdir()
    (complexes / "a.pdb").write_text("END\n")
    cfg = tmp_path / "w.yaml"
    cfg.write_text(
        f"complexes:\n  enabled: true\n  path: {complexes}\n  ligand_resname: STR\n"
        f"output:\n  interactions_csv: {tmp_path / 'out.csv'}\n"
    )
    workflow = load_existing_docking_config(cfg)
    assert workflow.interactions_config.complex_ligand_resname == "STR"


def test_cli_rejects_ligand_resname_without_complex_dir(tmp_path, capsys, monkeypatch):
    import sys

    from dock2md.cli import main

    monkeypatch.setattr(sys, "argv", [
        "dock2md", "interactions", "-r", str(tmp_path / "r.pdb"), "-d", str(tmp_path / "d.pdbqt"),
        "-o", str(tmp_path / "o.csv"), "--ligand-resname", "STR",
    ])
    with pytest.raises(SystemExit) as info:
        main()
    assert info.value.code != 0
    assert "--ligand-resname applies only with --complex-dir" in capsys.readouterr().err
