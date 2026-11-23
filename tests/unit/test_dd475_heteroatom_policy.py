"""
DD-475: `heteroatoms.policy: strip | refuse` for the MD receptor derivation.

DD-210 made the removal of a non-water heteroatom residue visible and left it a removal.
`refuse` turns it into a typed refusal; `strip` (the default) is the behaviour before this
key existed. The tests pin the trigger (why `NAP` must count although it is not in
`COFACTORS`), the default's neutrality, the wiring in both MD orchestrators, and the resume
fingerprint for records written before the key existed.
"""

from __future__ import annotations

from dataclasses import replace
from pathlib import Path

import pytest

import dock2md.md_prepare_orchestrator as prep_orch
import dock2md.md_run_orchestrator as run_orch
from dock2md.constants import COFACTORS
from dock2md.exceptions import PreparationError, UnsupportedHeteroatomError
from dock2md.md_receptor_extraction import gate_heteroatoms
from dock2md.md_resume import MDResumeError, MDRunProvenance, _snapshot_effective_config
from dock2md.md_workflow_config import MDWorkflowConfigError, load_md_workflow_config
from tests.unit import test_md_prepare_orchestrator_dispatch as prep_dispatch
from tests.unit import test_md_run_orchestrator_dispatch as run_dispatch
from tests.unit.test_md_resume import _config


def _atom(serial, name, res, chain, num, element, record="HETATM", at=1.0):
    # `at` is the x, y and z of the atom: a metal placed on a ligand atom would trip the DD-201
    # coordination gate, which these tests are not about, so metals and ions go far away.
    return (
        f"{record:<6}{serial:>5d} {name:<4} {res:>3} {chain}{num:>4}    "
        f"{at:>8.3f}{at:>8.3f}{at:>8.3f}{1.00:>6.2f}{0.00:>6.2f}          {element:>2}  \n"
    )


def _complex(tmp_path: Path, *, extra=()) -> Path:
    """A protein residue, a ligand (LIG), NAP (not in COFACTORS), glycerol, waters, a chloride and a zinc."""

    lines = [
        _atom(1, "N", "SER", "A", 1, "N", "ATOM"),
        _atom(2, "C1", "LIG", "A", 301, "C"),
        _atom(3, "C2", "LIG", "A", 301, "C"),
        _atom(4, "PA", "NAP", "A", 401, "P"),
        _atom(5, "O1A", "NAP", "A", 401, "O"),
        _atom(6, "O2A", "NAP", "A", 401, "O"),
        _atom(7, "C1", "GOL", "A", 402, "C"),
        _atom(8, "O1", "GOL", "A", 402, "O"),
        _atom(9, "O", "HOH", "A", 501, "O"),
        _atom(10, "O", "HOH", "A", 502, "O"),
        _atom(11, "CL", "CL", "A", 601, "CL", at=60.0),
        _atom(12, "ZN", "ZN", "A", 602, "ZN", at=80.0),
        *extra,
    ]
    path = tmp_path / "complex.pdb"
    path.write_text("".join(lines) + "END\n", encoding="utf-8")
    return path


def _names(entries):
    return sorted(e["residue"] for e in entries)


# ---- the trigger ---------------------------------------------------------------------------------


def test_nap_is_not_in_the_cofactor_name_list_so_the_trigger_cannot_be_that_list():
    # Why `refuse` is not keyed to COFACTORS: the list has no NAP (the cofactor of 1RA2 and 1MRQ),
    # so a name-list trigger would refuse HEM and wave NAP through.
    assert "NAP" not in COFACTORS
    assert "HEM" in COFACTORS


def test_strip_is_the_default_and_raises_nothing_but_lists_what_would_be_refused(tmp_path):
    path = _complex(tmp_path)
    before = path.read_bytes()
    removed = gate_heteroatoms(path, ligand_resname="LIG")  # default policy
    assert _names(removed) == ["GOL", "NAP"]
    assert path.read_bytes() == before  # the gate never writes


def test_refuse_names_the_cofactor_and_the_additive_and_nothing_else(tmp_path):
    path = _complex(tmp_path)
    with pytest.raises(UnsupportedHeteroatomError) as caught:
        gate_heteroatoms(path, ligand_resname="LIG", policy="refuse")
    assert isinstance(caught.value, PreparationError)
    message = str(caught.value)
    assert "NAP A:401" in message and "GOL A:402" in message
    # not the ligand, water, the chloride (monatomic) or the zinc DD-111 keeps
    for kept in ("LIG A:301", "HOH", "CL A:601", "ZN A:602"):
        assert kept not in message
    assert "heteroatoms.policy: refuse" in message
    assert "heteroatoms: {policy: strip}" in message


def test_a_named_cofactor_is_labelled_as_one(tmp_path):
    path = _complex(tmp_path, extra=[_atom(13, "FE", "HEM", "A", 403, "FE"), _atom(14, "NA", "HEM", "A", 403, "N")])
    with pytest.raises(UnsupportedHeteroatomError) as caught:
        gate_heteroatoms(path, ligand_resname="LIG", policy="refuse")
    assert "HEM A:403 (named cofactor, 2 atoms)" in str(caught.value)
    assert "NAP A:401 (other, 3 atoms)" in str(caught.value)


def test_a_structure_with_only_the_ligand_waters_ions_and_metals_passes_under_refuse(tmp_path):
    lines = [
        _atom(1, "N", "SER", "A", 1, "N", "ATOM"), _atom(2, "C1", "LIG", "A", 301, "C"),
        _atom(3, "O", "HOH", "A", 501, "O"), _atom(4, "CL", "CL", "A", 601, "CL", at=60.0),
        _atom(5, "ZN", "ZN", "A", 602, "ZN", at=80.0),
    ]
    path = tmp_path / "clean.pdb"
    path.write_text("".join(lines) + "END\n", encoding="utf-8")
    assert gate_heteroatoms(path, ligand_resname="LIG", policy="refuse") == []


def test_the_designated_ligand_is_never_counted(tmp_path):
    # When the ligand IS the NAP, removing it is deliberate, not a stripped cofactor.
    lines = [_atom(1, "N", "SER", "A", 1, "N", "ATOM"), _atom(2, "PA", "NAP", "A", 401, "P"), _atom(3, "O1A", "NAP", "A", 401, "O")]
    path = tmp_path / "nap_ligand.pdb"
    path.write_text("".join(lines) + "END\n", encoding="utf-8")
    assert gate_heteroatoms(path, ligand_resname="NAP", policy="refuse") == []


def test_an_unknown_policy_is_a_typed_error(tmp_path):
    with pytest.raises(UnsupportedHeteroatomError, match="Unknown heteroatoms.policy 'acknowledge'"):
        gate_heteroatoms(_complex(tmp_path), policy="acknowledge")


def test_an_unreadable_file_is_the_callers_error_not_this_gates(tmp_path):
    assert gate_heteroatoms(tmp_path / "missing.pdb", policy="refuse") == []


def test_a_monatomic_ion_with_alternate_locations_or_models_is_not_a_heteroatom_to_refuse(tmp_path):
    # Found in review: `atom_count` counts lines, so a chloride with altlocs A/B, or one present in two
    # MODELs, looked like a two-atom residue and was refused. A monatomic ion is one atom NAME.
    path = tmp_path / "altloc.pdb"
    # one chloride written twice, as alternate locations A and B (column 17)
    path.write_text(
        _atom(1, "N", "SER", "A", 1, "N", "ATOM") + _atom(2, "C1", "LIG", "A", 301, "C")
        + "HETATM    3  CL ACL A 601      60.000  60.000  60.000  0.60  0.00          CL  \n"
        + "HETATM    4  CL BCL A 601      61.000  60.000  60.000  0.40  0.00          CL  \n"
        + "END\n", encoding="utf-8",
    )
    assert gate_heteroatoms(path, ligand_resname="LIG", policy="refuse") == []

    two_models = tmp_path / "models.pdb"
    two_models.write_text(
        "MODEL        1\n" + _atom(2, "C1", "LIG", "A", 301, "C") + _atom(3, "CL", "CL", "A", 601, "CL", at=60.0)
        + "ENDMDL\nMODEL        2\n" + _atom(4, "C1", "LIG", "A", 301, "C") + _atom(5, "CL", "CL", "A", 601, "CL", at=60.0)
        + "ENDMDL\nEND\n", encoding="utf-8",
    )
    assert gate_heteroatoms(two_models, ligand_resname="LIG", policy="refuse") == []


def test_four_character_water_names_are_waters_not_other_heteroatoms(tmp_path):
    # Found in review (a DD-210 classification defect): `TIP3`, as CHARMM-GUI and GROMACS write it, fills
    # columns 18-21; the classifier read three columns (`TIP`), which is not a water name, so these waters
    # were reported as "other" heteroatoms and `refuse` would have refused a solvated CHARMM-GUI complex.
    from dock2md.md_receptor_extraction import scan_stripped_heteroatoms

    lines = [
        "HETATM    1  OH2 TIP3 A 701      50.000  50.000  50.000  1.00  0.00           O\n",
        "HETATM    2  H1  TIP3 A 701      50.900  50.000  50.000  1.00  0.00           H\n",
        "HETATM    3  H2  TIP3 A 701      49.500  50.800  50.000  1.00  0.00           H\n",
    ]
    assert [(s["classification"]) for s in scan_stripped_heteroatoms(lines, None)] == ["water"]
    path = tmp_path / "tip3.pdb"
    path.write_text("".join(lines) + "END\n", encoding="utf-8")
    assert gate_heteroatoms(path, policy="refuse") == []


# ---- configuration -------------------------------------------------------------------------------


def _write_config(tmp_path: Path, extra: str = "") -> Path:
    (tmp_path / "complex.pdb").write_text("placeholder\n")
    (tmp_path / "reference_ligand.sdf").write_text("placeholder\n")
    path = tmp_path / "md.yaml"
    path.write_text(
        "input:\n  complex:\n    enabled: true\n    file: complex.pdb\n    reference: reference_ligand.sdf\n"
        "force_field:\n  gaff2:\n    enabled: true\noutput:\n  workspace: run_output\n" + extra
    )
    return path


def test_the_default_policy_is_strip(tmp_path):
    assert load_md_workflow_config(_write_config(tmp_path)).heteroatom_policy == "strip"


def test_refuse_is_read_from_the_yaml(tmp_path):
    config = load_md_workflow_config(_write_config(tmp_path, "heteroatoms:\n  policy: refuse\n"))
    assert config.heteroatom_policy == "refuse"


def test_an_unknown_policy_value_is_refused_at_load(tmp_path):
    with pytest.raises(MDWorkflowConfigError, match=r"'heteroatoms.policy' must be 'strip' or 'refuse', got 'acknowledge'"):
        load_md_workflow_config(_write_config(tmp_path, "heteroatoms:\n  policy: acknowledge\n"))


def test_an_unknown_key_under_heteroatoms_is_refused_at_load(tmp_path):
    with pytest.raises(MDWorkflowConfigError, match="heteroatoms"):
        load_md_workflow_config(_write_config(tmp_path, "heteroatoms:\n  polcy: refuse\n"))


# ---- the orchestrators ---------------------------------------------------------------------------


def _prep_config(tmp_path, policy):
    config = replace(
        prep_dispatch._make_config(tmp_path, mode="complex"),
        receptor_path=None, docked_complex_path=_complex(tmp_path), heteroatom_policy=policy,
    )
    return config


def test_md_prepare_refuses_before_any_parameterization(monkeypatch, tmp_path):
    # DD-325's principle for a refusal: it costs milliseconds and runs nothing expensive. The ligand
    # name the gate needs is known before the ligand is loaded, so the gate sits there.
    recorder = prep_dispatch._Recorder()
    prep_dispatch._patch_engines(monkeypatch, recorder)
    with pytest.raises(UnsupportedHeteroatomError):
        prep_orch.run_md_prepare(_prep_config(tmp_path, "refuse"))
    assert recorder.calls == []   # not even the docked ligand was loaded


def test_md_prepare_under_the_default_proceeds_exactly_as_before(monkeypatch, tmp_path):
    recorder = prep_dispatch._Recorder()
    prep_dispatch._patch_engines(monkeypatch, recorder)
    prep_orch.run_md_prepare(_prep_config(tmp_path, "strip"))
    assert recorder.calls == [
        "_load_docked_mol", "Backend.__init__", "Backend.parameterize", "Backend.to_gromacs_topology",
        "derive_protein_only_receptor", "PreparationEngine.prepare",
    ]


def _run_config(tmp_path, policy):
    return replace(
        run_dispatch._make_config(tmp_path, mode="complex"),
        receptor_path=None, docked_complex_path=_complex(tmp_path), heteroatom_policy=policy,
    )


def _patch_run(monkeypatch, recorder):
    run_dispatch._patch_engines(monkeypatch, recorder)
    monkeypatch.setattr(run_orch, "_select_ligand_resname", lambda config: "LIG")
    seen = {}

    def fake_derive(complex_path, out_path, *, ligand_resname=None, altloc_record=None):
        seen["called"] = True
        return Path("/nonexistent/derived_receptor.pdb")

    monkeypatch.setattr(run_orch, "derive_protein_only_receptor", fake_derive)
    return seen


def test_md_run_refuses_before_any_parameterization(monkeypatch, tmp_path):
    recorder = run_dispatch._Recorder()
    seen = _patch_run(monkeypatch, recorder)
    with pytest.raises(UnsupportedHeteroatomError):
        run_orch.run_md_workflow(_run_config(tmp_path, "refuse"))
    assert "called" not in seen
    assert "Backend.parameterize" not in recorder.calls
    assert not any(call.startswith("PreparationEngine") for call in recorder.calls)


def test_md_run_under_the_default_derives_the_receptor_as_before(monkeypatch, tmp_path):
    recorder = run_dispatch._Recorder()
    seen = _patch_run(monkeypatch, recorder)
    run_orch.run_md_workflow(_run_config(tmp_path, "strip"))
    assert seen.get("called") is True


def test_a_supplied_receptor_file_is_never_gated(monkeypatch, tmp_path):
    # Dock2MD does not strip a user-supplied receptor, so there is nothing to refuse.
    recorder = prep_dispatch._Recorder()
    prep_dispatch._patch_engines(monkeypatch, recorder)
    config = replace(prep_dispatch._make_config(tmp_path, mode="complex"),
                     docked_complex_path=_complex(tmp_path), heteroatom_policy="refuse")
    assert config.receptor_path is not None
    prep_orch.run_md_prepare(config)  # does not raise


# ---- the resume fingerprint ----------------------------------------------------------------------


def test_the_policy_is_in_the_snapshot():
    assert _snapshot_effective_config(_config())["heteroatom_policy"] == "strip"
    assert _snapshot_effective_config(_config(heteroatom_policy="refuse"))["heteroatom_policy"] == "refuse"


def _record_without_the_key(config) -> MDRunProvenance:
    full = MDRunProvenance.capture(config)
    old = {k: v for k, v in full.effective_config.items() if k != "heteroatom_policy"}
    assert set(old) < set(full.effective_config)
    return MDRunProvenance(dock2md_version=full.dock2md_version, effective_config=old)


def test_a_record_written_before_the_key_existed_still_resumes_under_either_policy():
    # Not recorded means not compared (DD-325/DD-329): the run stripped, which is the default; the
    # gate itself runs again on every invocation, so `refuse` still refuses on resume.
    record = _record_without_the_key(_config())
    record.check_compatible(_config())
    record.check_compatible(_config(heteroatom_policy="refuse"))


def test_a_changed_recorded_policy_is_refused_and_named(tmp_path):
    path = tmp_path / "prov.json"
    MDRunProvenance.capture(_config(heteroatom_policy="refuse")).write(path)
    with pytest.raises(MDResumeError) as caught:
        MDRunProvenance.read(path).check_compatible(_config(heteroatom_policy="strip"))
    assert "heteroatom_policy" in " ".join(str(p) for p in (caught.value, getattr(caught.value, "expected", "")))
