"""
Windows MD physical-validation portability unit tests (DD-513).

Covers three cross-platform / scope-hardening fixes verified by DD-513:
- Fix 2 (P1): `restraint_generation.insert_posres_lig_include` falls back to
  `shutil.copy2` on `win32` when `Path.symlink_to` fails with a privilege error
  (`PermissionError` / `WinError 1314`), refreshes stale `win32` copies on
  re-runs sharing a workspace, handles `workspace == source_dir` safely, and
  continues to re-raise non-privilege `OSError` (e.g. `ENOSPC`) and any
  non-Windows `OSError`.
- Fix 3 (P2): the pure-Python `VAL-002` line filter in
  `test_validation_driver._filter_val002_complex_bytes` reproduces the declared
  `complex` asset SHA-256 byte-for-byte without requiring `awk` on PATH.
- Fix 4b (P2): OpenMM preparation refuses nucleic-acid residues (DNA/RNA,
  NEG-011) with a typed `UnsupportedResidueError` before `addHydrogens` (while
  distinguishing monatomic Uranium ions `"U"` from RNA uridine `"U"`), and
  `_explain_receptor_template_failures(..., catch_zero_division=True)` converts
  `ZeroDivisionError` from `addHydrogens` into a typed `PreparationError` while
  leaving `catch_zero_division=False` (`createSystem`) untouched.
"""

from __future__ import annotations

import errno
import hashlib
import importlib.util
import shutil
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest
import yaml

from dock2md import restraint_generation
from dock2md.exceptions import PreparationError, UnsupportedResidueError
from dock2md.restraint_generation import insert_posres_lig_include

REPO = Path(__file__).resolve().parents[2]
VAL002_DIR = REPO / "validation" / "systems" / "VAL-002_3HTB_JZ4"


# ==========================================================
# Fix 2 (P1): non-admin Windows symlink fallback in restraint_generation
# ==========================================================


def _write_multichain_prep(prep_dir: Path) -> Path:
    prep_dir.mkdir(parents=True, exist_ok=True)
    (prep_dir / "receptor_Protein_chain_A.itp").write_text(
        "[ moleculetype ]\nProtein_chain_A  3\n",
        encoding="utf-8",
    )
    (prep_dir / "receptor_Ion_chain_B.itp").write_text(
        "[ moleculetype ]\nIon_chain_B  3\n",
        encoding="utf-8",
    )
    (prep_dir / "posre_Protein_chain_A.itp").write_text(
        "[ position_restraints ]\n     1     1  1000  1000  1000\n",
        encoding="utf-8",
    )
    top = prep_dir / "system.top"
    top.write_text(
        '#include "amber14sb.ff/forcefield.itp"\n'
        '#include "receptor_Protein_chain_A.itp"\n'
        '#ifdef POSRES\n'
        '#include "posre_Protein_chain_A.itp"\n'
        '#endif\n'
        '#include "receptor_Ion_chain_B.itp"\n'
        '#include "/abs/path/ligand_GMX.itp"\n'
        "\n[ system ]\nMultichain Test\n",
        encoding="utf-8",
    )
    return top


def _make_winerror_1314(*, as_permission_error: bool = True):
    def _raiser(self, target, target_is_directory=False):
        cls = PermissionError if as_permission_error else OSError
        exc = cls(1314, "A required privilege is not held by the client")
        exc.winerror = 1314
        raise exc

    return _raiser


@pytest.mark.parametrize("as_permission_error", [True, False], ids=["PermissionError", "OSError_winerror1314"])
def test_insert_posres_lig_include_falls_back_to_copy2_on_win32_privilege_error(
    tmp_path, monkeypatch, as_permission_error,
):
    prep = tmp_path / "prep"
    workspace = tmp_path / "md_v2"
    workspace.mkdir()
    top = _write_multichain_prep(prep)
    original_top_text = top.read_text(encoding="utf-8")
    original_prot_text = (prep / "receptor_Protein_chain_A.itp").read_text(encoding="utf-8")
    original_ion_text = (prep / "receptor_Ion_chain_B.itp").read_text(encoding="utf-8")

    monkeypatch.setattr(restraint_generation.sys, "platform", "win32")
    monkeypatch.setattr(Path, "symlink_to", _make_winerror_1314(as_permission_error=as_permission_error))

    out = insert_posres_lig_include(top, "ligand_GMX.itp", "posre_Ligand.itp", workspace)

    assert out == workspace / "system_v2.top"
    out_text = out.read_text(encoding="utf-8")
    assert (
        '#include "/abs/path/ligand_GMX.itp"\n\n'
        '#ifdef POSRES_LIG\n#include "posre_Ligand.itp"\n#endif\n'
    ) in out_text
    assert top.read_text(encoding="utf-8") == original_top_text

    copied_prot = workspace / "receptor_Protein_chain_A.itp"
    copied_ion = workspace / "receptor_Ion_chain_B.itp"
    assert copied_prot.is_file() and not copied_prot.is_symlink()
    assert copied_ion.is_file() and not copied_ion.is_symlink()
    assert copied_prot.read_text(encoding="utf-8") == original_prot_text
    assert copied_ion.read_text(encoding="utf-8") == original_ion_text

    # Editing the workspace copy must never alter the pristine prep/ original.
    copied_prot.write_text("; modified in workspace\n", encoding="utf-8")
    assert (prep / "receptor_Protein_chain_A.itp").read_text(encoding="utf-8") == original_prot_text

    # `posre*` files remain excluded so per-window rewrites stay independent.
    assert not (workspace / "posre_Protein_chain_A.itp").exists()


def test_insert_posres_lig_include_win32_refreshes_stale_copy_on_rerun(
    tmp_path, monkeypatch,
):
    prep = tmp_path / "prep"
    workspace = tmp_path / "md_v2"
    workspace.mkdir()
    top = _write_multichain_prep(prep)

    monkeypatch.setattr(restraint_generation.sys, "platform", "win32")
    monkeypatch.setattr(Path, "symlink_to", _make_winerror_1314())

    insert_posres_lig_include(top, "ligand_GMX.itp", "posre_Ligand.itp", workspace)
    updated_text = "[ moleculetype ]\nProtein_chain_A  3\n; regenerated prep\n"
    (prep / "receptor_Protein_chain_A.itp").write_text(updated_text, encoding="utf-8")

    insert_posres_lig_include(top, "ligand_GMX.itp", "posre_Ligand.itp", workspace)
    assert (workspace / "receptor_Protein_chain_A.itp").read_text(encoding="utf-8") == updated_text


def test_insert_posres_lig_include_same_source_and_workspace_does_not_raise_same_file_error(
    tmp_path, monkeypatch,
):
    prep = tmp_path / "prep"
    top = _write_multichain_prep(prep)
    original_prot_text = (prep / "receptor_Protein_chain_A.itp").read_text(encoding="utf-8")

    monkeypatch.setattr(restraint_generation.sys, "platform", "win32")
    monkeypatch.setattr(Path, "symlink_to", _make_winerror_1314())

    out = insert_posres_lig_include(top, "ligand_GMX.itp", "posre_Ligand.itp", prep)
    assert out == prep / "system_v2.top"
    assert (prep / "receptor_Protein_chain_A.itp").read_text(encoding="utf-8") == original_prot_text


def test_insert_posres_lig_include_reraises_non_privilege_oserror_on_win32(
    tmp_path, monkeypatch,
):
    prep = tmp_path / "prep"
    workspace = tmp_path / "md_v2"
    workspace.mkdir()
    top = _write_multichain_prep(prep)

    def _raise_enospc(self, target, target_is_directory=False):
        raise OSError(errno.ENOSPC, "No space left on device")

    monkeypatch.setattr(restraint_generation.sys, "platform", "win32")
    monkeypatch.setattr(Path, "symlink_to", _raise_enospc)

    with pytest.raises(OSError, match="No space left on device"):
        insert_posres_lig_include(top, "ligand_GMX.itp", "posre_Ligand.itp", workspace)

    assert not (workspace / "receptor_Protein_chain_A.itp").exists()
    assert not (workspace / "system_v2.top").exists()


@pytest.mark.parametrize("platform_name", ["linux", "darwin"])
def test_insert_posres_lig_include_reraises_symlink_oserror_on_non_win32(
    tmp_path, monkeypatch, platform_name,
):
    prep = tmp_path / "prep"
    workspace = tmp_path / "md_v2"
    workspace.mkdir()
    top = _write_multichain_prep(prep)

    monkeypatch.setattr(restraint_generation.sys, "platform", platform_name)
    monkeypatch.setattr(Path, "symlink_to", _make_winerror_1314())

    with pytest.raises(PermissionError, match="privilege"):
        insert_posres_lig_include(top, "ligand_GMX.itp", "posre_Ligand.itp", workspace)

    assert not (workspace / "receptor_Protein_chain_A.itp").exists()
    assert not (workspace / "system_v2.top").exists()


# ==========================================================
# Fix 4b (P2): OpenMM NEG-011 nucleic-acid refusal & ZeroDivisionError hardening
# ==========================================================


_NEG011_DNA_RECEPTOR_PDB = (
    "ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00  0.00           N\n"
    "ATOM      2  CA  ALA A   1       1.458   0.000   0.000  1.00  0.00           C\n"
    "ATOM      3  C   ALA A   1       2.009   1.420   0.000  1.00  0.00           C\n"
    "ATOM      4  O   ALA A   1       1.251   2.390   0.000  1.00  0.00           O\n"
    "ATOM      5  CB  ALA A   1       1.988  -0.773  -1.199  1.00  0.00           C\n"
    "TER       6      ALA A   1\n"
    "ATOM      7  P    DT B1001      20.000   5.000   5.000  1.00  0.00           P\n"
    "ATOM      8  OP1  DT B1001      21.000   5.000   5.000  1.00  0.00           O\n"
    "ATOM      9  O5'  DT B1001      22.000   5.000   5.000  1.00  0.00           O\n"
    "ATOM     10  C5'  DT B1001      23.000   5.000   5.000  1.00  0.00           C\n"
    "ATOM     11  C4'  DT B1001      24.000   5.000   5.000  1.00  0.00           C\n"
    "ATOM     12  P    DA B1002      20.000   5.000   5.000  1.00  0.00           P\n"
    "ATOM     13  OP1  DA B1002      21.000   5.000   5.000  1.00  0.00           O\n"
    "ATOM     14  O5'  DA B1002      22.000   5.000   5.000  1.00  0.00           O\n"
    "ATOM     15  C5'  DA B1002      23.000   5.000   5.000  1.00  0.00           C\n"
    "ATOM     16  C4'  DA B1002      24.000   5.000   5.000  1.00  0.00           C\n"
    "TER      17       DA B1002\n"
    "END\n"
)


def _synthetic_modeller(residues: list[SimpleNamespace]) -> SimpleNamespace:
    return SimpleNamespace(topology=SimpleNamespace(residues=lambda: list(residues)))


def _res(
    name: str, chain_id: str = "A", res_id: str | int = "1",
    atoms: list[SimpleNamespace] | None = None,
) -> SimpleNamespace:
    ns = SimpleNamespace(name=name, chain=SimpleNamespace(id=chain_id), id=res_id)
    if atoms is not None:
        ns.atoms = lambda: list(atoms)
    return ns


def test_refuse_nucleic_acid_residues_refuses_dna_matching_neg011_contract():
    pytest.importorskip("openmm")
    from dock2md.openmm_backend import _refuse_nucleic_acid_residues

    modeller = _synthetic_modeller([
        _res("ALA", "A", "1"),
        _res("DT", "B", "1001"),
        _res("DA", "B", "1002"),
        _res("DT", "B", "1003"),
    ])

    with pytest.raises(UnsupportedResidueError) as excinfo:
        _refuse_nucleic_acid_residues(modeller)

    exc = excinfo.value
    assert isinstance(exc, PreparationError)
    text = str(exc)
    assert "DT (nucleic acid, 2 residue(s), first B:1001)" in text
    assert "DA (nucleic acid, 1 residue(s), first B:1002)" in text
    assert "nucleic" in text.lower()
    assert "remove them from the receptor" in text
    assert exc.expected
    assert exc.found
    assert exc.fix_suggestion


def test_refuse_nucleic_acid_residues_refuses_rna_u_and_ra():
    pytest.importorskip("openmm")
    from dock2md.openmm_backend import _refuse_nucleic_acid_residues

    modeller = _synthetic_modeller([
        _res("GLY", "A", "1"),
        _res("U", "C", "10"),
        _res("RA", "C", "11"),
        _res("U", "C", "12"),
    ])

    with pytest.raises(UnsupportedResidueError) as excinfo:
        _refuse_nucleic_acid_residues(modeller)

    text = str(excinfo.value)
    assert "U (nucleic acid, 2 residue(s), first C:10)" in text
    assert "RA (nucleic acid, 1 residue(s), first C:11)" in text
    assert "nucleic acid" in text


def test_refuse_nucleic_acid_residues_does_not_refuse_monatomic_uranium_ion(tmp_path):
    """M1: monatomic Uranium ion (`U` in `constants.METALS`) must not be misclassified as RNA uridine."""

    pytest.importorskip("openmm")
    from openmm.app import Modeller, PDBFile
    from dock2md.openmm_backend import _refuse_nucleic_acid_residues

    # Synthetic Uranium ion with element symbol and with name-only fallback.
    u_with_elem = _res("U", "A", "201", atoms=[SimpleNamespace(name="U", element=SimpleNamespace(symbol="U"))])
    u_name_only = _res("U", "A", "202", atoms=[SimpleNamespace(name="U", element=None)])
    assert _refuse_nucleic_acid_residues(_synthetic_modeller([_res("ALA", "A", "1"), u_with_elem, u_name_only])) is None

    # Real OpenMM PDBFile / Modeller containing a monatomic Uranium HETATM ion.
    pdb_path = tmp_path / "protein_with_uranium.pdb"
    pdb_path.write_text(
        "ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00  0.00           N  \n"
        "ATOM      2  CA  ALA A   1       1.458   0.000   0.000  1.00  0.00           C  \n"
        "ATOM      3  C   ALA A   1       2.009   1.420   0.000  1.00  0.00           C  \n"
        "ATOM      4  O   ALA A   1       1.251   2.390   0.000  1.00  0.00           O  \n"
        "TER       5      ALA A   1\n"
        "HETATM    6  U     U A 201      15.000   5.000   5.000  1.00  0.00           U  \n"
        "END\n",
        encoding="utf-8",
    )
    pdb = PDBFile(str(pdb_path))
    assert _refuse_nucleic_acid_residues(Modeller(pdb.topology, pdb.positions)) is None

    # Multi-atom RNA uridine `"U"` and single-atom non-U `"U"` MUST still be refused.
    rna_u = _res("U", "C", "10", atoms=[
        SimpleNamespace(name="P", element=SimpleNamespace(symbol="P")),
        SimpleNamespace(name="OP1", element=SimpleNamespace(symbol="O")),
    ])
    with pytest.raises(UnsupportedResidueError, match=r"U \(nucleic acid, 1 residue\(s\), first C:10\)"):
        _refuse_nucleic_acid_residues(_synthetic_modeller([_res("ALA", "A", "1"), rna_u]))

    partial_rna_u = _res("U", "C", "11", atoms=[SimpleNamespace(name="P", element=SimpleNamespace(symbol="P"))])
    with pytest.raises(UnsupportedResidueError, match=r"U \(nucleic acid, 1 residue\(s\), first C:11\)"):
        _refuse_nucleic_acid_residues(_synthetic_modeller([_res("ALA", "A", "1"), partial_rna_u]))


@pytest.mark.parametrize(
    "raw_name",
    [
        "DA", "DT", "DC", "DG", "DI", "DU",
        "DA3", "DA5", "DAN", "DT3", "DT5", "DTN",
        "DC3", "DC5", "DCN", "DG3", "DG5", "DGN",
        "RA", "RU", "RC", "RG",
        "RA3", "RA5", "RAN", "RU3", "RU5", "RUN",
        "RC3", "RC5", "RCN", "RG3", "RG5", "RGN",
        "A", "U", "C", "G",
        "A3", "A5", "U3", "U5", "C3", "C5", "G3", "G5",
        "ADE", "THY", "CYT", "GUA", "URA", "PSU",
        " dt ",
    ],
)
def test_refuse_nucleic_acid_residues_covers_all_declared_names(raw_name):
    pytest.importorskip("openmm")
    from dock2md.openmm_backend import _refuse_nucleic_acid_residues

    modeller = _synthetic_modeller([_res("ALA", "A", "1"), _res(raw_name, "B", "7")])

    with pytest.raises(UnsupportedResidueError) as excinfo:
        _refuse_nucleic_acid_residues(modeller)

    expected_name = raw_name.strip().upper()
    assert f"{expected_name} (nucleic acid, 1 residue(s), first B:7)" in str(excinfo.value)


def test_refuse_nucleic_acid_residues_leaves_protein_water_and_ions_untouched():
    pytest.importorskip("openmm")
    from dock2md.openmm_backend import _refuse_nucleic_acid_residues

    allowed = (
        "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
        "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
        "HID", "HIE", "HIP", "HSD", "HSE", "HSP", "CYX", "CYM", "ASH", "GLH", "LYN",
        "HOH", "WAT", "NA", "CL", "K", "MG", "ZN", "CA", "SOD", "CLA", "POT",
    )
    residues = [_res(name, "A", str(i)) for i, name in enumerate(allowed, start=1)]
    # Minimal residue objects with only `.name` (as used in unit mocks) must also pass cleanly.
    residues.append(SimpleNamespace(name="ALA"))
    modeller = _synthetic_modeller(residues)

    assert _refuse_nucleic_acid_residues(modeller) is None


def test_refuse_nucleic_acid_residues_handles_blank_chain_and_zero_resid():
    pytest.importorskip("openmm")
    from dock2md.openmm_backend import _refuse_nucleic_acid_residues

    modeller = _synthetic_modeller([_res("DT", "", 0)])

    with pytest.raises(UnsupportedResidueError) as excinfo:
        _refuse_nucleic_acid_residues(modeller)

    assert "DT (nucleic acid, 1 residue(s), first -:0)" in str(excinfo.value)


def test_prepare_apo_refuses_neg011_dna_receptor_before_add_hydrogens(tmp_path):
    """End-to-end NEG-011 receptor through `OpenMMPreparationBackend.prepare_apo`:
    must raise typed `UnsupportedResidueError`, never `ZeroDivisionError`."""

    pytest.importorskip("openmm")
    from dock2md.openmm_backend import OpenMMPreparationBackend

    receptor = tmp_path / "neg011_dna_receptor.pdb"
    receptor.write_text(_NEG011_DNA_RECEPTOR_PDB, encoding="utf-8")

    prep_dir = tmp_path / "prep"
    with pytest.raises(UnsupportedResidueError) as excinfo:
        OpenMMPreparationBackend(padding_nm=0.5).prepare_apo(receptor, "GAFF2", prep_dir)

    text = str(excinfo.value)
    assert "DT" in text and "DA" in text
    assert "nucleic" in text.lower()
    assert "remove them from the receptor" in text
    assert not (prep_dir / "system.xml").exists()


def test_prepare_complex_refuses_neg011_dna_receptor_before_ligand_merge(tmp_path, monkeypatch):
    """L3: `OpenMMPreparationBackend.prepare()` refuses DNA receptors before `addHydrogens` and `modeller.add`."""

    pytest.importorskip("openmm")
    pytest.importorskip("rdkit")
    pytest.importorskip("openff.toolkit")
    from rdkit import Chem
    from rdkit.Chem import AllChem

    import dock2md.openmm_backend as omb
    from dock2md.parameterization_backend import NativeLigandParameters, ParameterSource

    receptor = tmp_path / "neg011_dna_receptor.pdb"
    receptor.write_text(_NEG011_DNA_RECEPTOR_PDB, encoding="utf-8")

    mol = Chem.AddHs(Chem.MolFromSmiles("C"))
    assert AllChem.EmbedMolecule(mol, randomSeed=42) == 0

    native = NativeLigandParameters(
        backend_identity="stub", backend_tool_version="1.0",
        force_field_family="GAFF2", force_field_version="2.2.20",
        charge_method="am1bcc", atom_typing_method="gaff2",
        source=ParameterSource.GENERATED,
        topology_path=tmp_path / "lig.prmtop", coordinate_path=tmp_path / "lig.inpcrd",
        parameter_quality_notes=(), backend_run_diagnostics="stub", net_charge=0.0,
    )

    class _GuardedModeller(omb.Modeller):
        def addHydrogens(self, *args, **kwargs):
            raise AssertionError("addHydrogens must not be reached for nucleic-acid receptors")

        def add(self, *args, **kwargs):
            raise AssertionError("modeller.add must not be reached for nucleic-acid receptors")

    monkeypatch.setattr(omb, "Modeller", _GuardedModeller)
    monkeypatch.setattr(
        omb, "_import_system_generator",
        lambda: (lambda **kwargs: SimpleNamespace(forcefield=object())),
    )

    prep_dir = tmp_path / "prep_complex"
    with pytest.raises(UnsupportedResidueError) as excinfo:
        omb.OpenMMPreparationBackend(padding_nm=0.5).prepare(receptor, native, mol, prep_dir)

    text = str(excinfo.value)
    assert "DT" in text and "DA" in text
    assert not (prep_dir / "system.xml").exists()


def test_prepare_charmm_receptor_refuses_nucleic_acid_before_add_hydrogens():
    pytest.importorskip("openmm")
    from dock2md.openmm_backend import _prepare_charmm_receptor

    class _FakeCharmmModeller:
        def __init__(self):
            self.topology = SimpleNamespace(
                atoms=lambda: [],
                residues=lambda: [_res("ALA", "A", "1"), _res("DT", "B", "1001")],
            )

        def delete(self, _items):
            pass

        def addHydrogens(self, *_args, **_kwargs):
            raise AssertionError("addHydrogens must not be reached for nucleic-acid receptors")

    with pytest.raises(UnsupportedResidueError, match="DT"):
        _prepare_charmm_receptor(_FakeCharmmModeller(), forcefield=None)


def test_explain_receptor_template_failures_reraises_zero_division_by_default():
    """M2: default `catch_zero_division=False` keeps `createSystem` internal errors unmasked."""

    pytest.importorskip("openmm")
    from dock2md.openmm_backend import _explain_receptor_template_failures

    modeller = _synthetic_modeller([])
    with pytest.raises(ZeroDivisionError, match="0.0 cannot be raised to a negative power"):
        with _explain_receptor_template_failures(modeller, force_field="amber14"):
            raise ZeroDivisionError("0.0 cannot be raised to a negative power")


def test_explain_receptor_template_failures_converts_zero_division_when_opted_in():
    pytest.importorskip("openmm")
    from dock2md.openmm_backend import _explain_receptor_template_failures

    modeller = _synthetic_modeller([])
    with pytest.raises(PreparationError) as excinfo:
        with _explain_receptor_template_failures(
            modeller, force_field="amber14", catch_zero_division=True,
        ):
            raise ZeroDivisionError("0.0 cannot be raised to a negative power")

    exc = excinfo.value
    assert isinstance(exc.__cause__, ZeroDivisionError)
    text = str(exc)
    assert "amber14" in text
    assert "0.0 cannot be raised to a negative power" in text
    assert "degenerate" in text or "overlapping" in text
    assert exc.fix_suggestion


def test_explain_receptor_template_failures_zero_division_names_custom_force_field():
    pytest.importorskip("openmm")
    from dock2md.openmm_backend import _explain_receptor_template_failures

    modeller = _synthetic_modeller([])
    with pytest.raises(PreparationError) as excinfo:
        with _explain_receptor_template_failures(
            modeller, force_field="CHARMM36", catch_zero_division=True,
        ):
            raise ZeroDivisionError("0.0 cannot be raised to a negative power")

    text = str(excinfo.value)
    assert "CHARMM36" in text
    assert "amber14" not in text


def test_explain_receptor_template_failures_propagates_unrelated_errors():
    pytest.importorskip("openmm")
    from dock2md.openmm_backend import _explain_receptor_template_failures

    modeller = _synthetic_modeller([])
    with pytest.raises(RuntimeError, match="unrelated failure"):
        with _explain_receptor_template_failures(modeller, catch_zero_division=True):
            raise RuntimeError("unrelated failure")


# ==========================================================
# Fix 3 (P2): clean-Windows pure-Python VAL-002 line filter
# ==========================================================


def _load_test_validation_driver():
    existing = sys.modules.get("test_validation_driver")
    if existing is not None:
        return existing
    module_path = Path(__file__).with_name("test_validation_driver.py")
    spec = importlib.util.spec_from_file_location("_dd513_test_validation_driver", module_path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _filter_val002_complex_bytes(raw: bytes) -> bytes:
    return b"".join(
        line for line in raw.splitlines(keepends=True)
        if line.startswith((b"CRYST1", b"ATOM  ", b"TER", b"END"))
        or (line.startswith(b"HETATM") and line[17:20] == b"JZ4")
    )


def test_val002_pure_python_line_filter_matches_declared_complex_sha256():
    assets_yaml = VAL002_DIR / "assets.yaml"
    if not assets_yaml.is_file():
        pytest.skip("VAL-002 assets.yaml not present")

    doc = yaml.safe_load(assets_yaml.read_text(encoding="utf-8"))
    by_id = {asset["id"]: asset for asset in doc["assets"]}
    structure_entry = by_id[doc["canonical_reference"]["structure_asset"]]
    complex_entry = next(asset for asset in doc["assets"] if asset["role"] == "complex")

    structure_path = VAL002_DIR / structure_entry["location"]["in_repo"]["path"]
    complex_path = VAL002_DIR / complex_entry["location"]["in_repo"]["path"]

    produced = _filter_val002_complex_bytes(structure_path.read_bytes())

    assert hashlib.sha256(produced).hexdigest() == complex_entry["sha256"]
    assert produced == complex_path.read_bytes()

    if shutil.which("awk") is not None:
        awk_produced = subprocess.run(
            [
                "awk",
                '/^CRYST1/ || /^ATOM  / || /^TER/ || (/^HETATM/ && substr($0,18,3)=="JZ4") || /^END/',
                str(structure_path),
            ],
            capture_output=True, check=True,
        ).stdout
        if sys.platform == "win32":
            awk_produced = awk_produced.replace(b"\r\n", b"\n")
        assert produced == awk_produced


def test_validation_driver_awk_fallback_exercises_pure_python_helper(monkeypatch):
    """L1: `test_validation_driver._filter_val002_complex_bytes` and the no-`awk`
    fallback inside `test_the_complex_asset_is_reproducible_from_its_recorded_command`."""

    pytest.importorskip("yaml")
    pytest.importorskip("jsonschema")
    pytest.importorskip("rdkit")

    tvd = _load_test_validation_driver()
    manifest = tvd.loader.load_system("VAL-002")
    complex_asset = next(a for a in manifest.assets if a.role == "complex")
    structure = manifest.by_id(manifest.canonical_reference.structure_asset)

    direct = tvd._filter_val002_complex_bytes(structure.path.read_bytes())
    assert hashlib.sha256(direct).hexdigest() == complex_asset.sha256

    def _forbid_subprocess(*args, **kwargs):
        raise AssertionError("subprocess.run must not be called when awk is absent from PATH")

    monkeypatch.setattr(shutil, "which", lambda _cmd: None)
    monkeypatch.setattr(subprocess, "run", _forbid_subprocess)

    tvd.test_the_complex_asset_is_reproducible_from_its_recorded_command(manifest)


def test_val002_pure_python_line_filter_column_and_prefix_edges():
    sample = (
        b"REMARK   1 SHOULD BE DROPPED\n"
        b"CRYST1   60.000   60.000   60.000  90.00  90.00  90.00 P 1\n"
        b"ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00  0.00           N  \n"
        b"ATOM X    2  N   ALA A   1       0.000   0.000   0.000  1.00  0.00           N  \n"
        b"TER       2      ALA A   1\n"
        b"HETATM 1376  C4  JZ4 A 167      24.294 -24.124  -0.071  1.00 16.39           C  \n"
        b"HETATM 1377  O   HOH A 300      10.000  10.000  10.000  1.00 20.00  JZ4      O  \n"
        b"HETATM 1378  P   PO4 A 200      11.000  11.000  11.000  1.00 20.00           P  \n"
        b"HETATM short\n"
        b"CONECT 1376 1377\n"
        b"ENDMDL\n"
        b"END\n"
    )
    filtered = _filter_val002_complex_bytes(sample)
    lines = filtered.splitlines()
    assert len(lines) == 6
    assert lines[0].startswith(b"CRYST1")
    assert lines[1].startswith(b"ATOM      1")
    assert lines[2].startswith(b"TER")
    assert lines[3].startswith(b"HETATM 1376") and lines[3][17:20] == b"JZ4"
    assert lines[4] == b"ENDMDL"
    assert lines[5] == b"END"
