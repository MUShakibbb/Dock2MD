"""
DD-276 on real PLIP 3.0.0: only the ligand's own site reaches the records.

Before the fix, the non-MD callers scored every PLIP site. Measured then,
through `dock2md interactions --complex-dir`: VAL-005 3 of 6 records came from
the Zn site (the His94/96/119 first shell), VAL-011 4 of 11 from its Na/Ca
sites, VAL-013 23 of 31 from its NADP cofactor. On the docking path with
`include_hetatm`, the crystal ETS and the Zn left in 1CIL's receptor became
sites of their own, scored as the docked pose's.

Oracle: PLIP's own output for the ligand's site alone (normalized on its own),
so the checks say "exactly the ligand's site, nothing else", not a count
copied from the code under test.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import csv
import hashlib
import os
import subprocess
import sys
from collections import Counter
from pathlib import Path

import pytest

# RDKit before PLIP/OpenBabel: the reverse import order segfaults here.
pytest.importorskip("rdkit.Chem")
pytest.importorskip("plip")

from dock2md.plip_runner import (  # noqa: E402
    PLIPRunner,
    normalize_interactions,
    select_ligand_site,
    serialize_complex_for_plip,
)


_REPO_ROOT = Path(__file__).resolve().parent.parent.parent
_SYSTEMS = _REPO_ROOT / "validation" / "systems"

# (system dir, ligand site key, sha256 pinned in that system's assets.yaml)
_COMPLEXES = {
    "VAL-005": ("VAL-005_1CIL_ETS", "ETS:A:263",
                "fb59482dda90c4eb8d21f6bb80b3bb3f2c06fad7cd8970d5dd97dd9a9b5f942b"),
    "VAL-011": ("VAL-011_1OYT_FSN", "FSN:H:501",
                "27b39407b774436cfa86a883c73870a1b6c02a49a1c4f117ce4ad2c4f3187d6b"),
    "VAL-013": ("VAL-013_1MRQ_STR", "STR:A:501", None),
}


def _pinned_complex(system: str) -> Path:
    directory, _site, sha = _COMPLEXES[system]
    path = _SYSTEMS / directory / "inputs" / "complex_generic.pdb"
    if not path.is_file():
        pytest.skip(f"fixture missing: {path}")
    if sha is not None:
        assert hashlib.sha256(path.read_bytes()).hexdigest() == sha, path
    return path


def _own_site_oracle(path: Path, site: str, work: Path) -> Counter:
    """PLIP's records for the ligand's site ALONE: (type, protein residue) counts."""
    sets = PLIPRunner(work).analyze(path)
    assert site in sets, f"{site} not among PLIP's sites {sorted(sets)}"
    records = normalize_interactions(
        {site: sets[site]}, identifier="oracle", pose=1, docking_score=None,
        ligand_source="docking_pose", chemistry_basis="heavy_atom",
    )
    return Counter((r.interaction_type, r.protein_resname, str(r.protein_resnum)) for r in records)


def _cli(in_dir: Path, out: Path, *extra: str) -> subprocess.CompletedProcess:
    env = dict(os.environ)
    env["PYTHONPATH"] = os.pathsep.join(
        [str(_REPO_ROOT / "src")] + [p for p in [env.get("PYTHONPATH")] if p]
    )
    return subprocess.run(
        [sys.executable, "-m", "dock2md", "interactions", "--complex-dir", str(in_dir),
         "--output", str(out), "--quiet", *extra],
        capture_output=True, text=True, env=env, timeout=900,
    )


def _read(out: Path):
    rows = list(csv.DictReader(out.open(newline="")))
    summary = list(csv.DictReader(out.with_name(out.stem + ".summary.csv").open(newline="")))
    return rows, summary


@pytest.mark.parametrize("system", ["VAL-005", "VAL-011"])
def test_complex_dir_records_are_exactly_the_ligands_own_site(system, tmp_path):
    source = _pinned_complex(system)
    site = _COMPLEXES[system][1]
    in_dir = tmp_path / "in"
    in_dir.mkdir()
    (in_dir / f"{system}.pdb").write_bytes(source.read_bytes())
    out = tmp_path / "interactions.csv"

    proc = _cli(in_dir, out)
    assert proc.returncode == 0, proc.stderr[-2000:]
    rows, summary = _read(out)

    assert [s["status"] for s in summary] == ["ok"]
    assert {r["ligand_resname"] for r in rows} == {site.split(":")[0]}
    observed = Counter((r["interaction_type"], r["protein_resname"], r["protein_resnum"]) for r in rows)
    assert observed == _own_site_oracle(source, site, tmp_path / "oracle")


def test_val005_zn_first_shell_is_no_longer_the_compounds(tmp_path):
    """The F-1 / DD-272 mechanism: the Zn site's His rows never reach the compound."""
    in_dir = tmp_path / "in"
    in_dir.mkdir()
    (in_dir / "VAL-005.pdb").write_bytes(_pinned_complex("VAL-005").read_bytes())
    out = tmp_path / "interactions.csv"
    assert _cli(in_dir, out).returncode == 0
    rows, _ = _read(out)
    assert not [r for r in rows if r["interaction_type"] == "metal_complex"]
    assert not [r for r in rows if r["ligand_resname"] == "ZN"]


def test_ambiguous_complex_is_refused_then_resolved_by_the_override(tmp_path):
    source = _pinned_complex("VAL-013")
    in_dir = tmp_path / "in"
    in_dir.mkdir()
    (in_dir / "VAL-013.pdb").write_bytes(source.read_bytes())

    refused = tmp_path / "refused.csv"
    proc = _cli(in_dir, refused)
    #
    # DD-331. The property DD-276 wrote this line for is unchanged and is
    # now asserted directly rather than inferred from the exit code: the
    # refusal is a failure ROW, not a crash -- both CSVs are written and
    # no traceback is printed. What changed is only that the sole unit in
    # this run failed, so the command no longer claims success.
    #
    # This assertion read `returncode == 0` before DD-331, and that was
    # the defect itself: `_cli` passes `--quiet`, which suppresses the one
    # WARNING naming the ambiguity, so the pinned behaviour was an exit-0
    # run with a header-only CSV and nothing whatsoever telling the caller
    # the analysis had produced no result. The ERROR asserted below is at
    # a level `--quiet` keeps.
    #
    assert proc.returncode == 1, proc.stderr[-2000:]
    assert "Traceback" not in proc.stderr, "a per-file refusal is a failure row, not a crash"
    assert "no compound/pose was analyzed successfully" in proc.stderr
    rows, summary = _read(refused)
    assert rows == []
    assert [s["status"] for s in summary] == ["failed"]
    assert "NAP:A:500" in str(summary[0]) and "STR:A:501" in str(summary[0])

    resolved = tmp_path / "resolved.csv"
    assert _cli(in_dir, resolved, "--ligand-resname", "STR").returncode == 0
    rows, summary = _read(resolved)
    assert [s["status"] for s in summary] == ["ok"]
    assert {r["ligand_resname"] for r in rows} == {"STR"}
    observed = Counter((r["interaction_type"], r["protein_resname"], r["protein_resnum"]) for r in rows)
    assert observed == _own_site_oracle(source, "STR:A:501", tmp_path / "oracle")


def test_docking_path_ignores_hetero_groups_kept_in_the_receptor(tmp_path):
    """include_hetatm keeps 1CIL's crystal ETS and Zn: both become PLIP sites, neither is the pose."""
    from dock2md.engine import BuildEngine
    from dock2md.utils import BuildConfig

    inputs = _SYSTEMS / "VAL-005_1CIL_ETS" / "inputs"
    complex_obj = BuildEngine(BuildConfig(
        receptor=inputs / "1CIL.pdb", docking=inputs / "docked_smina.sdf", ligand=None,
        output_directory=tmp_path / "build", poses="1", engine="generic", quiet=True,
        include_hetatm=True,
    )).reconstruct(1)
    pdb = serialize_complex_for_plip(complex_obj, tmp_path / "plip")
    sets = PLIPRunner(tmp_path / "plip").analyze(pdb)

    assert {"ZN:A:262", "ETS:A:263"} <= set(sets), sorted(sets)
    assert list(select_ligand_site(sets, complex_obj, context="VAL-005 pose 1")) == ["LIG:L:1"]
