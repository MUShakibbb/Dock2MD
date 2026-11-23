"""
DD-270 (Colab F-19) compatibility pin -- NOT a regression test: this passes
on main too. Output written in DD-058F2's sharded layout (`0000/0_jz4/`)
and in the new flat default (`0_jz4/`) must both stay readable by the
recursive pose discovery and the co-located ligand lookup.
"""

from pathlib import Path

import pytest

from dock2md.constants import MOL2_EXTENSION, SDF_EXTENSION
from dock2md.parser import DirectoryMatcher, discover_pdbqt_files


def _mk(root: Path, leaf_parent: str) -> Path:
    leaf = root / leaf_parent
    leaf.mkdir(parents=True)
    for name in ("JZ4.sdf", "JZ4.pdbqt", "JZ4_out.pdbqt"):  # dock's per-compound shape
        (leaf / name).write_text("REMARK x\n")
    return leaf


@pytest.mark.parametrize("leaf_parent", ["0000/0_jz4", "0_jz4"])
def test_discovery_reads_legacy_sharded_and_flat_roots(tmp_path, leaf_parent):
    leaf = _mk(tmp_path, leaf_parent)
    assert discover_pdbqt_files(tmp_path) == [leaf / "JZ4_out.pdbqt"]
    matcher = DirectoryMatcher(leaf, extensions=(MOL2_EXTENSION, SDF_EXTENSION))
    assert matcher.find(leaf / "JZ4_out.pdbqt") == leaf / "JZ4.sdf"
