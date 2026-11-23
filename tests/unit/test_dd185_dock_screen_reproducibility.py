"""
DD-185: `dock2md dock`'s own output directory must be directly
consumable by `dock2md screen`/`interactions`, with no intermediate
derivation step outside the package.

Defect 1 (duplicate-identity collision) is covered in
test_compound_identity.py, alongside `discover_pdbqt_files`'s other
existing coverage. This file covers Defect 2 (co-located reference-
ligand resolution) and Defect 3's call-site wiring (identifier case
preserved through a real docking-engine runner's naming).

Deliberately no real receptor/PLIP/Meeko/Vina here -- these are fast,
pure unit tests of the new resolution tier and the case-preserving
call sites, not end-to-end reconstruction.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.interactions_engine import InteractionsEngine
from dock2md.parser import ColocatedLigandResolver, CompoundIdentity
from dock2md.utils import InteractionsConfig
from dock2md.writer import sanitize_identifier_for_filesystem


def _minimal_engine(tmp_path: Path) -> InteractionsEngine:
    receptor = tmp_path / "receptor.pdb"
    receptor.write_text("dummy receptor")
    docking = tmp_path / "docking"
    docking.mkdir()
    config = InteractionsConfig(
        receptor=receptor, docking=docking, csv_output=tmp_path / "out.csv"
    )
    return InteractionsEngine(config)


# ==========================================================
# Defect 2: co-located reference-ligand resolution
# ==========================================================


def test_interactions_engine_uses_shared_colocated_resolver(tmp_path):
    """DD-263: the lookup lives in one place, shared with build/batch."""
    engine = _minimal_engine(tmp_path)
    assert isinstance(engine._colocated_resolver, ColocatedLigandResolver)


def test_colocated_resolver_finds_same_stem_sdf(tmp_path):
    compound_dir = tmp_path / "0_bdb50013212"
    compound_dir.mkdir()
    (compound_dir / "bdb50013212.sdf").write_text("dummy sdf")
    dock_file = compound_dir / "bdb50013212_out.pdbqt"
    dock_file.write_text("dummy docked pose")

    found = ColocatedLigandResolver().find(dock_file, identity="bdb50013212")

    assert found == compound_dir / "bdb50013212.sdf"


def test_colocated_resolver_excludes_pdbqt_siblings(tmp_path):
    """
    The real dock2md-dock-output shape: prepared input .pdbqt, its .sdf
    companion, and the docked pose, all in one directory. Indexing the
    .pdbqt siblings too would make them spurious reference-ligand
    candidates and raise AmbiguousLigandMatchError for a compound that
    has a perfectly good .sdf companion sitting right there.
    """
    compound_dir = tmp_path / "0_bdb50013212"
    compound_dir.mkdir()
    (compound_dir / "bdb50013212.pdbqt").write_text("dummy prepared input")
    (compound_dir / "bdb50013212.sdf").write_text("dummy sdf")
    dock_file = compound_dir / "bdb50013212_out.pdbqt"
    dock_file.write_text("dummy docked pose")

    found = ColocatedLigandResolver().find(dock_file, identity="bdb50013212")  # must not raise

    assert found == compound_dir / "bdb50013212.sdf"


def test_colocated_resolver_treats_same_identity_sdf_and_mol2_as_no_confident_match(tmp_path):
    """
    DD-185, kept by DD-263: this tier runs with no user decision behind it,
    so an SDF and a MOL2 for the same identity are ambiguous and the caller
    falls through (e.g. to PubChem) -- never an implicit format priority.
    """
    compound_dir = tmp_path / "c"
    compound_dir.mkdir()
    (compound_dir / "X.sdf").write_text("dummy sdf")
    (compound_dir / "X.mol2").write_text("dummy mol2")
    dock_file = compound_dir / "X_out.pdbqt"
    dock_file.write_text("dummy")

    assert ColocatedLigandResolver().find(dock_file, identity="X") is None


def test_colocated_resolver_falls_back_to_mol2(tmp_path):
    compound_dir = tmp_path / "c"
    compound_dir.mkdir()
    (compound_dir / "X.mol2").write_text("dummy mol2")
    dock_file = compound_dir / "X_out.pdbqt"
    dock_file.write_text("dummy")

    assert ColocatedLigandResolver().find(dock_file, identity="X") == compound_dir / "X.mol2"


def test_colocated_resolution_ambiguity_falls_through_not_raises(tmp_path):
    """
    Regression: an implicit, automatic tier's ambiguity must not become
    a hard failure the way an explicit --ligand-dir's ambiguity
    correctly does -- the co-located tier must decline gracefully
    (None) so PubChem/failure still get their turn, not raise
    AmbiguousLigandMatchError and abort the whole run.
    """
    from dock2md.exceptions import AmbiguousLigandMatchError
    from dock2md.parser import DirectoryMatcher

    compound_dir = tmp_path / "ambiguous"
    (compound_dir / "nested").mkdir(parents=True)
    (compound_dir / "X.sdf").write_text("dummy sdf")
    (compound_dir / "nested" / "X.sdf").write_text("dummy sdf")
    dock_file = compound_dir / "X_out.pdbqt"
    dock_file.write_text("dummy")

    with pytest.raises(AmbiguousLigandMatchError):
        DirectoryMatcher(compound_dir).find(dock_file, identity="X")  # the explicit tier still raises...

    assert ColocatedLigandResolver().find(dock_file, identity="X") is None  # ...this one declines


def test_colocated_resolver_no_companion_returns_none(tmp_path):
    compound_dir = tmp_path / "no_companion"
    compound_dir.mkdir()
    dock_file = compound_dir / "X_out.pdbqt"
    dock_file.write_text("dummy")

    assert ColocatedLigandResolver().find(dock_file, identity="X") is None


def test_colocated_resolver_is_memoized_per_directory(tmp_path):
    resolver = ColocatedLigandResolver()
    compound_dir = tmp_path / "0_bdb50013212"
    compound_dir.mkdir()

    first = resolver._matcher_for(compound_dir)
    second = resolver._matcher_for(compound_dir)

    assert first is second


def test_colocated_resolver_scoped_per_directory_not_global(tmp_path):
    """A companion in one compound's directory must not leak into another's lookup."""
    dir_a = tmp_path / "a"
    dir_b = tmp_path / "b"
    dir_a.mkdir()
    dir_b.mkdir()
    (dir_a / "X.sdf").write_text("dummy")
    dock_file_b = dir_b / "X_out.pdbqt"
    dock_file_b.write_text("dummy")

    assert ColocatedLigandResolver().find(dock_file_b, identity="X") is None


# ==========================================================
# Defect 3: identifier case preserved through a real runner's naming
# ==========================================================


@pytest.mark.parametrize(
    "runner_module",
    ["vina_runner", "smina_runner", "gnina_runner", "autodock4_runner", "rdock_runner"],
)
def test_runner_prepare_ligand_call_site_preserves_case(runner_module):
    """
    Each docking-engine runner must sanitize the prepared-ligand/docked
    -pose filename with lowercase=False -- this filename round-trips
    back into CompoundIdentity.from_docking_filename's case-preservation
    promise. Verified by source inspection of the actual call site
    (not a mock), so a future edit that drops the flag is caught here
    rather than only end-to-end.
    """
    import importlib
    import inspect

    module = importlib.import_module(f"dock2md.{runner_module}")
    source = inspect.getsource(module)
    assert "sanitize_identifier_for_filesystem(" in source
    assert "lowercase=False" in source, (
        f"{runner_module} calls sanitize_identifier_for_filesystem without "
        "lowercase=False -- prepared-ligand/docked-pose filenames must "
        "preserve case (DD-185)."
    )


def test_docking_runner_batched_meeko_path_preserves_case():
    """The DD-126 batched Meeko preparation path (docking_runner.py) has
    its own two call sites -- both must preserve case."""
    import inspect

    from dock2md import docking_runner

    source = inspect.getsource(docking_runner)
    occurrences = source.count("sanitize_identifier_for_filesystem(")
    lowercase_false_occurrences = source.count("lowercase=False")
    assert occurrences >= 2
    assert lowercase_false_occurrences >= 2


def test_case_preserving_identifier_round_trips_through_identity_parsing():
    """
    The actual invariant DD-185's fix protects: a case-sensitive
    identifier, sanitized with lowercase=False the way a runner does,
    then built into a docked-pose filename, is recovered EXACTLY by
    CompoundIdentity.from_docking_filename -- what a naive
    lowercase=True round trip would break.
    """
    identifier = "REFLIG"

    safe = sanitize_identifier_for_filesystem(identifier, lowercase=False)
    docked_filename = f"{safe}_out.pdbqt"

    assert CompoundIdentity.from_docking_filename(docked_filename) == identifier

    # The regression this guards against: with the old, unconditional
    # lowercasing, this same round trip loses the case.
    lossy_safe = sanitize_identifier_for_filesystem(identifier)
    lossy_filename = f"{lossy_safe}_out.pdbqt"
    assert CompoundIdentity.from_docking_filename(lossy_filename) != identifier
