"""
test_dd126_chunk_equivalence.py

DD-126's central claim, pinned with a real Meeko: **chunk size is
scientifically irrelevant.**

The same ligands, prepared at chunk sizes 1, 5, 17, 32 and 64, must
produce byte-for-byte identical PDBQT files. This is the test that
licenses everything else in DD-126 -- the automatic policy, the
freedom to change the default 32 without a new design decision, and
the decision not to expose any of it to users. All three rest on the
outputs being independent of the batching, so that independence is
asserted permanently here rather than argued once in review.

The sizes are deliberately awkward. 1 is compatibility mode (one
process per ligand, exactly the pre-DD-126 route). 5 and 17 do not
divide the ligand count, so they exercise short trailing chunks. 64
exceeds it, so the whole set arrives as one under-full chunk. If any
of those changed a single byte, the "implementation detail" framing
would be false.

A real `mk_prepare_ligand.py` is required and deliberately not mocked:
the traps DD-126 had to design around -- exit status that does not
track success, silent duplicate-name disambiguation -- live in the
real tool's behaviour, and a stub would assert nothing about them.
"""

from __future__ import annotations

import hashlib
from pathlib import Path

import pytest

from dock2md.docking_runner import LigandBatchRequest
from dock2md.ligand_preparer import LigandCandidate, LigandPreparer
from dock2md.run_engine import _iter_chunks
from dock2md.vina_runner import VinaRunner

#
# Chemically varied on purpose -- a ring system, a charged group, a
# halogen, a sulfonamide, rotatable chains -- so the comparison covers
# genuinely different Meeko typing/torsion decisions rather than one
# molecule repeated.
#
_SMILES = [
    ("LIG-benzoic", "OC(=O)c1ccccc1"),
    ("LIG-ethanol", "CCO"),
    ("LIG-toluene", "Cc1ccccc1"),
    ("LIG-aniline", "Nc1ccccc1"),
    ("LIG-phenol", "Oc1ccccc1"),
    ("LIG-chlorobenzene", "Clc1ccccc1"),
    ("LIG-sulfonamide", "NS(=O)(=O)c1ccccc1"),
    ("LIG-butylamine", "CCCCN"),
    ("LIG-imidazole", "c1cnc[nH]1"),
    ("LIG-acetate", "CC(=O)[O-]"),
    ("LIG-propanol", "CCCO"),
    ("LIG-pyridine", "c1ccncc1"),
    ("LIG-naphthalene", "c1ccc2ccccc2c1"),
]

_CHUNK_SIZES = (1, 5, 17, 32, 64)


@pytest.fixture(scope="module")
def prepared_ligands():
    """
    Prepared ONCE, then reused for every chunk size. This isolates the
    property under test: conformer generation is not re-run per chunk
    size, so any difference between runs can only have come from the
    batching itself.
    """

    preparer = LigandPreparer(seed=0xD0CC)
    return [
        preparer.prepare(LigandCandidate(
            identifier=identifier, id_source="synthetic_row_index",
            original_format="smiles", smiles=smiles,
        ))
        for identifier, smiles in _SMILES
    ]


def _prepare_at_chunk_size(
    prepared_ligands, chunk_size: int, root: Path,
) -> dict[int, str]:
    """
    Prepare every ligand at the given chunk size, returning
    candidate_index -> SHA-256 of that ligand's PDBQT.
    """

    runner = VinaRunner()
    digests: dict[int, str] = {}
    indexed = list(enumerate(prepared_ligands))

    for chunk_number, chunk in enumerate(_iter_chunks(indexed, chunk_size)):
        batch = []
        for candidate_index, ligand in chunk:
            workspace = root / f"k{chunk_size}" / f"c{candidate_index}"
            workspace.mkdir(parents=True)
            batch.append(LigandBatchRequest(
                candidate_index=candidate_index, ligand=ligand, workspace=workspace,
            ))

        for candidate_index, outcome in runner.prepare_ligands(batch).items():
            assert isinstance(outcome, Path), (
                f"chunk size {chunk_size}, chunk {chunk_number}, candidate "
                f"{candidate_index} failed to prepare: {outcome}"
            )
            digests[candidate_index] = hashlib.sha256(outcome.read_bytes()).hexdigest()

    return digests


def test_prepared_pdbqt_is_identical_at_every_chunk_size(prepared_ligands, tmp_path):
    """
    Invariants I-1 and I-11. Every chunk size must yield byte-identical
    PDBQT files for the same ligands -- so the batching genuinely
    changes only how many processes are launched, and the automatic
    chunk size is genuinely an implementation detail free to change.
    """

    by_chunk_size = {
        chunk_size: _prepare_at_chunk_size(prepared_ligands, chunk_size, tmp_path)
        for chunk_size in _CHUNK_SIZES
    }

    # Compatibility mode (one process per ligand) is the reference.
    reference = by_chunk_size[1]
    assert len(reference) == len(_SMILES)

    for chunk_size in _CHUNK_SIZES[1:]:
        assert by_chunk_size[chunk_size] == reference, (
            f"chunk size {chunk_size} produced different PDBQT content than "
            "one-ligand-per-process preparation -- DD-126's core claim that "
            "batching cannot affect scientific output is violated."
        )

    #
    # Guards against a vacuous pass: identical-but-empty, or every
    # ligand collapsing to one shared digest, would satisfy the
    # comparison above while proving nothing.
    #
    assert len(set(reference.values())) == len(_SMILES)


@pytest.mark.slow
def test_batched_and_unbatched_routes_agree(prepared_ligands, tmp_path):
    """
    The same claim through the OTHER entry point: `prepare_ligand` (one
    ligand, one process -- the pre-DD-126 code path, still live and
    still used by rDock and `redocking_validation`) must agree with the
    batched route it now sits beside.

    DD-086 `slow`: this test pays one process launch per ligand, which
    is precisely the cost DD-126 exists to remove -- it is the most
    expensive test in the suite per assertion, and inherently so. The
    cheaper chunk-size comparison above already covers batched-route
    equivalence on every push; this one adds the cross-entry-point
    check and belongs in the scheduled full run.
    """

    runner = VinaRunner()

    unbatched: dict[int, str] = {}
    for candidate_index, ligand in enumerate(prepared_ligands):
        workspace = tmp_path / "unbatched" / f"c{candidate_index}"
        workspace.mkdir(parents=True)
        produced = runner.prepare_ligand(ligand, workspace)
        unbatched[candidate_index] = hashlib.sha256(produced.read_bytes()).hexdigest()

    batched = _prepare_at_chunk_size(prepared_ligands, 32, tmp_path / "batched")

    assert batched == unbatched


def test_batched_preparation_retains_the_same_workspace_files(prepared_ligands, tmp_path):
    """
    Invariant I-8: `--keep-prepared-inputs` preserves a candidate's
    whole workspace directory, so a retained workspace must look
    identical whether or not preparation was batched. The batch SDF
    lives in throwaway scratch and must never appear here.
    """

    runner = VinaRunner()

    unbatched_ws = tmp_path / "single"
    unbatched_ws.mkdir()
    runner.prepare_ligand(prepared_ligands[0], unbatched_ws)

    batched_ws = tmp_path / "batch"
    batched_ws.mkdir()
    runner.prepare_ligands([LigandBatchRequest(
        candidate_index=0, ligand=prepared_ligands[0], workspace=batched_ws,
    )])

    assert sorted(p.name for p in batched_ws.iterdir()) == sorted(
        p.name for p in unbatched_ws.iterdir()
    )
