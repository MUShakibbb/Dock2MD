"""
Integration test: a mixed docking-directory batch where one compound
succeeds (real CID 3152 fixture, real reconstruction + real PLIP) and
one fails (a synthetic docking file with no matching reference
ligand). Verifies the failure never stops the successful compound
from reaching fingerprint/screening output.
"""

from __future__ import annotations

import csv
import shutil

from dock2md.fingerprint_dataset import build_fingerprints, read_interaction_rows, read_summary_rows
from dock2md.interactions_engine import InteractionsEngine
from dock2md.utils import InteractionsConfig


def _write_synthetic_unmatched_docking_file(path) -> None:
    """A syntactically valid but minimal docking PDBQT for an
    identifier that has no matching reference ligand anywhere."""
    path.write_text(
        "MODEL 1\n"
        "REMARK VINA RESULT:     -9.0      0.000      0.000\n"
        "HETATM    1  C1          0     -14.378 -43.791  23.659  1.00  0.00     0.000 C \n"
        "ENDMDL\n"
    )


def test_mixed_batch_failure_does_not_block_successful_compound(
    cid3152_receptor, cid3152_docking, cid3152_ligand, tmp_path,
):
    docking_dir = tmp_path / "docking"
    ligand_dir = tmp_path / "ligands"
    docking_dir.mkdir()
    ligand_dir.mkdir()

    shutil.copy2(cid3152_docking, docking_dir / cid3152_docking.name)
    shutil.copy2(cid3152_ligand, ligand_dir / cid3152_ligand.name)
    _write_synthetic_unmatched_docking_file(docking_dir / "999999999_out.pdbqt")

    interactions_csv = tmp_path / "interactions.csv"
    config = InteractionsConfig(
        receptor=cid3152_receptor,
        docking=docking_dir,
        csv_output=interactions_csv,
        ligand_dir=ligand_dir,
        poses="1",
    )
    InteractionsEngine(config).run()

    summary_csv = tmp_path / "interactions.summary.csv"
    with summary_csv.open(newline="", encoding="utf-8") as handle:
        summary_rows = {row["identifier"]: row for row in csv.DictReader(handle)}

    assert summary_rows["3152"]["status"] == "ok"
    assert summary_rows["999999999"]["status"] == "failed"
    assert summary_rows["999999999"]["failure_stage"] == "ligand_resolution"

    # The failure must not have prevented 3152's interaction rows from
    # being recorded.
    interaction_rows = read_interaction_rows(interactions_csv)
    assert all(row["identifier"] == "3152" for row in interaction_rows)
    assert len(interaction_rows) == 12

    # And fingerprinting must proceed cleanly for the surviving
    # compound, with the failed one excluded (not an all-zero entry).
    fingerprints, failed = build_fingerprints(interaction_rows, read_summary_rows(summary_csv))

    assert len(fingerprints) == 1
    assert fingerprints[0].identifier == "3152"
    assert len(failed) == 1
    assert failed[0]["identifier"] == "999999999"
