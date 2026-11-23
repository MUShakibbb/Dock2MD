"""
val_g_template_comparator.py

Validation G, template-aware comparator (freeze:
`docs/validation/VAL_G_TEMPLATE_COMPARATOR_FREEZE.md`).

Validation G Stage 3 (`EV-BENCH-230`) compared Dock2MD's CCD-authoritative
ligand (Arm 2) against conventional preparation that perceives chemistry
from coordinates alone (Arm 1, `obabel -ipdb -p 7.4`). The publication
audit's remaining objection is that nobody competent prepares a ligand that
way when the CCD template is available. This module adds the two
comparators the audit asked for, on the same frozen inputs:

  * Arm 4 -- RDKit `AssignBondOrdersFromTemplate`. The crystal ligand is
    reduced to coordinates and connectivity (all bonds single, no charges,
    no aromaticity, no stereo tags). Bond orders and charges come from the
    CCD ideal template, stereo from the 3D coordinates, and hydrogens from
    `AddHs(addCoords=True)`. This is the usual practitioner recipe.
  * Arm 5 -- Open Babel with `-h` (no pH model) at the pinned build 3.2.1,
    on the same `crystal_ligand.pdb` Arm 1 read.

Arm 2 is re-executed in the same invocation, through the frozen
`Stage3ExecutionEngine._dispatch_arm2`, so ACPYPE timeouts from host load
fall on all three arms alike. Every arm shares the frozen Meeko / Vina /
ACPYPE / GROMACS dispatchers and the frozen Tier 2 oracle
(`evaluate_tier2_fidelity`). Neither `stage3_dispatchers.py` nor
`stage3_execution_harness.py` is modified: EV-BENCH-230 pins their hashes.

Inputs are read from the EV-BENCH-230 run directories
(`<runs>/<PDB>_<CCD>/common/`): the extracted crystal ligand, the CCD ideal
SDF and the prepared receptor. The new arms therefore see byte-identical
inputs to the Arm 2 that produced the headline number.
"""

from __future__ import annotations

import argparse
import json
import logging
import os
import sys
import time
from dataclasses import asdict, dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Optional

import yaml
from rdkit import Chem
from rdkit.Chem import AllChem

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from validation.stage3_dispatchers import (  # noqa: E402
    OpenBabelDispatcher,
    Stage3ExecutionEngine,
    Stage3FailureTaxonomy,
)
from validation.stage3_execution_harness import (  # noqa: E402
    ArmOutcome,
    compute_mcnemar_paired_test,
    evaluate_tier2_fidelity,
    verify_coordinate_identity,
)

logger = logging.getLogger(__name__)

ARMS = ("arm2", "arm4", "arm5")
OPEN_BABEL_PIN = "3.2.1"
AUTHORIZATION_ENV = "DOCK2MD_VALG_COMPARATOR_AUTHORIZED"
PRIMARY_CONTRASTS = (("arm2", "arm4"), ("arm2", "arm5"))
BONFERRONI_ALPHA = 0.025


class ComparatorRefusal(RuntimeError):
    """The run's preconditions do not hold; nothing is executed."""


# ---------------------------------------------------------------------------
# Arm 4: RDKit template recipe
# ---------------------------------------------------------------------------

def connectivity_only(mol: Chem.Mol) -> Chem.Mol:
    """
    Heavy atoms, coordinates and connectivity, with every piece of chemistry
    removed: bonds single, no aromatic flags, no formal charges, no explicit
    hydrogens, no stereo tags. This is what a practitioner's ligand PDB gives
    `AssignBondOrdersFromTemplate`.
    """

    rw = Chem.RWMol(Chem.RemoveHs(mol, sanitize=False))
    for bond in rw.GetBonds():
        bond.SetBondType(Chem.BondType.SINGLE)
        bond.SetIsAromatic(False)
        bond.SetStereo(Chem.BondStereo.STEREONONE)
    for atom in rw.GetAtoms():
        atom.SetFormalCharge(0)
        atom.SetIsAromatic(False)
        atom.SetNumExplicitHs(0)
        atom.SetNoImplicit(False)
        atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    probe = rw.GetMol()
    probe.UpdatePropertyCache(strict=False)
    return probe


def rdkit_template_ligand(crystal_mol: Chem.Mol, reference_ccd_mol: Chem.Mol) -> Chem.Mol:
    """Arm 4's ligand. Raises whatever RDKit raises; the caller records it."""

    template = Chem.RemoveHs(reference_ccd_mol)
    probe = connectivity_only(crystal_mol)
    assigned = AllChem.AssignBondOrdersFromTemplate(template, probe)
    Chem.AssignStereochemistryFrom3D(assigned)
    return Chem.AddHs(assigned, addCoords=True)


# ---------------------------------------------------------------------------
# Arm 5: Open Babel -h at a pinned build
# ---------------------------------------------------------------------------

class OpenBabelHydrogenDispatcher(OpenBabelDispatcher):
    """Arm 1's dispatcher with `-h` in place of `-p 7.4`."""

    def construct_command(self, input_pdb: Path, output_sdf: Path, ph: float = 7.4) -> list[str]:
        del ph  # Arm 5 applies no pH model, by design
        return [self.discover(), "-ipdb", str(input_pdb), "-osdf", "-O", str(output_sdf), "-h"]


# ---------------------------------------------------------------------------
# Engine
# ---------------------------------------------------------------------------

@dataclass
class ComparatorSystemResult:
    pdb_id: str
    ccd_id: str
    stratum: str
    arms: dict[str, dict[str, Any]] = field(default_factory=dict)
    max_coord_delta_arm4: Optional[float] = None
    note: str = ""

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


class TemplateComparatorEngine(Stage3ExecutionEngine):
    """Stage 3's dispatchers and oracle, with Arm 4 and Arm 5 added."""

    def __init__(self, *args: Any, **kwargs: Any):
        super().__init__(*args, **kwargs)
        self.obabel_h = OpenBabelHydrogenDispatcher(runner_fn=self.runner_fn)

    def run_system(
        self, source_dir: Path, output_dir: Path, pdb_id: str, ccd_id: str, stratum: str,
    ) -> ComparatorSystemResult:
        from dock2md.reference_box import compute_reference_autobox

        common = source_dir / "common"
        crystal_sdf = common / "crystal_ligand.sdf"
        crystal_pdb = common / "crystal_ligand.pdb"
        receptor_pdbqt = common / "receptor.pdbqt"
        crystal_mol = next(Chem.SDMolSupplier(str(crystal_sdf), removeHs=False), None)
        ccd_mol = next(Chem.SDMolSupplier(str(common / f"{ccd_id}_ideal.sdf"), removeHs=False), None)
        if crystal_mol is None or ccd_mol is None:
            raise ComparatorRefusal(f"{pdb_id}_{ccd_id}: frozen inputs do not parse")

        box = compute_reference_autobox(crystal_sdf, padding=8.0)
        result = ComparatorSystemResult(pdb_id=pdb_id, ccd_id=ccd_id, stratum=stratum)
        sys_dir = output_dir / f"{pdb_id}_{ccd_id}"
        for arm in ARMS:
            (sys_dir / arm).mkdir(parents=True, exist_ok=True)

        t0 = time.perf_counter()
        outcome, _ = self._dispatch_arm2(
            pdb_id=pdb_id, ccd_id=ccd_id, reference_ccd_mol=ccd_mol, crystal_mol=crystal_mol,
            receptor_pdbqt=receptor_pdbqt, arm_dir=sys_dir / "arm2", center=box.center, size=box.size,
        )
        outcome.execution_time_s = time.perf_counter() - t0
        result.arms["arm2"] = outcome.to_dict()

        t0 = time.perf_counter()
        outcome, arm4_mol = self._dispatch_arm4(
            pdb_id, ccd_id, ccd_mol, crystal_mol, receptor_pdbqt, sys_dir / "arm4", box.center, box.size,
        )
        outcome.execution_time_s = time.perf_counter() - t0
        result.arms["arm4"] = outcome.to_dict()
        if arm4_mol is not None:
            identity = verify_coordinate_identity(crystal_mol, arm4_mol, tolerance=1e-4)
            result.max_coord_delta_arm4 = identity.max_delta

        t0 = time.perf_counter()
        outcome = self._dispatch_arm5(
            pdb_id, ccd_id, ccd_mol, crystal_mol, crystal_pdb, receptor_pdbqt, sys_dir / "arm5",
            box.center, box.size,
        )
        outcome.execution_time_s = time.perf_counter() - t0
        result.arms["arm5"] = outcome.to_dict()
        return result

    def _dispatch_arm4(self, pdb_id, ccd_id, ccd_mol, crystal_mol, receptor_pdbqt, arm_dir, center, size):
        arm_sdf = arm_dir / "ligand_arm4.sdf"
        try:
            mol = rdkit_template_ligand(crystal_mol, ccd_mol)
        except Exception as exc:  # RDKit's own refusal is the outcome, recorded verbatim
            return ArmOutcome(
                arm_id="arm4", pdb_id=pdb_id, ccd_id=ccd_id,
                param_status=Stage3FailureTaxonomy.PARAM_FAIL.value,
                detail=f"AssignBondOrdersFromTemplate failed: {exc}",
            ), None
        writer = Chem.SDWriter(str(arm_sdf))
        writer.write(mol)
        writer.close()
        outcome = self._finish_arm(
            "arm4", pdb_id, ccd_id, mol, arm_sdf, Chem.GetFormalCharge(mol), ccd_mol, crystal_mol,
            receptor_pdbqt, arm_dir, center, size,
        )
        return outcome, mol

    def _dispatch_arm5(self, pdb_id, ccd_id, ccd_mol, crystal_mol, crystal_pdb, receptor_pdbqt, arm_dir, center, size):
        arm_sdf = arm_dir / "ligand_arm5.sdf"
        record, mol = self.obabel_h.perceive_and_convert(crystal_pdb, arm_sdf)
        if not record.success or mol is None:
            return ArmOutcome(
                arm_id="arm5", pdb_id=pdb_id, ccd_id=ccd_id,
                param_status=Stage3FailureTaxonomy.TOOL_LIMIT.value,
                detail=f"Open Babel -h failed: {record.error_message}",
            )
        return self._finish_arm(
            "arm5", pdb_id, ccd_id, mol, arm_sdf, Chem.GetFormalCharge(mol), ccd_mol, crystal_mol,
            receptor_pdbqt, arm_dir, center, size,
        )

    def _finish_arm(
        self, arm_id, pdb_id, ccd_id, mol, arm_sdf, net_charge, ccd_mol, crystal_mol,
        receptor_pdbqt, arm_dir, center, size,
    ) -> ArmOutcome:
        """Steps 2-6 of `_dispatch_arm2`, unchanged: Meeko, Vina, ACPYPE, Tier 2, EM."""

        arm_pdbqt = arm_dir / f"ligand_{arm_id}.pdbqt"
        docked_pdbqt = arm_dir / "docked.pdbqt"
        meeko_rec = self.meeko.prepare_ligand(arm_sdf, arm_pdbqt, expected_heavy_atoms=mol.GetNumHeavyAtoms())
        if not meeko_rec.success:
            return ArmOutcome(
                arm_id=arm_id, pdb_id=pdb_id, ccd_id=ccd_id,
                param_status=Stage3FailureTaxonomy.TOOL_LIMIT.value,
                detail=f"Meeko preparation failed: {meeko_rec.error_message}",
            )
        _, poses = self.vina.run_docking(
            receptor_pdbqt=receptor_pdbqt, ligand_pdbqt=arm_pdbqt, output_pdbqt=docked_pdbqt,
            center=center, size=size,
        )
        _, top_rmsd, best_rmsd, _ = self._evaluate_docking_metrics(
            poses, crystal_mol, docked_pdbqt=docked_pdbqt, reference_sdf=arm_sdf,
        )
        sampling_ok = best_rmsd is not None and best_rmsd <= 2.0
        ranking_ok = top_rmsd is not None and top_rmsd <= 2.0

        acpype_rec, t1_data = self.acpype.run_parameterization(arm_sdf, net_charge=net_charge, output_dir=arm_dir)
        t1_ok = t1_data.get("tier1_valid", False)
        t2_ok, t2_reason, _ = evaluate_tier2_fidelity(mol, ccd_mol)
        if t1_ok and t2_ok:
            status, valid, detail = Stage3FailureTaxonomy.VALID.value, True, f"{arm_id} valid"
        elif t1_ok:
            status, valid, detail = Stage3FailureTaxonomy.PARAM_CORRUPT.value, False, f"Silent Chemical Error in {arm_id}: {t2_reason}"
        else:
            status, valid, detail = Stage3FailureTaxonomy.PARAM_FAIL.value, False, f"{arm_id} parameterization failed: {acpype_rec.error_message}"

        t3_ok = False
        if valid:
            stem = arm_sdf.stem
            itp = arm_dir / f"{stem}.acpype" / f"{stem}_GMX.itp"
            gro = arm_dir / f"{stem}.acpype" / f"{stem}_GMX.gro"
            if itp.exists() and gro.exists():
                _, t3_data = self.gromacs.run_energy_minimization(gro, itp, arm_dir / "em")
                t3_ok = t3_data.get("tier3_valid", False)

        return ArmOutcome(
            arm_id=arm_id, pdb_id=pdb_id, ccd_id=ccd_id, tier1_feasible=t1_ok, tier2_faithful=t2_ok,
            valid=valid, param_status=status, formal_charge_assigned=net_charge,
            dockable=len(poses) > 0, num_poses=len(poses), best_rmsd=best_rmsd, top_rmsd=top_rmsd,
            sampling_success=sampling_ok, ranking_success=ranking_ok,
            scoring_failure=sampling_ok and not ranking_ok, tier3_em_passed=t3_ok, detail=detail,
        )


# ---------------------------------------------------------------------------
# Analysis
# ---------------------------------------------------------------------------

def summarise(results: list[dict[str, Any]], n_cohort: int) -> dict[str, Any]:
    """
    Pre-specified analysis (freeze §4). Systems without frozen inputs count
    as not valid in every arm, so the 120 frame and the E frame give the same
    McNemar result; both denominators are reported.
    """

    def column(arm: str, key: str) -> list[bool]:
        return [bool(r["arms"].get(arm, {}).get(key, False)) for r in results]

    out: dict[str, Any] = {"n_cohort": n_cohort, "n_evaluable": len(results), "arms": {}, "contrasts": {}}
    for arm in ARMS:
        statuses = [r["arms"].get(arm, {}).get("param_status") for r in results]
        out["arms"][arm] = {
            "p_md_valid": sum(column(arm, "valid")),
            "p_rank": sum(column(arm, "ranking_success")),
            "p_samp": sum(column(arm, "sampling_success")),
            "status_counts": {s: statuses.count(s) for s in sorted(set(filter(None, statuses)))},
        }
    for a, b in PRIMARY_CONTRASTS:
        out["contrasts"][f"{a}_vs_{b}"] = {
            "p_md": compute_mcnemar_paired_test(column(a, "valid"), column(b, "valid"), alpha=BONFERRONI_ALPHA),
            "p_rank": compute_mcnemar_paired_test(column(a, "ranking_success"), column(b, "ranking_success"), alpha=0.05),
        }
    return out


def arm2_reproducibility(results: list[dict[str, Any]], source_runs: Path) -> dict[str, Any]:
    """Re-executed Arm 2 against EV-BENCH-230's recorded Arm 2, per system."""

    agree, differ = 0, []
    for r in results:
        triad = source_runs / f"{r['pdb_id']}_{r['ccd_id']}" / "triad_result.json"
        recorded = json.loads(triad.read_text(encoding="utf-8")).get("arm2") or {}
        now = r["arms"]["arm2"]
        if recorded.get("param_status") == now.get("param_status"):
            agree += 1
        else:
            differ.append({
                "system": f"{r['pdb_id']}_{r['ccd_id']}",
                "ev_bench_230": recorded.get("param_status"),
                "this_run": now.get("param_status"),
                "detail": now.get("detail", "")[:300],
            })
    return {"agree": agree, "differ": differ}


# ---------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------

FREEZE_MANIFEST = REPO_ROOT / "validation/data/manifests/val_g_template_comparator_freeze.json"
_SELF = "validation/val_g_template_comparator.py"


def _sha256(path: Path) -> str:
    import hashlib

    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_frozen_files(freeze: Path = FREEZE_MANIFEST, root: Path = REPO_ROOT) -> dict[str, str]:
    """
    Every pinned file must match the freeze. This module cannot pin its own
    hash from inside itself, so it is checked against the freeze too but
    also recorded in the report, where a reader can compare it.
    """

    pins = json.loads(freeze.read_text(encoding="utf-8"))["files_sha256"]
    actual = {rel: _sha256(root / rel) for rel in pins}
    wrong = sorted(rel for rel, digest in pins.items() if actual[rel] != digest)
    if wrong:
        raise ComparatorRefusal(f"Files differ from the freeze: {wrong}")
    return actual


def check_preconditions(authorized: bool, engine: TemplateComparatorEngine) -> None:
    if not authorized or os.environ.get(AUTHORIZATION_ENV) != "1":
        raise ComparatorRefusal(
            f"Live execution needs --authorized and {AUTHORIZATION_ENV}=1 (freeze §6)."
        )
    version = engine.obabel.probe_version()
    if version != OPEN_BABEL_PIN:
        raise ComparatorRefusal(f"Open Babel {version} found; the freeze pins {OPEN_BABEL_PIN}.")
    verify_frozen_files()


def evaluable_entries(manifest: Path, source_runs: Path) -> tuple[int, list[dict[str, Any]]]:
    entries = yaml.safe_load(manifest.read_text(encoding="utf-8"))["entries"]
    keep = [
        e for e in entries
        if (source_runs / f"{e['pdb_id']}_{e['ccd_id']}" / "common" / "receptor.pdbqt").exists()
    ]
    return len(entries), keep


def run(manifest: Path, source_runs: Path, output_dir: Path, authorized: bool,
        engine: Optional[TemplateComparatorEngine] = None, limit: Optional[int] = None) -> dict[str, Any]:
    engine = engine or TemplateComparatorEngine()
    check_preconditions(authorized, engine)
    n_cohort, entries = evaluable_entries(manifest, source_runs)
    if limit:
        entries = entries[:limit]
    output_dir.mkdir(parents=True, exist_ok=True)
    results: list[dict[str, Any]] = []
    for i, entry in enumerate(entries, 1):
        pdb, ccd = entry["pdb_id"], entry["ccd_id"]
        record = output_dir / f"{pdb}_{ccd}" / "comparator_result.json"
        if record.exists():
            results.append(json.loads(record.read_text(encoding="utf-8")))
            continue
        logger.info("[%d/%d] %s_%s", i, len(entries), pdb, ccd)
        result = engine.run_system(source_runs / f"{pdb}_{ccd}", output_dir, pdb, ccd, entry["stratum"])
        record.write_text(json.dumps(result.to_dict(), indent=2), encoding="utf-8")
        results.append(result.to_dict())

    report = {
        "study": "Validation G template-aware comparator",
        "freeze": "docs/validation/VAL_G_TEMPLATE_COMPARATOR_FREEZE.md",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "source_runs": str(source_runs),
        "files_sha256": {_SELF: _sha256(REPO_ROOT / _SELF), **verify_frozen_files()},
        "summary": summarise(results, n_cohort),
        "arm2_reproducibility": arm2_reproducibility(results, source_runs),
        "systems": results,
    }
    (output_dir / "val_g_template_comparator_report.json").write_text(
        json.dumps(report, indent=2), encoding="utf-8",
    )
    return report


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[1])
    parser.add_argument("--manifest", type=Path, default=REPO_ROOT / "validation/data/manifests/val_g_stage3.yaml")
    parser.add_argument("--source-runs", type=Path, required=True,
                        help="EV-BENCH-230's per-system run directories (the frozen inputs).")
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--authorized", action="store_true")
    parser.add_argument("--limit", type=int, default=None)
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    try:
        report = run(args.manifest, args.source_runs, args.output_dir, args.authorized, limit=args.limit)
    except ComparatorRefusal as exc:
        print(f"Refused: {exc}", file=sys.stderr)
        return 2
    print(json.dumps(report["summary"], indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
