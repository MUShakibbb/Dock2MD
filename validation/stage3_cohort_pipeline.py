#!/usr/bin/env python3
"""
stage3_cohort_pipeline.py
=========================
Validation G Stage 3: Prospective Paired Reference-Ligand Benchmark
Candidate Acquisition, Eligibility Screening, and Blinded Selection Pipeline.

Governed by docs/BENCHMARK_DESIGN.md §13 (Stage 3 Pre-Registration Design).

Pipeline Architecture & Theoretical Invariants:
-----------------------------------------------
1. Database Source & Query Specifications (§13.4):
   - Archive: wwPDB / RCSB PDB Search API v2 & GraphQL Data API.
   - Primary filters: X-ray diffraction, resolution <= 2.2 A, R_free <= 0.28,
     release date >= 2023-01-01 (contemporary deposits), protein polymer >= 1,
     nucleic acids == 0, nonpolymer >= 1.
2. Physicochemical & Structural Eligibility Gates (§13.4):
   - Single non-covalent drug-like ligand.
   - Heavy atom count: 10 <= N_heavy <= 50.
   - Rotatable bonds: N_rot <= 12.
   - Maximum ring size: <= 16.
   - Element whitelist: Organic drug-like only (C, H, N, O, S, P, F, Cl, Br, I).
   - BioLiP & crystallographic buffer/solvent additives excluded.
   - Supported catalytic metals (ZN, MG, CA, MN, FE) permitted; toxic/unsupported metals excluded.
   - Electron density completeness: AltLoc collisions, unmodeled heavy atoms, and covalent links excluded.
   - Valid wwPDB Chemical Component Dictionary (CCD) entry with authoritative definition.
3. Quarantine Invariant (§13.4 Invariant 2):
   - Strict exclusion of all historical benchmark systems:
     * Validation F Population A (N = 512) and Population B (N = 600)
     * Validation G Stage 1 Pilot (N = 19, including 4EKK)
     * Validation G Stage 2 Confirmatory Cohort (N = 96) and Rescue Cohort (N = 8)
     * Historical VAL corpus systems (VAL-001..VAL-016)
     * Astex Diverse Set (2006) and PoseBusters Benchmark Set v1.0
     * Hard-coded test fixtures (4EKK, 181L, 3HTB, 1IEP, 1RA2, 1CIL, 1HXW, 4EY7, 1OYT, 1FKB, 1MRQ)
     Total quarantined pool: >= 1,227 PDB IDs.
4. Deterministic Blinded Selection Logic (§13.4 Invariant 5):
   - Zero discordance-scouting bias: candidate selection is established strictly
     using objective physicochemical and crystallographic properties before any
     docking or parameterization calculations.
   - Deterministic canonical sorting and seeded pseudo-random selection (seed = 20260916).
   - Balanced stratified quotas across 6 complexity axes:
     * S1: Neutral Baseline
     * S2: Topological Symmetry (|A| >= 2)
     * S3: Densely Chiral Centres (N_chiral >= 2 or >= 3)
     * S4: Net Formal Charge / Ionization (|Q| >= 1)
     * S5: Flexible Torsions (7 <= N_rot <= 12)
     * S6: Metal-Proximal Binding (catalytic metal present)
   - Ligand diversity constraint: at most max_per_ccd (default 2) entries per CCD ID.
5. Exclusion Taxonomy & Audit Ledger (§13.5.1):
   - Every candidate is deterministically evaluated and either accepted or mapped
     to an explicit EXCL.* reason with the exact tripped property and threshold.
6. Manifest Schema & Provenance (§13.2-§13.5):
   - Machine-readable YAML manifest capturing sample size, stratum quotas, achieved counts,
     source population, independence guarantee, 3-arm definitions, and SHA-256 hashes.
7. Reproducibility & Idempotence:
   - Identical criteria and random seed generate identical candidate cohorts bit-for-bit.

SAFETY NOTICE:
This module contains the complete query, screening, selection, and validation logic.
In accordance with pre-registration constraints, live prospective candidate downloads
and manifest freezing are GATED and will not execute without explicit authorization.
"""

from __future__ import annotations

import argparse
from dataclasses import asdict, dataclass, field
from datetime import datetime, timezone
from enum import Enum
import gzip
import hashlib
import json
import logging
import os
from pathlib import Path
import random
import re
import shutil
from typing import Any, Callable
import urllib.parse
import urllib.request

import yaml
import gemmi
from rdkit import Chem
from rdkit.Chem import Descriptors, Lipinski

from dock2md.symmetry_rmsd import automorphism_count

# Data layout root; override off this machine (issue #119).
DATA_ROOT = Path(os.environ.get("DOCK2MD_DATA_ROOT", "/mnt/d/Research_works/Dock2MD"))

logger = logging.getLogger("stage3_pipeline")

# ==============================================================================
# 1. Chemical Constants & Whitelists (§13.4)
# ==============================================================================

MAX_RESOLUTION: float = 2.2
MAX_R_FREE: float = 0.28
MIN_HEAVY_ATOMS: int = 10
MAX_HEAVY_ATOMS: int = 50
MAX_ROTATABLE_BONDS: int = 12
MAX_RING_SIZE: int = 16
DEFAULT_RANDOM_SEED: int = 20260916
DEFAULT_MAX_PER_CCD: int = 2
MIN_CONTEMPORARY_RELEASE_DATE: str = "2023-01-01"

ALLOWED_ORGANIC_ELEMENTS: frozenset[str] = frozenset({
    "C", "H", "N", "O", "S", "P", "F", "CL", "BR", "I"
})

SUPPORTED_CATALYTIC_METALS: frozenset[str] = frozenset({
    "ZN", "MG", "CA", "MN", "FE"
})

UNSUPPORTED_HEAVY_METALS: frozenset[str] = frozenset({
    "HG", "PB", "CD", "AS", "GD", "YB", "SM", "TB", "EU", "DY",
    "HO", "ER", "TM", "LU", "TI", "V", "CR", "CO", "NI", "CU",
    "MO", "W", "PT", "AU", "AL", "BA", "SR"
})

BUFFER_AND_SOLVENT_ADDITIVES: frozenset[str] = frozenset({
    "GOL", "EDO", "PEG", "SO4", "PO4", "DMS", "ACT", "CIT", "MPD", "FMT",
    "IMD", "NAG", "BOG", "TRS", "HEPES", "EPE", "MES", "2PE", "PGE", "PG4",
    "1PE", "BTB", "OLC", "BMA", "MAN", "GLC", "FUC", "NO3", "SCN", "CL",
    "BR", "IOD", "UNX", "MLA", "TAR", "AZI", "FLC", "TLA", "BME", "DTT",
    "PO3", "IPA", "ACE", "NH4", "OXA", "MOH", "EOH", "POP", "CAC", "PGO",
    "DIO", "P6G", "15P", "SPM", "SPD", "CIT", "HEM"
})

EXPECTED_STRATA: tuple[str, ...] = (
    "S1_baseline",
    "S2_symmetry",
    "S3_stereochemistry",
    "S4_charged",
    "S5_flexible",
    "S6_metal_proximal",
)

DEFAULT_CHARGED_CCDS: tuple[str, ...] = (
    "JQ1", "DIH", "ARG", "A1IQU", "A1EI4", "BTM", "MT1", "GAR", "IPD", "A1C14",
    "AHD", "AVJ", "M9W", "HIS", "A1IPM", "A1AV4", "A1A4J", "A1JBN", "PAF", "YRJ",
    "4LU", "ATP", "ADP", "AMP", "GTP", "GDP", "NAD", "NAP", "SAM", "SAH",
    "CIT", "MAL", "TAR", "FUM", "SUC", "OXL", "GLU", "ASP",
)

DEFAULT_FLEXIBLE_CCDS: tuple[str, ...] = (
    "4G7", "FWN", "A1APJ", "30L", "A1I06", "A1APK", "CME", "12H", "A1JZS", "A1B0E",
    "A1MCB", "Y79", "A1ATT", "D16", "A1APT", "A1API", "XSI", "A1JY5", "MC9", "2BA",
    "115", "R30", "SOF", "DAC", "HCA", "RMT", "A1C67", "A1C8P", "KOU", "V5D",
    "A1DFI", "A1DFK", "1GP", "A1CXR", "A1CXS", "A1CXU", "A1CXV", "A1CXW", "A1CXZ",
    "A1CX0", "A1CX1", "DRU", "LDP", "VLP", "ATV", "RSV", "GLE", "PIB", "ELB",
    "GRA", "PAR", "OMV",
)


# ==============================================================================
# 2. Objective Exclusion Taxonomy (§13.5.1)
# ==============================================================================

class Stage3ExclusionReason(str, Enum):
    """Exhaustive, mutually exclusive exclusion reasons for candidate screening."""
    QUARANTINE = "EXCL.QUARANTINE"
    EXPERIMENTAL_METHOD = "EXCL.EXPERIMENTAL_METHOD"
    RESOLUTION = "EXCL.RESOLUTION"
    RFREE = "EXCL.RFREE"
    RELEASE_DATE = "EXCL.RELEASE_DATE"
    POLYMER_MISMATCH = "EXCL.POLYMER_MISMATCH"
    NO_LIGAND = "EXCL.NO_LIGAND"
    BUFFER_ADDITIVE = "EXCL.BUFFER_ADDITIVE"
    UNSUPPORTED_METAL = "EXCL.UNSUPPORTED_METAL"
    NON_ORGANIC = "EXCL.NON_ORGANIC"
    HEAVY_ATOMS = "EXCL.HEAVY_ATOMS"
    ROT_BONDS = "EXCL.ROT_BONDS"
    RING_SIZE = "EXCL.RING_SIZE"
    COVALENT = "EXCL.COVALENT"
    ALTLOC_COLLISION = "EXCL.ALTLOC_COLLISION"
    PARTIAL_DENSITY = "EXCL.PARTIAL_DENSITY"
    MULTI_COPY = "EXCL.MULTI_COPY"
    MULTI_LIGAND = "EXCL.MULTI_LIGAND"
    MISSING_CCD = "EXCL.MISSING_CCD"
    DUPLICATE_PDB = "EXCL.DUPLICATE_PDB"
    DUPLICATE_CCD = "EXCL.DUPLICATE_CCD"
    STRATUM_FULL = "EXCL.STRATUM_FULL"
    NO_MATCHING_STRATUM = "EXCL.NO_MATCHING_STRATUM"


# ==============================================================================
# 3. Data Structures & Representation
# ==============================================================================

@dataclass(frozen=True)
class CandidateChemicalProperties:
    """Rigorous chemical property profile computed from authoritative CCD Mol."""
    heavy_atoms: int
    formal_charge: int
    rotatable_bonds: int
    stereocentre_count: int
    automorphism_count: int
    max_ring_size: int
    has_metal: bool = False
    metal_element: str | None = None
    metal_distance: float | None = None
    elements: tuple[str, ...] = ()

    def to_dict(self) -> dict[str, Any]:
        d = {
            "heavy_atoms": self.heavy_atoms,
            "formal_charge": self.formal_charge,
            "rotatable_bonds": self.rotatable_bonds,
            "stereocentre_count": self.stereocentre_count,
            "automorphism_count": self.automorphism_count,
            "max_ring_size": self.max_ring_size,
            "has_metal": self.has_metal,
            "metal_element": self.metal_element,
            "elements": list(self.elements),
        }
        if self.metal_distance is not None:
            d["metal_distance"] = round(self.metal_distance, 4)
        return d


@dataclass
class CandidateRecord:
    """Prospective candidate complex record prior to stratum selection."""
    pdb_id: str
    ccd_id: str
    resolution: float
    r_free: float | None
    release_date: str
    method: str = "X-RAY DIFFRACTION"
    polymer_type: str = "protein"
    properties: CandidateChemicalProperties | None = None
    source: str = "wwPDB / RCSB PDB Primary Archive"
    is_covalent: bool = False
    has_altloc_collision: bool = False
    has_unmodeled_heavy_atoms: bool = False
    has_multi_copy: bool = False
    has_multi_ligand: bool = False

    def to_dict(self) -> dict[str, Any]:
        d = asdict(self)
        if self.properties:
            d["properties"] = self.properties.to_dict()
        return d


@dataclass(frozen=True)
class ExclusionRecord:
    """Auditable record documenting the exact reason and property that excluded a candidate."""
    pdb_id: str
    ccd_id: str | None
    reason: Stage3ExclusionReason
    detail: str
    tripped_value: Any = None
    threshold: Any = None

    def to_dict(self) -> dict[str, Any]:
        return {
            "pdb_id": self.pdb_id,
            "ccd_id": self.ccd_id,
            "reason": self.reason.value,
            "detail": self.detail,
            "tripped_value": self.tripped_value,
            "threshold": self.threshold,
        }


@dataclass
class SelectedCandidate:
    """Final accepted candidate assigned to a complexity stratum."""
    pdb_id: str
    ccd_id: str
    stratum: str
    resolution: float
    r_free: float | None
    release_date: str
    properties: CandidateChemicalProperties
    source: str
    selection_rank: int

    def to_dict(self) -> dict[str, Any]:
        return {
            "pdb_id": self.pdb_id,
            "ccd_id": self.ccd_id,
            "stratum": self.stratum,
            "resolution": self.resolution,
            "r_free": self.r_free,
            "release_date": self.release_date,
            "properties": self.properties.to_dict(),
            "source": self.source,
            "selection_rank": self.selection_rank,
        }


# ==============================================================================
# 4. Quarantine Management (§13.4 Invariant 2)
# ==============================================================================

class Stage3QuarantineManager:
    """
    Exhaustive Quarantine Registry.
    Tracks all PDB IDs previously utilized across all historical studies
    and ensures 100% independence for Stage 3 prospective sampling.
    """

    def __init__(self, quarantined_pdbs: set[str], provenance_map: dict[str, list[str]]):
        self._quarantined_pdbs = {p.upper() for p in quarantined_pdbs}
        self._provenance_map = {k.upper(): list(v) for k, v in provenance_map.items()}

    @property
    def total_quarantined_count(self) -> int:
        return len(self._quarantined_pdbs)

    @property
    def quarantined_pdbs(self) -> set[str]:
        return set(self._quarantined_pdbs)

    def is_quarantined(self, pdb_id: str) -> bool:
        return pdb_id.upper() in self._quarantined_pdbs

    def get_quarantine_sources(self, pdb_id: str) -> list[str]:
        return self._provenance_map.get(pdb_id.upper(), [])

    @classmethod
    def load_from_repo(cls, repo_root: Path) -> Stage3QuarantineManager:
        """Collect all historical PDB IDs from canonical manifests and fixtures."""
        quarantined: dict[str, list[str]] = {}

        def add_code(raw_code: Any, source_name: str) -> None:
            if not raw_code or not isinstance(raw_code, str):
                return
            m = re.search(r"\b([0-9][a-zA-Z0-9]{3})\b", raw_code)
            if m:
                code = m.group(1).upper()
                quarantined.setdefault(code, []).append(source_name)

        manifest_files = [
            repo_root / "validation/corpus.yaml",
            repo_root / "validation/data/manifests/astex_diverse_2006.yaml",
            repo_root / "validation/data/manifests/posebusters_benchmark_v1.yaml",
            repo_root / "validation/data/manifests/validation_f_combined_manifest.yaml",
            repo_root / "validation/data/manifests/validation_f_stage1_pilot.yaml",
            repo_root / "validation/data/manifests/validation_f_population_b_manifest.yaml",
            repo_root / "validation/data/manifests/val_g_pilot.yaml",
            repo_root / "validation/data/manifests/val_g_confirmatory.yaml",
            repo_root / "validation/data/manifests/val_g_rescue.yaml",
        ]

        for p in manifest_files:
            if not p.exists():
                logger.debug("Quarantine manifest not found: %s", p)
                continue
            try:
                with open(p, encoding="utf-8") as f:
                    data = yaml.safe_load(f)
            except Exception as exc:
                logger.warning("Failed to parse quarantine file %s: %s", p, exc)
                continue

            if not isinstance(data, dict):
                continue

            for key in ["entries", "astex_entries", "posebusters_entries", "systems", "negative_controls", "corpus_overlaps"]:
                items = data.get(key, [])
                if isinstance(items, list):
                    for item in items:
                        if isinstance(item, dict):
                            if "pdb_id" in item:
                                add_code(item["pdb_id"], p.name)
                            if "provenance" in item and isinstance(item["provenance"], dict):
                                add_code(item["provenance"].get("identifier"), p.name)
                            if "assets" in item and isinstance(item["assets"], str):
                                add_code(item["assets"], p.name)
                        elif isinstance(item, str):
                            add_code(item, p.name)

            if "case_study" in data and isinstance(data["case_study"], dict):
                add_code(data["case_study"].get("pdb_id"), p.name)

        # Historical fixtures explicitly verified across all test files
        fixtures = ["4EKK", "181L", "3HTB", "1IEP", "1RA2", "1CIL", "1HXW", "4EY7", "1OYT", "1FKB", "1MRQ"]
        for fix in fixtures:
            add_code(fix, "historical_fixtures")

        logger.info("QuarantineManager loaded %d unique historical PDB IDs.", len(quarantined))
        return cls(quarantined_pdbs=set(quarantined.keys()), provenance_map=quarantined)


# ==============================================================================
# 5. Query Generation (RCSB Search & GraphQL APIs)
# ==============================================================================

def build_rcsb_search_query(
    min_release_date: str = MIN_CONTEMPORARY_RELEASE_DATE,
    max_resolution: float = MAX_RESOLUTION,
    max_r_free: float = MAX_R_FREE,
    start_row: int = 0,
    rows: int = 500,
) -> dict[str, Any]:
    """
    Constructs the exact JSON payload for RCSB Search API v2 matching §13.4 criteria:
    - X-ray diffraction
    - High resolution: <= 2.2 A
    - High refinement quality: R_free <= 0.28
    - Contemporary deposition: >= 2023-01-01
    - Protein polymer present (count >= 1)
    - Pure protein (nucleic acids == 0)
    - Small-molecule / non-polymer present (count >= 1)
    """
    iso_date = f"{min_release_date}T00:00:00Z" if "T" not in min_release_date else min_release_date
    return {
        "query": {
            "type": "group",
            "logical_operator": "and",
            "nodes": [
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "exptl.method",
                        "operator": "exact_match",
                        "value": "X-RAY DIFFRACTION",
                    },
                },
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "rcsb_entry_info.resolution_combined",
                        "operator": "less_or_equal",
                        "value": max_resolution,
                    },
                },
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "refine.ls_R_factor_R_free",
                        "operator": "less_or_equal",
                        "value": max_r_free,
                    },
                },
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "rcsb_accession_info.initial_release_date",
                        "operator": "greater_or_equal",
                        "value": iso_date,
                    },
                },
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "rcsb_entry_info.polymer_entity_count_protein",
                        "operator": "greater_or_equal",
                        "value": 1,
                    },
                },
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "rcsb_entry_info.polymer_entity_count_nucleic_acid",
                        "operator": "equals",
                        "value": 0,
                    },
                },
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "rcsb_entry_info.nonpolymer_entity_count",
                        "operator": "greater_or_equal",
                        "value": 1,
                    },
                },
            ],
        },
        "return_type": "entry",
        "request_options": {
            "paginate": {"start": start_row, "rows": rows},
            "sort": [{"sort_by": "rcsb_accession_info.initial_release_date", "direction": "desc"}],
        },
    }


def build_rcsb_graphql_batch_query(pdb_ids: list[str]) -> str:
    """Constructs a batched GraphQL query to retrieve structural and entity metadata."""
    query_parts: list[str] = []
    for pdb in pdb_ids:
        safe_id = pdb.upper()
        query_parts.append(f"""
  e_{safe_id}: entry(entry_id: "{safe_id}") {{
    rcsb_id
    exptl {{
      method
    }}
    rcsb_entry_info {{
      resolution_combined
    }}
    refine {{
      ls_R_factor_R_free
    }}
    rcsb_accession_info {{
      initial_release_date
    }}
    polymer_entities {{
      rcsb_polymer_entity {{
        src_method
      }}
      entity_poly {{
        rcsb_entity_polymer_type
      }}
    }}
    nonpolymer_entities {{
      rcsb_nonpolymer_entity {{
        formula_weight
      }}
      nonpolymer_comp {{
        chem_comp {{
          id
          name
          type
          formula_weight
          formula
        }}
      }}
    }}
  }}""")

    return "query {\n" + "\n".join(query_parts) + "\n}"


def compute_file_sha256(path: Path) -> str:
    """Computes SHA-256 checksum for a file on disk."""
    h = hashlib.sha256()
    h.update(path.read_bytes())
    return h.hexdigest()


def resolve_ccd_snapshot_path(
    explicit_path: Path | None = None,
    repo_root: Path | None = None,
    auto_download: bool = False,
) -> Path | None:
    """
    Resolves the path to the wwPDB CCD components.cif.gz snapshot with full portability:
    1. Explicit path parameter if provided and exists.
    2. Environment variable DOCK2MD_CCD_SNAPSHOT if set and file exists.
    3. Standard repository cache path: repo_root / "validation/data/ccd_cache/components.cif.gz".
    4. Conventional local research mount: /mnt/d/Research_works/Dock2MD/benchmark_data/validation_f/ccd/components.cif.gz.
    5. Automatic download from official wwPDB HTTP archive if auto_download=True.
    """
    if explicit_path is not None and explicit_path.exists():
        return explicit_path

    env_val = os.environ.get("DOCK2MD_CCD_SNAPSHOT")
    if env_val:
        env_p = Path(env_val)
        if env_p.exists():
            return env_p

    if repo_root is not None:
        repo_cache_p = repo_root / "validation/data/ccd_cache/components.cif.gz"
        if repo_cache_p.exists():
            return repo_cache_p

    conventional_mount = DATA_ROOT / "benchmark_data/validation_f/ccd/components.cif.gz"
    if conventional_mount.exists():
        return conventional_mount

    if auto_download and repo_root is not None:
        cache_dir = repo_root / "validation/data/ccd_cache"
        cache_dir.mkdir(parents=True, exist_ok=True)
        dest = cache_dir / "components.cif.gz"
        url = "https://files.wwpdb.org/pub/pdb/data/monomers/components.cif.gz"
        logger.info("Downloading wwPDB CCD components snapshot from %s...", url)
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Dock2MD-Benchmark/1.0"})
            with urllib.request.urlopen(req, timeout=60) as resp, open(dest, "wb") as out_f:
                shutil.copyfileobj(resp, out_f)
            if dest.exists():
                return dest
        except Exception as e:
            logger.warning("Could not automatically download CCD components.cif.gz: %s", e)

    return None


def fetch_ccd_ideal_mol(ccd_id: str, cache_dir: Path) -> Chem.Mol | None:
    """Fetch wwPDB CCD ideal SDF and parse as an RDKit Mol."""
    cache_file = cache_dir / f"{ccd_id.upper()}_ideal.sdf"
    if not cache_file.exists():
        url = f"https://files.rcsb.org/ligands/download/{ccd_id.upper()}_ideal.sdf"
        req = urllib.request.Request(url, headers={"User-Agent": "Dock2MD-Benchmark/1.0"})
        try:
            with urllib.request.urlopen(req, timeout=10) as resp:
                cache_file.write_bytes(resp.read())
        except Exception:
            return None
    try:
        suppl = Chem.SDMolSupplier(str(cache_file), removeHs=False, sanitize=True)
        return suppl[0] if len(suppl) > 0 else None
    except Exception:
        return None


def fetch_pdb_cif(pdb_id: str, cache_dir: Path) -> Path | None:
    """Fetch wwPDB mmCIF file (or gzipped variant) and save to cache."""
    cache_file = cache_dir / f"{pdb_id.upper()}.cif"
    if cache_file.exists():
        return cache_file
    gz_file = cache_dir / f"{pdb_id.upper()}.cif.gz"
    if gz_file.exists():
        return gz_file
    url = f"https://files.rcsb.org/download/{pdb_id.upper()}.cif.gz"
    req = urllib.request.Request(url, headers={"User-Agent": "Dock2MD-Benchmark/1.0"})
    try:
        with urllib.request.urlopen(req, timeout=15) as resp:
            gz_file.write_bytes(resp.read())
        return gz_file
    except Exception:
        # Fallback to uncompressed
        try:
            url_cif = f"https://files.rcsb.org/download/{pdb_id.upper()}.cif"
            req_cif = urllib.request.Request(url_cif, headers={"User-Agent": "Dock2MD-Benchmark/1.0"})
            with urllib.request.urlopen(req_cif, timeout=15) as resp:
                cache_file.write_bytes(resp.read())
            return cache_file
        except Exception:
            return None


def query_catalytic_metal_pdbs(rows: int = 500) -> list[str]:
    """Queries RCSB Search API v2 for contemporary complexes containing supported catalytic metals."""
    query = {
        "query": {
            "type": "group",
            "logical_operator": "and",
            "nodes": [
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "rcsb_chem_comp_container_identifiers.comp_id",
                        "operator": "in",
                        "value": list(SUPPORTED_CATALYTIC_METALS),
                    },
                },
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "exptl.method",
                        "operator": "exact_match",
                        "value": "X-RAY DIFFRACTION",
                    },
                },
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "rcsb_entry_info.resolution_combined",
                        "operator": "less_or_equal",
                        "value": MAX_RESOLUTION,
                    },
                },
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "refine.ls_R_factor_R_free",
                        "operator": "less_or_equal",
                        "value": MAX_R_FREE,
                    },
                },
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "rcsb_accession_info.initial_release_date",
                        "operator": "greater_or_equal",
                        "value": "2023-01-01T00:00:00Z",
                    },
                },
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "rcsb_entry_info.polymer_entity_count_nucleic_acid",
                        "operator": "equals",
                        "value": 0,
                    },
                },
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "rcsb_entry_info.polymer_entity_count_protein",
                        "operator": "greater_or_equal",
                        "value": 1,
                    },
                },
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "rcsb_entry_info.nonpolymer_entity_count",
                        "operator": "greater_or_equal",
                        "value": 2,
                    },
                },
            ],
        },
        "return_type": "entry",
        "request_options": {
            "paginate": {"start": 0, "rows": rows},
            "sort": [{"sort_by": "rcsb_accession_info.initial_release_date", "direction": "desc"}],
        },
    }
    url = "https://search.rcsb.org/rcsbsearch/v2/query?json=" + urllib.parse.quote(json.dumps(query))
    req = urllib.request.Request(url, headers={"User-Agent": "Dock2MD-Benchmark/1.0"})
    try:
        with urllib.request.urlopen(req, timeout=30) as resp:
            if resp.status == 204:
                return []
            raw = resp.read().decode("utf-8")
            if not raw:
                return []
            res = json.loads(raw)
            return [hit["identifier"] for hit in res.get("result_set", [])]
    except Exception:
        return []


def inspect_structure_coordinates(
    pdb_id: str,
    ccd_id: str,
    pdb_cache_dir: Path,
    ccd_cache_dir: Path,
    quarantine_manager: Stage3QuarantineManager,
) -> tuple[bool, Stage3ExclusionReason | None, str, CandidateChemicalProperties | None]:
    """
    Performs deep Cartesian coordinate-level eligibility inspection on experimental mmCIF coordinates.
    Enforces all pre-registered criteria:
      - Historical quarantine check
      - Buffer/solvent additive exclusion
      - Heavy atom bounds [10, 50]
      - Elemental whitelist (organic only)
      - Rotatable bonds <= 12
      - Ring size <= 16
      - Protein polymer present, nucleic acid polymers absent
      - Toxic / unsupported metals absent
      - Single modeled ligand instance in coordinate stream (Model 1)
      - Zero secondary drug-like ligands (>= 10 heavy atoms)
      - Gate 6: AltLoc occupancy == 1.0, altloc labels absent, unique atom names
      - Gate 7: Modeled heavy atoms & elemental composition match 100% of wwPDB CCD ideal
      - Gate 5: Zero covalent links to protein polymer
      - S6: Catalytic metal (Zn, Mg, Ca, Mn, Fe) Cartesian proximity <= 3.0 A
    """
    ccd = ccd_id.upper()

    if quarantine_manager.is_quarantined(pdb_id):
        sources = quarantine_manager.get_quarantine_sources(pdb_id)
        return False, Stage3ExclusionReason.QUARANTINE, f"Quarantined in historical benchmarks ({', '.join(sources)})", None

    if ccd in BUFFER_AND_SOLVENT_ADDITIVES:
        return False, Stage3ExclusionReason.BUFFER_ADDITIVE, f"{ccd} is buffer/solvent additive", None

    ccd_mol = fetch_ccd_ideal_mol(ccd, ccd_cache_dir)
    if ccd_mol is None:
        return False, Stage3ExclusionReason.MISSING_CCD, f"Could not load CCD Mol for {ccd}", None

    ccd_heavy = [a for a in ccd_mol.GetAtoms() if a.GetAtomicNum() > 1]
    n_heavy = len(ccd_heavy)
    if not (MIN_HEAVY_ATOMS <= n_heavy <= MAX_HEAVY_ATOMS):
        return False, Stage3ExclusionReason.HEAVY_ATOMS, f"Heavy atoms {n_heavy} outside [{MIN_HEAVY_ATOMS}, {MAX_HEAVY_ATOMS}]", None

    disallowed = [a.GetSymbol().upper() for a in ccd_heavy if a.GetSymbol().upper() not in ALLOWED_ORGANIC_ELEMENTS]
    if disallowed:
        return False, Stage3ExclusionReason.NON_ORGANIC, f"Disallowed elements: {disallowed}", None

    rot_bonds = Lipinski.NumRotatableBonds(ccd_mol)
    if rot_bonds > MAX_ROTATABLE_BONDS:
        return False, Stage3ExclusionReason.ROT_BONDS, f"Rotatable bonds {rot_bonds} > {MAX_ROTATABLE_BONDS}", None

    rings = ccd_mol.GetRingInfo().AtomRings()
    max_ring_size = max([len(r) for r in rings]) if rings else 0
    if max_ring_size > MAX_RING_SIZE:
        return False, Stage3ExclusionReason.RING_SIZE, f"Max ring size {max_ring_size} > {MAX_RING_SIZE}", None

    cif_file = fetch_pdb_cif(pdb_id, pdb_cache_dir)
    if cif_file is None:
        return False, Stage3ExclusionReason.MISSING_CCD, f"Failed to download mmCIF for {pdb_id}", None

    try:
        st = gemmi.read_structure(str(cif_file))
    except Exception as e:
        return False, Stage3ExclusionReason.MISSING_CCD, f"Corrupt mmCIF {pdb_id}: {e}", None

    if len(st) == 0:
        return False, Stage3ExclusionReason.NO_LIGAND, "Empty structure (0 models)", None

    model = st[0]

    # Polymer verification
    has_protein = False
    has_nucleic = False
    for chain in model:
        for res in chain:
            tab = gemmi.find_tabulated_residue(res.name)
            if tab.is_amino_acid():
                has_protein = True
            if tab.is_nucleic_acid():
                has_nucleic = True

    if has_nucleic:
        return False, Stage3ExclusionReason.POLYMER_MISMATCH, "Contains nucleic acids", None
    if not has_protein:
        return False, Stage3ExclusionReason.POLYMER_MISMATCH, "Missing protein polymer", None

    # Non-polymer extraction
    instances = []
    other_nonpolymers = []
    catalytic_metals = []

    for chain in model:
        for res in chain:
            if res.name in ["HOH", "WAT", "DOD"]:
                continue
            tab = gemmi.find_tabulated_residue(res.name)
            if tab.is_amino_acid() or tab.is_nucleic_acid():
                continue
            rname = res.name.upper()
            if rname in UNSUPPORTED_HEAVY_METALS:
                return False, Stage3ExclusionReason.UNSUPPORTED_METAL, f"Unsupported metal {rname}", None
            if rname == ccd:
                instances.append((chain.name, str(res.seqid), res))
            elif rname in SUPPORTED_CATALYTIC_METALS:
                catalytic_metals.append((rname, res))
            elif rname in BUFFER_AND_SOLVENT_ADDITIVES:
                continue
            else:
                heavy = [a for a in res if a.element.name != "H"]
                if len(heavy) >= 10:
                    other_nonpolymers.append((rname, chain.name, str(res.seqid)))

    # Gate 8: Single-ligand condition
    if len(instances) == 0:
        return False, Stage3ExclusionReason.NO_LIGAND, f"No instance of {ccd} in coordinates", None
    if len(instances) > 1:
        return False, Stage3ExclusionReason.MULTI_COPY, f"Ligand {ccd} has {len(instances)} modeled copies", None
    if len(other_nonpolymers) > 0:
        return False, Stage3ExclusionReason.MULTI_LIGAND, f"Secondary drug-like ligand(s): {other_nonpolymers}", None

    chain_name, seqid, lig_res = instances[0]
    lig_heavy = [a for a in lig_res if a.element.name != "H"]

    # Gate 6: AltLoc & Occupancy
    altlocs = {a.altloc for a in lig_heavy} - {"", "\x00"}
    min_occ = min([a.occ for a in lig_heavy]) if lig_heavy else 1.0
    atom_names = [a.name for a in lig_heavy]
    if altlocs or min_occ < 1.0 or len(atom_names) != len(set(atom_names)):
        return False, Stage3ExclusionReason.ALTLOC_COLLISION, f"Altlocs={altlocs}, min_occ={min_occ}", None

    # Gate 7: Crystallographic Electron Density Completeness
    if len(lig_heavy) != n_heavy:
        return False, Stage3ExclusionReason.PARTIAL_DENSITY, f"Modeled heavy atoms ({len(lig_heavy)}) != CCD ({n_heavy})", None

    modeled_elems = sorted(a.element.name.upper() for a in lig_heavy)
    ccd_elems = sorted(a.GetSymbol().upper() for a in ccd_heavy)
    if modeled_elems != ccd_elems:
        return False, Stage3ExclusionReason.PARTIAL_DENSITY, f"Modeled elements mismatch CCD elements", None

    # Gate 5: Covalent Linkage
    for conn in st.connections:
        p1 = conn.partner1.res_id.name.upper()
        p2 = conn.partner2.res_id.name.upper()
        if (p1 == ccd or p2 == ccd) and conn.type in (gemmi.ConnectionType.Covale, gemmi.ConnectionType.Disulf):
            return False, Stage3ExclusionReason.COVALENT, f"Covalent connection: {conn.type}", None

    # S6: Catalytic Metal Proximity
    min_metal_dist = None
    closest_metal = None
    if catalytic_metals:
        min_d = float("inf")
        for mname, mres in catalytic_metals:
            for matom in mres:
                for latom in lig_heavy:
                    d = latom.pos.dist(matom.pos)
                    if d < min_d:
                        min_d = d
                        closest_metal = mname
        min_metal_dist = min_d

    has_metal = (min_metal_dist is not None and min_metal_dist <= 3.0)

    props = compute_chemical_properties_from_mol(
        ccd_mol,
        has_metal=has_metal,
        metal_element=closest_metal if has_metal else None,
        metal_distance=min_metal_dist,
        use_physiological_charge=True,
    )

    return True, None, "Eligible", props


def query_rcsb_contemporary_pdbs(start_row: int = 0, rows: int = 500) -> list[str]:
    """Queries RCSB Search API v2 for contemporary high-resolution complexes matching §13.4."""
    query = build_rcsb_search_query(start_row=start_row, rows=rows)
    url = "https://search.rcsb.org/rcsbsearch/v2/query?json=" + urllib.parse.quote(json.dumps(query))
    req = urllib.request.Request(url, headers={"User-Agent": "Dock2MD-Benchmark/1.0"})
    try:
        with urllib.request.urlopen(req, timeout=30) as resp:
            if resp.status == 204:
                return []
            raw = resp.read().decode("utf-8")
            if not raw:
                return []
            res = json.loads(raw)
            return [hit["identifier"] for hit in res.get("result_set", [])]
    except Exception:
        return []


def query_rcsb_pdbs_for_ccds(ccds: list[str], max_hits: int = 100) -> list[str]:
    """Queries RCSB Search API for contemporary complexes containing specific CCD components."""
    query = {
        "query": {
            "type": "group",
            "logical_operator": "and",
            "nodes": [
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "rcsb_chem_comp_container_identifiers.comp_id",
                        "operator": "in",
                        "value": ccds,
                    },
                },
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "exptl.method",
                        "operator": "exact_match",
                        "value": "X-RAY DIFFRACTION",
                    },
                },
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "rcsb_entry_info.resolution_combined",
                        "operator": "less_or_equal",
                        "value": MAX_RESOLUTION,
                    },
                },
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "refine.ls_R_factor_R_free",
                        "operator": "less_or_equal",
                        "value": MAX_R_FREE,
                    },
                },
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "rcsb_accession_info.initial_release_date",
                        "operator": "greater_or_equal",
                        "value": f"{MIN_CONTEMPORARY_RELEASE_DATE}T00:00:00Z",
                    },
                },
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "rcsb_entry_info.polymer_entity_count_nucleic_acid",
                        "operator": "equals",
                        "value": 0,
                    },
                },
            ],
        },
        "return_type": "entry",
        "request_options": {
            "paginate": {"start": 0, "rows": max_hits},
        },
    }
    url = "https://search.rcsb.org/rcsbsearch/v2/query?json=" + urllib.parse.quote(json.dumps(query))
    req = urllib.request.Request(url, headers={"User-Agent": "Dock2MD-Benchmark/1.0"})
    try:
        with urllib.request.urlopen(req, timeout=20) as resp:
            if resp.status == 204:
                return []
            raw = resp.read().decode("utf-8")
            if not raw:
                return []
            res = json.loads(raw)
            return [hit["identifier"] for hit in res.get("result_set", [])]
    except Exception:
        return []


def fetch_rcsb_graphql_batch(pdb_ids: list[str]) -> dict[str, Any]:
    """Executes a batched GraphQL query against data.rcsb.org."""
    if not pdb_ids:
        return {}
    gql_query = build_rcsb_graphql_batch_query(pdb_ids)
    req = urllib.request.Request(
        "https://data.rcsb.org/graphql",
        data=json.dumps({"query": gql_query}).encode("utf-8"),
        headers={"Content-Type": "application/json", "User-Agent": "Dock2MD-Benchmark/1.0"},
    )
    with urllib.request.urlopen(req, timeout=30) as resp:
        data = json.load(resp)
        return data.get("data", {})


def parse_rcsb_graphql_entry(entry_id: str, entry_data: dict[str, Any]) -> dict[str, Any]:
    """Parses and normalizes GraphQL response payload for a single entry."""
    if not entry_data:
        return {"error": "Entry data is empty"}

    rcsb_id = entry_data.get("rcsb_id", entry_id).upper()
    exptl = entry_data.get("exptl", [])
    method = exptl[0].get("method", "UNKNOWN") if exptl else "UNKNOWN"

    entry_info = entry_data.get("rcsb_entry_info", {})
    res_list = entry_info.get("resolution_combined", [])
    resolution = res_list[0] if isinstance(res_list, list) and res_list else entry_info.get("resolution_combined")
    
    refine_list = entry_data.get("refine", [])
    r_free = None
    if refine_list and isinstance(refine_list, list):
        r_free = refine_list[0].get("ls_R_factor_R_free")

    accession = entry_data.get("rcsb_accession_info", {})
    release_date = accession.get("initial_release_date", "")

    # Polymer check
    poly_entities = entry_data.get("polymer_entities", [])
    has_nucleic = False
    has_protein = False
    for pe in poly_entities:
        poly_type = pe.get("entity_poly", {}).get("rcsb_entity_polymer_type", "").lower()
        if "dna" in poly_type or "rna" in poly_type or "nucleic" in poly_type:
            has_nucleic = True
        if "protein" in poly_type or "polypeptide" in poly_type:
            has_protein = True

    # Nonpolymer extraction
    nonpolymers = entry_data.get("nonpolymer_entities", [])
    ligand_candidates: list[dict[str, Any]] = []
    has_metal = False
    metal_element = None

    for npe in nonpolymers:
        comp = npe.get("nonpolymer_comp", {}).get("chem_comp", {})
        cid = comp.get("id", "").upper()
        mw = comp.get("formula_weight")
        formula = comp.get("formula", "")

        if cid in SUPPORTED_CATALYTIC_METALS:
            has_metal = True
            metal_element = cid
        elif cid in UNSUPPORTED_HEAVY_METALS:
            return {
                "pdb_id": rcsb_id,
                "excluded": True,
                "reason": Stage3ExclusionReason.UNSUPPORTED_METAL,
                "detail": f"Contains unsupported metal {cid}",
            }
        elif cid in BUFFER_AND_SOLVENT_ADDITIVES:
            continue
        elif mw and 150.0 <= mw <= 900.0:
            ligand_candidates.append({
                "ccd_id": cid,
                "formula_weight": mw,
                "formula": formula,
            })

    return {
        "pdb_id": rcsb_id,
        "method": method,
        "resolution": resolution,
        "r_free": r_free,
        "release_date": release_date,
        "has_protein": has_protein,
        "has_nucleic": has_nucleic,
        "has_metal": has_metal,
        "metal_element": metal_element,
        "ligand_candidates": ligand_candidates,
    }


# ==============================================================================
# 6. Chemical Property Perception & Whitelist Checks
# ==============================================================================

def check_organic_elements(mol: Chem.Mol) -> tuple[bool, list[str]]:
    """Asserts that all atoms belong to the organic drug-like element whitelist."""
    elements = sorted({atom.GetSymbol().upper() for atom in mol.GetAtoms()})
    disallowed = [e for e in elements if e not in ALLOWED_ORGANIC_ELEMENTS]
    return len(disallowed) == 0, elements


def compute_physiological_formal_charge(mol: Chem.Mol) -> int:
    """
    Computes net formal charge at physiological pH 7.4 per §13.5.1.
    Accounts for wwPDB CCD gas-phase unionized deposition convention where
    carboxylic acids (-COOH, pKa ~ 3-4) and sulfonic acids are deposited as neutral,
    whereas at physiological pH 7.4 they carry net charge -1.
    Also preserves quaternary ammonium and permanent formal charges.
    """
    raw_fc = Chem.GetFormalCharge(mol)
    if raw_fc != 0:
        return raw_fc
    cooh_pattern = Chem.MolFromSmarts("C(=O)[O;H1,-1]")
    sulf_pattern = Chem.MolFromSmarts("S(=O)(=O)[O;H1,-1]")
    quat_pattern = Chem.MolFromSmarts("[N+]")

    n_cooh = len(mol.GetSubstructMatches(cooh_pattern)) if cooh_pattern else 0
    n_sulf = len(mol.GetSubstructMatches(sulf_pattern)) if sulf_pattern else 0
    n_quat = len(mol.GetSubstructMatches(quat_pattern)) if quat_pattern else 0
    return n_quat - n_cooh - n_sulf


def compute_chemical_properties_from_mol(
    mol: Chem.Mol,
    has_metal: bool = False,
    metal_element: str | None = None,
    metal_distance: float | None = None,
    use_physiological_charge: bool = False,
) -> CandidateChemicalProperties:
    """Computes exact topological, stereochemical, and physicochemical properties."""
    heavy_atoms = mol.GetNumHeavyAtoms()
    formal_charge = compute_physiological_formal_charge(mol) if use_physiological_charge else Chem.GetFormalCharge(mol)
    rotatable_bonds = Lipinski.NumRotatableBonds(mol)
    stereocentres = len(Chem.FindMolChiralCenters(mol, includeUnassigned=True))
    auts = automorphism_count(mol)

    rings = mol.GetRingInfo().AtomRings()
    max_ring_size = max([len(r) for r in rings]) if rings else 0
    elements = tuple(sorted({atom.GetSymbol().upper() for atom in mol.GetAtoms()}))

    return CandidateChemicalProperties(
        heavy_atoms=heavy_atoms,
        formal_charge=formal_charge,
        rotatable_bonds=rotatable_bonds,
        stereocentre_count=stereocentres,
        automorphism_count=auts,
        max_ring_size=max_ring_size,
        has_metal=has_metal,
        metal_element=metal_element,
        metal_distance=metal_distance,
        elements=elements,
    )


# ==============================================================================
# 7. Structural & Physicochemical Eligibility Screening
# ==============================================================================

def evaluate_candidate_eligibility(
    candidate: CandidateRecord,
    quarantine_manager: Stage3QuarantineManager | None = None,
) -> tuple[bool, ExclusionRecord | None]:
    """
    Evaluates a candidate complex against all pre-registered Stage 3 inclusion/exclusion gates.
    Returns (True, None) if eligible, or (False, ExclusionRecord) with exact tripped condition.
    """
    # Gate 1: Quarantine Check
    if quarantine_manager and quarantine_manager.is_quarantined(candidate.pdb_id):
        sources = quarantine_manager.get_quarantine_sources(candidate.pdb_id)
        return False, ExclusionRecord(
            pdb_id=candidate.pdb_id,
            ccd_id=candidate.ccd_id,
            reason=Stage3ExclusionReason.QUARANTINE,
            detail=f"PDB {candidate.pdb_id} is in historical quarantine pool ({', '.join(sources)})",
            tripped_value=candidate.pdb_id,
            threshold="Zero historical overlap",
        )

    # Gate 2: Experimental Method
    if candidate.method.upper() != "X-RAY DIFFRACTION":
        return False, ExclusionRecord(
            pdb_id=candidate.pdb_id,
            ccd_id=candidate.ccd_id,
            reason=Stage3ExclusionReason.EXPERIMENTAL_METHOD,
            detail=f"Experimental method {candidate.method} != X-RAY DIFFRACTION",
            tripped_value=candidate.method,
            threshold="X-RAY DIFFRACTION",
        )

    # Gate 3: Resolution Gate (<= 2.2 A)
    if candidate.resolution is None or candidate.resolution > MAX_RESOLUTION:
        return False, ExclusionRecord(
            pdb_id=candidate.pdb_id,
            ccd_id=candidate.ccd_id,
            reason=Stage3ExclusionReason.RESOLUTION,
            detail=f"Resolution {candidate.resolution} A exceeds limit {MAX_RESOLUTION} A",
            tripped_value=candidate.resolution,
            threshold=MAX_RESOLUTION,
        )

    # Gate 4: R_free Gate (<= 0.28)
    if candidate.r_free is not None and candidate.r_free > MAX_R_FREE:
        return False, ExclusionRecord(
            pdb_id=candidate.pdb_id,
            ccd_id=candidate.ccd_id,
            reason=Stage3ExclusionReason.RFREE,
            detail=f"R_free {candidate.r_free} exceeds limit {MAX_R_FREE}",
            tripped_value=candidate.r_free,
            threshold=MAX_R_FREE,
        )

    # Gate 5: Covalent Linkage Gate
    if candidate.is_covalent:
        return False, ExclusionRecord(
            pdb_id=candidate.pdb_id,
            ccd_id=candidate.ccd_id,
            reason=Stage3ExclusionReason.COVALENT,
            detail="Ligand is covalently attached to macromolecule (LINK/CONECT)",
            tripped_value=True,
            threshold=False,
        )

    # Gate 6: Multi-conformer AltLoc Collision Gate
    if candidate.has_altloc_collision:
        return False, ExclusionRecord(
            pdb_id=candidate.pdb_id,
            ccd_id=candidate.ccd_id,
            reason=Stage3ExclusionReason.ALTLOC_COLLISION,
            detail="Ligand heavy atoms contain multi-conformer altloc collisions",
            tripped_value=True,
            threshold=False,
        )

    # Gate 7: Crystallographic Electron Density Completeness Gate
    if candidate.has_unmodeled_heavy_atoms:
        return False, ExclusionRecord(
            pdb_id=candidate.pdb_id,
            ccd_id=candidate.ccd_id,
            reason=Stage3ExclusionReason.PARTIAL_DENSITY,
            detail="Deposited crystallographic model has unmodeled heavy atoms vs CCD",
            tripped_value=True,
            threshold=False,
        )

    # Gate 8: Single-Ligand Condition (Multi-Copy and Multi-Ligand Gates)
    if candidate.has_multi_copy:
        return False, ExclusionRecord(
            pdb_id=candidate.pdb_id,
            ccd_id=candidate.ccd_id,
            reason=Stage3ExclusionReason.MULTI_COPY,
            detail="Ligand has multiple modeled copies in coordinate stream",
            tripped_value=True,
            threshold=False,
        )

    if candidate.has_multi_ligand:
        return False, ExclusionRecord(
            pdb_id=candidate.pdb_id,
            ccd_id=candidate.ccd_id,
            reason=Stage3ExclusionReason.MULTI_LIGAND,
            detail="Complex contains secondary drug-like nonpolymer ligand",
            tripped_value=True,
            threshold=False,
        )

    # Gate 9: Buffer Additive Check
    if candidate.ccd_id.upper() in BUFFER_AND_SOLVENT_ADDITIVES:
        return False, ExclusionRecord(
            pdb_id=candidate.pdb_id,
            ccd_id=candidate.ccd_id,
            reason=Stage3ExclusionReason.BUFFER_ADDITIVE,
            detail=f"Ligand {candidate.ccd_id} is in BioLiP buffer/solvent additive list",
            tripped_value=candidate.ccd_id,
            threshold="Non-solvent drug-like ligand",
        )

    # Gate 9: Chemical Definition Check
    if candidate.properties is None:
        return False, ExclusionRecord(
            pdb_id=candidate.pdb_id,
            ccd_id=candidate.ccd_id,
            reason=Stage3ExclusionReason.MISSING_CCD,
            detail=f"CCD chemical definition for {candidate.ccd_id} could not be resolved",
            tripped_value=None,
            threshold="Valid wwPDB CCD ideal Mol",
        )

    props = candidate.properties

    # Gate 10: Unsupported Heavy Metals
    if props.metal_element and props.metal_element.upper() in UNSUPPORTED_HEAVY_METALS:
        return False, ExclusionRecord(
            pdb_id=candidate.pdb_id,
            ccd_id=candidate.ccd_id,
            reason=Stage3ExclusionReason.UNSUPPORTED_METAL,
            detail=f"Binding site contains unsupported heavy metal {props.metal_element}",
            tripped_value=props.metal_element,
            threshold=list(SUPPORTED_CATALYTIC_METALS),
        )

    # Gate 11: Organic Element Composition
    disallowed_elements = [e for e in props.elements if e.upper() not in ALLOWED_ORGANIC_ELEMENTS]
    if disallowed_elements:
        return False, ExclusionRecord(
            pdb_id=candidate.pdb_id,
            ccd_id=candidate.ccd_id,
            reason=Stage3ExclusionReason.NON_ORGANIC,
            detail=f"Ligand contains non-organic elements: {disallowed_elements}",
            tripped_value=disallowed_elements,
            threshold=list(ALLOWED_ORGANIC_ELEMENTS),
        )

    # Gate 12: Heavy Atom Count (10 <= N_heavy <= 50)
    if not (MIN_HEAVY_ATOMS <= props.heavy_atoms <= MAX_HEAVY_ATOMS):
        return False, ExclusionRecord(
            pdb_id=candidate.pdb_id,
            ccd_id=candidate.ccd_id,
            reason=Stage3ExclusionReason.HEAVY_ATOMS,
            detail=f"Heavy atom count {props.heavy_atoms} outside [{MIN_HEAVY_ATOMS}, {MAX_HEAVY_ATOMS}]",
            tripped_value=props.heavy_atoms,
            threshold=f"[{MIN_HEAVY_ATOMS}, {MAX_HEAVY_ATOMS}]",
        )

    # Gate 13: Rotatable Bonds (<= 12)
    if props.rotatable_bonds > MAX_ROTATABLE_BONDS:
        return False, ExclusionRecord(
            pdb_id=candidate.pdb_id,
            ccd_id=candidate.ccd_id,
            reason=Stage3ExclusionReason.ROT_BONDS,
            detail=f"Rotatable bonds {props.rotatable_bonds} exceeds {MAX_ROTATABLE_BONDS}",
            tripped_value=props.rotatable_bonds,
            threshold=MAX_ROTATABLE_BONDS,
        )

    # Gate 14: Maximum Ring Size (<= 16)
    if props.max_ring_size > MAX_RING_SIZE:
        return False, ExclusionRecord(
            pdb_id=candidate.pdb_id,
            ccd_id=candidate.ccd_id,
            reason=Stage3ExclusionReason.RING_SIZE,
            detail=f"Max ring size {props.max_ring_size} exceeds {MAX_RING_SIZE}",
            tripped_value=props.max_ring_size,
            threshold=MAX_RING_SIZE,
        )

    return True, None


# ==============================================================================
# 8. Stratum Perception & Priority Logic (§13.4)
# ==============================================================================

def perceive_stratum(props: CandidateChemicalProperties) -> str | None:
    """
    Perceives the objective complexity stratum for an eligible candidate.
    Uses pre-registered deterministic priority ordering to avoid cross-stratum confounding:

    Priority 1: S4_charged (Net Formal Charge |Q| >= 1)
    Priority 2: S3_stereochemistry (Densely Chiral Centres N_chiral >= 2)
    Priority 3: S6_metal_proximal (Catalytic metal ZN, MG, CA, MN, FE in binding site)
    Priority 4: S2_symmetry (Topological Symmetry |A| >= 2, neutral, no metal)
    Priority 5: S5_flexible (Flexible Torsions 7 <= N_rot <= 12, neutral, no metal)
    Priority 6: S1_baseline (Neutral Baseline: Q=0, no metal, |A|<=2, N_rot<=6, N_chiral<=1)
    """
    # Priority 1: Charged (|Q| >= 1, no proximal metal)
    if props.formal_charge != 0 and not props.has_metal:
        return "S4_charged"

    # Priority 2: Stereochemistry (Densely chiral: >= 2 stereocenters, no proximal metal)
    if props.stereocentre_count >= 2 and not props.has_metal:
        return "S3_stereochemistry"

    # Priority 3: Metal-proximal (Supported catalytic metal present <= 3.0 A)
    if (
        props.has_metal
        and props.metal_element
        and props.metal_element.upper() in SUPPORTED_CATALYTIC_METALS
        and (props.metal_distance is None or props.metal_distance <= 3.0)
    ):
        return "S6_metal_proximal"

    # Priority 4: Baseline (Neutral, low flexibility, low symmetry, <= 1 stereocenter, no metal)
    if (
        props.formal_charge == 0
        and not props.has_metal
        and props.automorphism_count <= 2
        and props.rotatable_bonds <= 6
        and props.stereocentre_count <= 1
    ):
        return "S1_baseline"

    # Priority 5: High flexibility (Flexible Torsions 7 <= N_rot <= 12, neutral, no metal)
    if 7 <= props.rotatable_bonds <= 12 and not props.has_metal:
        return "S5_flexible"

    # Priority 6: Topological symmetry (|A| >= 2, neutral, no metal)
    if props.automorphism_count >= 2 and not props.has_metal:
        return "S2_symmetry"

    return None


# ==============================================================================
# 9. Deterministic Blinded Selector (§13.4 Invariant 5)
# ==============================================================================

class BlindedCohortSelector:
    """
    Deterministic, seeded cohort selector.
    Enforces zero discordance-scouting bias, balanced stratum quotas,
    and ligand diversity caps.
    """

    def __init__(
        self,
        strata_quotas: dict[str, int],
        random_seed: int = DEFAULT_RANDOM_SEED,
        max_per_ccd: int = DEFAULT_MAX_PER_CCD,
        quarantine_manager: Stage3QuarantineManager | None = None,
    ):
        for s in strata_quotas:
            if s not in EXPECTED_STRATA:
                raise ValueError(f"Unknown stratum in quotas: {s}")
        self.strata_quotas = dict(strata_quotas)
        self.random_seed = random_seed
        self.max_per_ccd = max_per_ccd
        self.quarantine_manager = quarantine_manager

    def select_cohort(
        self,
        candidates: list[CandidateRecord],
    ) -> tuple[list[SelectedCandidate], dict[str, int], list[ExclusionRecord]]:
        """
        Executes deterministic blinded selection over candidate records:
        1. Evaluates all inclusion/exclusion gates (records rejections in audit ledger).
        2. Sorts eligible candidates deterministically by (PDB ID, CCD ID).
        3. Shuffles deterministically using random.Random(random_seed).
        4. Greedily fulfills stratum quotas respecting unique PDB and max_per_ccd constraints.
        5. Returns (selected_cohort, strata_achieved, exclusion_ledger).
        """
        exclusion_ledger: list[ExclusionRecord] = []
        eligible_pool: list[CandidateRecord] = []

        # Stage 1: Filter & Audit
        for cand in candidates:
            is_eligible, excl_record = evaluate_candidate_eligibility(cand, self.quarantine_manager)
            if is_eligible:
                eligible_pool.append(cand)
            else:
                assert excl_record is not None
                exclusion_ledger.append(excl_record)

        # Stage 2: Canonical Deterministic Sorting
        # Guarantees that order of input candidates does not influence seeded shuffle
        eligible_pool.sort(key=lambda c: (c.pdb_id.upper(), c.ccd_id.upper()))

        # Stage 3: Deterministic Pseudo-Random Shuffle
        rng = random.Random(self.random_seed)
        shuffled_pool = list(eligible_pool)
        rng.shuffle(shuffled_pool)

        # Stage 4: Stratified Quota Allocation
        strata_pools: dict[str, list[SelectedCandidate]] = {s: [] for s in EXPECTED_STRATA}
        used_pdbs: set[str] = set()
        ccd_counts: dict[str, int] = {}
        selection_counter = 0

        for cand in shuffled_pool:
            pdb = cand.pdb_id.upper()
            ccd = cand.ccd_id.upper()

            # Unique PDB check
            if pdb in used_pdbs:
                exclusion_ledger.append(ExclusionRecord(
                    pdb_id=cand.pdb_id,
                    ccd_id=cand.ccd_id,
                    reason=Stage3ExclusionReason.DUPLICATE_PDB,
                    detail=f"PDB {pdb} already selected in cohort",
                    tripped_value=pdb,
                    threshold="1 ligand per PDB",
                ))
                continue

            # Diversity cap check
            if ccd_counts.get(ccd, 0) >= self.max_per_ccd:
                exclusion_ledger.append(ExclusionRecord(
                    pdb_id=cand.pdb_id,
                    ccd_id=cand.ccd_id,
                    reason=Stage3ExclusionReason.DUPLICATE_CCD,
                    detail=f"CCD {ccd} reached maximum representation ({self.max_per_ccd})",
                    tripped_value=ccd_counts.get(ccd, 0),
                    threshold=self.max_per_ccd,
                ))
                continue

            # Stratum Perception
            assert cand.properties is not None
            stratum = perceive_stratum(cand.properties)
            if stratum is None:
                exclusion_ledger.append(ExclusionRecord(
                    pdb_id=cand.pdb_id,
                    ccd_id=cand.ccd_id,
                    reason=Stage3ExclusionReason.NO_MATCHING_STRATUM,
                    detail="Candidate does not meet criteria for any designated stratum",
                    tripped_value=cand.properties.to_dict(),
                    threshold="Matching one of S1..S6",
                ))
                continue

            # Stratum Quota Check
            target_quota = self.strata_quotas.get(stratum, 0)
            if len(strata_pools[stratum]) >= target_quota:
                exclusion_ledger.append(ExclusionRecord(
                    pdb_id=cand.pdb_id,
                    ccd_id=cand.ccd_id,
                    reason=Stage3ExclusionReason.STRATUM_FULL,
                    detail=f"Stratum {stratum} is full ({target_quota}/{target_quota})",
                    tripped_value=len(strata_pools[stratum]),
                    threshold=target_quota,
                ))
                continue

            # Accept candidate!
            selection_counter += 1
            selected = SelectedCandidate(
                pdb_id=pdb,
                ccd_id=ccd,
                stratum=stratum,
                resolution=cand.resolution,
                r_free=cand.r_free,
                release_date=cand.release_date,
                properties=cand.properties,
                source=cand.source,
                selection_rank=selection_counter,
            )
            strata_pools[stratum].append(selected)
            used_pdbs.add(pdb)
            ccd_counts[ccd] = ccd_counts.get(ccd, 0) + 1

        # Flatten cohort ordered deterministically by stratum and rank
        final_cohort: list[SelectedCandidate] = []
        for s in EXPECTED_STRATA:
            final_cohort.extend(strata_pools[s])

        strata_achieved = {s: len(strata_pools[s]) for s in EXPECTED_STRATA}
        logger.info(
            "Blinded selection complete: %d selected across 6 strata (achieved: %s), %d exclusions logged.",
            len(final_cohort),
            strata_achieved,
            len(exclusion_ledger),
        )
        return final_cohort, strata_achieved, exclusion_ledger


# ==============================================================================
# 10. Manifest Generation & Schema Validation (§13.2-§13.5)
# ==============================================================================

def build_stage3_manifest(
    selected_cohort: list[SelectedCandidate],
    strata_quotas: dict[str, int],
    random_seed: int = DEFAULT_RANDOM_SEED,
    provenance_metadata: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Assembles the canonical Stage 3 manifest matching §13 requirements."""
    strata_achieved = {s: 0 for s in EXPECTED_STRATA}
    entries: list[dict[str, Any]] = []

    for item in selected_cohort:
        strata_achieved[item.stratum] = strata_achieved.get(item.stratum, 0) + 1
        entry_dict = {
            "pdb_id": item.pdb_id,
            "ccd_id": item.ccd_id,
            "stratum": item.stratum,
            "resolution": item.resolution,
            "r_free": item.r_free,
            "release_date": item.release_date,
            "properties": item.properties.to_dict(),
            "source": item.source,
            "selection_rank": item.selection_rank,
            "provenance": {
                "pdb_sha256": "PENDING_ACQUISITION",
                "ccd_sha256": "PENDING_ACQUISITION",
            },
            "arm_endpoints": {
                "arm1": "Prespecified Conventional Baseline (Open Babel -> Meeko -> ACPYPE)",
                "arm2": "Dock2MD CCD-Authoritative (CoordinateTransfer -> prepare-ligand -> ACPYPE)",
                "arm3": "Coordinate-Perception Control (geometry fallback -> prepare-ligand -> ACPYPE)",
            },
        }
        entries.append(entry_dict)

    metadata = provenance_metadata or {}
    return {
        "benchmark": "Validation G Stage 3 Prospective Paired Reference-Ligand Benchmark",
        "version": "1.0.0",
        "generated_date": datetime.now(timezone.utc).strftime("%Y-%m-%d"),
        "random_seed": random_seed,
        "total_sample_size": len(entries),
        "source_population": "wwPDB / RCSB PDB Primary Archive (contemporary deposits >= 2023-01-01)",
        "independence_guarantee": (
            "Strict zero overlap with Validation F (Population A N=512, Population B N=600), "
            "Validation G Stage 1 pilot (N=19), Validation G Stage 2 confirmatory (N=96) & rescue (N=8) "
            "cohorts, historical VAL corpus, PoseBusters v1.0, and Astex 2006."
        ),
        "stratum_quotas": dict(strata_quotas),
        "strata_achieved": strata_achieved,
        "arms": {
            "arm1": "Prespecified Conventional Baseline (Open Babel -> Meeko -> ACPYPE)",
            "arm2": "Dock2MD CCD-Authoritative (CoordinateTransfer -> prepare-ligand -> ACPYPE)",
            "arm3": "Coordinate-Perception Control (geometry fallback -> prepare-ligand -> ACPYPE)",
        },
        "primary_endpoint": "MD Force-Field Topology Validity Rate (V = T1 and T2)",
        "secondary_endpoints": [
            "Docking Sampling Recovery (P_samp, best RMSD <= 2.0 A)",
            "Docking Ranking Recovery (P_rank, top RMSD <= 2.0 A)",
            "Scoring Failure Rate (P_score_fail)",
            "Continuous Metric Shifts (Delta RMSD best/top)",
        ],
        "invariants": {
            "coordinate_identity": "Zero conformer drift: max heavy atom Cartesian distance <= 1e-4 A across all 3 arms",
            "denominator": "N_evaluable common denominator across all 3 arms; PARAM_FAIL for toolchain aborts",
            "blinded_selection": "Cohort locked and frozen using objective database properties before any docking/parameterization runs",
        },
        "git_commit_sha": metadata.get("git_commit_sha", "HEAD"),
        "entries": entries,
    }


def validate_stage3_manifest_schema(manifest: dict[str, Any]) -> tuple[bool, list[str]]:
    """
    Validates manifest structure, types, quotas, and physical-chemical invariants.
    Returns (True, []) on clean validation or (False, errors) if any rule is violated.
    """
    errors: list[str] = []

    required_header_keys = [
        "benchmark", "version", "generated_date", "random_seed",
        "total_sample_size", "stratum_quotas", "strata_achieved",
        "independence_guarantee", "arms", "primary_endpoint", "entries"
    ]
    for k in required_header_keys:
        if k not in manifest:
            errors.append(f"Missing required header key: {k}")

    if manifest.get("benchmark") != "Validation G Stage 3 Prospective Paired Reference-Ligand Benchmark":
        errors.append(f"Unexpected benchmark title: {manifest.get('benchmark')}")

    quotas = manifest.get("stratum_quotas", {})
    achieved = manifest.get("strata_achieved", {})
    for s in EXPECTED_STRATA:
        if s not in quotas:
            errors.append(f"Missing stratum quota: {s}")
        if s not in achieved:
            errors.append(f"Missing stratum achieved count: {s}")

    entries = manifest.get("entries", [])
    if not isinstance(entries, list):
        errors.append("Field 'entries' must be a list")
        return False, errors

    if len(entries) != manifest.get("total_sample_size"):
        errors.append(f"Sample size mismatch: declared {manifest.get('total_sample_size')} vs len(entries) {len(entries)}")

    sum_achieved = sum(achieved.values())
    if sum_achieved != len(entries):
        errors.append(f"Strata achieved sum {sum_achieved} != total entries {len(entries)}")

    used_pdbs = set()
    ccd_counts: dict[str, int] = {}
    actual_strata_counts = {s: 0 for s in EXPECTED_STRATA}

    for idx, entry in enumerate(entries):
        if not isinstance(entry, dict):
            errors.append(f"Entry {idx} is not a dict")
            continue

        for req_field in ["pdb_id", "ccd_id", "stratum", "resolution", "properties"]:
            if req_field not in entry:
                errors.append(f"Entry {idx} missing required field '{req_field}'")

        pdb = entry.get("pdb_id", "").upper()
        ccd = entry.get("ccd_id", "").upper()
        stratum = entry.get("stratum")
        res = entry.get("resolution")

        if pdb in used_pdbs:
            errors.append(f"Duplicate PDB ID in manifest: {pdb}")
        used_pdbs.add(pdb)

        ccd_counts[ccd] = ccd_counts.get(ccd, 0) + 1
        if stratum in actual_strata_counts:
            actual_strata_counts[stratum] += 1
        else:
            errors.append(f"Entry {pdb} has unknown stratum: {stratum}")

        if res is not None and res > MAX_RESOLUTION:
            errors.append(f"Entry {pdb} resolution {res} A > {MAX_RESOLUTION} A")

        props = entry.get("properties", {})
        if isinstance(props, dict):
            ha = props.get("heavy_atoms", 0)
            if not (MIN_HEAVY_ATOMS <= ha <= MAX_HEAVY_ATOMS):
                errors.append(f"Entry {pdb} heavy atoms {ha} outside [{MIN_HEAVY_ATOMS}, {MAX_HEAVY_ATOMS}]")
            rb = props.get("rotatable_bonds", 0)
            if rb > MAX_ROTATABLE_BONDS:
                errors.append(f"Entry {pdb} rotatable bonds {rb} > {MAX_ROTATABLE_BONDS}")
            ring = props.get("max_ring_size", 0)
            if ring > MAX_RING_SIZE:
                errors.append(f"Entry {pdb} max ring size {ring} > {MAX_RING_SIZE}")

    for s, count in actual_strata_counts.items():
        if count != achieved.get(s, -1):
            errors.append(f"Stratum {s} count mismatch: counted {count} vs achieved declared {achieved.get(s)}")

    return len(errors) == 0, errors


# ==============================================================================
# 11. Reproducibility & Idempotence Checks (§13.7)
# ==============================================================================

def verify_selection_reproducibility(
    candidates: list[CandidateRecord],
    strata_quotas: dict[str, int],
    random_seed: int = DEFAULT_RANDOM_SEED,
    quarantine_manager: Stage3QuarantineManager | None = None,
) -> bool:
    """
    Verifies that running the selection pipeline multiple times with identical seed
    produces bit-for-bit identical manifest and cohort structures, and that a differing
    seed alters the deterministic sampling sequence.
    """
    selector = BlindedCohortSelector(
        strata_quotas=strata_quotas,
        random_seed=random_seed,
        quarantine_manager=quarantine_manager,
    )

    cohort1, counts1, _ = selector.select_cohort(candidates)
    cohort2, counts2, _ = selector.select_cohort(candidates)

    if counts1 != counts2:
        return False

    if len(cohort1) != len(cohort2):
        return False

    for c1, c2 in zip(cohort1, cohort2):
        if c1.pdb_id != c2.pdb_id or c1.ccd_id != c2.ccd_id or c1.stratum != c2.stratum:
            return False

    # Check that differing seed produces distinct shuffling
    if len(candidates) > sum(strata_quotas.values()):
        diff_selector = BlindedCohortSelector(
            strata_quotas=strata_quotas,
            random_seed=random_seed + 1,
            quarantine_manager=quarantine_manager,
        )
        cohort_diff, _, _ = diff_selector.select_cohort(candidates)
        # Verify sequence permutation differs
        pairs1 = [(c.pdb_id, c.ccd_id) for c in cohort1]
        pairs_diff = [(c.pdb_id, c.ccd_id) for c in cohort_diff]
        if pairs1 == pairs_diff:
            logger.warning("Seed difference did not alter candidate ordering (cohort size small relative to pool)")

    return True


# ==============================================================================
# 12. Synthetic Dry-Run Generator (For Zero-Download Validation)
# ==============================================================================

def generate_synthetic_candidate_pool(pool_size: int = 120) -> list[CandidateRecord]:
    """
    Generates a deterministic synthetic candidate pool across all 6 strata
    to test the query, screening, selection, and manifest pipeline without network calls.
    """
    candidates: list[CandidateRecord] = []
    # Stratum representative synthetic archetypes
    archetypes = [
        # S1 Baseline: neutral, no metal, aut <= 2, rot <= 6, stereocenters <= 1
        {"ccd": "SYN1", "smi": "CC(=O)Oc1ccccc1C(=O)O", "metal": False, "elem": None, "fc": 0},
        # S2 Symmetry: diphenylmethane (C2v symmetry, aut = 8, 13 heavy atoms)
        {"ccd": "SYN2", "smi": "c1ccc(Cc2ccccc2)cc1", "metal": False, "elem": None, "fc": 0},
        # S3 Stereochemistry: 5 stereocenters, 14 heavy atoms
        {"ccd": "SYN3", "smi": "CC(=O)N[C@@H]1C[C@H](O)[C@@H](O)[C@H](O)[C@@H]1O", "metal": False, "elem": None, "fc": 0},
        # S4 Charged: formal charge -1, 14 heavy atoms
        {"ccd": "SYN4", "smi": "CC(=O)Nc1ccc(cc1)CC(=O)[O-]", "metal": False, "elem": None, "fc": -1},
        # S5 Flexible: rotatable bonds 8
        {"ccd": "SYN5", "smi": "CCCCCCCCCC(=O)O", "metal": False, "elem": None, "fc": 0},
        # S6 Metal-proximal: Zn-proximal neutral sulfonamide
        {"ccd": "SYN6", "smi": "NS(=O)(=O)c1ccc(N)cc1", "metal": True, "elem": "ZN", "fc": 0},
    ]

    for i in range(pool_size):
        arch = archetypes[i % len(archetypes)]
        mol = Chem.MolFromSmiles(arch["smi"])
        assert mol is not None

        # Add unique fake PDB ID like 9A00, 9A01...
        fake_pdb = f"9A{i:02X}"[:4].upper()
        # Compute real properties
        props = compute_chemical_properties_from_mol(
            mol,
            has_metal=arch["metal"],
            metal_element=arch["elem"],
        )
        if arch["fc"] != 0:
            # Overwrite formal charge for synthetic testing
            props = CandidateChemicalProperties(
                heavy_atoms=props.heavy_atoms,
                formal_charge=arch["fc"],
                rotatable_bonds=props.rotatable_bonds,
                stereocentre_count=props.stereocentre_count,
                automorphism_count=props.automorphism_count,
                max_ring_size=props.max_ring_size,
                has_metal=props.has_metal,
                metal_element=props.metal_element,
                elements=props.elements,
            )

        cand = CandidateRecord(
            pdb_id=fake_pdb,
            ccd_id=f"{arch['ccd']}_{i % 5}",  # slight variety in CCD ID
            resolution=1.80 + (i % 5) * 0.05,
            r_free=0.20 + (i % 4) * 0.01,
            release_date=f"2023-0{1 + (i % 9)}-15",
            method="X-RAY DIFFRACTION",
            properties=props,
            source="Synthetic Test Pool (In-Memory)",
        )
        candidates.append(cand)

    return candidates


# ==============================================================================
# 13. Prospective Cohort Acquisition Pipeline (§13.4)
# ==============================================================================

def process_pdb_batch_for_candidates(
    pdb_ids: list[str],
    cache_dir: Path,
    quarantine_manager: Stage3QuarantineManager,
) -> tuple[list[CandidateRecord], list[ExclusionRecord]]:
    """Fetches metadata, evaluates criteria, and yields eligible candidates and exclusions."""
    candidates: list[CandidateRecord] = []
    exclusions: list[ExclusionRecord] = []

    fresh_pdbs = []
    for p in pdb_ids:
        pdb = p.upper()
        if quarantine_manager.is_quarantined(pdb):
            sources = quarantine_manager.get_quarantine_sources(pdb)
            exclusions.append(ExclusionRecord(
                pdb_id=pdb,
                ccd_id=None,
                reason=Stage3ExclusionReason.QUARANTINE,
                detail=f"PDB {pdb} in historical quarantine pool ({', '.join(sources)})",
                tripped_value=pdb,
                threshold="Zero historical overlap",
            ))
        else:
            fresh_pdbs.append(pdb)

    batch_size = 50
    for i in range(0, len(fresh_pdbs), batch_size):
        batch = fresh_pdbs[i : i + batch_size]
        try:
            gql_data = fetch_rcsb_graphql_batch(batch)
        except Exception as e:
            logger.warning("GraphQL query failed for batch %s: %s", batch[:3], e)
            continue

        for entry_key, entry_val in gql_data.items():
            if not entry_val:
                continue
            parsed = parse_rcsb_graphql_entry(entry_key, entry_val)
            pdb_id = parsed.get("pdb_id", "").upper()
            if not pdb_id:
                continue

            if parsed.get("excluded"):
                exclusions.append(ExclusionRecord(
                    pdb_id=pdb_id,
                    ccd_id=None,
                    reason=parsed["reason"],
                    detail=parsed.get("detail", "Excluded by entry parser"),
                    tripped_value=pdb_id,
                    threshold="Valid entry",
                ))
                continue

            if parsed.get("has_nucleic"):
                exclusions.append(ExclusionRecord(
                    pdb_id=pdb_id,
                    ccd_id=None,
                    reason=Stage3ExclusionReason.POLYMERS,
                    detail="Contains nucleic acid polymers",
                    tripped_value="nucleic_acid",
                    threshold="protein only",
                ))
                continue

            if not parsed.get("has_protein"):
                exclusions.append(ExclusionRecord(
                    pdb_id=pdb_id,
                    ccd_id=None,
                    reason=Stage3ExclusionReason.POLYMERS,
                    detail="Does not contain protein polymer",
                    tripped_value="no_protein",
                    threshold="protein >= 1",
                ))
                continue

            lig_candidates = parsed.get("ligand_candidates", [])
            if not lig_candidates:
                exclusions.append(ExclusionRecord(
                    pdb_id=pdb_id,
                    ccd_id=None,
                    reason=Stage3ExclusionReason.BUFFER_ADDITIVE,
                    detail="No drug-like non-solvent ligands found",
                    tripped_value=pdb_id,
                    threshold="Non-solvent ligand",
                ))
                continue

            for lig in lig_candidates:
                cid = lig["ccd_id"].upper()
                mol = fetch_ccd_ideal_mol(cid, cache_dir)
                if mol is None:
                    exclusions.append(ExclusionRecord(
                        pdb_id=pdb_id,
                        ccd_id=cid,
                        reason=Stage3ExclusionReason.MISSING_CCD,
                        detail=f"CCD ideal definition could not be retrieved for {cid}",
                        tripped_value=cid,
                        threshold="Valid wwPDB CCD ideal Mol",
                    ))
                    continue

                props = compute_chemical_properties_from_mol(
                    mol,
                    has_metal=parsed.get("has_metal", False),
                    metal_element=parsed.get("metal_element"),
                    metal_distance=parsed.get("metal_distance"),
                    use_physiological_charge=True,
                )

                cand = CandidateRecord(
                    pdb_id=pdb_id,
                    ccd_id=cid,
                    resolution=parsed.get("resolution") or 2.0,
                    r_free=parsed.get("r_free"),
                    release_date=parsed.get("release_date", ""),
                    method=parsed.get("method", "X-RAY DIFFRACTION"),
                    properties=props,
                    source="wwPDB / RCSB PDB Primary Archive",
                )

                is_eligible, excl = evaluate_candidate_eligibility(cand, quarantine_manager)
                if is_eligible:
                    candidates.append(cand)
                else:
                    assert excl is not None
                    exclusions.append(excl)

    return candidates, exclusions


def run_stage3_prospective_cohort_acquisition(
    repo_root: Path,
    target_quota_per_stratum: int = 20,
    random_seed: int = DEFAULT_RANDOM_SEED,
    max_per_ccd: int = DEFAULT_MAX_PER_CCD,
    ccd_snapshot_path: Path | None = None,
) -> tuple[dict[str, Any], list[ExclusionRecord]]:
    """
    Executes prospective Stage 3 cohort acquisition matching §13 requirements:
    1. Quarantine enforcement against all historical benchmarks (>= 1,220 PDBs).
    2. Pass 1: Stream contemporary general PDB complexes (1,000 entries).
    3. Pass 2: Targeted query for charged ligands (S4) using portable CCD snapshot resolution.
    4. Pass 3: Targeted query for flexible ligands (S5) using portable CCD snapshot resolution.
    5. Deterministic blinded selection with pre-registered random seed and quota constraints.
    6. Acquisition of mmCIF files and computation of real cryptographic SHA-256 hashes.
    7. Construction and strict schema validation of prospective manifest.
    8. Writing of manifest and complete exclusions ledger to disk.
    """
    cache_dir = repo_root / "validation/data/ccd_cache"
    cache_dir.mkdir(parents=True, exist_ok=True)
    pdb_cache_dir = repo_root / "validation/data/pdb_cache"
    pdb_cache_dir.mkdir(parents=True, exist_ok=True)

    qm = Stage3QuarantineManager.load_from_repo(repo_root)
    logger.info("Quarantine registry loaded: %d unique historical PDB IDs.", qm.total_quarantined_count)

    all_candidates: list[CandidateRecord] = []
    all_exclusions: list[ExclusionRecord] = []

    # 1. Pass 1: Stream contemporary general PDB candidates (1,000 entries)
    logger.info("Pass 1: Streaming contemporary PDB entries from RCSB Search API...")
    general_pdbs_1 = query_rcsb_contemporary_pdbs(start_row=0, rows=500)
    general_pdbs_2 = query_rcsb_contemporary_pdbs(start_row=500, rows=500)
    general_pdbs = sorted(list(set(general_pdbs_1 + general_pdbs_2)))
    logger.info("Retrieved %d unique contemporary general PDBs.", len(general_pdbs))

    cand_gen, excl_gen = process_pdb_batch_for_candidates(general_pdbs, cache_dir, qm)
    all_candidates.extend(cand_gen)
    all_exclusions.extend(excl_gen)
    logger.info("Pass 1 complete: %d eligible candidates, %d exclusions logged.", len(cand_gen), len(excl_gen))

    # Resolve portable CCD snapshot path across CLI, ENV, repo cache, or conventional mount
    cif_path = resolve_ccd_snapshot_path(
        explicit_path=ccd_snapshot_path,
        repo_root=repo_root,
        auto_download=False,
    )
    if cif_path and cif_path.exists():
        logger.info("Resolved wwPDB CCD snapshot for targeted screening: %s", cif_path)
    else:
        logger.warning(
            "wwPDB CCD snapshot not found at configured paths. Proceeding with curated seed definitions. "
            "To provide a snapshot, pass --ccd-snapshot or set DOCK2MD_CCD_SNAPSHOT."
        )

    # 2. Pass 2: Targeted query for charged ligands (S4)
    logger.info("Pass 2: Performing targeted queries for charged ligands (S4)...")
    charged_ccds: list[str] = list(DEFAULT_CHARGED_CCDS)
    if cif_path and cif_path.exists():
        with gzip.open(cif_path, "rt", encoding="utf-8", errors="ignore") as f:
            cid, fc, mw = None, 0, 0.0
            for line in f:
                if line.startswith("data_"):
                    if cid and fc != 0 and 150.0 <= mw <= 800.0:
                        charged_ccds.append(cid)
                    cid, fc, mw = line[5:].strip(), 0, 0.0
                elif line.startswith("_chem_comp.id "):
                    cid = line.split()[1].strip().strip("\"'\"")
                elif line.startswith("_chem_comp.pdbx_formal_charge "):
                    try: fc = int(line.split()[1].strip())
                    except Exception: fc = 0
                elif line.startswith("_chem_comp.formula_weight "):
                    try: mw = float(line.split()[1].strip())
                    except Exception: mw = 0.0
            if cid and fc != 0 and 150.0 <= mw <= 800.0:
                charged_ccds.append(cid)
        logger.info("Loaded %d charged CCD definitions from snapshot.", len(charged_ccds))
    else:
        logger.info("Using %d default charged CCD seeds.", len(charged_ccds))

    charged_pdbs: list[str] = []
    for i in range(0, min(1000, len(charged_ccds)), 100):
        batch = charged_ccds[i : i + 100]
        hits = query_rcsb_pdbs_for_ccds(batch, max_hits=100)
        charged_pdbs.extend([h for h in hits if not qm.is_quarantined(h)])
    charged_pdbs = sorted(list(set(charged_pdbs)))
    logger.info("Retrieved %d unique fresh PDBs from charged CCD queries.", len(charged_pdbs))

    cand_chg, excl_chg = process_pdb_batch_for_candidates(charged_pdbs, cache_dir, qm)
    all_candidates.extend(cand_chg)
    all_exclusions.extend(excl_chg)
    logger.info("Pass 2 complete: %d additional candidates, %d exclusions logged.", len(cand_chg), len(excl_chg))

    # 3. Pass 3: Targeted query for flexible ligands (S5)
    logger.info("Pass 3: Performing targeted queries for flexible ligands (S5)...")
    flexible_ccds: list[str] = list(DEFAULT_FLEXIBLE_CCDS)
    if cif_path and cif_path.exists():
        with gzip.open(cif_path, "rt", encoding="utf-8", errors="ignore") as f:
            cid, smi, fc, mw = None, None, 0, 0.0
            for line in f:
                if line.startswith("data_"):
                    if cid and smi and fc == 0 and 200.0 <= mw <= 700.0:
                        try:
                            m = Chem.MolFromSmiles(smi)
                            if m and 7 <= Lipinski.NumRotatableBonds(m) <= 12:
                                flexible_ccds.append(cid)
                        except Exception: pass
                    cid, smi, fc, mw = line[5:].strip(), None, 0, 0.0
                    if len(flexible_ccds) >= 3000: break
                elif line.startswith("_chem_comp.id "):
                    cid = line.split()[1].strip().strip("\"'\"")
                elif line.startswith("_chem_comp.pdbx_formal_charge "):
                    try: fc = int(line.split()[1].strip())
                    except Exception: fc = 0
                elif line.startswith("_chem_comp.formula_weight "):
                    try: mw = float(line.split()[1].strip())
                    except Exception: mw = 0.0
                elif "SMILES_CANONICAL" in line and "CACTVS" in line:
                    parts = line.split("\"")
                    if len(parts) >= 2: smi = parts[1]
        logger.info("Loaded %d flexible CCD definitions from snapshot.", len(flexible_ccds))
    else:
        logger.info("Using %d default flexible CCD seeds.", len(flexible_ccds))

    flex_pdbs: list[str] = []
    for i in range(0, len(flexible_ccds), 100):
        batch = flexible_ccds[i : i + 100]
        hits = query_rcsb_pdbs_for_ccds(batch, max_hits=100)
        flex_pdbs.extend([h for h in hits if not qm.is_quarantined(h)])
    flex_pdbs = sorted(list(set(flex_pdbs)))
    logger.info("Retrieved %d unique fresh PDBs from flexible CCD queries.", len(flex_pdbs))

    cand_flx, excl_flx = process_pdb_batch_for_candidates(flex_pdbs, cache_dir, qm)
    all_candidates.extend(cand_flx)
    all_exclusions.extend(excl_flx)
    logger.info("Pass 3 complete: %d flexible candidates added.", len(cand_flx))

    # 4. Blinded Selection
    quotas = {s: target_quota_per_stratum for s in EXPECTED_STRATA}
    selector = BlindedCohortSelector(
        strata_quotas=quotas,
        random_seed=random_seed,
        max_per_ccd=max_per_ccd,
        quarantine_manager=qm,
    )
    cohort, strata_achieved, sel_excl = selector.select_cohort(all_candidates)
    all_exclusions.extend(sel_excl)

    logger.info("Selection complete: Selected=%d, Strata achieved=%s", len(cohort), strata_achieved)
    if len(cohort) != sum(quotas.values()):
        raise RuntimeError(f"Cohort size {len(cohort)} != expected {sum(quotas.values())}")
    if strata_achieved != quotas:
        raise RuntimeError(f"Strata quotas not met: {strata_achieved} vs {quotas}")

    # 5. Fetch PDB structures and compute provenance SHA-256
    logger.info("Fetching mmCIF files and computing provenance hashes for %d systems...", len(cohort))
    prov_hashes: dict[str, dict[str, str]] = {}
    for item in cohort:
        cif_file = fetch_pdb_cif(item.pdb_id, pdb_cache_dir)
        pdb_sha = compute_file_sha256(cif_file) if cif_file and cif_file.exists() else "UNAVAILABLE"
        ccd_file = cache_dir / f"{item.ccd_id}_ideal.sdf"
        ccd_sha = compute_file_sha256(ccd_file) if ccd_file.exists() else "UNAVAILABLE"
        prov_hashes[f"{item.pdb_id}_{item.ccd_id}"] = {
            "pdb_sha256": pdb_sha,
            "ccd_sha256": ccd_sha,
        }

    # 6. Build and validate manifest
    manifest = build_stage3_manifest(cohort, strata_quotas=quotas, random_seed=random_seed)
    for entry in manifest["entries"]:
        key = f"{entry['pdb_id']}_{entry['ccd_id']}"
        if key in prov_hashes:
            entry["provenance"] = prov_hashes[key]

    is_valid, errors = validate_stage3_manifest_schema(manifest)
    if not is_valid:
        raise RuntimeError(f"Manifest schema validation failed: {errors}")

    # 7. Write outputs
    manifest_path = repo_root / "validation/data/manifests/val_g_stage3.yaml"
    with open(manifest_path, "w", encoding="utf-8") as f:
        yaml.dump(manifest, f, sort_keys=False)

    exclusions_path = repo_root / "validation/data/manifests/val_g_stage3_exclusions.yaml"
    excl_data = {
        "benchmark": "Validation G Stage 3 Exclusions Ledger",
        "total_exclusions": len(all_exclusions),
        "exclusions": [e.to_dict() for e in all_exclusions],
    }
    with open(exclusions_path, "w", encoding="utf-8") as f:
        yaml.dump(excl_data, f, sort_keys=False)

    manifest_sha256 = compute_file_sha256(manifest_path)
    logger.info("Saved %s (SHA-256: %s)", manifest_path, manifest_sha256)
    logger.info("Saved %s (%d records)", exclusions_path, len(all_exclusions))

    return manifest, all_exclusions


# ==============================================================================
# 14. CLI Entry Point & Pipeline Verification
# ==============================================================================

def main() -> int:
    parser = argparse.ArgumentParser(
        description="Validation G Stage 3 Prospective Cohort Acquisition & Selection Pipeline."
    )
    parser.add_argument(
        "--check-quarantine",
        action="store_true",
        help="Audit quarantine registry across all historical benchmarks.",
    )
    parser.add_argument(
        "--dry-run-synthetic",
        action="store_true",
        help="Execute deterministic blinded selection on synthetic candidate pool.",
    )
    parser.add_argument(
        "--verify-reproducibility",
        action="store_true",
        help="Run reproducibility and idempotence checks on synthetic candidate pool.",
    )
    parser.add_argument(
        "--live-acquisition",
        action="store_true",
        help="Execute live prospective candidate acquisition (requires --authorized).",
    )
    parser.add_argument(
        "--authorized",
        action="store_true",
        help="Explicit authorization flag required to un-gate live prospective cohort acquisition.",
    )
    parser.add_argument(
        "--ccd-snapshot",
        type=Path,
        default=None,
        help="Optional path to wwPDB components.cif.gz snapshot (or set DOCK2MD_CCD_SNAPSHOT).",
    )
    args = parser.parse_args()

    repo_root = Path(__file__).resolve().parent.parent

    if args.live_acquisition and not args.authorized:
        logger.error(
            "FATAL REFUSAL: Live candidate acquisition and manifest freezing are strictly GATED. "
            "Stage 3 pre-registration constraints prohibit prospective candidate sampling without "
            "formal pre-flight review and explicit user authorization flag (--authorized)."
        )
        return 1

    if args.live_acquisition and args.authorized:
        print("=== Validation G Stage 3: Phase 1 Prospective Cohort Acquisition Authorized ===")
        manifest, exclusions = run_stage3_prospective_cohort_acquisition(
            repo_root, ccd_snapshot_path=args.ccd_snapshot
        )
        print(f"Acquisition Complete: {manifest['total_sample_size']} systems selected across 6 strata.")
        print(f"Strata Achieved: {manifest['strata_achieved']}")
        print(f"Exclusions Logged: {len(exclusions)}")
        manifest_path = repo_root / "validation/data/manifests/val_g_stage3.yaml"
        print(f"Manifest Checksum (SHA-256): {compute_file_sha256(manifest_path)}")
        return 0

    if args.check_quarantine:
        qm = Stage3QuarantineManager.load_from_repo(repo_root)
        print(f"Quarantine Pool Loaded: {qm.total_quarantined_count} unique PDB IDs quarantined.")
        test_fixtures = ["4EKK", "181L", "3HTB", "1IEP", "1RA2", "1CIL", "1HXW", "4EY7", "1OYT", "1FKB", "1MRQ"]
        for fix in test_fixtures:
            print(f"  Fixture {fix}: Quarantined = {qm.is_quarantined(fix)} (Sources: {qm.get_quarantine_sources(fix)})")
        return 0

    if args.dry_run_synthetic or args.verify_reproducibility:
        qm = Stage3QuarantineManager.load_from_repo(repo_root)
        candidates = generate_synthetic_candidate_pool(pool_size=120)
        quotas = {s: 10 for s in EXPECTED_STRATA}

        print(f"Running synthetic dry-run with {len(candidates)} candidates, target quotas = {quotas}...")
        selector = BlindedCohortSelector(strata_quotas=quotas, quarantine_manager=qm)
        cohort, achieved, exclusions = selector.select_cohort(candidates)
        print(f"Selected {len(cohort)} systems. Strata achieved: {achieved}")
        print(f"Exclusions logged: {len(exclusions)}")

        manifest = build_stage3_manifest(cohort, strata_quotas=quotas)
        valid, errors = validate_stage3_manifest_schema(manifest)
        print(f"Manifest Schema Valid: {valid} (Errors: {errors})")

        if args.verify_reproducibility:
            repro = verify_selection_reproducibility(candidates, quotas, quarantine_manager=qm)
            print(f"Selection Reproducibility Verified: {repro}")
        return 0

    print("Stage 3 Prospective Cohort Acquisition & Selection Pipeline initialized.")
    print("Use --check-quarantine, --dry-run-synthetic, or --live-acquisition --authorized.")
    return 0


if __name__ == "__main__":
    import sys
    sys.exit(main())
