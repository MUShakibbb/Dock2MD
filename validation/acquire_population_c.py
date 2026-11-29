"""Validation F Population C: acquisition, filtering, parity screen and seeded draw.

Population C is a fresh, frozen cohort of post-fix deposits (released in
``[since, until)``) for a single unblinded pass of the shipped CLI. It has no
strata quotas and no Tanimoto filter; the draw is a plain seeded random sample
from the TIER_CONSISTENT pool (primary) plus every REF_DISCREPANCY candidate
up to ``--n-secondary`` (secondary).

    PYTHONPATH=<tree>/src python validation/acquire_population_c.py \
        --until 2026-10-31 --seed 20261031 [--limit 300]

Heavy caches live under ``$DOCK2MD_DATA_ROOT/benchmark_data/validation_f_c/``
(never inside the repository). The RCSB Search API rule that matters here:
``request_options`` may hold EITHER ``paginate`` OR ``return_counts``, never
both; this script only pages (``paginate``).

Helpers copied from Population B (not imported, to keep that frozen script
untouched), with their source named at each site:
  * ligand gate and EXCLUDED_CCDS: validation/acquire_and_screen_population_b.py
  * ``check_tier_parity``: imported lazily from the same file, with its cache
    directory globals re-pointed at this script's cache dir.
"""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import os
import re
import subprocess
import sys
import time
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Any, Callable, Iterable

import numpy as np
import yaml

REPO_ROOT = Path(__file__).resolve().parent.parent
MANIFEST_DIR = REPO_ROOT / "validation" / "data" / "manifests"
DEFAULT_OUT_MANIFEST = MANIFEST_DIR / "validation_f_population_c_manifest.yaml"
CORPUS_YAML = REPO_ROOT / "validation" / "corpus.yaml"

DATA_ROOT = Path(os.environ.get("DOCK2MD_DATA_ROOT", "/mnt/d/Research_works/Dock2MD"))
DEFAULT_CACHE_DIR = DATA_ROOT / "benchmark_data" / "validation_f_c"
POP_B_RAW_ENTRIES = DATA_ROOT / "benchmark_data" / "validation_f" / "population_b_raw_entries.json"
POP_B_CHEM_COMPS = DATA_ROOT / "benchmark_data" / "validation_f" / "population_b_chem_comps.json"

POST_FIX_DATE = "2026-09-25"
MW_MIN, MW_MAX = 150.0, 1000.0
RESOLUTION_MAX = 2.5

# Copied from validation/acquire_and_screen_population_b.py (EXCLUDED_CCDS).
EXCLUDED_CCDS = {
    "GOL", "EDO", "DMS", "SO4", "PO4", "ACT", "PEG", "MPD", "NAG", "CIT",
    "FMT", "TRS", "BOG", "MES", "HEPES", "EPE", "PGE", "PG4", "1PE", "2PE",
    "BTB", "FAD", "NAD", "NAP", "NDP", "HEM", "DTT", "BME", "PO3", "CL",
    "NA", "MG", "CA", "ZN", "MN", "K", "FE", "CU", "NI", "CO", "CD", "HG",
}

PDB_ID_RE = re.compile(r"[0-9][A-Za-z0-9]{3}")
SYSTEM_ID_RE = re.compile(r"([0-9][A-Za-z0-9]{3})_([A-Za-z0-9]{1,5})")
CCD_KEYS = {"ccd_id", "ccd", "ligand_ccd", "ligand_id"}


# --------------------------------------------------------------------------
# RCSB Search API
# --------------------------------------------------------------------------

def _terminal(attribute: str, operator: str, value: Any) -> dict:
    return {"type": "terminal", "service": "text",
            "parameters": {"attribute": attribute, "operator": operator, "value": value}}


def build_search_query(since: str, until: str, start: int, rows: int) -> dict:
    """Search API v2 query for the candidate entry ids; ``until`` is exclusive.

    Paging uses ``paginate`` only: the API rejects ``paginate`` together with
    ``return_counts`` in the same ``request_options``.
    """
    return {
        "query": {
            "type": "group", "logical_operator": "and",
            "nodes": [
                _terminal("exptl.method", "exact_match", "X-RAY DIFFRACTION"),
                _terminal("rcsb_entry_info.resolution_combined", "less_or_equal", RESOLUTION_MAX),
                _terminal("rcsb_entry_info.polymer_entity_count_protein", "greater_or_equal", 1),
                _terminal("rcsb_entry_info.polymer_entity_count_nucleic_acid", "equals", 0),
                _terminal("rcsb_entry_info.nonpolymer_entity_count", "greater_or_equal", 1),
                _terminal("rcsb_accession_info.initial_release_date", "greater_or_equal",
                          f"{since}T00:00:00Z"),
                _terminal("rcsb_accession_info.initial_release_date", "less",
                          f"{until}T00:00:00Z"),
            ],
        },
        "return_type": "entry",
        "request_options": {"paginate": {"start": start, "rows": rows}},
    }


def check_request_options(query: dict) -> None:
    ro = query.get("request_options", {})
    if "paginate" in ro and "return_counts" in ro:
        raise ValueError("request_options may contain paginate OR return_counts, not both")


def in_window(release_date: str | None, since: str, until: str) -> bool:
    """True when the date part of ``release_date`` is in ``[since, until)``."""
    if not release_date:
        return False
    return since <= release_date[:10] < until


def _http_json(url: str, data: bytes | None = None, retries: int = 4) -> Any:
    headers = {"User-Agent": "Dock2MD-Benchmark/1.0"}
    if data is not None:
        headers["Content-Type"] = "application/json"
    last: Exception | None = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, data=data, headers=headers)
            with urllib.request.urlopen(req, timeout=60) as resp:
                body = resp.read().decode("utf-8")
                return json.loads(body) if body.strip() else {}
        except Exception as exc:  # noqa: BLE001 - retried then re-raised
            last = exc
            time.sleep(2 ** attempt)
    raise RuntimeError(f"request failed after {retries} attempts: {url[:120]}: {last}")


def search_entry_ids(since: str, until: str, limit: int | None = None, rows: int = 1000,
                     http: Callable[..., Any] = _http_json) -> list[str]:
    ids: list[str] = []
    start = 0
    while True:
        q = build_search_query(since, until, start, rows)
        check_request_options(q)
        url = "https://search.rcsb.org/rcsbsearch/v2/query?json=" + urllib.parse.quote(json.dumps(q))
        res = http(url)
        hits = [h["identifier"].upper() for h in (res or {}).get("result_set", [])]
        ids.extend(hits)
        if len(hits) < rows or (limit is not None and len(ids) >= limit):
            break
        start += rows
    ids = sorted(set(ids))
    return ids[:limit] if limit is not None else ids


# --------------------------------------------------------------------------
# GraphQL
# --------------------------------------------------------------------------

def build_entry_query(pdb_ids: list[str]) -> str:
    parts = []
    for pdb in pdb_ids:
        pid = pdb.upper()
        parts.append(f"""
  e_{pid}: entry(entry_id: "{pid}") {{
    rcsb_id
    rcsb_entry_info {{ resolution_combined }}
    rcsb_accession_info {{ initial_release_date }}
    polymer_entities {{
      rcsb_polymer_entity_container_identifiers {{ uniprot_ids }}
    }}
    nonpolymer_entities {{
      nonpolymer_comp {{ chem_comp {{ id formula_weight }} }}
    }}
  }}""")
    return "query {\n" + "\n".join(parts) + "\n}"


def build_chem_comp_query(ccd_ids: list[str]) -> str:
    ids = ", ".join(f'"{c}"' for c in ccd_ids)
    return ("query { chem_comps(comp_ids: [" + ids + "]) { chem_comp { id formula_weight } "
            "rcsb_chem_comp_descriptor { SMILES_stereo InChIKey } } }")


def _gql(query: str, http: Callable[..., Any]) -> dict:
    res = http("https://data.rcsb.org/graphql", data=json.dumps({"query": query}).encode())
    return (res or {}).get("data") or {}


def fetch_entries(pdb_ids: list[str], cache_file: Path, batch: int = 50,
                  http: Callable[..., Any] = _http_json) -> dict[str, dict]:
    cache: dict[str, dict] = json.loads(cache_file.read_text()) if cache_file.exists() else {}
    todo = [p for p in pdb_ids if p not in cache]
    for i in range(0, len(todo), batch):
        chunk = todo[i:i + batch]
        data = _gql(build_entry_query(chunk), http)
        for p in chunk:
            cache[p] = data.get(f"e_{p}") or {}
        _atomic_write_json(cache_file, cache)
    return {p: cache.get(p, {}) for p in pdb_ids}


def fetch_chem_comps(ccd_ids: Iterable[str], cache_file: Path, batch: int = 100,
                     http: Callable[..., Any] = _http_json) -> dict[str, dict]:
    cache: dict[str, dict] = json.loads(cache_file.read_text()) if cache_file.exists() else {}
    todo = sorted({c for c in ccd_ids if c not in cache})
    for i in range(0, len(todo), batch):
        chunk = todo[i:i + batch]
        data = _gql(build_chem_comp_query(chunk), http)
        got = {}
        for cc in data.get("chem_comps") or []:
            if not cc:
                continue
            cid = (cc.get("chem_comp") or {}).get("id")
            desc = cc.get("rcsb_chem_comp_descriptor") or {}
            if cid:
                got[cid] = {"formula_weight": (cc.get("chem_comp") or {}).get("formula_weight"),
                            "InChIKey": desc.get("InChIKey"),
                            "SMILES_stereo": desc.get("SMILES_stereo")}
        for c in chunk:
            cache[c] = got.get(c, {})
        _atomic_write_json(cache_file, cache)
    return {c: cache.get(c, {}) for c in ccd_ids}


def _atomic_write_json(path: Path, obj: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + f".tmp{os.getpid()}")
    tmp.write_text(json.dumps(obj, sort_keys=True))
    os.replace(tmp, path)


# --------------------------------------------------------------------------
# Exclusion sets
# --------------------------------------------------------------------------

def _walk(node: Any, pdbs: set, ccds: set, ikeys: set) -> None:
    if isinstance(node, dict):
        for k, v in node.items():
            if isinstance(k, str) and PDB_ID_RE.fullmatch(k) and re.search(r"[A-Za-z]", k):
                pdbs.add(k.upper())
            if k in CCD_KEYS and isinstance(v, str):
                ccds.add(v.upper())
            if str(k).lower() in ("inchikey", "inchi_key") and isinstance(v, str) and len(v) >= 14:
                ikeys.add(v[:14].upper())
            _walk(v, pdbs, ccds, ikeys)
    elif isinstance(node, (list, tuple)):
        for v in node:
            _walk(v, pdbs, ccds, ikeys)
    elif isinstance(node, str):
        s = node.strip()
        m = SYSTEM_ID_RE.fullmatch(s)
        if m:
            pdbs.add(m.group(1).upper())
            ccds.add(m.group(2).upper())
        elif PDB_ID_RE.fullmatch(s) and re.search(r"[A-Za-z]", s):
            pdbs.add(s.upper())


def collect_exclusions(manifest_dir: Path = MANIFEST_DIR, corpus: Path | None = CORPUS_YAML,
                       skip: Iterable[Path] = ()) -> tuple[set[str], set[str], set[str]]:
    """PDB ids, CCD ids and InChIKey first blocks seen in every manifest and the corpus.

    Deliberately over-inclusive for PDB ids (any 4-character id-shaped string with
    a letter, in any yaml/json value or key): excluding too much is the safe
    direction for an independence guarantee. ``skip`` names files to ignore
    (Population C's own output manifest).
    """
    skip_resolved = {Path(p).resolve() for p in skip}
    pdbs: set[str] = set()
    ccds: set[str] = set()
    ikeys: set[str] = set()
    files = sorted(p for p in Path(manifest_dir).rglob("*") if p.suffix in (".yaml", ".yml", ".json"))
    if corpus is not None and Path(corpus).exists():
        files.append(Path(corpus))
    for f in files:
        if f.resolve() in skip_resolved:
            continue
        try:
            doc = json.loads(f.read_text()) if f.suffix == ".json" else yaml.safe_load(f.read_text())
        except Exception as exc:  # noqa: BLE001
            raise RuntimeError(f"cannot parse exclusion source {f}: {exc}") from exc
        _walk(doc, pdbs, ccds, ikeys)
    return pdbs, ccds, ikeys


# --------------------------------------------------------------------------
# Filters
# --------------------------------------------------------------------------

def ligand_gate(entries: dict[str, dict]) -> list[dict]:
    """Largest-MW eligible nonpolymer per entry (Population B's gate; see
    acquire_and_screen_population_b.py main(), step 3)."""
    out = []
    for pid in sorted(entries):
        ent = entries[pid]
        if not ent:
            continue
        cands = []
        for npe in ent.get("nonpolymer_entities") or []:
            comp = (npe.get("nonpolymer_comp") or {}).get("chem_comp") or {}
            cid = (comp.get("id") or "").upper()
            fw = comp.get("formula_weight") or 0.0
            if cid and cid not in EXCLUDED_CCDS and MW_MIN <= fw <= MW_MAX:
                cands.append((cid, fw))
        if not cands:
            continue
        cands.sort(key=lambda x: (-x[1], x[0]))
        cid, fw = cands[0]
        uids: list[str] = []
        for pe in ent.get("polymer_entities") or []:
            uids.extend((pe.get("rcsb_polymer_entity_container_identifiers") or {}).get("uniprot_ids") or [])
        res = (ent.get("rcsb_entry_info") or {}).get("resolution_combined")
        res = res[0] if isinstance(res, list) and res else res
        if res is None or res > RESOLUTION_MAX:
            continue
        out.append({
            "pdb_id": pid.upper(), "ccd_id": cid, "formula_weight": fw,
            "uniprot_id": uids[0] if uids else f"TARGET_UNKNOWN_{pid.upper()}",
            "resolution": res,
            "release_date": ((ent.get("rcsb_accession_info") or {}).get("initial_release_date") or "")[:10],
        })
    return out


def level1(cands: list[dict], excluded_pdbs: set[str]) -> list[dict]:
    return [c for c in cands if c["pdb_id"].upper() not in excluded_pdbs]


def level2(cands: list[dict], excluded_ccds: set[str], excluded_ikeys: set[str],
           chem: dict[str, dict]) -> list[dict]:
    out = []
    for c in cands:
        if c["ccd_id"] in excluded_ccds:
            continue
        info = chem.get(c["ccd_id"]) or {}
        ik = info.get("InChIKey")
        if not info.get("SMILES_stereo") or not ik:
            continue  # cannot establish InChIKey independence
        if ik[:14].upper() in excluded_ikeys:
            continue
        out.append({**c, "inchikey": ik, "smiles": info["SMILES_stereo"]})
    return out


def level3(cands: list[dict]) -> list[dict]:
    """One entry per UniProt id: earliest release date, tie-break PDB id."""
    best: dict[str, dict] = {}
    for c in sorted(cands, key=lambda c: (c["release_date"], c["pdb_id"])):
        u = c["uniprot_id"]
        if u.startswith("TARGET_UNKNOWN_"):
            best[u] = c
        elif u not in best:
            best[u] = c
    return sorted(best.values(), key=lambda c: c["pdb_id"])


# --------------------------------------------------------------------------
# Parity and selection
# --------------------------------------------------------------------------

def _download(url: str, dest: Path, *, check: Callable[[bytes], bool], attempts: int = 6,
              timeout: float = 90.0, sleep: Callable[[float], None] = time.sleep,
              opener: Callable[..., Any] | None = None) -> str:
    """Fetch ``url`` to ``dest`` with retries; return ok | cached | FETCH_FAILED.

    The Population B helpers used by the parity screen give up after one 15-20 s
    attempt and report a transient network failure as PARSE_ERROR, which this
    cohort would then count as a chemistry-unevaluable deposit (DD-448). Fetching
    here first, with backoff, leaves the screen to read the cache.
    """
    if dest.exists() and dest.stat().st_size >= 50:
        return "cached"
    opener = opener or urllib.request.urlopen
    tmp = dest.with_name(dest.name + f".tmp.{os.getpid()}")
    for k in range(attempts):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            with opener(req, timeout=timeout) as resp:
                data = resp.read()
            if len(data) >= 50 and check(data):
                tmp.write_bytes(data)
                os.replace(tmp, dest)
                return "ok"
        except Exception:  # noqa: BLE001 - any transport failure is retried
            pass
        sleep(min(60.0, 2.0 ** (k + 1)))
    if tmp.exists():
        tmp.unlink()
    return "FETCH_FAILED"


def prefetch(cands: list[dict], cache_dir: Path, workers: int, **kw: Any) -> dict[str, str]:
    """Download every candidate's CIF and CCD ideal SDF into the caches the parity screen reads."""
    (cache_dir / "ccd" / "cache").mkdir(parents=True, exist_ok=True)
    (cache_dir / "cif_cache").mkdir(parents=True, exist_ok=True)
    jobs: dict[str, tuple[str, Path, Callable[[bytes], bool]]] = {}
    for c in cands:
        jobs[f"cif:{c['pdb_id']}"] = (f"https://files.rcsb.org/download/{c['pdb_id']}.cif.gz",
                                      cache_dir / "cif_cache" / f"{c['pdb_id']}.cif.gz",
                                      lambda b: b[:2] == b"\x1f\x8b")
        jobs[f"ccd:{c['ccd_id']}"] = (f"https://files.rcsb.org/ligands/download/{c['ccd_id']}_ideal.sdf",
                                      cache_dir / "ccd" / "cache" / f"{c['ccd_id']}_ideal.sdf",
                                      lambda b: b"M  END" in b)

    def one(item: tuple[str, tuple[str, Path, Callable[[bytes], bool]]]) -> tuple[str, str]:
        key, (url, dest, check) = item
        return key, _download(url, dest, check=check, **kw)

    with ThreadPoolExecutor(max_workers=max(1, workers)) as ex:
        return dict(ex.map(one, sorted(jobs.items())))


def run_parity(cands: list[dict], cache_dir: Path, workers: int,
               parity_fn: Callable[[str, str], tuple[str, dict | None]] | None = None) -> list[dict]:
    if parity_fn is None:
        # Lazy import: the module creates cache dirs under DATA_ROOT at import
        # time. Its fetch helpers read these module globals at call time, so
        # re-pointing them sends the caches to this cohort's directory.
        sys.path.insert(0, str(REPO_ROOT))
        import validation.acquire_and_screen_population_b as popb
        popb.CCD_CACHE_DIR = cache_dir / "ccd" / "cache"
        popb.CIF_CACHE_DIR = cache_dir / "cif_cache"
        popb.CCD_CACHE_DIR.mkdir(parents=True, exist_ok=True)
        popb.CIF_CACHE_DIR.mkdir(parents=True, exist_ok=True)
        parity_fn = popb.check_tier_parity

    def one(c: dict) -> dict:
        try:
            status, detail = parity_fn(c["pdb_id"], c["ccd_id"])
        except Exception as exc:  # noqa: BLE001
            status, detail = "PARSE_ERROR", {"reason": f"EXCEPTION: {type(exc).__name__}: {exc}"}
        return {**c, "parity": status, "parity_detail": detail}

    with ThreadPoolExecutor(max_workers=max(1, workers)) as ex:
        return list(ex.map(one, cands))


def select_population(screened: list[dict], seed: int, n_primary: int, n_secondary: int
                      ) -> tuple[list[dict], dict]:
    """Seeded draw. Pools are sorted by pdb_id first so the draw is reproducible."""
    consistent = sorted((c for c in screened if c["parity"] == "TIER_CONSISTENT"), key=lambda c: c["pdb_id"])
    discrepant = sorted((c for c in screened if c["parity"] == "REF_DISCREPANCY"), key=lambda c: c["pdb_id"])
    unevaluable = sorted((c for c in screened if c["parity"] == "PARSE_ERROR"), key=lambda c: c["pdb_id"])
    rng = np.random.default_rng(seed)

    def draw(pool: list[dict], n: int) -> list[dict]:
        if len(pool) <= n:
            return list(pool)
        idx = sorted(rng.choice(len(pool), size=n, replace=False).tolist())
        return [pool[i] for i in idx]

    primary = draw(consistent, n_primary)
    secondary = draw(discrepant, n_secondary)
    entries = []
    for stratum, group in (("consistent", primary), ("discrepant", secondary)):
        for c in group:
            entries.append({
                "pdb_id": c["pdb_id"], "ccd_id": c["ccd_id"], "stratum": stratum,
                "release_date": c["release_date"],
                "post_fix": c["release_date"] >= POST_FIX_DATE,
                "resolution": c["resolution"], "uniprot_id": c["uniprot_id"],
                "inchikey": c["inchikey"], "smiles": c["smiles"],
                "formula_weight": c["formula_weight"],
            })
    entries.sort(key=lambda e: e["pdb_id"])
    pools = {
        "eligible_consistent_pool": len(consistent),
        "eligible_discrepant_pool": len(discrepant),
        "unevaluable_pool": len(unevaluable),
        "unevaluable": [{"pdb_id": c["pdb_id"], "ccd_id": c["ccd_id"],
                         "reason": (c.get("parity_detail") or {}).get("reason", "UNKNOWN")}
                        for c in unevaluable],
    }
    return entries, pools


def build_manifest(entries: list[dict], pools: dict, header: dict) -> dict:
    return {**header, **{k: v for k, v in pools.items() if k != "unevaluable"},
            "unevaluable": pools["unevaluable"],
            "n_primary_selected": sum(e["stratum"] == "consistent" for e in entries),
            "n_secondary_selected": sum(e["stratum"] == "discrepant" for e in entries),
            "total_entries": len(entries), "entries": entries}


def dump_manifest(manifest: dict, path: Path) -> str:
    text = yaml.safe_dump(manifest, sort_keys=True, default_flow_style=False, width=120)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8", newline="\n")
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def _git(*args: str) -> str:
    try:
        return subprocess.run(["git", *args], cwd=REPO_ROOT, capture_output=True, text=True,
                              check=True).stdout.strip()
    except Exception:  # noqa: BLE001
        return "unknown"


# --------------------------------------------------------------------------
# main
# --------------------------------------------------------------------------

def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--since", default="2026-01-01")
    ap.add_argument("--until", required=True, help="freeze date, exclusive (YYYY-MM-DD)")
    ap.add_argument("--seed", required=True, type=int)
    ap.add_argument("--n-primary", type=int, default=500)
    ap.add_argument("--n-secondary", type=int, default=100)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--limit", type=int, default=None, help="dry-run cap on candidates examined")
    ap.add_argument("--out-manifest", type=Path, default=DEFAULT_OUT_MANIFEST)
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    a = ap.parse_args(argv)
    for d in (a.since, a.until):
        dt.date.fromisoformat(d)
    if a.since >= a.until:
        ap.error("--since must be before --until")

    if a.limit is not None and a.out_manifest == DEFAULT_OUT_MANIFEST:
        ap.error("--limit is a dry run: give an explicit --out-manifest so the frozen default path is not written")

    cache = a.cache_dir
    cache.mkdir(parents=True, exist_ok=True)
    counts: dict[str, Any] = {}

    ids = search_entry_ids(a.since, a.until, a.limit)
    counts["search_hits"] = len(ids)
    print(f"search: {len(ids)} entries in [{a.since}, {a.until})")

    entries = fetch_entries(ids, cache / "pop_c_entries.json")
    entries = {p: e for p, e in entries.items()
               if in_window((e.get("rcsb_accession_info") or {}).get("initial_release_date"), a.since, a.until)}
    counts["after_window_recheck"] = len(entries)

    pdbs, ccds, ikeys = collect_exclusions(skip=[a.out_manifest])
    if POP_B_RAW_ENTRIES.exists():
        pdbs |= {(e.get("rcsb_id") or "").upper() for e in json.loads(POP_B_RAW_ENTRIES.read_text())}
    print(f"exclusions: {len(pdbs)} PDB ids, {len(ccds)} CCD ids, {len(ikeys)} InChIKey blocks (pre-chem)")

    gated = ligand_gate(entries)
    counts["after_ligand_gate"] = len(gated)
    l1 = level1(gated, pdbs)
    counts["after_level1_pdb_independence"] = len(l1)
    print(f"ligand gate: {len(gated)}; level 1: {len(l1)}")

    # InChIKey blocks of every excluded CCD (from Population B's cache + fetch the rest).
    chem_pool = fetch_chem_comps(sorted(ccds | {c["ccd_id"] for c in l1}), cache / "pop_c_chem_comps.json")
    if POP_B_CHEM_COMPS.exists():
        for k, v in json.loads(POP_B_CHEM_COMPS.read_text()).items():
            if v.get("InChIKey") and k in ccds:
                ikeys.add(v["InChIKey"][:14].upper())
    for k in ccds:
        ik = (chem_pool.get(k) or {}).get("InChIKey")
        if ik:
            ikeys.add(ik[:14].upper())
    l2 = level2(l1, ccds, ikeys, chem_pool)
    counts["after_level2_ccd_inchikey_independence"] = len(l2)
    l3 = level3(l2)
    counts["after_level3_one_per_uniprot"] = len(l3)
    print(f"level 2: {len(l2)}; level 3: {len(l3)}")

    fetch_status = prefetch(l3, cache, a.workers)
    n_failed = sum(1 for v in fetch_status.values() if v == "FETCH_FAILED")
    print(f"prefetch: {len(fetch_status)} files, {n_failed} failed after retries")
    counts["prefetch_files"] = len(fetch_status)
    counts["prefetch_failed_after_retries"] = n_failed
    screened = run_parity(l3, cache, a.workers)
    sel, pools = select_population(screened, a.seed, a.n_primary, a.n_secondary)
    print(f"pools: consistent={pools['eligible_consistent_pool']} "
          f"discrepant={pools['eligible_discrepant_pool']} unevaluable={pools['unevaluable_pool']}")
    if pools["eligible_consistent_pool"] < a.n_primary:
        print(f"WARNING: consistent pool {pools['eligible_consistent_pool']} < n-primary {a.n_primary}")

    header = {
        "benchmark": "Validation F Population C (fresh frozen cohort)",
        "since": a.since, "until": a.until, "seed": a.seed,
        "n_primary_requested": a.n_primary, "n_secondary_requested": a.n_secondary,
        "dry_run_limit": a.limit,
        "counts": counts,
        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "git_commit": _git("rev-parse", "HEAD"),
        "generated_date": dt.date.today().isoformat(),
        "post_fix_threshold": POST_FIX_DATE,
    }
    sha = dump_manifest(build_manifest(sel, pools, header), a.out_manifest)
    print(f"manifest: {a.out_manifest}\nmanifest sha256: {sha}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
