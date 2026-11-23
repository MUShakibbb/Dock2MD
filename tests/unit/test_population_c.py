"""Offline tests for the Validation F Population C tooling (no network, no real builds)."""
from __future__ import annotations

import hashlib
import json
import sys
import urllib.parse
from pathlib import Path

import pytest
import yaml

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from validation import acquire_population_c as acq
from validation import check_deposit_stereo_inchi as inchi
from validation import run_population_c as run


def _cand(i: int, parity: str = "TIER_CONSISTENT", uniprot: str | None = None, date: str = "2026-03-01") -> dict:
    return {"pdb_id": f"9A{i:02d}", "ccd_id": f"L{i:02d}", "formula_weight": 300.0 + i,
            "uniprot_id": uniprot or f"P{i:05d}", "resolution": 2.0, "release_date": date,
            "inchikey": f"KEYKEYKEYKEY{i:02d}-AAAAAAAAAA-N", "smiles": "CC",
            "parity": parity, "parity_detail": {"reason": "X"} if parity == "PARSE_ERROR" else None}


def _screened() -> list[dict]:
    return ([_cand(i) for i in range(40)]
            + [_cand(i, "REF_DISCREPANCY") for i in range(40, 50)]
            + [_cand(i, "PARSE_ERROR") for i in range(50, 53)])


# ---- selection ----------------------------------------------------------

def test_selection_is_deterministic_and_seed_sensitive():
    a, _ = acq.select_population(_screened(), 7, 10, 4)
    b, _ = acq.select_population(list(reversed(_screened())), 7, 10, 4)
    c, _ = acq.select_population(_screened(), 8, 10, 4)
    assert a == b
    assert [e["pdb_id"] for e in a] != [e["pdb_id"] for e in c]
    assert sum(e["stratum"] == "consistent" for e in a) == 10
    assert sum(e["stratum"] == "discrepant" for e in a) == 4


def test_selection_never_includes_unevaluable_and_lists_them():
    entries, pools = acq.select_population(_screened(), 1, 100, 100)
    ids = {e["pdb_id"] for e in entries}
    assert not ({f"9A{i:02d}" for i in range(50, 53)} & ids)
    assert pools["unevaluable_pool"] == 3
    assert pools["unevaluable"][0]["reason"] == "X"
    # pools smaller than the request are taken whole and the shortfall is visible
    assert pools["eligible_consistent_pool"] == 40 and len(entries) == 50


def test_post_fix_flag_and_manifest_bytes_deterministic(tmp_path):
    cands = [_cand(0, date="2026-09-24"), _cand(1, date="2026-09-25")]
    entries, pools = acq.select_population(cands, 1, 5, 5)
    assert {e["pdb_id"]: e["post_fix"] for e in entries} == {"9A00": False, "9A01": True}
    header = {"since": "2026-01-01", "until": "2026-10-31", "seed": 1}
    m = acq.build_manifest(entries, pools, header)
    s1 = acq.dump_manifest(m, tmp_path / "a.yaml")
    s2 = acq.dump_manifest(m, tmp_path / "b.yaml")
    assert s1 == s2 == hashlib.sha256((tmp_path / "a.yaml").read_bytes()).hexdigest()


# ---- exclusion and filters ------------------------------------------------

def test_collect_exclusions_walks_manifests_and_corpus(tmp_path):
    (tmp_path / "m1.yaml").write_text(yaml.safe_dump(
        {"entries": [{"pdb_id": "1ABC", "ccd_id": "xyz", "inchikey": "AAAAAAAAAAAAAA-BBBBBBBBBB-N"}],
         "generated_date": "2026-09-06", "n": 2023}))
    (tmp_path / "m2.json").write_text(json.dumps({"systems": ["2DEF_QQQ"], "hash": "ab12"}))
    (tmp_path / "own.yaml").write_text(yaml.safe_dump({"entries": [{"pdb_id": "7OWN", "ccd_id": "OWN"}]}))
    corpus = tmp_path / "corpus.yaml"
    corpus.write_text(yaml.safe_dump({"systems": [{"provenance": {"identifier": "3GHI"}}]}))
    pdbs, ccds, ikeys = acq.collect_exclusions(tmp_path, corpus, skip=[tmp_path / "own.yaml"])
    assert pdbs == {"1ABC", "2DEF", "3GHI"}  # '2023' has no letter; own manifest skipped
    assert ccds == {"XYZ", "QQQ"}
    assert ikeys == {"AAAAAAAAAAAAAA"}


def test_levels_apply_in_order_with_inchikey_and_uniprot():
    entries = {
        "9AAA": _ent("9AAA", "LIG1", 300.0, "P1", "2026-02-01"),
        "9BBB": _ent("9BBB", "LIG1", 300.0, "P1", "2026-01-15"),   # same uniprot, earlier
        "9CCC": _ent("9CCC", "LIG2", 300.0, "P2", "2026-03-01"),
        "9DDD": _ent("9DDD", "LIG3", 120.0, "P3", "2026-03-01"),   # below MW gate
        "9EEE": _ent("9EEE", "GOL", 400.0, "P4", "2026-03-01"),    # solvent CCD
        "9FFF": _ent("9FFF", "LIG4", 300.0, "P5", "2026-03-01"),   # excluded pdb
        "9GGG": _ent("9GGG", "LIG5", 300.0, "P6", "2026-03-01"),   # excluded inchikey block
    }
    gated = acq.ligand_gate(entries)
    assert {c["pdb_id"] for c in gated} == {"9AAA", "9BBB", "9CCC", "9FFF", "9GGG"}
    l1 = acq.level1(gated, {"9FFF"})
    assert "9FFF" not in {c["pdb_id"] for c in l1}
    chem = {k: {"SMILES_stereo": "CC", "InChIKey": f"{k:<14}"[:14].replace(" ", "X") + "-AAAAAAAAAA-N"}
            for k in ("LIG1", "LIG2", "LIG5")}
    l2 = acq.level2(l1, set(), {"LIG5".ljust(14, "X")}, chem)
    assert {c["pdb_id"] for c in l2} == {"9AAA", "9BBB", "9CCC"}
    l3 = acq.level3(l2)
    assert {c["pdb_id"] for c in l3} == {"9BBB", "9CCC"}  # earliest release wins for P1
    # CCD exclusion
    assert acq.level2(l1, {"LIG2"}, set(), chem) != acq.level2(l1, set(), set(), chem)


def _ent(pid, cid, mw, uni, date):
    return {"rcsb_id": pid, "rcsb_entry_info": {"resolution_combined": [2.0]},
            "rcsb_accession_info": {"initial_release_date": f"{date}T00:00:00Z"},
            "polymer_entities": [{"rcsb_polymer_entity_container_identifiers": {"uniprot_ids": [uni]}}],
            "nonpolymer_entities": [{"nonpolymer_comp": {"chem_comp": {"id": cid, "formula_weight": mw}}}]}


def test_window_is_since_inclusive_until_exclusive():
    assert acq.in_window("2026-01-01T00:00:00Z", "2026-01-01", "2026-10-31")
    assert acq.in_window("2026-10-30T23:59:59Z", "2026-01-01", "2026-10-31")
    assert not acq.in_window("2026-10-31T00:00:00Z", "2026-01-01", "2026-10-31")
    assert not acq.in_window("2025-12-31T00:00:00Z", "2026-01-01", "2026-10-31")
    assert not acq.in_window(None, "2026-01-01", "2026-10-31")
    q = acq.build_search_query("2026-01-01", "2026-10-31", 0, 100)
    ops = {(n["parameters"]["attribute"], n["parameters"]["operator"]): n["parameters"]["value"]
           for n in q["query"]["nodes"]}
    assert ops[("rcsb_accession_info.initial_release_date", "greater_or_equal")] == "2026-01-01T00:00:00Z"
    assert ops[("rcsb_accession_info.initial_release_date", "less")] == "2026-10-31T00:00:00Z"


def test_search_options_use_paginate_only():
    q = acq.build_search_query("2026-01-01", "2026-10-31", 200, 100)
    assert set(q["request_options"]) == {"paginate"}
    acq.check_request_options(q)
    bad = {"request_options": {"paginate": {"start": 0, "rows": 1}, "return_counts": True}}
    with pytest.raises(ValueError):
        acq.check_request_options(bad)


def test_search_pages_until_short_page_and_honours_limit():
    calls = []

    def fake(url, data=None):
        start = json.loads(urllib.parse.unquote(url.split("json=")[1]))["request_options"]["paginate"]["start"]
        calls.append(start)
        if start >= 9:
            return {"result_set": []}
        return {"result_set": [{"identifier": f"9{start + i:03d}"} for i in range(3)]}

    ids = acq.search_entry_ids("2026-01-01", "2026-10-31", rows=3, http=fake)
    assert calls == [0, 3, 6, 9] and len(ids) == 9
    assert len(acq.search_entry_ids("2026-01-01", "2026-10-31", limit=4, rows=3, http=fake)) == 4


def test_parity_screen_with_injected_function_and_exception_becomes_unevaluable(tmp_path):
    def parity(pdb, ccd):
        if pdb.endswith("01"):
            raise RuntimeError("boom")
        return "TIER_CONSISTENT", None

    out = acq.run_parity([_cand(0), _cand(1)], tmp_path, 2, parity_fn=parity)
    assert [c["parity"] for c in out] == ["TIER_CONSISTENT", "PARSE_ERROR"]
    assert "boom" in out[1]["parity_detail"]["reason"]


# ---- stereo InChI check ---------------------------------------------------

BASE = "InChI=1S/C4H8O/c1-3-4-5-2/h3-4H,1-2H3"


def test_inchi_stereo_comparison_toy_cases():
    assert inchi.compare_inchi_stereo(BASE, BASE)["verdict"] == "match"
    assert inchi.compare_inchi_stereo(BASE + "/b4-3+", BASE + "/b4-3+")["verdict"] == "match"
    r = inchi.compare_inchi_stereo(BASE + "/b4-3+", BASE + "/b4-3-")
    assert r["verdict"] == "mismatch" and "/b" in r["reasons"][0]
    assert inchi.compare_inchi_stereo(BASE + "/t4-/m0/s1", BASE + "/t4-/m1/s1")["verdict"] == "mismatch"
    # /s and /p /q differences alone do not matter
    assert inchi.compare_inchi_stereo(BASE + "/t4-/m0/s1", BASE + "/p+1/t4-/m0")["verdict"] == "match"
    # stereo lost in the output
    assert inchi.compare_inchi_stereo(BASE + "/b4-3+", BASE)["verdict"] == "mismatch"
    # different connectivity: not comparable
    other = "InChI=1S/C4H8O/c1-3-5-4-2/h3-4H,1-2H3"
    assert inchi.compare_inchi_stereo(BASE, other)["verdict"] == "undetermined"
    assert inchi.compare_inchi_stereo("junk", BASE)["verdict"] == "undetermined"


def test_inchi_check_system_missing_inputs_are_undetermined(tmp_path):
    r = inchi.check_system("ABC", tmp_path / "nope.sdf", tmp_path, fetch=False)
    assert r["verdict"] == "undetermined"
    sdf = tmp_path / "x.sdf"
    sdf.write_text("x")
    r = inchi.check_system("ABC", sdf, tmp_path, fetch=False)
    assert r["verdict"] == "undetermined"  # no cached CCD file and fetch disabled


def test_obabel_absent_is_a_clear_error(monkeypatch):
    monkeypatch.setattr(inchi.shutil, "which", lambda _: None)
    with pytest.raises(RuntimeError, match="obabel not found"):
        inchi.find_obabel()


def test_ccd_inchi_parsed_from_cif_text():
    cif = ("data_X\nloop_\n_pdbx_chem_comp_descriptor.comp_id\n_pdbx_chem_comp_descriptor.type\n"
           "_pdbx_chem_comp_descriptor.program\n_pdbx_chem_comp_descriptor.program_version\n"
           "_pdbx_chem_comp_descriptor.descriptor\nX SMILES X 1 CC\nX InChI InChI 1.06 "
           f"'{BASE}/b4-3+'\n")
    assert inchi.inchi_from_ccd_cif_text(cif, "X") == BASE + "/b4-3+"


# real data, skipped when the cached Population B artefacts are absent
_PB = Path("/mnt/d/Research_works/Dock2MD/validation_f/population_b_production")
_CIF = inchi.DEFAULT_CCD_CACHE


@pytest.mark.parametrize("sid", ["7XRU_2CF", "9DP5_IHP"])
def test_known_true_stereoisomer_deposits_mismatch(sid):
    ccd = sid.split("_")[1]
    sdf = next((_PB / sid / "p_xtal_f0").glob("*_reconstructed_ligand.sdf"), None) if _PB.exists() else None
    if sdf is None or not (_CIF / f"{ccd}.cif").exists() or not inchi.shutil.which("obabel"):
        pytest.skip("cached Population B artefacts / CCD cif / obabel not available")
    assert inchi.check_system(ccd, sdf, _CIF, fetch=False)["verdict"] == "mismatch"


# ---- driver ---------------------------------------------------------------

@pytest.mark.parametrize("rc,text,timed,expected", [
    (0, "all good", False, ("success", "")),
    (1, "ERROR: Dock2MD failed: ChiralInversionError: would invert 1 stereocentre", False,
     ("refused", "ChiralInversionError")),
    (1, "Dock2MD failed: ambiguous geometry at C3", False, ("refused", "StereochemicalAmbiguityError")),
    (1, "Dock2MD failed: bonded metal (DD-040 set) rejected explicitly", False, ("refused", "DD-040_metal")),
    (1, "Dock2MD failed: some other typed message", False, ("refused", "other_typed_refusal")),
    (1, "Dock2MD failed: boom\nTraceback (most recent call last):\n  File x", False,
     ("crashed", "unhandled_exception")),
    (1, "Dock2MD failed: ligand not found", False, ("crashed", "input_fault")),
    (139, "", False, ("crashed", "nonzero_exit_139")),
    (None, "partial", True, ("crashed", "timeout")),
])
def test_classifier_outcomes(rc, text, timed, expected):
    assert run.classify_outcome(rc, text, timed) == expected


def test_first_error_line():
    assert run.first_error_line("info\nERROR: Dock2MD failed: x\nmore").startswith("ERROR: Dock2MD failed")
    assert run.first_error_line("") == ""


def _manifest(tmp_path) -> tuple[Path, str]:
    m = tmp_path / "m.yaml"
    m.write_text(yaml.safe_dump({"entries": [
        {"pdb_id": "9A00", "ccd_id": "L00", "stratum": "consistent"},
        {"pdb_id": "9A01", "ccd_id": "L01", "stratum": "consistent"},
        {"pdb_id": "9A02", "ccd_id": "L02", "stratum": "discrepant"}]}))
    return m, hashlib.sha256(m.read_bytes()).hexdigest()


def test_refuses_on_checksum_mismatch_and_on_dirty_tree(tmp_path):
    m, sha = _manifest(tmp_path)
    with pytest.raises(run.PreflightError, match="sha256 mismatch"):
        run.preflight(m, "0" * 64, allow_dirty=True)
    with pytest.raises(run.PreflightError, match="tracked changes"):
        run.preflight(m, sha, git_changes=lambda: [" M src/dock2md/x.py"])
    assert run.preflight(m, sha, git_changes=lambda: []) == sha
    assert run.preflight(m, sha, allow_dirty=True, git_changes=lambda: [" M src/x"]) == sha
    # main() reports the refusal through its exit code, not by raising
    assert run.main(["--manifest", str(m), "--expect-manifest-sha256", "0" * 64,
                     "--out-dir", str(tmp_path / "o")]) == 2


def _fake_extract(entry, cache_dir, sys_dir):
    if entry["pdb_id"] == "9A01":
        return None
    for n in ("p.pdb", "l.sdf", "c.sdf"):
        (sys_dir / n).write_text("x")
    return sys_dir / "p.pdb", sys_dir / "l.sdf", sys_dir / "c.sdf"


def test_run_system_outcomes_with_mocks(tmp_path):
    ok = run.run_system({"pdb_id": "9A00", "ccd_id": "L00"}, str(tmp_path), str(tmp_path), 5,
                        extract=_fake_extract, runner=lambda cmd, t: (0, "fine", False))
    assert ok["status"] == "success" and ok["exit_code"] == 0
    bad = run.run_system({"pdb_id": "9A01", "ccd_id": "L01"}, str(tmp_path), str(tmp_path), 5,
                         extract=_fake_extract, runner=lambda cmd, t: (0, "", False))
    assert bad["status"] == "crashed" and bad["reason"] == "input_extraction_failed"
    ref = run.run_system({"pdb_id": "9A02", "ccd_id": "L02"}, str(tmp_path), str(tmp_path), 5,
                         extract=_fake_extract,
                         runner=lambda cmd, t: (1, "ERROR: Dock2MD failed: ChiralInversionError", False))
    assert ref["status"] == "refused" and ref["reason"] == "ChiralInversionError"
    assert "Dock2MD failed" in ref["first_error"]


def test_command_pattern_matches_population_b_rerun():
    cmd = run.build_command(Path("p.pdb"), Path("l.sdf"), Path("X_ideal.sdf"), Path("o"))
    assert cmd == ["dock2md", "build", "-r", "p.pdb", "-d", "l.sdf", "-l", "X_ideal.sdf",
                   "--engine", "generic", "--mode", "md", "--include-hetatm", "--overwrite", "-o", "o"]


def test_resume_skips_recorded_systems_and_never_retries_failures(tmp_path):
    m, _ = _manifest(tmp_path)
    entries = yaml.safe_load(m.read_text())["entries"]
    ck_path = tmp_path / "ck.json"
    seen: list[str] = []

    def worker(entry, out, cache, timeout):
        sid = f"{entry['pdb_id']}_{entry['ccd_id']}"
        seen.append(sid)
        status = "crashed" if sid == "9A00_L00" else "success"
        return {"system": sid, "stratum": entry["stratum"], "status": status,
                "reason": "x" if status == "crashed" else "", "exit_code": 1, "first_error": ""}

    # first pass is interrupted after one record: simulate by seeding the checkpoint
    run.save_checkpoint(ck_path, {"meta": {}, "results": {
        "9A00_L00": {"system": "9A00_L00", "status": "crashed", "reason": "timeout",
                     "exit_code": None, "first_error": "", "stratum": "consistent"}}})
    ck = run.execute(entries, tmp_path / "o", tmp_path, ck_path, 1, 5, {"manifest_sha256": "s"}, worker_fn=worker)
    assert seen == ["9A01_L01", "9A02_L02"]            # the crashed one was not re-run
    assert ck["results"]["9A00_L00"]["reason"] == "timeout"
    assert json.loads(ck_path.read_text())["meta"]["manifest_sha256"] == "s"
    assert run.summarize(ck)["tally"] == {"success": 2, "refused": 0, "crashed": 1}
    seen.clear()
    run.execute(entries, tmp_path / "o", tmp_path, ck_path, 1, 5, {}, worker_fn=worker)
    assert seen == []                                    # fully recorded: nothing runs


# --- prefetch retries (DD-448) -------------------------------------------------

class _Resp:
    def __init__(self, data: bytes):
        self._d = data

    def read(self):
        return self._d

    def __enter__(self):
        return self

    def __exit__(self, *a):
        return False


def test_download_retries_a_transient_failure_then_succeeds(tmp_path):
    from validation.acquire_population_c import _download
    calls = {"n": 0}

    def opener(req, timeout):
        calls["n"] += 1
        if calls["n"] < 3:
            raise OSError("Temporary failure in name resolution")
        return _Resp(b"x" * 100 + b"M  END")

    dest = tmp_path / "A_ideal.sdf"
    out = _download("http://x", dest, check=lambda b: b"M  END" in b, opener=opener, sleep=lambda s: None)
    assert out == "ok" and dest.exists() and calls["n"] == 3


def test_download_reports_fetch_failed_after_all_attempts_and_leaves_no_file(tmp_path):
    from validation.acquire_population_c import _download

    def opener(req, timeout):
        raise OSError("down")

    dest = tmp_path / "B_ideal.sdf"
    out = _download("http://x", dest, check=lambda b: True, attempts=3, opener=opener, sleep=lambda s: None)
    assert out == "FETCH_FAILED" and not dest.exists()


def test_download_uses_the_cache_without_a_request(tmp_path):
    from validation.acquire_population_c import _download
    dest = tmp_path / "C_ideal.sdf"
    dest.write_bytes(b"y" * 80)

    def opener(req, timeout):
        raise AssertionError("must not fetch")

    assert _download("http://x", dest, check=lambda b: True, opener=opener) == "cached"


def test_download_rejects_content_that_fails_the_check(tmp_path):
    from validation.acquire_population_c import _download
    dest = tmp_path / "D.cif.gz"
    out = _download("http://x", dest, check=lambda b: b[:2] == b"\x1f\x8b", attempts=2,
                    opener=lambda req, timeout: _Resp(b"<html>" + b"z" * 80), sleep=lambda s: None)
    assert out == "FETCH_FAILED" and not dest.exists()


# --- InChI check reads the ligand out of a built complex PDB (2026-10-31) ----------

def test_ligand_block_from_complex_pdb_keeps_only_the_ligand_and_its_conect():
    from validation.check_deposit_stereo_inchi import ligand_block_from_complex_pdb
    pdb = "\n".join([
        "ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00  0.00           N",
        "HETATM    2  C1  LIG L   1       1.000   0.000   0.000  1.00  0.00           C",
        "HETATM    3  O1  LIG L   1       2.000   0.000   0.000  1.00  0.00           O",
        "HETATM    4  O   HOH A   9       5.000   0.000   0.000  1.00  0.00           O",
        "CONECT    1    2",
        "CONECT    2    3    3",
        "CONECT    3    2    2",
        "CONECT    4    1",
        "END",
    ])
    out = ligand_block_from_complex_pdb(pdb).splitlines()
    assert [ln[:6] for ln in out] == ["HETATM", "HETATM", "CONECT", "CONECT", "END"]
    assert all("ALA" not in ln and "HOH" not in ln for ln in out)
    assert out[2].split()[:3] == ["CONECT", "2", "3"] and out[3].split()[1] == "3"


def test_ligand_block_without_the_residue_is_empty_of_atoms():
    from validation.check_deposit_stereo_inchi import ligand_block_from_complex_pdb
    assert ligand_block_from_complex_pdb("ATOM      1  N   ALA A   1       0.0   0.0   0.0\nEND\n").count("\n") == 1
