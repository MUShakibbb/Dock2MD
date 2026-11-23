"""Stereo cross-check by InChI stereo layers, with no RDKit stereo perception.

check_deposit_stereoisomer.py decides "same stereoisomer?" with RDKit (3D
perception plus a graph match). That makes RDKit both the pre-screen and the
judge. This module is the independent second opinion: it compares the stereo
layers of

  * the reference: the wwPDB CCD's own InChI descriptor
    (``_pdbx_chem_comp_descriptor`` with type ``InChI``, read with gemmi from
    ``files.rcsb.org/ligands/download/<ID>.cif``, cached), against
  * the output: Open Babel's InChI of the Dock2MD output SDF
    (``obabel <sdf> -oinchi``; stereo perceived by Open Babel/InChI from the
    SDF's coordinates or parity flags).

Which layers are compared. Only ``/b`` (double-bond), ``/t`` (tetrahedral) and
``/m`` (absolute-stereo inversion flag). ``/s`` (stereo type 1/2/3) is ignored:
for a single enantiopure ligand it is a function of whether ``/t`` exists and
adds no independent information, and Open Babel may emit it differently from
the CCD. ``/p`` and ``/q`` (protonation, charge) and ``/h`` (mobile H) are not
stereo layers and differ legitimately between the CCD (neutral deposit form)
and a prepared output; they are ignored for the verdict. The stereo layers
refer to canonical atom numbers, which are only comparable when the ``/c``
connectivity layers are identical, so a ``/c`` difference yields
``undetermined`` (not mismatch) with the reason recorded.

Verdicts: ``match`` (stereo layers equal, including both absent),
``mismatch`` (they differ), ``undetermined`` (a missing input, a tool failure,
or non-comparable connectivity). An undetermined result is never a pass.

Known blind spots (InChI limits, not bugs here):
  * stereo in rings smaller than 8 members (cis/trans double bonds) is not
    encoded in ``/b``, so a ring E/Z flip is invisible;
  * atropisomers and other axial/planar chirality are not perceived;
  * stereo at metal centres and some P/S/N stereogenic centres follows InChI's
    own rules and may be absent from either side;
  * a ligand whose output InChI has no ``/t`` because Open Babel found the
    input flat (all z equal / no parity) reads ``mismatch`` against a chiral
    CCD: that is a genuine loss of stereo information, reported as such.

    python validation/check_deposit_stereo_inchi.py --manifest M.yaml \
        --run-dir RUN --out stereo_inchi.json [--ccd-cache DIR] [--sdf-glob G]

``--sdf-glob`` (default ``{system_id}/build/*complex.pdb``, relative to ``--run-dir``)
is where the Dock2MD output is looked for. A real ``--mode md`` build (checked on
three builds, 2026-10-31) writes the ligand only inside that complex PDB, as residue
``LIG`` with CONECT records; the checker extracts those lines and lets Open Babel
perceive the stereo from the 3D coordinates. An ``.sdf`` input is also accepted.
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
import urllib.request
from pathlib import Path

import gemmi
import yaml

DATA_ROOT = Path(os.environ.get("DOCK2MD_DATA_ROOT", "/mnt/d/Research_works/Dock2MD"))
DEFAULT_CCD_CACHE = DATA_ROOT / "benchmark_data" / "validation_f_c" / "ccd" / "cif"
# A `dock2md build --mode md` run writes the ligand only inside the complex PDB
# (residue LIG, with CONECT records that carry bond multiplicity), at
# <run>/<system_id>/build/*complex.pdb. An SDF input is still accepted.
DEFAULT_SDF_GLOB = "{system_id}/build/*complex.pdb"
LIGAND_RESNAME = "LIG"
STEREO_LAYERS = ("b", "t", "m")


def parse_inchi_layers(inchi: str) -> dict[str, str]:
    """Split ``InChI=1S/<formula>/c../h../...`` into {layer letter: content}."""
    s = inchi.strip()
    if not s.startswith("InChI="):
        raise ValueError(f"not an InChI string: {s[:40]!r}")
    parts = s.split("/")
    layers = {"formula": parts[1] if len(parts) > 1 else ""}
    for p in parts[2:]:
        if p:
            layers[p[0]] = p[1:]
    return layers


def compare_inchi_stereo(ref_inchi: str, out_inchi: str) -> dict:
    """Pure comparison; returns {verdict, reasons, ref_layers, out_layers}."""
    try:
        r = parse_inchi_layers(ref_inchi)
        o = parse_inchi_layers(out_inchi)
    except ValueError as exc:
        return {"verdict": "undetermined", "reasons": [str(exc)]}
    info = {"ref_stereo": {k: r.get(k) for k in STEREO_LAYERS},
            "out_stereo": {k: o.get(k) for k in STEREO_LAYERS}}
    if r.get("formula") != o.get("formula") or r.get("c") != o.get("c"):
        return {"verdict": "undetermined", "reasons": [
            "formula or connectivity (/c) layer differs; canonical numbering not comparable",
            f"ref {r.get('formula')}/{r.get('c')}", f"out {o.get('formula')}/{o.get('c')}"], **info}
    diffs = [f"/{k}: ref={r.get(k)!r} out={o.get(k)!r}" for k in STEREO_LAYERS if r.get(k) != o.get(k)]
    if diffs:
        return {"verdict": "mismatch", "reasons": diffs, **info}
    return {"verdict": "match", "reasons": [], **info}


def find_obabel() -> str:
    exe = shutil.which("obabel")
    if not exe:
        raise RuntimeError("obabel not found on PATH; install Open Babel or add its bin/ to PATH")
    return exe


def ligand_block_from_complex_pdb(text: str, resname: str = LIGAND_RESNAME) -> str:
    """The ligand's HETATM lines and the CONECT lines that start at one of its atoms."""
    lines = text.splitlines()
    het = [ln for ln in lines if ln.startswith(("HETATM", "ATOM")) and ln[17:20].strip() == resname]
    serials = {int(ln[6:11]) for ln in het}
    con = []
    for ln in lines:
        if ln.startswith("CONECT"):
            first = ln[6:11].strip()
            if first.isdigit() and int(first) in serials:
                con.append(ln)
    return "\n".join(het + con + ["END"]) + "\n"


def obabel_inchi(path: Path, obabel: str | None = None, timeout: int = 60) -> str:
    exe = obabel or find_obabel()
    path = Path(path)
    if path.suffix.lower() == ".pdb":
        block = ligand_block_from_complex_pdb(path.read_text())
        if block.count("\n") <= 1:
            raise RuntimeError(f"no {LIGAND_RESNAME} residue in {path}")
        r = subprocess.run([exe, "-ipdb", "-oinchi"], input=block, capture_output=True, text=True, timeout=timeout)
    else:
        r = subprocess.run([exe, str(path), "-oinchi"], capture_output=True, text=True, timeout=timeout)
    for line in r.stdout.splitlines():
        if line.startswith("InChI="):
            return line.strip()
    raise RuntimeError(f"obabel produced no InChI for {path} (rc={r.returncode}): {r.stderr.strip()[:200]}")


def inchi_from_ccd_cif_text(text: str, ccd_id: str) -> str | None:
    doc = gemmi.cif.read_string(text)
    for block in doc:
        loop = block.find("_pdbx_chem_comp_descriptor.", ["type", "descriptor"])
        for row in loop:
            if gemmi.cif.as_string(row[0]) == "InChI":
                return gemmi.cif.as_string(row[1])
    return None


def ccd_reference_inchi(ccd_id: str, cache_dir: Path, fetch: bool = True) -> str | None:
    path = Path(cache_dir) / f"{ccd_id}.cif"
    if not path.exists() or path.stat().st_size < 50:
        if not fetch:
            return None
        url = f"https://files.rcsb.org/ligands/download/{ccd_id}.cif"
        req = urllib.request.Request(url, headers={"User-Agent": "Dock2MD-Benchmark/1.0"})
        with urllib.request.urlopen(req, timeout=30) as resp:
            data = resp.read()
        path.parent.mkdir(parents=True, exist_ok=True)
        tmp = path.with_suffix(f".tmp{os.getpid()}")
        tmp.write_bytes(data)
        os.replace(tmp, path)
    return inchi_from_ccd_cif_text(path.read_text(), ccd_id)


def check_system(ccd_id: str, out_sdf: Path | None, cache_dir: Path, obabel: str | None = None,
                 fetch: bool = True) -> dict:
    if out_sdf is None or not Path(out_sdf).exists():
        return {"verdict": "undetermined", "reasons": ["output SDF not found"]}
    try:
        ref = ccd_reference_inchi(ccd_id, cache_dir, fetch=fetch)
    except Exception as exc:  # noqa: BLE001
        return {"verdict": "undetermined", "reasons": [f"reference CCD fetch failed: {exc}"]}
    if not ref:
        return {"verdict": "undetermined", "reasons": ["no InChI descriptor in CCD file"]}
    try:
        out = obabel_inchi(Path(out_sdf), obabel)
    except Exception as exc:  # noqa: BLE001
        return {"verdict": "undetermined", "reasons": [f"output InChI failed: {exc}"]}
    return {**compare_inchi_stereo(ref, out), "ref_inchi": ref, "out_inchi": out}


def run_manifest(manifest: Path, run_dir: Path, cache_dir: Path, sdf_glob: str = DEFAULT_SDF_GLOB,
                 fetch: bool = True) -> dict:
    find_obabel()  # fail loudly before looping
    entries = yaml.safe_load(Path(manifest).read_text())["entries"]
    results = {}
    for e in entries:
        sid = f"{e['pdb_id']}_{e['ccd_id']}"
        hits = sorted(Path(run_dir).glob(sdf_glob.format(system_id=sid)))
        results[sid] = check_system(e["ccd_id"], hits[0] if hits else None, cache_dir, fetch=fetch)
    return results


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--manifest", type=Path, required=True)
    ap.add_argument("--run-dir", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--ccd-cache", type=Path, default=DEFAULT_CCD_CACHE)
    ap.add_argument("--sdf-glob", default=DEFAULT_SDF_GLOB)
    ap.add_argument("--no-fetch", action="store_true")
    a = ap.parse_args(argv)
    try:
        res = run_manifest(a.manifest, a.run_dir, a.ccd_cache, a.sdf_glob, fetch=not a.no_fetch)
    except RuntimeError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2
    a.out.write_text(json.dumps(res, indent=1, sort_keys=True))
    tally: dict[str, int] = {}
    for v in res.values():
        tally[v["verdict"]] = tally.get(v["verdict"], 0) + 1
    print(json.dumps(tally))
    return 0


if __name__ == "__main__":
    sys.exit(main())
