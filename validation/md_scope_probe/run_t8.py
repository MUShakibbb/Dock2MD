"""T8: MD-side scope probe, preparation only (protocol docs/validation/T8_MD_SCOPE_PROBE_PROTOCOL_2026-11-08.md).

For each pre-listed PDB entry: download the unedited RCSB PDB file (and, where a ligand is designated, its CCD
ideal SDF), place them under the shipped template's default file names, run `dock2md md init` and `dock2md md
prepare` through the package CLI, and record exit codes, logs, the composition of the input and of the prepared
solute, and a provisional classification. No mdrun, no minimisation, no production MD. The final classification
is entered by reading each log (protocol section 4). Results are written after every system.

    python -I validation/md_scope_probe/run_t8.py --out-dir <NEW empty dir> --gmx /usr/local/gromacs/bin/gmx [--arm 2]

Arm 1 (default) is the pre-specified run. Arm 2 is POST HOC (Amendment 1): only the five complex systems that arm 1
stopped at ligand detection, run again with the single template key `input.complex.resname` set to the designated
ligand, everything else identical.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import subprocess
import sys
import time
import urllib.request
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
CAP_S = 1800
WATER = {"HOH", "WAT", "SOL", "H2O"}
AMINO = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE", "LEU", "LYS", "MET", "PHE", "PRO",
         "SER", "THR", "TRP", "TYR", "VAL", "HID", "HIE", "HIP", "HSD", "HSE", "HSP", "CYX", "CYM", "ASH", "GLH", "LYN", "ACE", "NME", "NHE"}
NUCLEIC = {"DA", "DC", "DG", "DT", "A", "C", "G", "U", "DA5", "DA3", "DC5", "DC3", "DG5", "DG3", "DT5", "DT3", "RA", "RC", "RG", "RU"}
REMOVAL_VERBS = re.compile(r"remov|strip|delet|dropp|drop |ignor|skip|discard|convert|treated as|replaced|replace |exclud|not simulated|omit|renam|reduced", re.I)

# class, entry, template, designated ligand (CCD) or None, phrases that would name the scope feature in a refusal or error
SYSTEMS = [
    ("apo protein", "1LYZ", "apo", None, []),
    ("heme enzyme", "1A6M", "standard", "HEM", ["HEM", "heme", "haem", "iron", "cofactor", "metal"]),
    ("two ligands, NADP cofactor", "1RX2", "standard", "FOL", ["NAP", "NADP", "FOL", "second ligand", "more than one", "multiple ligand", "cofactor"]),
    ("phosphorylated residue", "1ATP", "standard", "ATP", ["SEP", "TPO", "phospho", "modified residue", "unsupported residue", "not found in residue topology"]),
    ("selenomethionine", "1MWR", "apo", None, ["MSE", "selenomethionine", "selenium", "modified residue", "not found in residue topology"]),
    ("glycoprotein", "2BAT", "standard", "SIA", ["NAG", "glycan", "glyco", "carbohydrate", "sugar", "BMA", "MAN", "NGK", "FUL"]),
    ("nucleic-acid complex", "1TUP", "apo", None, ["DNA", "nucleic", "oligonucleotide", "DA", "DT", "DC", "DG"]),
    ("membrane protein", "2RH1", "standard", "CAU", ["membrane", "lipid", "CLR", "PLM", "cholesterol", "transmembrane"]),
    ("covalent inhibitor", "2J5F", "standard", "DJK", ["covalent", "LINK", "DJK", "bonded", "SG"]),
    ("iron-sulfur cluster", "1FD2", "apo", None, ["SF4", "F3S", "iron-sulfur", "iron sulfur", "cluster", "Fe"]),
    ("metal-bound ligand, three copies", "3HS4", "standard", "AZM", ["ZN", "zinc", "metal", "coordination", "AZM", "more than one", "multiple"]),
]

# end-point files (searched recursively under ws/) and the pre-solvation solute file used for composition, per template
END_FILES = {"standard": ["system.top", "system.gro", "system_em.tpr"], "apo": ["receptor.top", "system_ions.gro", "system_em.tpr"]}
ARM2 = {"1RX2": "FOL", "2BAT": "SIA", "2RH1": "CAU", "2J5F": "DJK", "3HS4": "AZM"}
SOLUTE_GRO = {"standard": "system.gro", "apo": "receptor_processed.gro"}


def sha256(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def fetch(url: str, dest: Path) -> dict:
    req = urllib.request.Request(url, headers={"User-Agent": "dock2md-t8"})
    dest.write_bytes(urllib.request.urlopen(req, timeout=120).read())
    return {"url": url, "sha256": sha256(dest), "bytes": dest.stat().st_size}


def _classify(name: str, is_atom_record: bool, atom_names: set[str]) -> str:
    if name in WATER:
        return "water"
    if name in AMINO or (is_atom_record and name not in NUCLEIC and len(name) == 3 and {"N", "CA"} <= atom_names):
        return "protein"
    if name in NUCLEIC or re.fullmatch(r"D?[ACGTU][53N]?", name):
        return "nucleic"
    return "other"


def pdb_composition(path: Path) -> dict:
    """Model-1 residue instances of a PDB file by class; a residue is one (chain, number+icode, name)."""
    res: dict[tuple, dict] = {}
    order = []
    for ln in path.read_text(errors="replace").splitlines():
        if ln.startswith("ENDMDL"):
            break
        if not ln.startswith(("ATOM", "HETATM")):
            continue
        key = (ln[21], ln[22:27], ln[17:20].strip())
        if key not in res:
            res[key] = {"atom": ln.startswith("ATOM"), "atoms": set()}
            order.append(key)
        res[key]["atoms"].add(ln[12:16].strip())
    out = {"water": 0, "protein": 0, "nucleic": 0, "other": {}}
    chains = set()
    for key in order:
        c = _classify(key[2], res[key]["atom"], res[key]["atoms"])
        if c == "other":
            out["other"][key[2]] = out["other"].get(key[2], 0) + 1
        else:
            out[c] += 1
            if c in ("protein", "nucleic"):
                chains.add(key[0])
    out["chains"] = len(chains)
    return out


def gro_composition(path: Path) -> dict:
    """Residue instances of a .gro file by class, counted by change of (number, name) along the file, so that
    chains that restart their numbering are not merged."""
    lines = path.read_text(errors="replace").splitlines()[2:-1]
    out = {"water": 0, "protein": 0, "nucleic": 0, "other": {}}
    prev = None
    for ln in lines:
        key = (ln[0:5], ln[5:10])
        if key == prev:
            continue
        prev = key
        name = ln[5:10].strip()
        c = _classify(name, False, set())
        if name in AMINO:
            c = "protein"
        if c == "other":
            out["other"][name] = out["other"].get(name, 0) + 1
        else:
            out[c] += 1
    return out


def run(cmd: list[str], cwd: Path, log: Path, env: dict) -> dict:
    t0 = time.time()
    with log.open("ab") as fh:
        fh.write(("\n$ " + " ".join(cmd) + "\n").encode())
        fh.flush()
        try:
            r = subprocess.run(cmd, cwd=cwd, stdout=fh, stderr=subprocess.STDOUT, env=env, timeout=CAP_S)
            code, to = r.returncode, False
        except subprocess.TimeoutExpired:
            code, to = None, True
    return {"cmd": cmd, "exit": code, "timed_out": to, "seconds": round(time.time() - t0, 1)}


def mentioned(token: str, text: str) -> bool:
    if len(token) <= 3:
        return re.search(rf"(?<![A-Za-z0-9]){re.escape(token)}(?![A-Za-z0-9])", text) is not None
    return token.lower() in text.lower()


def recorded(token: str, text: str) -> bool:
    """A statement that the component was removed, converted or ignored: the same log line names it and
    carries a removal or conversion verb. A bare mention (for example CL in an ion-addition message) does not count."""
    for ln in text.splitlines():
        if mentioned(token, ln) and REMOVAL_VERBS.search(ln):
            return True
    return False


def classify(steps: list[dict], end_point: bool, silent: list[str], recorded_alt: list[str], text: str) -> str:
    """Provisional class; precedence is fixed in protocol section 4."""
    if any(s["timed_out"] for s in steps):
        return "timed out"
    if steps[0]["exit"] != 0:
        return "not run: md init failed"
    last = steps[-1]
    if last["exit"] == 0 and end_point:
        if silent:
            return "ran after silent alteration"
        if recorded_alt:
            return "ran after recorded alteration"
        return "ran, nothing absent"
    if last["exit"] == 0:
        return "exit 0 without the end point"
    marker = re.findall(r"DOCK2MD_OUTCOME: (\w+)", text)
    m = marker[-1] if marker else ""
    if m in ("typed_error", "reported_failure"):
        return "typed refusal (end-point files present)" if end_point else "typed refusal"
    if m in ("exit_requested", "interrupted"):
        return "interrupted or exit requested"
    if m == "unexpected_error" or "Traceback (most recent call last)" in text:
        return "crashed"
    if re.search(r"Fatal error|Program: gmx|Segmentation fault|antechamber|acpype.*(error|failed)", text, re.I):
        return "raw tool error"
    return "stopped, unclassified"


def find(ws: Path, name: str) -> Path | None:
    hits = sorted(ws.rglob(name))
    return hits[0] if hits else None


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-dir", required=True, type=Path)
    ap.add_argument("--gmx", required=True)
    ap.add_argument("--arm", type=int, choices=(1, 2), default=1)
    a = ap.parse_args()
    if a.out_dir.exists() and any(a.out_dir.iterdir()):
        print(f"REFUSED: {a.out_dir} exists and is not empty.", file=sys.stderr)
        return 2
    a.out_dir.mkdir(parents=True, exist_ok=True)
    sys.path.insert(0, str(REPO_ROOT / "src"))
    import dock2md
    if not str(Path(dock2md.__file__).resolve()).startswith(str(REPO_ROOT / "src")):
        print(f"REFUSED: dock2md imported from {dock2md.__file__}", file=sys.stderr)
        return 2
    env = dict(os.environ)
    env["PYTHONPATH"] = str(REPO_ROOT / "src")
    env["PYTHONNOUSERSITE"] = "1"
    env["PATH"] = str(Path(sys.executable).parent) + os.pathsep + env.get("PATH", "")
    base = [sys.executable, "-m", "dock2md"]
    head = subprocess.run(["git", "rev-parse", "HEAD"], cwd=REPO_ROOT, capture_output=True, text=True).stdout.strip()
    dirty = bool(subprocess.run(["git", "status", "--porcelain", "--", "src"], cwd=REPO_ROOT, capture_output=True, text=True).stdout.strip())
    results = []

    def save(done: bool) -> None:
        (a.out_dir / "results.json").write_text(json.dumps({
            "study": "T8 MD-side scope probe (preparation only)", "arm": a.arm, "complete": done, "tree_sha": head, "src_dirty": dirty,
            "dock2md_file": dock2md.__file__, "script_sha256": sha256(Path(__file__)), "gmx": a.gmx,
            "python": sys.version.split()[0], "results": results}, indent=1))

    for cls, pid, tmpl, lig, phrases in SYSTEMS:
        if a.arm == 2 and pid not in ARM2:
            continue
        d = a.out_dir / pid
        d.mkdir()
        log = d / "run.log"
        rec = {"class": cls, "entry": pid, "template": tmpl, "ligand": lig, "inputs": {}, "steps": []}
        try:
            infile = "receptor.pdb" if tmpl == "apo" else "complex.pdb"
            rec["inputs"][infile] = fetch(f"https://files.rcsb.org/download/{pid}.pdb", d / infile)
            if lig:
                rec["inputs"]["reference_ligand.sdf"] = fetch(f"https://files.rcsb.org/ligands/download/{lig}_ideal.sdf", d / "reference_ligand.sdf")
        except Exception as exc:
            rec["fetch_error"] = f"{type(exc).__name__}: {exc}"[:300]
            rec["classification_provisional"] = "not run (download failed)"
            results.append(rec)
            save(False)
            continue
        rec["input_composition"] = pdb_composition(d / infile)
        rec["steps"].append(run(base + ["md", "init", "--template", tmpl, str(d)], d, log, env))
        yaml_name = "md_apo.yaml" if tmpl == "apo" else "md_standard.yaml"
        if a.arm == 2 and rec["steps"][0]["exit"] == 0:
            y = d / yaml_name
            txt = y.read_text()
            assert txt.count("resname: null") >= 1
            y.write_text(txt.replace("resname: null", f"resname: {ARM2[pid]}", 1))
            rec["template_edit"] = f"input.complex.resname: null -> {ARM2[pid]} (first occurrence only)"
        rec["template_file_sha256"] = sha256(d / yaml_name) if (d / yaml_name).exists() else None
        if rec["steps"][0]["exit"] == 0:
            rec["steps"].append(run(base + ["md", "prepare", yaml_name, "--workspace", "ws", "--gmx-bin", a.gmx], d, log, env))
        text = log.read_text(errors="replace")
        ws = d / "ws"
        rec["end_files"] = {n: bool(ws.is_dir() and find(ws, n)) for n in END_FILES[tmpl]}
        rec["end_point"] = all(rec["end_files"].values())
        solute = find(ws, SOLUTE_GRO[tmpl]) if ws.is_dir() else None
        rec["solute_file"] = str(solute.relative_to(d)) if solute else None
        rec["output_composition"] = gro_composition(solute) if solute else None
        silent, rec_alt = [], []
        if rec["output_composition"]:
            oc, ic = rec["output_composition"], rec["input_composition"]
            for name in ic["other"]:
                if name == lig:
                    continue
                if name not in oc["other"]:
                    (rec_alt if recorded(name, text) else silent).append(name)
            if ic["nucleic"] and not oc["nucleic"]:
                (rec_alt if recorded("DNA", text) or recorded("nucleic", text) else silent).append("nucleic acid")
            if ic["protein"] and oc["protein"] < 0.9 * ic["protein"]:
                (rec_alt if recorded("residue", text) else silent).append(f"protein residues {ic['protein']}->{oc['protein']}")
            if lig:
                c_in = ic["other"].get(lig, 0)
                c_out = sum(n for k, n in oc["other"].items() if k == lig or k not in ic["other"])
                rec["ligand_copies"] = {"input": c_in, "prepared_solute": c_out}
                if c_out == 0:
                    silent.append(f"designated ligand {lig} absent")
                elif c_out < c_in:
                    (rec_alt if recorded(lig, text) else silent).append(f"ligand copies {c_in}->{c_out}")
        rec["silently_missing"], rec["alterations_recorded"] = silent, rec_alt
        rec["classification_provisional"] = classify(rec["steps"], rec["end_point"], silent, rec_alt, text)
        rec["scope_phrases_hit"] = [p for p in phrases if mentioned(p, text)]
        rec["last_lines"] = [ln[:300] for ln in text.strip().splitlines()[-6:]]
        results.append(rec)
        save(False)
        print(json.dumps({k: rec[k] for k in ("entry", "class", "classification_provisional", "end_point", "silently_missing", "alterations_recorded")}), flush=True)
    save(True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
