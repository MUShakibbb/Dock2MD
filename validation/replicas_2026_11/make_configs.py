"""Write the twelve run configs of the 5 ns replica study (DD-442).

Each config is the shipped `src/dock2md/templates/md_standard.yaml` with ONLY the keys named in
`manifest.yaml: config_keys_set_per_run` changed: the system's complex file, ligand reference, resname and
identifier, the 5 ns production length, the replica's seed, `execution.resume: true`, and the replica's workspace.
Nothing else in the template changes (the unit test asserts it), `execution.replicas` stays 1, and no device or
thread count is written: those go on the `dock2md md run` command line (`--device gpu --threads N`).

The inputs are not in the manifest by path alone; each one's SHA-256 is checked before a config is written, and a
mismatch stops the script (an input that differs from the one the design names is a deviation, not a warning).

Usage:
    python make_configs.py --inputs-root /path/to/experiments        # configs land beside the inputs
    python make_configs.py --inputs-root R --check-only              # verify hashes, write nothing
"""

from __future__ import annotations

import argparse
import copy
import hashlib
import re
import sys
from pathlib import Path
from typing import Any

import yaml

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
MANIFEST = HERE / "manifest.yaml"
TEMPLATE = REPO / "src" / "dock2md" / "templates" / "md_standard.yaml"


class ManifestError(RuntimeError):
    """The manifest or an input disagrees with itself, with the reason."""


def load_manifest(path: Path = MANIFEST) -> dict[str, Any]:
    return yaml.safe_load(path.read_text(encoding="utf-8"))


def load_template(path: Path = TEMPLATE) -> dict[str, Any]:
    return yaml.safe_load(path.read_text(encoding="utf-8"))


def seed_for(manifest: dict[str, Any], system: str, replica: int) -> int:
    return int(manifest["seed_base"]) + 10 * int(manifest["systems"][system]["index"]) + replica


def replicas(manifest: dict[str, Any]) -> range:
    return range(1, int(manifest["replicas_per_system"]) + 1)


def workspace_for(manifest: dict[str, Any], replica: int, *, retry: bool = False) -> str:
    return manifest["workspace_name"].format(r=replica) + (manifest["retry_suffix"] if retry else "")


def config_name_for(manifest: dict[str, Any], replica: int, *, retry: bool = False) -> str:
    name = manifest["config_name"].format(r=replica)
    if retry:
        stem, dot, ext = name.rpartition(".")
        name = f"{stem}{manifest['retry_suffix']}{dot}{ext}"
    return name


def build_config(manifest: dict[str, Any], template: dict[str, Any], system: str, replica: int,
                 *, retry: bool = False) -> dict[str, Any]:
    spec = manifest["systems"][system]
    config = copy.deepcopy(template)
    complex_mode = config["input"]["complex"]
    complex_mode["file"] = spec["complex"]["file"]
    complex_mode["reference"] = spec["reference"]["file"]
    complex_mode["resname"] = spec["resname"]
    complex_mode["identifier"] = spec["identifier"]
    config["protocol"]["production_length_ns"] = float(manifest["production_length_ns"])
    config["protocol"]["seed"] = seed_for(manifest, system, replica)
    config["execution"]["resume"] = True
    config["output"]["workspace"] = workspace_for(manifest, replica, retry=retry)
    return config


def _flatten(node: Any, prefix: str = "") -> dict[str, Any]:
    if isinstance(node, dict):
        out: dict[str, Any] = {}
        for key, value in node.items():
            out.update(_flatten(value, f"{prefix}.{key}" if prefix else str(key)))
        return out
    return {prefix: node}


def keys_differing_from_template(config: dict[str, Any], template: dict[str, Any]) -> set[str]:
    """Dotted keys whose value differs between a generated config and the shipped template."""
    a, b = _flatten(config), _flatten(template)
    return {k for k in set(a) | set(b) if a.get(k) != b.get(k)}


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_inputs(manifest: dict[str, Any], inputs_root: Path) -> list[str]:
    """One message per input that is missing or whose hash differs from the manifest; empty when all agree."""
    problems: list[str] = []
    for system, spec in manifest["systems"].items():
        for role in ("complex", "reference"):
            path = inputs_root / spec["dir"] / spec[role]["file"]
            if not path.is_file():
                problems.append(f"{system} {role}: {path} does not exist")
            elif sha256(path) != spec[role]["sha256"]:
                problems.append(f"{system} {role}: {path} has sha256 {sha256(path)}, the manifest names {spec[role]['sha256']}")
    return problems


def validate_manifest(manifest: dict[str, Any]) -> list[str]:
    """Internal consistency: unique seeds, no two systems on one index, the shipped template's keys exist."""
    problems: list[str] = []
    seeds = [seed_for(manifest, s, r) for s in manifest["systems"] for r in replicas(manifest)]
    if len(seeds) != len(set(seeds)):
        problems.append("two runs share a seed")
    indices = [spec["index"] for spec in manifest["systems"].values()]
    if len(indices) != len(set(indices)):
        problems.append("two systems share an index")
    template = load_template()
    template_text = TEMPLATE.read_text(encoding="utf-8")
    for dotted in manifest["config_keys_set_per_run"]:
        node: Any = template
        parts = dotted.split(".")
        for i, part in enumerate(parts):
            if isinstance(node, dict) and part in node:
                node = node[part]
                continue
            # An optional key the template documents as a commented example (`# seed: 42`) is a key of the
            # template for this purpose; anything the template does not mention at all is not.
            last = i == len(parts) - 1
            if not (last and re.search(rf"^\s*#\s*{re.escape(part)}:", template_text, re.M)):
                problems.append(f"{dotted} is not a key of the shipped template")
            break
    return problems


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--inputs-root", type=Path, required=True,
                        help="directory holding <system dir>/<input files>, e.g. experiments/")
    parser.add_argument("--out-root", type=Path, default=None,
                        help="where configs are written (default: beside the inputs, in <inputs-root>/<system dir>/)")
    parser.add_argument("--check-only", action="store_true", help="verify the manifest and the input hashes, write nothing")
    parser.add_argument("--retry", metavar="SYSTEM:REPLICA", default=None,
                        help="write only the DD-151-rule retry config of that run (e.g. VAL-004:2): same seed, new "
                             "workspace with the manifest's retry suffix. For an infrastructure failure only.")
    args = parser.parse_args(argv)

    manifest = load_manifest()
    problems = validate_manifest(manifest) + check_inputs(manifest, args.inputs_root)
    if problems:
        for p in problems:
            print(f"STOP: {p}", file=sys.stderr)
        return 1
    print(f"manifest and {2 * len(manifest['systems'])} input hashes agree")
    if args.check_only:
        return 0

    template = load_template()
    out_root = args.out_root or args.inputs_root
    written = 0
    retry = args.retry is not None
    if retry:
        try:
            retry_system, retry_replica = args.retry.split(":")
            wanted = {(retry_system, int(retry_replica))}
        except ValueError:
            print(f"STOP: --retry takes SYSTEM:REPLICA, for example VAL-004:2, not {args.retry!r}", file=sys.stderr)
            return 1
        if retry_system not in manifest["systems"] or int(retry_replica) not in replicas(manifest):
            print(f"STOP: {args.retry} is not a run of this study", file=sys.stderr)
            return 1
    for system, spec in manifest["systems"].items():
        for r in replicas(manifest):
            if retry and (system, r) not in wanted:
                continue
            config = build_config(manifest, template, system, r, retry=retry)
            expected = set(manifest["config_keys_set_per_run"])
            changed = keys_differing_from_template(config, template)
            if not changed <= expected:
                print(f"STOP: {system} replica {r} changes keys outside the manifest: {sorted(changed - expected)}",
                      file=sys.stderr)
                return 1
            target = out_root / spec["dir"] / config_name_for(manifest, r, retry=retry)
            if retry and target.exists():
                print(f"STOP: {target} already exists; a run has one retry only (DESIGN.md section 5)", file=sys.stderr)
                return 1
            target.parent.mkdir(parents=True, exist_ok=True)
            header = (f"# Replica study (DD-442, validation/replicas_2026_11/DESIGN.md): {system} replica {r}{' RETRY (same seed, new workspace)' if retry else ''}, seed "
                      f"{config['protocol']['seed']}.\n# Generated by make_configs.py from manifest.yaml and the shipped "
                      f"md_standard.yaml; do not hand-edit.\n# Run: dock2md md run {target.name} --device gpu --threads N\n\n")
            target.write_text(header + yaml.safe_dump(config, sort_keys=False, default_flow_style=False), encoding="utf-8")
            written += 1
            print(f"wrote {target}  seed={config['protocol']['seed']}  workspace={config['output']['workspace']}")
    print(f"{written} configs written")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
