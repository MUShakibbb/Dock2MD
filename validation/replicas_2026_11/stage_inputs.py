"""Copy the replica study's input files into the layout `make_configs.py` and the VM expect, hash-checked.

The inputs of VAL-003 and VAL-004 are not tracked in the repository (they live in the working checkout's
`experiments/`), and VAL-010's TER-split input is derived by `validation/systems/VAL-010_4EY7_E20/
derive_complex_ter_split.py`. This script gathers all eight files under <out>/<system dir>/..., refusing any whose
SHA-256 differs from `manifest.yaml`, and writes <out>/SHA256SUMS so the copy on the VM can be re-verified with
`sha256sum -c SHA256SUMS`.

Usage:
    python stage_inputs.py --experiments-root /path/to/experiments --out /path/to/bundle
The VAL-010 complex is taken from the repository (validation/systems/VAL-010_4EY7_E20/inputs/complex_ter_split.pdb),
every other file from --experiments-root/<system dir>/.
"""

from __future__ import annotations

import argparse
import shutil
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import make_configs as mc  # noqa: E402

REPO = HERE.parents[1]
VAL010_TER = REPO / "validation" / "systems" / "VAL-010_4EY7_E20" / "inputs" / "complex_ter_split.pdb"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--experiments-root", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args(argv)

    manifest = mc.load_manifest()
    sums: list[str] = []
    for system, spec in manifest["systems"].items():
        for role in ("complex", "reference"):
            relative = spec[role]["file"]
            source = (VAL010_TER if (system == "VAL-010" and role == "complex")
                      else args.experiments_root / spec["dir"] / relative)
            if not source.is_file():
                print(f"STOP: {system} {role}: {source} does not exist", file=sys.stderr)
                return 1
            digest = mc.sha256(source)
            if digest != spec[role]["sha256"]:
                print(f"STOP: {system} {role}: {source} has sha256 {digest}, the manifest names {spec[role]['sha256']}",
                      file=sys.stderr)
                return 1
            target = args.out / spec["dir"] / relative
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(source, target)
            sums.append(f"{digest}  {spec['dir']}/{relative}")
            print(f"staged {spec['dir']}/{relative}")
    (args.out / "SHA256SUMS").write_text("\n".join(sums) + "\n", encoding="utf-8")
    print(f"{len(sums)} files staged, SHA256SUMS written")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
