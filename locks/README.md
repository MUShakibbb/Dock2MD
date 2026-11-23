# Environment lock files (linux-64)

`environment.yml` pins top-level packages only, so two installs made on different days resolve to different versions (Open Babel 3.1.x and 3.2.1 gave different results in EV-UOX-007 and EV-BENCH-232). These two files record the exact package set of the environment the project's CI ran on, so a result can name the environment it came from.

| File | What it is |
|---|---|
| `conda-linux-64.explicit.txt` | `conda list --explicit --md5` of the CI environment `dock2md-ci` (217 packages, each with its URL and md5). |
| `pip.txt` | The 54 packages in that environment that pip installed (`name==version`). `dock2md` itself is left out: it is an editable install of whichever checkout built the environment. |

Recorded 2026-11-09 from the self-hosted runner's `dock2md-ci` environment, conda 26.7.2, Python 3.12. Notable versions: RDKit 2025.09.5, Open Babel 3.1.1 conda build (reports `3.1.0`), Meeko 0.7.1 (pip), PLIP 3.0.0, OpenMM 8.5.2, AmberTools 24.8, ACPYPE 2023.10.27.

## Rebuild

```bash
conda create -n dock2md-locked --file locks/conda-linux-64.explicit.txt
PYTHONNOUSERSITE=1 conda run -n dock2md-locked python -s -m pip install --no-deps -r locks/pip.txt
pip install --no-deps -e .     # the checkout you want to run, from its own directory
```

`PYTHONNOUSERSITE=1` and `python -s` are not optional. A user-site directory (`~/.local/lib/python3.12/site-packages`) that already holds numpy, pandas or openpyxl makes pip report them as satisfied and skip them, and the rebuilt environment then silently differs from the recorded one.

## What was checked, and what was not

Checked on 2026-11-09: an environment built from these two files has 279 packages against 280 in the original, the single difference being `dock2md` itself; RDKit, Open Babel and Meeko import and report the versions above. Not checked: that the full test suite passes in the rebuilt environment; any platform other than linux-64 (no lock for macOS or Windows exists); that every URL stays available on conda-forge (packages are removed from channels from time to time; an `--offline` rebuild worked only because most packages were in the local cache, and one, `contourpy`, had to be downloaded).

The files are a record of one environment, not a statement that these are the only versions that work, and they are not read by CI. Do not bundle PLIP and Open Babel into a published container from them without settling the licence question first (PLIP is GPL-2.0-only).
