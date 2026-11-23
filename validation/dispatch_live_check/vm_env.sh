#!/usr/bin/env bash
# Run ON the VM after the source tree (git archive of the commit under test) has been unpacked in ~/src_tree.
# Builds the environment from the repository's lock files exactly as locks/README.md says, then installs the tree editable.
set -euo pipefail
cd "$HOME/src_tree"
export PYTHONNOUSERSITE=1
C="$HOME/miniforge3/bin/conda"
"$C" create -y -n dock2md-locked --file locks/conda-linux-64.explicit.txt
"$C" run -n dock2md-locked python -s -m pip install --no-deps -r locks/pip.txt
"$C" run -n dock2md-locked python -s -m pip install --no-deps -e .
"$C" run -n dock2md-locked dock2md --version
echo "env done: $(date -u +%FT%TZ)"
