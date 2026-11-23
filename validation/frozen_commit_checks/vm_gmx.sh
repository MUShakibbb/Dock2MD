#!/usr/bin/env bash
# Run ON a fresh Ubuntu 22.04 VM: build tools, Miniforge, and GROMACS 2026.3 built from the source tarball with the flags of the
# workstation build (mixed precision, thread-MPI, built-in FFTW, no GPU). A safety shutdown is scheduled so a forgotten VM stops.
set -euo pipefail
sudo shutdown -P +420 "frozen-commit checks: safety shutdown" >/dev/null 2>&1 || true
for i in 1 2 3 4 5 6; do sudo apt-get update -y -o Acquire::ForceIPv4=true && break || sleep 15; done
sudo DEBIAN_FRONTEND=noninteractive apt-get install -y -o Acquire::ForceIPv4=true build-essential rsync curl ca-certificates bzip2 python3-pip libgomp1
sudo pip3 install cmake          # GROMACS 2026 needs CMake 3.28; Ubuntu 22.04 ships 3.22

if [ ! -x "$HOME/miniforge3/bin/conda" ]; then
  curl -fsSL -o /tmp/mf.sh https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
  bash /tmp/mf.sh -b -p "$HOME/miniforge3"
fi
sudo ln -sf "$HOME/miniforge3/bin/conda" /usr/local/bin/conda

cd "$HOME"
tar xzf gromacs-2026.3.tar.gz
mkdir -p gromacs-2026.3/build && cd gromacs-2026.3/build
cmake .. -DGMX_BUILD_OWN_FFTW=ON -DGMX_GPU=OFF -DGMX_MPI=OFF -DREGRESSIONTEST_DOWNLOAD=OFF -DCMAKE_BUILD_TYPE=Release \
      -DCMAKE_INSTALL_PREFIX=/usr/local/gromacs > "$HOME/gmx_cmake.log" 2>&1
make -j"$(nproc)" > "$HOME/gmx_make.log" 2>&1
sudo make install > "$HOME/gmx_install.log" 2>&1
/usr/local/gromacs/bin/gmx --version | grep -E "GROMACS version|Precision|MPI library|GPU support"
echo "gmx done: $(date -u +%FT%TZ)"
