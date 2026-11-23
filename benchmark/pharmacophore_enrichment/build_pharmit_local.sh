#!/bin/bash
# Build dkoes/pharmit locally without root, for the DD-409 feasibility gate.
#
# This records exactly what was run on 2026-10-20 (Ubuntu 24.04 under WSL2, no sudo). Pharmit's
# README assumes apt packages and a 2015-era toolchain; none of that is available here, so the
# dependencies come from a conda env and the rest is built from source. Every deviation from
# Pharmit's own instructions is marked "DEVIATION" with the reason.
#
#   TOOLS=/path/to/workdir bash build_pharmit_local.sh
#
# Pinned sources (checked out and verified by clone_at below):
#   dkoes/pharmit    49d2c0a573f6e58bca62f674b33874bdd42c2274   (2026-03-11)
#   smina (SF git)   192d6fdeac509cdee182f978313383390b527961
#   tlk00/BitMagic   a567f5bc7532b5297a7af3a2a3cf6c8f765a5e24
#   fcgi2            47f2c03b7771f0ef61d887734ef91e6fa747f837
#   cgicc            3.2.20 (ftp.gnu.org tarball)
# Toolchain in the env: GCC 11.4.0, Boost 1.84, OpenBabel 3.2.1, LEMON 1.3.1.
set -euo pipefail
TOOLS=${TOOLS:-$HOME/tools}
ENV=pharmit-build
mkdir -p "$TOOLS"; cd "$TOOLS"

# 1. conda env. DEVIATION: cgicc, libfcgi and bmagic are not on conda-forge (built below).
#    Boost 1.84 is the newest that solves together with OpenBabel 3.2.1 and GCC 11 (Boost 1.82
#    removes OpenBabel; 1.92 breaks smina/pharmit's old code).
mamba create -n $ENV -y -c conda-forge lemon ann gperftools glpk jsoncpp eigen swig coin-or-cbc \
    libcurl cmake autoconf automake libtool make pkg-config "gxx_linux-64=11" "gcc_linux-64=11" \
    openbabel "libboost-devel=1.84"
P=$(mamba run -n $ENV printenv CONDA_PREFIX)
export PATH=$P/bin:$PATH
CXX=$P/bin/x86_64-conda-linux-gnu-g++; CC=$P/bin/x86_64-conda-linux-gnu-gcc

# 2. sources, checked out at the pinned commits (a plain clone would build whatever HEAD is that day)
clone_at() {   # url dir sha
  git clone -q "$1" "$2" && git -C "$2" checkout -q "$3"
  test "$(git -C "$2" rev-parse HEAD)" = "$3" || { echo "pin failed for $2"; exit 1; }
}
clone_at https://github.com/dkoes/pharmit.git            pharmit-src 49d2c0a573f6e58bca62f674b33874bdd42c2274
clone_at https://git.code.sf.net/p/smina/code            smina       192d6fdeac509cdee182f978313383390b527961
clone_at https://github.com/tlk00/BitMagic.git           BitMagic    a567f5bc7532b5297a7af3a2a3cf6c8f765a5e24
clone_at https://github.com/FastCGI-Archives/fcgi2.git   fcgi2       47f2c03b7771f0ef61d887734ef91e6fa747f837
curl -sfLO https://ftp.gnu.org/gnu/cgicc/cgicc-3.2.20.tar.gz
echo "0f91c5ce8adf406ad35a46152ffb2b9c8d6079604b796d81f48b66d1f068ad4e  cgicc-3.2.20.tar.gz" | sha256sum -c -
tar xzf cgicc-3.2.20.tar.gz

# 3. cgicc and fcgi2 as STATIC libraries. DEVIATION: the shared build fails in conda's linker
#    ("relocation R_X86_64_PC32 against undefined hidden symbol __TMC_END__").
export CC CXX CPPFLAGS="-I$P/include" LDFLAGS="-L$P/lib -Wl,-rpath,$P/lib"
( cd cgicc-3.2.20 && CFLAGS="-fPIC -O2" CXXFLAGS="-fPIC -O2" ./configure --disable-shared --enable-static \
    --with-pic --prefix="$P" && make -j4 && make install )
( cd fcgi2 && autoreconf -i && CFLAGS="-fPIC -O2" CXXFLAGS="-fPIC -O2" ./configure --disable-shared \
    --enable-static --with-pic --prefix="$P" && make -j4 && make install )

# 4. libsmina.a. DEVIATION: smina's CMakeLists forces static Boost, which conda does not ship.
( cd smina
  sed -i 's/set(Boost_USE_STATIC_LIBS   ON)/set(Boost_USE_STATIC_LIBS   OFF)/' CMakeLists.txt
  grep -q 'Boost_USE_STATIC_LIBS   OFF' CMakeLists.txt || { echo 'smina CMakeLists patch did not apply'; exit 1; }
  rm -rf build && mkdir build && cd build
  cmake .. -DCMAKE_C_COMPILER=$CC -DCMAKE_CXX_COMPILER=$CXX \
    -DCMAKE_CXX_FLAGS="-std=gnu++14 -fPIC -O2 -w -DBOOST_TIMER_ENABLE_DEPRECATED -DBOOST_ALLOW_DEPRECATED_HEADERS" \
    -DCMAKE_PREFIX_PATH=$P -DOPENBABEL3_INCLUDE_DIR=$P/include/openbabel3 \
    -DOPENBABEL3_LIBRARIES=$P/lib/libopenbabel.so -DCMAKE_BUILD_TYPE=Release
  make -j4 libsmina )

# 5. Pharmit. DEVIATIONS, each forced by a compile error:
#    - BitMagic is header-only but Pharmit includes it as <bm/bm.h>: a symlink supplies that path.
#    - conda's Eigen 5 and smina's bundled Eigen clash in one file: the env's include/eigen3 is
#      DELETED and replaced by a symlink to smina's bundled Eigen. This edits the conda env, not a
#      source tree; the env is private to this build and must not be reused for anything else.
#    - -include chrono/thread/cstdint/limits: old headers rely on transitive includes.
#    - -include lemon/clp.h, lemon/cbc.h: conda's LEMON is configured with several LP solvers but
#      lp.h includes only one.
mkdir -p bmagic-include && ln -sfn "$TOOLS/BitMagic/src" bmagic-include/bm
rm -rf "$P/include/eigen3" && ln -sfn "$TOOLS/smina/src/lib" "$P/include/eigen3"
( cd pharmit-src/src && rm -rf build && mkdir build && cd build
  cmake .. -DCMAKE_C_COMPILER=$CC -DCMAKE_CXX_COMPILER=$CXX \
    -DCMAKE_CXX_FLAGS="-std=gnu++14 -fPIC -O2 -w -DBOOST_TIMER_ENABLE_DEPRECATED -DBOOST_ALLOW_DEPRECATED_HEADERS -I$TOOLS/smina/src/lib -I$TOOLS/bmagic-include -include chrono -include thread -include cstdint -include limits -include lemon/clp.h -include lemon/cbc.h" \
    -DCMAKE_PREFIX_PATH=$P -DCMAKE_BUILD_TYPE=Release -DEIGEN3_INCLUDE_DIR=$TOOLS/smina/src/lib \
    -DSMINA_DIR=$TOOLS/smina -DSMINALIB=$TOOLS/smina/build/libsmina.a -DLEMON_DIR=$P/share/lemon/cmake
  make -j4 pharmit )

echo "built: $TOOLS/pharmit-src/src/build/pharmit"
echo "run with LD_LIBRARY_PATH=$P/lib   (usage: pharmit --cmd dbcreate|dbsearch --dbdir DB --in FILE ...)"
