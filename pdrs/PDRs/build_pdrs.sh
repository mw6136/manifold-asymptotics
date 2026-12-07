#!/usr/bin/env bash
# Build SUNDIALS 4.1.0 (Fortran 77 interfaces, static) and the patched PDRs with
# gfortran.  Tested on Linux with gfortran 13.3 (needs GCC >= 10).  No Intel MKL
# and no CEQ download are needed (see README.md).
#
#   ./build_pdrs.sh [install_prefix]        (default: $HOME/opt/sundials)
#
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
prefix="${1:-$HOME/opt/sundials}"
work="$(mktemp -d)"

# 1. SUNDIALS 4.1.0 (the version PDRs Release 1.0 was written against)
cd "$work"
curl -L -o sundials-4.1.0.tar.gz \
  https://github.com/LLNL/sundials/releases/download/v4.1.0/sundials-4.1.0.tar.gz
tar xzf sundials-4.1.0.tar.gz
mkdir build && cd build
# -fcommon: SUNDIALS 4's FCMIX layer defines F2C_* globals in headers, which
# GCC >= 10 (-fno-common by default) rejects at link time as duplicates.
cmake ../sundials-4.1.0 \
  -DCMAKE_INSTALL_PREFIX="$prefix" -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_C_FLAGS="-O2 -fPIC -fcommon" \
  -DF77_INTERFACE_ENABLE=ON -DBUILD_SHARED_LIBS=OFF -DBUILD_STATIC_LIBS=ON \
  -DBUILD_CVODE=ON -DBUILD_KINSOL=ON -DBUILD_ARKODE=OFF -DBUILD_CVODES=OFF \
  -DBUILD_IDA=OFF -DBUILD_IDAS=OFF -DEXAMPLES_ENABLE_C=OFF -DEXAMPLES_ENABLE_CXX=OFF
make -j"$(nproc)" install

# 2. PDRs (patched tree next to this script, unpacked from the archive if needed)
if [ ! -d "$here/PDRs-Release-1_0-patched" ]; then
  tar xzf "$here/PDRs-Release-1_0-patched.tar.gz" -C "$here"
fi
cd "$here/PDRs-Release-1_0-patched"
mkdir -p obj mod lib bin
cd src
make opt SUNDIALS_DIR="$prefix"
echo "built: $here/PDRs-Release-1_0-patched/bin/pdrs"
rm -rf "$work"
