#!/bin/bash
set -euo pipefail

rm -rf build/CMakeCache.txt build/CMakeFiles build/external_build build/generated
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="$PREFIX" \
    -DEVG_INSTALL_TOOLS_SCRIPT=OFF
cmake --build build -j "$CPU_COUNT"
cmake --install build
mkdir -p "$PREFIX/etc/conda/activate.d"
cp completion/conda_activate.sh "$PREFIX/etc/conda/activate.d/evg.sh"
