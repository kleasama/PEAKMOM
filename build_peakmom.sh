#!/usr/bin/env bash
# Build PEAKMOM's Fortran core as a Linux shared library and write env.sh for this repo.
# usage: tools/build_peakmom.sh <PEAKMOM root holding kernel/ and lib/> [jobs]
set -euo pipefail
root=$(cd "$1" && pwd)
jobs=${2:-$(nproc)}
build=$root/kernel/build-linux
here=$(cd "$(dirname "$0")/.." && pwd)
cmake -S "$root/kernel" -B "$build" -G Ninja -DCMAKE_BUILD_TYPE=Release -DPM_V3=OFF -DPM_V4=OFF -DPM_MARCH=native \
  -DCMAKE_POSITION_INDEPENDENT_CODE=ON -DCMAKE_C_FLAGS=-fPIC \
  -DCMAKE_Fortran_FLAGS="-Wno-error=maybe-uninitialized -Wno-error=uninitialized" > /dev/null
ninja -C "$build" -j "$jobs" peakmom_core > /dev/null
mkdir -p "$root/lib"
gfortran -shared -fPIC -o "$root/lib/peakmom.so" "$build"/CMakeFiles/peakmom_core.dir/src/*.o -lpthread -Wl,-z,nodelete
printf 'export PEAKMOM_HOME=%s/kernel\nexport PEAKMOM_DLL=%s/lib/peakmom.so\nexport PYTHONPATH=%s\n' "$root" "$root" "$here" > "$here/env.sh"
PEAKMOM_DLL=$root/lib/peakmom.so python3 -c "import sys; sys.path.insert(0, '$root/kernel'); import peakmom; peakmom._load(); print('peakmom.so OK')"
