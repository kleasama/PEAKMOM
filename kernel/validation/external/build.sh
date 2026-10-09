#!/bin/sh
# Builds the competitor pair integrators of docs/BENCHMARKS.md from pinned commits, outside the tree:
# DIRECTFN and DEMCEM into $PEAKMOM_EXTERNAL (default ~/.cache/peakmom-external) and touching, their driver.
set -eu
X=${PEAKMOM_EXTERNAL:-$HOME/.cache/peakmom-external}
HERE=$(cd "$(dirname "$0")" && pwd)
CXX="${CXX:-g++} -O3 -march=native -std=c++14"
fetch() {
    [ -d "$X/$1/.git" ] || git clone -q "https://github.com/thanospol/$1.git" "$X/$1"
    git -C "$X/$1" checkout -q "$2"
}
mkdir -p "$X/obj"
fetch DIRECTFN e1fc43e5acba7421133f8066e6ef842c13a01558
fetch DEMCEM 4b8e2c915eb33fda229b714bf04a49666795835c
D=$X/DEMCEM/src/c++
for f in "$X"/DIRECTFN/src/*.cpp; do $CXX -I"$X/DIRECTFN/include" -c "$f" -o "$X/obj/dfn_$(basename "$f" .cpp).o"; done
for f in "$D"/DEMCEM_*/*.cpp "$D/Examples/gl_quad.cpp"; do
    $CXX -I"$(dirname "$f")" -I"$D/Examples" -c "$f" -o "$X/obj/dem_$(basename "$f" .cpp).o"
done
$CXX -I"$X/DIRECTFN/include" "$HERE/touching.cpp" "$X"/obj/*.o -o "$X/touching"
echo "$X/touching"
