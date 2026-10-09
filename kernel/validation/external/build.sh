#!/bin/sh
# Builds the competitor pair integrators of docs/peakmom.tex §5 from pinned commits, outside the tree, into
# $PEAKMOM_EXTERNAL (default ~/.cache/peakmom-external): DIRECTFN and DEMCEM with touching, their driver, and
# SCUFF-EM with scuff, its driver.  SCUFF-EM needs autoconf, automake, libtool, readline, BLAS and LAPACK.
set -eu
X=${PEAKMOM_EXTERNAL:-$HOME/.cache/peakmom-external}
HERE=$(cd "$(dirname "$0")" && pwd)
FLAGS="-O3 -march=native"
CXX="${CXX:-g++} $FLAGS -std=c++14"
fetch() {
    [ -d "$X/${1#*/}/.git" ] || git clone -q "https://github.com/$1.git" "$X/${1#*/}"
    git -C "$X/${1#*/}" checkout -q "$2"
}
mkdir -p "$X/obj"
fetch thanospol/DIRECTFN e1fc43e5acba7421133f8066e6ef842c13a01558
fetch thanospol/DEMCEM 4b8e2c915eb33fda229b714bf04a49666795835c
fetch HomerReid/scuff-em 9c6d0cb7695463af803dee8d04cdae939740cdcc
D=$X/DEMCEM/src/c++
for f in "$X"/DIRECTFN/src/*.cpp; do $CXX -I"$X/DIRECTFN/include" -c "$f" -o "$X/obj/dfn_$(basename "$f" .cpp).o"; done
for f in "$D"/DEMCEM_*/*.cpp "$D/Examples/gl_quad.cpp"; do
    $CXX -I"$(dirname "$f")" -I"$D/Examples" -c "$f" -o "$X/obj/dem_$(basename "$f" .cpp).o"
done
$CXX -I"$X/DIRECTFN/include" "$HERE/touching.cpp" "$X"/obj/*.o -o "$X/touching"
S=$X/scuff-em
if [ "$(cat "$X/scuff-em-install/commit" 2>/dev/null)" != "$(git -C "$S" rev-parse HEAD)" ]; then
    (cd "$S" && sh autogen.sh --prefix="$X/scuff-em-install" --without-python --without-hdf5 \
        CFLAGS="$FLAGS" CXXFLAGS="$FLAGS" && make -j"$(nproc)" && make install) > "$X/scuff-em.log" 2>&1 ||
        { tail -20 "$X/scuff-em.log"; exit 1; }
    git -C "$S" rev-parse HEAD > "$X/scuff-em-install/commit"
fi
$CXX -DHAVE_CONFIG_H -I"$S" -I"$S/libs/libscuff" -I"$X/scuff-em-install/include/scuff-em" "$HERE/scuff.cpp" \
    -L"$X/scuff-em-install/lib" -lscuff -Wl,-rpath,"$X/scuff-em-install/lib" -o "$X/scuff"
echo "$X/touching" "$X/scuff"
