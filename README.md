<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/logo/peakmom-dark.svg">
    <img src="docs/logo/peakmom-light.svg" alt="PEAKMOM" width="480">
  </picture>
</p>

# PEAKMOM

PEAKMOM computes the Galerkin method-of-moments integrals of electromagnetic surface integral
equations over flat and curved (quadratic) triangles. It is a Fortran 2018 library with a C ABI and no dependencies.
The caller keeps the mesh, the matrix assembly and the solver.

## What you get

| entry | returns |
|---|---|
| `peakmom_eval_tested_pair` | tested EFIE and MFIE blocks (L, n x L, K, n x K) of one triangle pair |
| `peakmom_rwg_pair` | C, C++: the same for RWG on both sides, 12 arguments |
| `peakmom_eval_point_moments` | potentials of one triangle at many points |
| `peakmom_eval_pw_moments` | plane-wave moments of one triangle for many directions |
| `peakmom_eval_*_curved` | 6-node curved triangles: the same pair blocks; points and plane waves per basis function (handbook, chapter Curved triangles) |

A block is for the 3 half-RWG functions of each triangle, not a matrix entry. The caller adds the
two halves of each RWG, with signs (`benchmark/examples/`).

Declarations: `kernel/peakmom.h`. Wavenumber k is complex; time convention $e^{-\mathrm{i}\omega t}$.
Status 0 is success.

## First result

```sh
git clone https://github.com/kleasama/PEAKMOM && cd PEAKMOM
make build                            # about 30 s; lib/peakmom.so (needs: section Build)
python3 benchmark/examples/plate.py   # needs NumPy; sigma( 0 deg) =  10.2295 dB, 1 x 1 wavelength PEC plate
```

## First call

Python only: `pip install git+https://github.com/kleasama/PEAKMOM` (needs git, gfortran >= 13, gcc; pip gets the rest).

Two triangles 2 m apart, k = 1: 3 x 3 block of operator L. All three programs give
`-0.066375 - 0.028149i` as first entry (Fortran: handbook, section First call).

```python
import numpy as np, peakmom as pm                     # after pip, or PYTHONPATH=kernel
T = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0.0]])     # (3, 3): one row per vertex
S = T + [2.0, 0, 0]                                   # 2 m along x
r = pm.tested_pair(T, S, 1.0, ops=pm.L)               # T tested against S
print(r['L'][0, 0])
```

```c
#include <stdio.h>
#include "peakmom.h"
int main(void) {
  double vt[9] = {0,0,0, 1,0,0, 0,1,0}, vs[9] = {2,0,0, 3,0,0, 2,1,0};
  peakmom_complex zl[9];
  int st = peakmom_rwg_pair(vt, vs, 1.0, 0.0,        /* T, T', k = 1 + 0i */
      PEAKMOM_OP_L, 0,                               /* operator L, default order */
      zl, NULL, NULL, NULL, NULL, NULL);             /* L; no nL, K, nK, identity terms */
  printf("%d %.6f %.6f\n", st, creal(zl[0]), cimag(zl[0]));
  return st;
}
```

| from | build line |
|---|---|
| checkout | `gcc first.c -Ikernel lib/peakmom.so -Wl,-rpath,$PWD/lib` |
| zip or `make dist`, `P` = its folder | `PKG_CONFIG_PATH=$P/lib/pkgconfig; export PKG_CONFIG_PATH`<br>`cc first.c $(pkg-config --cflags --libs peakmom) -Wl,-rpath,$P/lib` |
| the same, CMake | `find_package(peakmom REQUIRED)`; link `peakmom::peakmom`; configure with `-DCMAKE_PREFIX_PATH=$P` |
| the same, Python | `PYTHONPATH=$P/lib` (Windows: `bin`) |

Without `-rpath` (or `LD_LIBRARY_PATH`) the program links but does not start.

**Threads: give each one a stack of 1 MB or more** (`OMP_STACKSIZE=2M`; the macOS default, 0.5 MB, is too
small for curved triangles). A smaller stack can end the process with no status.

## Design

| item | rule |
|---|---|
| accuracy | error <= 1e-6 against an independent reference; every pair class; good (angles > 15 degrees) and fair (aspect 3 to 20) triangles; kd to 24. Curved: kd <= 16 and the limits of handbook table "Range" |
| pair classes | self, edge, vertex (touching), near, far; one route each |
| orders | frozen at compile time per route and kd band; no run-time adaptivity |
| tables | all quadrature rules and series coefficients are compile-time constants |
| threads | the library is serial and reentrant; the caller threads the fill, one writer per pair block |
| CPU | AVX2 + FMA by default (`MARCH=avx2`); SSE2 fallback (`MARCH=sse2`); host (`MARCH=native`) |
| kd | wavenumber x larger triangle diameter |
| mesh | healthy and conforming: triangles meet only at shared vertices or edges |

## Download

Each GitHub release has `peakmom.pdf` and one zip per platform: `linux-x64-avx2`, `linux-x64-sse2`,
`windows-x64-avx2`, `windows-x64-sse2`, `macos-arm64`. Use `sse2` if the CPU has no AVX2.

| zip folder | content |
|---|---|
| `lib/` or `bin/` | library, also with its linker name (`libpeakmom.so`, `libpeakmom.dylib`, `peakmom.dll.a`); Python package `peakmom/`; Windows: `libwinpthread-1.dll` |
| `include/` | `peakmom.h`; `peakmom.mod` (same gfortran only) |
| `lib/cmake`, `lib/pkgconfig` | `find_package(peakmom)`, `pkg-config peakmom` |
| `share/peakmom/` | `peakmom.f90` (Fortran interface, any compiler), `build_mex.m`, `peakmom_mex.c`, `peakmom_help.m` (MATLAB, Octave), `LICENSE`, `examples/` |

Linux: glibc 2.35 or newer (Ubuntu 22.04) and `libgfortran5`; else build from source.

| MATLAB, Octave | commands |
|---|---|
| zip | `cd share/peakmom; addpath(build_mex()); addpath('examples'); plate` |
| checkout, after `make build` | `cd kernel; addpath(build_mex()); addpath('../benchmark/examples'); plate` |

MATLAB: always run `build_mex`; a `peakmom.mex` in a zip or in `lib/` is for Octave only.

## Build

```sh
make build test     # gfortran >= 13, gcc, CMake >= 3.22, Ninja; libraries in lib/
make dist           # install to dist/peakmom, then every gateway against it
ctest --test-dir kernel/build/release -LE 'slow|memcheck'   # kernel tests only, 25 s
```
All tests: about 10 min on 4 cores. The benchmark tests need `pip install numpy scipy mpmath matplotlib gmsh`.
Without a package its tests show `Skipped`, and ctest still passes.
Windows: MSYS2 UCRT64 gfortran, or Intel ifx and icx on `PATH`; VS Code kits in `kernel/.vscode`.
SIMD: `MARCH=avx2|sse2|native`.

## Handbook

[`docs/peakmom.pdf`](docs/peakmom.pdf) (source `docs/peakmom.tex`): mathematics, API, routes, orders, benchmarks, accuracy,
cost, curved triangles.
[Slides: curved near pairs, step by step](docs/curved-near-2026-12-30.pdf) (64 slides, state of `master` 6224ee3, 2026-12-30).
From a concept to its code, formula and tests: `python3 kg/check.py --show <id>`; ids: `--find <file, symbol or label>`.
Contributors: `CONTRIBUTING.md`.

## Benchmarks and examples

`benchmark/` (see `benchmark/README.md`): tutorial examples in five languages, sphere, PIFA, patch and Yagi
benchmarks against reference solutions, CI gates, and the Python prototype of the curved routes. `docs/tutorial.html`:
interactive steps of the five curved pair classes (open in a browser).

## Licence

BSD 3-Clause (`LICENSE`).

Cite: `CITATION.cff`.
