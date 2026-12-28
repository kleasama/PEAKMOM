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

| callback | returns |
|---|---|
| `peakmom_eval_tested_pair` | tested EFIE and MFIE blocks (L, n x L, K, n x K) of one triangle pair |
| `peakmom_eval_point_moments` | potentials of one triangle at many points |
| `peakmom_eval_pw_moments` | plane-wave moments of one triangle for many directions |
| `peakmom_eval_*_curved` | the same three on 6-node curved triangles (handbook chapter 8, Curved triangles) |

Declarations: `kernel/peakmom.h`. Wavenumber k is complex; time convention $e^{-\mathrm{i}\omega t}$.
Status 0 is success.

## Design

| item | rule |
|---|---|
| accuracy | error <= 1e-6 against order-32 results; every pair class; good and fair triangles; kd 0.5 to 24 (curved: kd <= 16) |
| pair classes | self, edge, vertex (touching), near, far; one route each |
| orders | frozen at compile time per route and kd band; no run-time adaptivity |
| tables | all quadrature rules and series coefficients are compile-time constants |
| threads | the library is serial and reentrant; the caller threads the fill, one writer per pair block |
| CPU | AVX2 + FMA by default (`MARCH=avx2`); SSE2 fallback (`MARCH=sse2`); host (`MARCH=native`) |
| mesh | healthy and conforming: triangles meet only at shared vertices or edges |

## Download

Each GitHub release has `peakmom.pdf` and one zip per platform: `linux-x64-avx2`, `linux-x64-sse2`,
`windows-x64-avx2`, `windows-x64-sse2`, `macos-arm64`. Use `sse2` if the CPU has no AVX2.

| zip folder | content |
|---|---|
| `lib/` or `bin/` | library; Python package `peakmom/` beside it (Linux needs `libgfortran5`) |
| `include/` | `peakmom.h`; `peakmom.mod` (same gfortran only) |
| `lib/cmake`, `lib/pkgconfig` | `find_package(peakmom)`, `pkg-config peakmom` |
| `share/peakmom/` | `peakmom.f90` (Fortran interface, any compiler), `build_mex.m`, `peakmom_mex.c`, `peakmom_help.m` (MATLAB, Octave), `examples/` |

MATLAB or Octave: `cd share/peakmom; addpath(build_mex()); addpath('examples'); plate`.

## Build

```sh
make build test     # gfortran >= 13, gcc, CMake >= 3.22, Ninja; libraries in lib/
make dist           # install to dist/peakmom, then every gateway against it
```
Windows: MSYS2 UCRT64 gfortran, or Intel ifx and icx on `PATH`; VS Code kits in `kernel/.vscode`.
SIMD: `MARCH=avx2|sse2|native`.

## Handbook

`docs/peakmom.pdf` (source `docs/peakmom.tex`): mathematics, API, routes, orders, benchmarks, accuracy,
cost, curved triangles.
Contributors: `CONTRIBUTING.md`.

## Benchmarks and examples

`benchmark/` (see `benchmark/README.md`): tutorial examples in five languages, sphere, PIFA, patch and Yagi
benchmarks against reference solutions, CI gates, and the Python prototype of the curved routes. `docs/tutorial.html`:
interactive steps of the five pair classes (open in a browser).

## Licence

BSD 3-Clause (`LICENSE`).
