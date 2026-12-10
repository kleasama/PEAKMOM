<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/logo/peakmom-dark.svg">
    <img src="docs/logo/peakmom-light.svg" alt="PEAKMOM" width="480">
  </picture>
</p>

# PEAKMOM

PEAKMOM computes the Galerkin method-of-moments integrals of electromagnetic surface integral
equations over flat triangles. It is a Fortran 2018 library with a C ABI and no dependencies.
The caller keeps the mesh, the matrix assembly and the solver.

## What you get

| callback | returns |
|---|---|
| `peakmom_eval_tested_pair` | tested EFIE and MFIE blocks (L, n x L, K, n x K) of one triangle pair |
| `peakmom_eval_point_moments` | potentials of one triangle at many points |
| `peakmom_eval_pw_moments` | plane-wave moments of one triangle for many directions |

Declarations: `kernel/peakmom.h`. Wavenumber k is complex; time convention $e^{-\mathrm{i}\omega t}$.
Status 0 is success.

## Design

| item | rule |
|---|---|
| accuracy | error <= 1e-6 against order-32 results; every pair class; good and fair triangles; kd 0.5 to 24 |
| pair classes | self, edge, vertex (touching), near, far; one route each |
| orders | frozen at compile time per route and kd band; no run-time adaptivity |
| tables | all quadrature rules and series coefficients are compile-time constants |
| threads | the library is serial and reentrant; the caller threads the fill, one writer per pair block |
| CPU | AVX2 + FMA by default if the host has it; SSE2 fallback (`make build MARCH=`) |
| mesh | healthy and conforming: triangles meet only at shared vertices or edges |

## Build

```sh
make build test     # gfortran >= 13, gcc, CMake >= 3.22, Ninja; libraries in lib/
```

## Handbook

`docs/peakmom.pdf` (source `docs/peakmom.tex`): mathematics, API, routes, orders, accuracy, cost.
Contributors: `CONTRIBUTING.md`.

## Curved triangles (prototype)

`curved/`: Python prototype of the pair classes, operators and callbacks on quadratic triangles, with the Fortran port design (handbook chapter 12). `make curved` runs its tests. Fortran port in progress: entries `peakmom_eval_tested_pair_curved` (far, touching and near pairs), `peakmom_eval_point_curved`, `peakmom_eval_pw_curved` (handbook section 12.8). `curved/pifa.py`: conformal PIFA benchmark with near pairs; `curved/view.py`: mesh view of sphere and PIFA (SVG, TikZ). `curved/tutorial.html`: interactive steps of the five pair classes (open in a browser).

## Licence

BSD 3-Clause (`LICENSE`).
