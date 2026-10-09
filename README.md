<h1><picture><source media="(prefers-color-scheme: dark)" srcset="docs/logo/peakmom-dark.svg"><img src="docs/logo/peakmom-light.svg" alt="PEAKMOM" height="64"></picture></h1>

[![ci](https://github.com/kleasama/peakmom/actions/workflows/ci.yml/badge.svg)](https://github.com/kleasama/peakmom/actions/workflows/ci.yml)

Galerkin Method-of-Moments integrals for flat triangles, delivered as a self-contained C-ABI shared library
(Fortran 2018, no dependencies beyond the compiler runtime). A triangle pair, a complex wavenumber, a basis and an operator mask go
in; the singular, near-singular and regular integrals of the EFIE, MFIE, CFIE and PMCHWT operators come out
with an error estimate that is checked against the requested tolerance. Mesh handling, assembly and solvers
stay with the caller.

| | |
|---|---|
| operators | $\mathcal L$, $\hat n\times\mathcal L$, $\mathcal K$, $\hat n\times\mathcal K$ tested blocks; the moments $A$, $B^{(l)}$, $C$, $D^{(l)}$ behind them; point potentials; plane-wave moments |
| bases | RWG, $\hat n\times$RWG and caller tables of nodal shapes to order 3 |
| pairs | self, common edge, common vertex, contact (T-junctions, piercings, crossings), coplanar overlap, near, far — every pair classified and integrated by the method of its class, every result with an estimate unless a positive fixed order is asked |
| wavenumber | any complex $k$ (time dependence $e^{-i\omega t}$); checked from $k\,d = 10^{-4}$ to 200, for $\|k\|$ to $10^6$ in absolute units and for Im $k$ of both signs to the overflow edge |
| threads | a built-in pool (8 MB worker stacks; a calling thread needs 600 KB); results bitwise identical for any thread count and any batching |
| gateways | C (`peakmom.h`), Fortran (`peakmom.f90`), Python/NumPy (`peakmom.py`), MATLAB/Octave (`peakmom_mex.c`) |

## Quick start

```sh
make build test                 # cmake --preset release, ctest; libraries in lib/
make all                        # clean, build, test, bench, validate (Mie and EMCC benchmarks) -> reports/
make coverage memcheck bench-instr  # memcheck and bench-instr: after make build, with valgrind
cmake --install kernel/build/release --prefix <dir>     # find_package(peakmom) -> peakmom::peakmom;
                                                        # PYTHONPATH=<dir>/lib (lib64 on some systems, bin on Windows) -> import peakmom
pip install .                   # the Python package with its libraries (three on x86-64; wheel: python -m build)
```

```python
import numpy as np, peakmom as pm                       # pip install ., or kernel/ on PYTHONPATH
V = ...                                                 # (nt, 3, 3) vertex coordinates of a closed mesh
r = pm.tested_blocks(V, V, k, ops=pm.L | pm.NK, sym=False, tol=1e-6)
Z_L, Z_nK, est, status = r['L'], r['nK'], r['est'], r['status']     # blocks (nt, ns, 3, 3) over the half-RWG functions
```

`kernel/examples/plate.{py,c,cpp,f90,m}` solve the EFIE of a PEC plate end to end; `kernel/validation/sphere.py`,
`dielectric_sphere.py` and `emcc.py` the PEC and penetrable spheres against the Mie series and the EMCC almond
and ogive. Toolchain: gfortran ≥ 13, gcc, CMake ≥ 3.21, Ninja; Python 3 with NumPy (the stress suite also needs
mpmath, the Mie and EMCC benchmarks SciPy, the independent integrator numba); valgrind for `make memcheck` and `make bench-instr`; for the gateway MATLAB R2018a
or Octave 8.4 or later (interleaved complex API, no separate-complex path). The build makes `lib/peakmom`
(portable; the only one off x86-64), `peakmom_v3` (AVX2/FMA) and `peakmom_v4` (AVX-512); the loaders pick the widest the CPU runs.

## Layout

| where | what |
|---|---|
| `kernel/PEAKMOM_KERNEL.md` | conventions, API, integration methods, measured accuracy and cost, build |
| `kernel/src` | the library |
| `kernel/test`, `kernel/validation` | accuracy suite (27 reference pairs) and ten themed suites (373 checks in 140 `ctest` tests per library), stress suite (18 adversarial checks), the independent integrator, benchmarks |
| `docs/peakmom.pdf` (`.tex`) | textbook: theory, algorithms, implementation notes, limits |
| `docs/HANDBOOK.md` | developer handbook: pipeline, control flow, data structures, accuracy contract, bug record, verification kit, measurements |
| `PROGRESS.md`, `CHANGELOG.md` | project tracker; release notes |

BSD 3-Clause license (`LICENSE`): link it into any code, open or closed, GPL or not, keeping the notice.
