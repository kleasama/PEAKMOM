<h1><picture><source media="(prefers-color-scheme: dark)" srcset="docs/logo/peakmom-dark.svg"><img src="docs/logo/peakmom-light.svg" alt="PEAKMOM" height="64"></picture></h1>

[![ci](https://github.com/kleasama/peakmom/actions/workflows/ci.yml/badge.svg)](https://github.com/kleasama/peakmom/actions/workflows/ci.yml)
[![manual](https://github.com/kleasama/peakmom/actions/workflows/manual.yml/badge.svg)](https://github.com/kleasama/peakmom/actions/workflows/manual.yml)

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
| wavenumber | any complex $k$; checked from $k\,d = 10^{-4}$ to 200, for $\|k\|$ to $10^6$ in absolute units and for Im $k$ of both signs to the overflow edge |
| threads | a built-in pool (8 MB worker stacks; a calling thread needs 700 KB); results bitwise identical for any thread count and any batching |
| gateways | C (`peakmom.h`), Fortran (`peakmom.f90`), Python/NumPy (`peakmom.py`), MATLAB/Octave (`peakmom_mex.c`) |

## Quick start

```sh
make build test                 # cmake --preset release, ctest; libraries in lib/
make all                        # clean, build, test, bench, validate (Mie and EMCC benchmarks) -> reports/
make coverage memcheck bench-instr  # memcheck and bench-instr: after make build, with valgrind
cmake --install kernel/build/release --prefix <dir>     # find_package(peakmom) -> peakmom::peakmom;
                                                        # pkg-config peakmom; Fortran: use peakmom (include/peakmom.mod)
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
and ogive. Toolchain, the three libraries and build options: manual, Tutorial (Build, test, files).

## API

| entry | does |
|---|---|
| `peakmom_version` | the library version |
| `peakmom_cpu_v3`, `peakmom_cpu_v4` | 1 when this library's instruction set runs on the CPU |
| `peakmom_get_last_error` | the calling thread's last error message |
| `peakmom_opts_default` | the default `peakmom_opts` (`tol`, `far_ratio`, `snap`, `fixed_order`, `threads`) |
| `peakmom_basis_builtin` | the node tables of RWG or $\hat n\times$RWG on one triangle |
| `peakmom_eval_moments_pair` | the moments $A$, $B^{(l)}$, $C$, $D^{(l)}$ of one pair |
| `peakmom_eval_point_moments` | the potentials $S$, $S'$, $\nabla S$ of one triangle at points |
| `peakmom_eval_pw_moments` | the plane-wave moments of one triangle in given directions |
| `peakmom_eval_tested_pair` | the $\mathcal L$, $\hat n\times\mathcal L$, $\mathcal K$, $\hat n\times\mathcal K$ blocks of one pair |
| `peakmom_eval_tested_pairs` | the same for pair $i$ of two stacked lists, threaded |
| `peakmom_eval_tested_blocks` | the same for every pair of two lists; `sym` for one list |

| convention | rule |
|---|---|
| time dependence | $e^{-i\omega t}$ |
| Green function | $g = e^{ikR}/(4\pi R)$, any complex $k$ |
| loss | Im $k > 0$ is lossy; Im $k < 0$ grows |
| units | any length unit, $k$ in its inverse |
| arrays | column-major, dimensions as in the header's comments; a triangle is 9 doubles, vertex by vertex; complex outputs `peakmom_complex` (`double _Complex`, `std::complex<double>` in C++); the pair entries take NULL for parts and operators not asked; a NULL requested output (any block of the point and plane-wave entries) is status 1 |
| status | 0 met, 1 null argument, 2 invalid argument, 3 non-finite, 4 degenerate triangle, 5 tol not met (values and `est` returned), 6 overlap not resolved |

Declarations: `kernel/peakmom.h`; definitions, status and estimates: manual, Tutorial (C API, Tolerance and
estimates); threads and pool: Implementation notes (Threading).

## Layout

| where | what |
|---|---|
| `kernel/src` | the library |
| `kernel/test`, `kernel/validation` | accuracy suite (27 reference pairs) and ten themed suites (377 checks in 144 `ctest` tests per library), stress suite (18 adversarial checks), the independent integrator, the calibration harness, benchmarks |
| `docs/peakmom.tex` | manual: What PEAKMOM computes, Tutorial, Mathematics, Implementation notes, Validation and benchmarks, Calibrated mode, Bug record, Limits, Development; [PDF](https://github.com/kleasama/PEAKMOM/releases/latest/download/peakmom.pdf) attached to each release and to every `manual` workflow run |
| `docs/RESEARCH.md` | research notes and the ranked proposals |
| `PROGRESS.md` | project tracker |

## Releases

The ABI (`peakmom.h`) is unchanged across releases; every bug with its fix and regression test: manual, Bug record.

| version | date | tag |
|---|---|---|
| 1.3 series | unreleased | — |
| 1.2.0 | 2026-10-08 | `v1.2.0` (9345cfa) |
| 1.1.0 | 2026-10-08 | — |
| 1.0.0 | — | — |

## Licence

BSD 3-Clause (`LICENSE`): link it into any code, open or closed, GPL or not, keeping the notice.
