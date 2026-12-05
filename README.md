<h1><picture><source media="(prefers-color-scheme: dark)" srcset="docs/logo/peakmom-dark.svg"><img src="docs/logo/peakmom-light.svg" alt="PEAKMOM" height="64"></picture></h1>

[![ci](https://github.com/kleasama/PEAKMOM/actions/workflows/ci.yml/badge.svg)](https://github.com/kleasama/PEAKMOM/actions/workflows/ci.yml)
[![manual](https://github.com/kleasama/PEAKMOM/actions/workflows/manual.yml/badge.svg)](https://github.com/kleasama/PEAKMOM/actions/workflows/manual.yml)
[![licence](https://img.shields.io/badge/licence-BSD--3--Clause-blue.svg)](LICENSE)
[![release](https://img.shields.io/github/v/release/kleasama/PEAKMOM?label=release)](https://github.com/kleasama/PEAKMOM/releases/latest)

Galerkin Method-of-Moments integrals for flat triangles, delivered as a self-contained C-ABI shared library
(Fortran 2018, no dependencies beyond the compiler runtime). A triangle pair, a complex wavenumber, a basis and an
operator mask go in; the singular, near-singular and regular integrals of the EFIE, MFIE, CFIE and PMCHWT operators
come out with an error estimate that is checked against the requested tolerance. Mesh handling, assembly and
solvers stay with the caller.

| feature | scope |
|---|---|
| operators | $\mathcal{L}$, $\hat{n}\times\mathcal{L}$, $\mathcal{K}$, $\hat{n}\times\mathcal{K}$ tested blocks; the moments $A$, $B^{(l)}$, $C$, $D^{(l)}$ behind them; point potentials; plane-wave moments |
| bases | RWG, $\hat{n}\times\mathrm{RWG}$ and caller tables of nodal shapes to order 3 |
| pairs | self, common edge, common vertex, contact (T-junctions, piercings, crossings), coplanar overlap, near, far: every pair classified and integrated by the method of its class, every result with an estimate unless a positive fixed order is asked |
| wavenumber | any complex k; checked from $k\,d = 10^{-4}$ to 200, for $\lvert k\rvert$ to $10^6$ in absolute units and for $\operatorname{Im} k$ of both signs to the overflow edge |
| threads | a built-in pool (8 MB worker stacks; a calling thread needs 700 KB); results bitwise identical for any thread count and any batching |
| gateways | C (`peakmom.h`), Fortran (`peakmom.f90`), Python/NumPy (`peakmom.py`), MATLAB/Octave (`peakmom_mex.c`) |

## Quick start

Needs gfortran 13 or later, gcc, CMake 3.22 or later, Ninja and, for the binding, Python 3 with NumPy.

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
V = np.array([[[0, 0, 0], [0, 1, 0], [1, 0, 0]], [[0, 0, 0], [1, 0, 0], [0, 0, 1]],   # (nt, 3, 3) vertices of a closed mesh
              [[0, 0, 0], [0, 0, 1], [0, 1, 0]], [[1, 0, 0], [0, 1, 0], [0, 0, 1]]], float)
k = 2.0                                                 # any complex k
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
| `peakmom_basis_builtin` | the node tables of RWG or $\hat{n}\times\mathrm{RWG}$ on one triangle |
| `peakmom_eval_moments_pair` | the moments $A$, $B^{(l)}$, $C$, $D^{(l)}$ of one pair |
| `peakmom_eval_point_moments` | the potentials $S$, $S'$, $\nabla S$ of one triangle at points |
| `peakmom_eval_pw_moments` | the plane-wave moments of one triangle in given directions |
| `peakmom_eval_tested_pair` | the $\mathcal{L}$, $\hat{n}\times\mathcal{L}$, $\mathcal{K}$, $\hat{n}\times\mathcal{K}$ blocks of one pair |
| `peakmom_eval_tested_pairs` | the same for pair i of two stacked lists, threaded |
| `peakmom_eval_tested_blocks` | the same for every pair of two lists; `sym` for one list |

| convention | rule |
|---|---|
| time dependence | $e^{-\mathrm{i}\omega t}$ |
| Green function | $g = e^{\mathrm{i}kR}/(4\pi R)$, any complex k |
| loss | $\operatorname{Im} k > 0$ is lossy; $\operatorname{Im} k < 0$ grows |
| units | any length unit, k in its inverse |
| arrays | column-major, dimensions as in the header's comments; a triangle is 9 doubles, vertex by vertex; complex outputs `peakmom_complex` (`double _Complex`, `std::complex<double>` in C++); the pair entries take NULL for parts and operators not asked; a NULL requested output (any block of the point and plane-wave entries) is status 1 |
| status | 0 met, 1 null argument, 2 invalid argument, 3 non-finite, 4 degenerate triangle, 5 tol not met (values and `est` returned), 6 overlap not resolved |

Declarations: `kernel/peakmom.h`; definitions, status and estimates: manual, Tutorial (C API, Tolerance and
estimates); threads and pool: Implementation notes (Threading).

## Where to read next

| for | read |
|---|---|
| the method, the API in depth, validation, bugs, limits | the manual, [PDF](https://github.com/kleasama/PEAKMOM/releases/latest/download/peakmom.pdf) of the latest release or the `peakmom-pdf` artifact of the latest [`manual` run](https://github.com/kleasama/PEAKMOM/actions/workflows/manual.yml); source `docs/peakmom.tex` |
| open questions and the ranked proposals | [`docs/RESEARCH.md`](docs/RESEARCH.md) |
| the work in progress and the open bugs | [`PROGRESS.md`](PROGRESS.md) |
| a change of your own | [`CONTRIBUTING.md`](CONTRIBUTING.md) |
| a citation | [`CITATION.cff`](CITATION.cff) |

## Layout

| where | what |
|---|---|
| `kernel/src` | the library |
| `kernel/peakmom.h`, `peakmom.f90`, `peakmom.py`, `peakmom_mex.c` | the gateways: C header, Fortran module, Python/NumPy binding, MATLAB/Octave MEX source |
| `kernel/build_mex.m` | builds the MEX gateway into `lib/` from MATLAB or Octave (CMake does it where Octave 8.4 or later is found) |
| `kernel/exports.def` | the Windows export list of the C ABI |
| `kernel/CMakeLists.txt`, `CMakePresets.json` | build; presets `release`, `debug`, `coverage`, `release-tdm`, `debug-tdm` |
| `kernel/examples` | the PEC plate tutorial in Python, C, C++, Fortran and MATLAB/Octave (each run by `ctest`) |
| `kernel/test`, `kernel/validation` | accuracy suite (27 reference pairs) and ten themed suites (387 checks in 147 `ctest` tests per library), stress suite (18 adversarial checks), the independent integrator, the calibration harness, benchmarks |
| `kernel/run_pec_plate_demo.py` | the PEC plate with its surface current and bistatic RCS, written to CSV, NPY and PNG files |
| `kernel/run_pec_sphere_demo.py`, `run_dielectric_sphere_demo.py` | the runs of `validation/sphere.py` (EFIE, MFIE, CFIE) and `dielectric_sphere.py` (PMCHWT) plotted against Mie |
| `kernel/peakmom_farfield.py` | far field and bistatic RCS of an RWG current, for the plate demo |
| `lib/` | the built libraries (not tracked) |
| `Makefile`, `pyproject.toml` | the pipeline; the Python package build |
| `docs/peakmom.tex` | manual: What PEAKMOM computes, Tutorial, Mathematics, Implementation notes, Validation and benchmarks, Calibrated mode, Bug record, Limits, Development |
| `docs/RESEARCH.md` | research notes and the ranked proposals |
| `docs/logo` | the logo (light and dark) and the social preview |
| `PROGRESS.md` | project tracker |
| `CONTRIBUTING.md`, `CITATION.cff`, `LICENSE` | how to contribute, how to cite, the licence |
| `.github/workflows` | `ci.yml` (build and test on Linux, macOS, Windows), `manual.yml` (the manual PDF), `nightly.yml` (stress, reference, coverage) |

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
