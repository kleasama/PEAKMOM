<h1><picture><source media="(prefers-color-scheme: dark)" srcset="docs/logo/peakmom-dark.svg"><img src="docs/logo/peakmom-light.svg" alt="PEAKMOM" height="64"></picture></h1>

[![ci](https://github.com/kleasama/PEAKMOM/actions/workflows/ci.yml/badge.svg)](https://github.com/kleasama/PEAKMOM/actions/workflows/ci.yml)
[![manual](https://github.com/kleasama/PEAKMOM/actions/workflows/manual.yml/badge.svg)](https://github.com/kleasama/PEAKMOM/actions/workflows/manual.yml)
[![licence](https://img.shields.io/badge/licence-BSD--3--Clause-blue.svg)](LICENSE)
[![release](https://img.shields.io/github/v/release/kleasama/PEAKMOM?label=release)](https://github.com/kleasama/PEAKMOM/releases/latest)

Galerkin MoM integrals over flat triangles. C-ABI shared library, Fortran 2018, no dependencies beyond the
compiler runtime. In: triangle pair, complex k, basis, operator mask. Out: EFIE, MFIE, CFIE and PMCHWT integrals
with an error estimate checked against the tolerance. Mesh, assembly and solver stay with the caller.

| feature | scope |
|---|---|
| operators | $\mathcal{L}$, $\hat{n}\times\mathcal{L}$, $\mathcal{K}$, $\hat{n}\times\mathcal{K}$ tested blocks; the moments $A$, $B^{(l)}$, $C$, $D^{(l)}$ behind them; point potentials; plane-wave moments |
| bases | RWG, $\hat{n}\times\mathrm{RWG}$ and caller tables of nodal shapes to order 3 |
| pairs | self, common edge, common vertex, contact (T-junctions, piercings, crossings), coplanar overlap, near, far: each class has its own method; estimate on every result except at a positive fixed order |
| wavenumber | any complex k; checked for $k\,d$ from $10^{-4}$ to 200, $\lvert k\rvert$ to $10^6$, $\operatorname{Im} k$ of both signs to overflow |
| threads | built-in pool (8 MB worker stacks; caller needs 700 KB); bitwise identical for any thread count and batching |
| gateways | C (`peakmom.h`), Fortran (`peakmom.f90`), Python/NumPy (`peakmom.py`), MATLAB/Octave (`peakmom_mex.c`) |

## Quick start

Needs gfortran ≥ 13, gcc, CMake ≥ 3.22, Ninja; Python 3 with NumPy for the binding.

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

`kernel/examples/plate.{py,c,cpp,f90,m}`: PEC plate EFIE end to end. `kernel/validation/sphere.py`,
`dielectric_sphere.py`, `emcc.py`: spheres against Mie; EMCC almond and ogive. Build options: manual, Tutorial.

## API

| entry | does |
|---|---|
| `peakmom_version` | the library version |
| `peakmom_cpu_v3`, `peakmom_cpu_v4` | 1 if the CPU runs this ISA |
| `peakmom_get_last_error` | last error of the calling thread |
| `peakmom_opts_default` | the default `peakmom_opts` (`tol`, `far_ratio`, `snap`, `fixed_order`, `threads`) |
| `peakmom_basis_builtin` | RWG or $\hat{n}\times\mathrm{RWG}$ node tables |
| `peakmom_eval_moments_pair` | the moments $A$, $B^{(l)}$, $C$, $D^{(l)}$ of one pair |
| `peakmom_eval_point_moments` | the potentials $S$, $S'$, $\nabla S$ of one triangle at points |
| `peakmom_eval_pw_moments` | the plane-wave moments of one triangle in given directions |
| `peakmom_eval_tested_pair` | the $\mathcal{L}$, $\hat{n}\times\mathcal{L}$, $\mathcal{K}$, $\hat{n}\times\mathcal{K}$ blocks of one pair |
| `peakmom_eval_tested_pairs` | same, pair i of two lists, threaded |
| `peakmom_eval_tested_blocks` | same, all pairs of two lists; `sym` for one list |

| convention | rule |
|---|---|
| time dependence | $e^{-\mathrm{i}\omega t}$ |
| Green function | $g = e^{\mathrm{i}kR}/(4\pi R)$, any complex k |
| loss | $\operatorname{Im} k > 0$ is lossy; $\operatorname{Im} k < 0$ grows |
| units | any length unit, k in its inverse |
| arrays | column-major, dimensions as in the header's comments; a triangle is 9 doubles, vertex by vertex; complex outputs `peakmom_complex` (`double _Complex`, `std::complex<double>` in C++); the pair entries take NULL for parts and operators not asked; a NULL requested output (any block of the point and plane-wave entries) is status 1 |
| status | 0 met, 1 null argument, 2 invalid argument, 3 non-finite, 4 degenerate triangle, 5 tol not met (values and `est` returned), 6 overlap not resolved |

Declarations: `kernel/peakmom.h`. Details: manual, Tutorial and Implementation notes.

## Where to read next

| for | read |
|---|---|
| method, API, validation, bugs, limits | manual: [PDF](https://github.com/kleasama/PEAKMOM/releases/latest/download/peakmom.pdf), [`manual` run](https://github.com/kleasama/PEAKMOM/actions/workflows/manual.yml) artifact, `docs/peakmom.tex` |
| research, ranked proposals | [`docs/RESEARCH.md`](docs/RESEARCH.md) |
| progress, open bugs | [`PROGRESS.md`](PROGRESS.md) |
| contributing | [`CONTRIBUTING.md`](CONTRIBUTING.md) |
| citation | [`CITATION.cff`](CITATION.cff) |

## Layout

| where | what |
|---|---|
| `kernel/src` | the library |
| `kernel/peakmom.h`, `peakmom.f90`, `peakmom.py`, `peakmom_mex.c` | gateways: C, Fortran, Python/NumPy, MATLAB/Octave MEX |
| `kernel/build_mex.m` | MEX build into `lib/` (CMake does it with Octave ≥ 8.4) |
| `kernel/exports.def` | Windows export list |
| `kernel/CMakeLists.txt`, `CMakePresets.json` | build; presets `release`, `debug`, `coverage`, `release-tdm`, `debug-tdm` |
| `kernel/examples` | PEC plate tutorial in five languages (run by `ctest`) |
| `kernel/test`, `kernel/validation` | accuracy suite (27 reference pairs), ten themed suites (389 checks in 148 `ctest` tests per library), stress suite (18 checks), independent integrator, calibration harness, benchmarks |
| `kernel/run_pec_plate_demo.py` | PEC plate current and RCS to CSV, NPY, PNG |
| `kernel/run_pec_sphere_demo.py`, `run_dielectric_sphere_demo.py` | sphere runs plotted against Mie |
| `kernel/peakmom_farfield.py` | far field and RCS of an RWG current |
| `lib/` | built libraries (untracked) |
| `Makefile`, `pyproject.toml` | pipeline; Python package |
| `docs/peakmom.tex` | manual |
| `docs/RESEARCH.md` | research notes, ranked proposals |
| `docs/logo` | logo |
| `PROGRESS.md` | project tracker |
| `CONTRIBUTING.md`, `CITATION.cff`, `LICENSE` | contributing, citation, licence |
| `.github/workflows` | `ci.yml` (test), `manual.yml` (PDF), `nightly.yml` (stress, reference, coverage) |

## Releases

ABI unchanged across releases. Bugs and fixes: manual, Bug record.

| version | date | tag |
|---|---|---|
| 1.3 series | unreleased | — |
| 1.2.0 | 2026-10-08 | `v1.2.0` (9345cfa) |
| 1.1.0 | 2026-10-08 | — |
| 1.0.0 | — | — |

## Licence

BSD 3-Clause (`LICENSE`).
