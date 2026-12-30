---
name: build-test
description: Build PEAKMOM and run tests, one suite, memcheck or coverage. Use after any change to kernel/, CMake or tests.
---

# Build and test

| step | command | when |
|---|---|---|
| build | `make build` | always |
| all suites | `make test` | before push |
| kernel suites | `ctest --test-dir kernel/build/release -LE 'slow\|memcheck' -j 4` (under 1 min) | after each kernel change |
| one suite | `ctest --test-dir kernel/build/release -R '^<theme>\.' --output-on-failure` | while fixing |
| memcheck | `make build MARCH=sse2 memcheck` (SSE2 for valgrind) | state or array-bound change |
| coverage | `make coverage` (gate 95 %) | new or removed code |

Themes: `api operators geometry scale points symmetry identity convergence extremes rules curved curvedcb crot cnear`.
Other tests: `accuracy`, `c`, `threads` (OpenMP caller; library serial), `exports`, `install`, `consumer`, `install_py`, `build_mex`, `gateway_input`, `gateway_python`, `example_*`, `gateway_curved`.
Benchmark tests (Python, `kg/bench`; all: `ctest -L slow`): `benchmark engine model_* report layered wizard pifa patch yagi mesh mesh_gmsh`.

Rules:
- After a failure, re-run only the failed suite until it passes.
- A fix adds a regression case in `kernel/test/test_<theme>.f90` that fails on the old source.
- A case is a `case ('label')` line in the suite's select; CMake registers it as a ctest.
- Compare with `check_lt(err, tol, what, st)` or `check_eq(got, want, what)` of `test_common`: a failure prints the numbers. `check` is for logicals only.
- Toolchain: gfortran >= 13, gcc, CMake >= 3.22, Ninja. Python: numpy scipy mpmath pyyaml coverage ruff; optional gmsh numba matplotlib.
