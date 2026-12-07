# Contributing to PEAKMOM

Handbook: `docs/peakmom.pdf` (source `docs/peakmom.tex`).

## Toolchain

gfortran ≥ 13, gcc (C11), CMake ≥ 3.22, Ninja; Linux, macOS or Windows (MSYS2 UCRT64). Python 3 with NumPy for
binding, validation and benchmarks; valgrind for `make memcheck` and `make bench-instr`.

The default build uses AVX2 + FMA if the host has it. `make build MARCH=` gives the SSE2 build
(valgrind needs it).

| make target | does |
|---|---|
| `build`, `test` | preset `release` into `lib/`; `ctest` |
| `memcheck`, `coverage` | valgrind over the suites; line coverage of `kernel/src` (gate 95 %) |
| `bench-instr`, `bench` | instruction counts (callgrind); timings |
| `validate`, `all` | Mie and EMCC benchmarks into `reports/`; clean, build, test, bench, validate |

## Conventions

| item | rule |
|---|---|
| commit | `<area>: <summary>`, lower case (`kernel`, `fix`, `perf`, `test`, `build`, `ci`, `validation`, `docs`, `release`); body: mechanism and measured effect; no co-author lines |
| Fortran | modules private by default; routines `pure` except the API layer; scalars by `value`; one contract comment per routine |
| format | 90 columns; warnings are errors |
| tests | each fix adds a regression test in `kernel/test/test_<theme>.f90` that fails on the old source; coverage of `kernel/src` ≥ 95 % |
| results | no accuracy or performance regression; `instr.py --compare kernel/validation/data/instr.json` (0.5 % gate), then `bench.py` |
| docs | `peakmom.tex`, rebuilt `peakmom.pdf` and `README.md` in the same commit |
| graph | `kg/` nodes match code and handbook; `python3 kg/check.py` (CI job `kg`) |

## Pull requests

1. Branch from `master`, one commit per step.
2. `make build test` before each push; `make memcheck` after changes to state or array bounds;
   `accuracy.py --n 3` after a kernel change.
3. CI (`ci.yml`, `manual.yml`) must pass.
4. The owner reviews and merges.
