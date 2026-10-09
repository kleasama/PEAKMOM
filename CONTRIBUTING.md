# Contributing to PEAKMOM

The rules in full: the manual, chapter Development (`docs/peakmom.tex`; toolchain, conventions, pickup checklist).

## Toolchain

gfortran 13 or later, gcc (C11), CMake 3.21 or later and Ninja on Linux, macOS or Windows (MSYS2 UCRT64); Python 3
with NumPy for the binding, the validation and the benchmarks; valgrind for `make memcheck` and `make bench-instr`.

| make target | does |
|---|---|
| `build`, `test` | CMake preset `release` into `lib/`; `ctest` |
| `memcheck`, `coverage` | valgrind over the suites; line coverage of `kernel/src` (gate 95 %) |
| `bench-instr`, `bench` | instruction counts (callgrind); timings |
| `validate`, `all` | Mie and EMCC benchmarks into `reports/`; clean, build, test, bench, validate |

## Conventions

| item | rule |
|---|---|
| commit | `<area>: <summary>` in lower case (`fix`, `perf`, `test`, `build`, `ci`, `validation`, `benchmarks`, `research`, `docs`, `release`, `progress`); a body with the mechanism and the measured effect; no co-author lines |
| Fortran | modules private by default with an explicit public list; routines `pure` except the API layer; scalar arguments by `value`; one banner comment per routine stating its contract |
| format | 90 columns (`-ffree-line-length-90`); warnings are errors (`-Werror`) |
| tests | each fix carries a regression test in its themed suite (`kernel/test/test_<theme>.f90`) that fails on the old source; tests assert values; coverage of `kernel/src` stays at or above 95 % |
| results | no accuracy or performance regression; a performance change passes `kernel/validation/instr.py --compare kernel/validation/data/instr.json` (0.5 % gate), then `bench.py` |
| docs | the manual section, `README.md` count or limit a change touches, in the same commit |

## Pull requests

1. A branch from `master`, one commit per step.
2. `make build test` before every push; `make memcheck` after a change that adds state or touches array bounds;
   `python3 kernel/validation/stress.py --quick` after a kernel change.
3. Open a pull request to `master`; CI (`ci.yml`, and `manual.yml` for the manual) must pass.
4. The owner reviews and merges.
