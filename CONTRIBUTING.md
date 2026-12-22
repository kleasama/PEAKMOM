# Contributing to PEAKMOM

Handbook: `docs/peakmom.pdf` (source `docs/peakmom.tex`). Toolchain, make targets, suites and
scripts: handbook chapter "Build, test, validation".

## Conventions

| item | rule |
|---|---|
| commit | `<area>: <summary>`, lower case (`kernel`, `fix`, `perf`, `test`, `build`, `ci`, `validation`, `docs`, `release`); body: mechanism and measured effect; no co-author lines or other trailers |
| Fortran | modules private by default; routines `pure` except the API layer; scalars by `value`; one contract comment per routine |
| format | 90 columns; warnings are errors |
| Python | `ruff check .` (rules in `pyproject.toml`) |
| tests | each fix adds a regression test in `kernel/test/test_<theme>.f90` that fails on the old source; coverage of `kernel/src` ≥ 95 % (`make coverage`) |
| results | no accuracy or performance regression; `instr.py --compare benchmark/gates/instr.json` (0.5 % gate), then `bench.py` |
| docs | `peakmom.tex`, rebuilt `peakmom.pdf` and `README.md` in the same commit; during the clean-up waves only wave 4a rebuilds the PDF |
| graph | `kg/` nodes match code and handbook; `python3 kg/check.py` (CI job `linux`) |

## Pull requests

1. Branch from `master`, one commit per step; one PR per thread.
2. `make build test` before each push; `make memcheck` after changes to state or array bounds;
   `accuracy.py --n 3` after a kernel change.
3. PR CI must pass: `ci.yml` (`linux`, `valgrind`, `coverage`) and `manual.yml`.
4. Merge when results are bit-equal or inside the frozen 1e-6 gate; the `master` run (also macOS,
   Windows) must end green. Ask the owner first for a
   change to maths, accuracy, API or kernel orders.
