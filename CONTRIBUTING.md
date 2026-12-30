# Contributing to PEAKMOM

Handbook: `docs/peakmom.pdf` (source `docs/peakmom.tex`). Toolchain, make targets, suites and
scripts: handbook chapter "Build, test, validation".

## Conventions

| item | rule |
|---|---|
| commit | `<area>: <summary>`, lower case; area: the module or folder changed (`kernel`, `mom_core`, `mesh_core`, `sphere`, `benchmark`, `gates`, `docs`, `ci`, `kg`), or `perf`, `test`, `build`, `release`; body: mechanism and measured effect; no co-author lines or other trailers |
| prose | British English, ASD-STE100: short clear statements, tables |
| design | the rules of `README.md`, section Design |
| Fortran | modules private by default; routines `pure` except the API layer; scalars by `value`; one contract comment per routine; inner `implicit none`; `! Finished` and `return` before `end` |
| format | Fortran 90 columns, Python 120; warnings are errors |
| Python | `ruff check .` (rules in `pyproject.toml`) |
| tests | each fix adds a regression test in `kernel/test/test_<theme>.f90` that fails on the old source; coverage of `kernel/src` ≥ 95 % (`make coverage`). A change in `benchmark/` adds a test in the `test_*.py` beside it (rules: `benchmark/README.md`) |
| results | no accuracy or performance regression; `instr.py --compare benchmark/gates/instr.json` (0.5 % gate), then `bench.py`. A kernel edit other than a comment or a rename can change bits in another routine: also `bits.py --tol 0` against the old library |
| docs | `peakmom.tex`, rebuilt `peakmom.pdf` and `README.md` in the same commit. PDF: `cd docs; latexmk -pdf -halt-on-error -outdir=build peakmom.tex; cp build/peakmom.pdf .`; packages: `.github/workflows/manual.yml` |
| graph | `kg/` nodes match code and handbook; `python3 kg/check.py` (CI job `linux`) |

## Pull requests

1. Branch from `master`, one commit per step; one PR per thread.
2. `make build test` before each push; `make memcheck` after changes to state or array bounds;
   `accuracy.py --n 3` after a kernel change.
3. PR CI must pass: `ci.yml` (`linux`, `valgrind`, `coverage`) and `manual.yml` (runs only if its paths change).
4. Merge when results are bit-equal or inside the frozen 1e-6 gate; the `master` run (also macOS,
   Windows) must end green. Ask the owner first for a
   change to maths, accuracy, API or kernel orders.

Release: set the version (`version.py` checks all places), then publish the GitHub release; `manual.yml` adds
the PDF and the zips.
