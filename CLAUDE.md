# PEAKMOM

Galerkin MoM moments and tested blocks over flat and curved (6-node) triangles; C ABI; Fortran 2018.

## Load first

| need | read |
|---|---|
| a concept | `python3 kg/check.py --show <id>`; ids in `kg/**/*.yaml` |
| maths, tables | `docs/peakmom.tex` at the node's `doc` label |
| code | the node's `src` path#symbol |
| layout | `kernel/`: src (generators in `src/gen`), unit tests, bridges; `benchmark/README.md`: the rest |

## Commands

| task | command |
|---|---|
| build, test | `make build test` |
| one suite | `ctest --test-dir kernel/build/release -R '^<theme>\.' --output-on-failure` |
| benchmark suites | same, `-R '^(benchmark|engine|model_.*|report|layered|wizard|pifa|patch|yagi|mesh|mesh_gmsh)$'` |
| accuracy | `python3 benchmark/gates/accuracy.py --n 3`; curved: `accuracy_curved.py --n 2` |
| gates of CI | `make gates`: accuracy, benchmarks with limits (`benchmark/run.py`) |
| lint | `ruff check .` |
| graph | `python3 kg/check.py && (cd kg && python3 -m unittest -q)` |
| curved prototype | `make curved`; Mie: `python3 benchmark/curved/run.py 1 2 [MFIE]`; orders: `python3 benchmark/curved/accuracy.py --p 1` |

## Rules

| item | rule |
|---|---|
| prose | human first: short clear statements; minimum words; tables; British English; ASD-STE100 |
| commit | `<area>: <summary>`, author Klearchos Samaras; no co-author lines |
| change | code, `docs/peakmom.tex`, `kg/` in the same PR; CI green |
| merge | one PR per thread; `.claude/skills/ship` |
| orders | API `order`: 0 frozen table (`orders.frozen`), -1 fast preset (`orders.fast`), 1-32 forced; no tol |
| constants | quadrature rules and series terms are compile-time literals (`quad.tables`) |
| classes | self, edge, vertex, near, far only (`route.classify`) |
| Fortran | routine template kept: inner `implicit none`, `! Finished` + `return`; 90 columns |
| threads | none in the library; the caller threads (`api.threads`) |
| speed | reuse and SIMD only; AVX2 + FMA default, SSE2 fallback (`build.cmake`) |
| target | 1e-6 (`contract.accuracy`); coverage >= 95 % |

Agents: `.claude/agents/`. Skills: `.claude/skills/`.
