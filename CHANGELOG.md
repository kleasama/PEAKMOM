# Changelog

The ABI (`peakmom.h`) is unchanged across these releases. `docs/HANDBOOK.md` Chapter 5 records every bug with
its mechanism, fix and regression test; `PROGRESS.md` the measurements behind each change.

## 1.2.0 — 2026-10-08

- Contact pairs (T-junctions, vertices on faces, piercings): the composed `K`, `nK`, `nL` blocks were judged by
  the piece estimates alone and could be 120 % off with status 0 (B13); now judged and refined as a whole.
- Touching pairs: the panelled levels map every piece about its nearest feature and halve a piece with a
  feature at each end; the tip-fan and folded-sliver pairs that stalled in status 5 now meet tol.
- One classification per pair; edge ladders continued in the composed-block pass instead of restarted
  (−1 % instructions on touching pairs).
- `fixed_order = −1` reports `est = tol` instead of −1 (floors and the near remainder still apply).
- Verification: `make bench-instr` (callgrind counts), `make memcheck`, the `contact/blocks` stress check, thin
  shapes in the reference check, the independent integrator extended to thin and grazing pairs, order-2 and
  order-3 compose kernels tested in Fortran; 27 reference pairs, 66 API checks, line coverage 98.0 %.
- Build: install rule and package config (`find_package(peakmom)` → `peakmom::peakmom`), CI workflow, BSD
  3-Clause license.

## 1.1.0 — 2026-10-08

- Fixed B1–B6, B8–B12 (handbook Chapter 5): scale invariance of touching pairs above |k| ≈ 100, the estimate of
  split and overlapping pairs, a crash on sub-snap needles, piercings missed on slivers, the near remainder
  check above k·d 30, the rounding floor of thin triangles, the composed blocks of thin triangles.
- Far pairs: ladder from the calibrated degree, symmetric rules, every far pair of a tile batched (−30 to −42 %
  per pair, fills −12 to −17 %); near pairs −7 %.
- Portable CMake presets, Linux and Windows builds, Python/MATLAB loaders, `make` pipeline, the stress suite,
  the independent integrator with a two-resolution guard, Mie and EMCC validation, the developer handbook.

## 1.0.0

- Initial release: moments, tested blocks, point and plane-wave entries; Windows build.
