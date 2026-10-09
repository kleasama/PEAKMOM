# Changelog

The ABI (`peakmom.h`) is unchanged across these releases. `docs/HANDBOOK.md` Chapter 5 records every bug with
its mechanism, fix and regression test; `PROGRESS.md` the measurements behind each change.

## Unreleased (1.3 series)

- Far ladders below distance ratio 1 start with a guard rung and decide on two changes, far edges too; `stress.py
  far` finds no silent failure (status 0 above 10 tol) where it found 21 (B14).
- A fixed order 41–64 keeps a far pair on the far rules, capped at degree 40; it took the near route (B15).
- A thin near source whose closed-form loss 10⁻¹⁵ γ σ passes tol/10 with γ > 100 takes exact ray moments; any
  other carries that loss in its floor; near pairs at status 0 up to 15 tol are within tol or status 5 (B17).
- Far pairs from distance ratio 1 that are not thin start at an a-priori bound: far pairs −26 % and −39 % at
  k d 2.4, sphere fills −21 to −28 % (B14).
- `pm_eik` takes the largest distance in a vectorised loop, bitwise equal: far pairs −4 to −8 %, fills −3 to
  −6 % (K2).
- Verification: the API suite split into ten themed suites, one `ctest` test per check; the status and last error
  of every entry on each input error; far pairs at small gap ratios and thin near pairs against references;
  concurrent callers through every batched entry; instruction counts gated against a tracked baseline.
- Benchmarks: contact, piercing, overlap, point and plane-wave classes; the common test pairs against bempp-cl,
  SCUFF-EM, DIRECTFN and DEMCEM; sphere fills against bempp-cl.
- Validation: the sphere tables measured in `sphere.py`, and every case over tol in the stress report.
- Benchmarks: the far fields of the sphere fills against Mie; the 0.5 d gap and far rows of the test pairs
  after B14.
- Build: `pip install .`; the installed Python package finds its libraries; the C++ plate tutorial; the runtime
  off x86 and off Linux; gfortran 16; the gateway compiles on glibc and writes interleaved complex outputs in
  place (MATLAB R2018a or Octave 8.4 and later).
- CI: Ubuntu, macOS and Windows; the image carries mpmath for the stress suite; memcheck and the instruction gate in jobs of their own; a new push to a pull
  request cancels its running run.
- Docs: the logo; the C ABI comments name the library, `pm_classify` and est = tol; the textbook and kernel notes follow the 1.2 control flow; research notes; the calibrated-mode
  design note.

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
