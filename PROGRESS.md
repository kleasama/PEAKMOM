# PEAKMOM hardening and performance — progress tracker

Repo: `peakmom/` (git, initial commit = pristine 1.0.0 zip). Host: Linux x86-64 (AVX-512), gfortran 13.3, 2 vCPU, 7 GB.
Commit format: `<area>: <imperative summary>` (+ optional body). No co-author lines.

## Baseline (pristine sources, this host)

| item | result |
|---|---|
| `cmake --preset release` | fails: presets hard-code Windows toolchain paths |
| build | fails ×3: `-Werror=maybe-uninitialized` (pm_contact `ao`, pm_point `v1r/v1i`), objects not PIC, `-static-libgfortran` into a `.so` |
| ctest (after local fixes) | tests linked `-static` segfault at exit in libgfortran `close_unit_1` (after passing); dynamic link: 10/10 pass |
| accuracy (26 ref cases, tol 1e-11) | worst 2.65e-11, 0 failures (all three libs) |
| bench v3, 1 thread (µs/pair) | self 11.8, edge 132, vertex 201, near 1010, far 16.4 (k·d 2.4, tol 1e-6); sphere L,sym 2.16, L 4.0, L\|nK 8.9 |
| bench v4 vs v3 | v4 *slower* on far pairs (20.9 vs 16.4; 1240 vs 754 at k·d 24) — loader would pick it |
| sphere vs Mie (level 2→3) | L2 far-field error 2.2e-2 → 5.6e-3 (EFIE, ka 1); MFIE/CFIE consistent; 0 NOT_MET |

## Known bugs

| id | severity | description | status |
|---|---|---|---|
| B1 | critical, silent | touching pairs (self/edge/vertex) at absolute \|k\| ≳ 100: block = 0 with est = 0, status 0 (k≈100–250); est = 1e308 status 5 (k≈300–900); non-finite (k ≥ 1000). Independent of triangle size and position; near/far pairs unaffected. Cause: `pm_touch::kernel_strip` pads unused lanes with `rz = 1`, so `ds = nd + 8 + ⌈½·max κ⌉` sees absolute \|k\|; Miller's backward recurrence then runs O(\|k\|) steps and the small-κ lanes overflow. No overflow guard exists even for legitimate strips (κ from 1e-6 to 20 in one strip). | open |
| P1 | build | Linux build/test pipeline broken (see baseline) | fixed ⟂1 |
| P2 | build | loaders (`peakmom.py`, `peakmom_mex.c`) look for `*.dll` only | fixed ⟂1 |
| P3 | perf | AVX-512 library slower than AVX2 on far pairs; load policy "widest wins" | open |
| P4 | hygiene | stray artifacts in the tree: `kernel/pm_kinds.mod`, `kernel/pm_samples.txt`, `kernel/validation/pm_samples.txt`, `kernel/pec_sphere_rcs_L3_ka2.png` | fixed ⟂1 |

## Checklist

Legend: ☐ pending · ◐ in progress · ☑ done · ⟂ checkpoint (commit, review, fresh session)

### Phase 1 — pipeline: clean → build → test → bench → validate
| # | step | status | notes |
|---|---|---|---|
| 1.1 | CMake portability: PIC core objects; `-static*` link flags Windows-only; `winmm` Windows-only; portable presets (`release`, `debug`, `coverage`) next to the Windows ones (`*-tdm`) | ☑ | warning-free under full `-Werror`; `lib/` created at configure |
| 1.2 | root-fix the two `-Werror` warnings (initialize `ao`/`ai`, `v1r`/`v1i`) | ☑ | false positives of gfortran 13; zeroing costs nothing measurable |
| 1.3 | platform-aware library lookup in `peakmom.py` and `peakmom_mex.c` (`.so`/`.dylib`/`.dll`), `PEAKMOM_DLL` override kept | ☑ | mex already handled `.so`; `.dylib` added |
| 1.4 | one driver `Makefile` (repo root): `clean build test bench validate coverage all`; tables land in `reports/` | ☑ | `bench`/`validate` reuse the existing scripts |
| 1.5 | remove stray artifacts (Q2) | ☑ | `pm_kinds.mod`, 2× `pm_samples.txt`, the PNG; rsps files kept |
| 1.6 | coverage build (`--coverage`) and a `coverage` target; record baseline line coverage | ☑ | gcovr mis-parses gfortran JSON → own 50-line `validation/coverage.py` over gcov text; baseline **94.7 %** (pm_near 75 %: thin-T′ path untested) |
| ⟂1 | commit "build: …", review | ☑ | |

### Phase 2 — stress harness ("bleed")
| # | step | status | notes |
|---|---|---|---|
| 2.1 | `validation/stress.py`: invariance sweeps (scale 1e-6..1e3 at fixed k·d, translation to 1e3, rotation, vertex permutation, swap symmetry L/K, reciprocity), complex k (Im k up to overflow edge), tol 1e-2..1e-14, p 1..3, caller tables, batch vs single bitwise, threads 1 vs 2 bitwise | ☐ | truth = self-consistency + fixed_order 40 + swap |
| 2.2 | geometry torture: slivers/needles/caps to the 1e-12 degeneracy edge, obtuse 179.9°, ε-shifted copies (1e-14..1e-2 d), gap just above/below `snap`, T-junctions, crossings, coplanar overlaps, piercing, hovering vertex, size ratios 1e3 | ☐ | |
| 2.3 | electrical-size torture: k·d 0.001..200 on all classes; est honesty (status 0 ⇒ err ≤ tol, err ≤ 10·est) | ☐ | |
| 2.4 | point/plane-wave entries: points on vertices, edges, interior, grazing, far; directions non-unit (reject), huge batches | ☐ | |
| 2.5 | memory/UB: Debug `-fcheck=all -fsanitize=address,undefined` over tests + reduced stress; valgrind on test_api | ☐ | |
| 2.6 | thread safety: concurrent batched calls from several caller threads (pool-busy path), TSan build of runtime | ☐ | |
| 2.7 | file every finding above as B*n* with a 5-line reproducer | ☐ | |
| ⟂2 | commit "test: …", review | ☐ | |

### Phase 3 — fixes (one commit per bug, regression test with each)
| # | step | status | notes |
|---|---|---|---|
| 3.1 | B1: padding lanes κ = 0; per-lane Miller start degree (lane-masked), forward recurrence for κ ≫ n_d; regression test = scale sweep | ☐ | |
| 3.2 | B2.. as found | ☐ | |
| 3.3 | fold stress regressions into `test/test_stress.f90` (ctest) so the suite guards them | ☐ | |
| ⟂3 | commit(s), review | ☐ | |

### Phase 4 — performance (black-box and accuracy unchanged; bitwise thread determinism kept)
| # | step | status | notes |
|---|---|---|---|
| 4.1 | profile on Linux (gprof `-pg` static exe / callgrind) per class: far strips, common vertex, common edge, near | ☐ | project sampler is Windows-only |
| 4.2 | build-level: `-fno-semantic-interposition`, LTO, `-fno-math-errno`; v4 flags (`-mprefer-vector-width`), fix P3 load policy | ☐ | measure each |
| 4.3 | `pm_eik`: shorter minimax sin/cos/exp kernels (full double on the reduced range) | ☐ | |
| 4.4 | far ladder: evaluate embedded (same-node) error estimate à la Laurie/Berntsen–Espelid to remove the coarse rule evaluation; adopt only if the 20 000-pair honesty sweep shows no regression (Q6) | ☐ | |
| 4.5 | common-vertex pairs (25 % of a sphere fill): confirmation step n₁→n₁+2 (Gauss parity), level reuse | ☐ | |
| 4.6 | bench table before/after every change; no regression accepted | ☐ | |
| ⟂4 | commit(s), review | ☐ | |

### Phase 5 — validation against established benchmarks
| # | step | status | notes |
|---|---|---|---|
| 5.1 | PEC sphere (Mie): EFIE/MFIE/CFIE levels 2–4, ka 1–8 incl. resonances; dielectric/lossy sphere PMCHWT | ☐ | quantitative |
| 5.2 | EMCC targets: NASA almond (1.19 GHz) and ogive (1.18 GHz), parametric meshes with tip slivers, CFIE monostatic HH/VV vs published measurements (Q1) | ☐ | robustness + physics |
| 5.3 | performance tables on these fills (µs/pair by class, threads) | ☐ | |
| ⟂5 | commit, review | ☐ | |

### Phase 6 — documentation
| # | step | status | notes |
|---|---|---|---|
| 6.1 | `docs/HANDBOOK.md`: numbered chapters/equations/algorithms, data-structure decisions, metrics, pickup notes | ☐ | |
| 6.2 | update `peakmom.tex` / `PEAKMOM_KERNEL.md` where behaviour or numbers changed; version bump (Q3) | ☐ | |
| ⟂6 | final commit, review | ☐ | |

## Open questions for Klearchos (answered 2026-10-07: all defaults accepted)
| id | question |
|---|---|
| Q1 | EMCC scope: almond 1.19 GHz + ogive 1.18 GHz (≈1 λ, dense solve fits this box). Do you have digitized Woo-1993 measured curves to drop in, or shall I search/digitize published data (±1 dB)? Your 7 GHz almond needs ≈20k unknowns → not solvable densely here. |
| Q2 | Delete the stray artifacts (P4) and the rsps-specific `README_RSPS.md`/`unit_scaling_excerpt.cpp` once B1 is fixed? |
| Q3 | Version 1.0.0 → 1.1.0 at the end (ABI unchanged)? |
| Q4 | Handbook as `docs/HANDBOOK.md` beside the textbook `peakmom.tex`? |
| Q5 | Coverage ≥ 95 % measured over `kernel/src` lines with gcov; agreed? |
| Q6 | OK to pursue the embedded far-pair estimate (4.4) only under the no-regression rule, otherwise drop it? |

## Notes
- Measured on a noisy 2-vCPU cloud box: bench numbers are ≈2× the i7-12850HX figures of the textbook; compare relative changes only.
