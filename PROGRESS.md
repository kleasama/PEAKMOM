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
| B1 | critical, silent | touching pairs at absolute \|k\| ≳ 100 lost scale invariance (block 0 with est 0 at k≈100–250; est 1e308/status 5 at 300–900; non-finite from 1e3): `kernel_strip` took Miller's start degree from the padding lanes (κ = \|k\|), no overflow guard. Fix a189ae4: active-lane start degree, 1e150 rescaling, forward recurrence for κ ≥ 2n_d+40. k·d ≤ 30 unchanged to 1e-15; edge swap at k·d 100: 2.5e-9 → 4e-12; independent reference agrees to 7.5e-11 (k·d 60), 1.2e-10 (k·d 100). | fixed |
| B2 | high, silent | `pieces_pair` read the unrequested families into `est` (uninitialised stack): est/status of split and overlapping pairs depended on the thread count and on batching. | fixed be69c51 |
| B3 | crash | `snap_pair` could map two vertices of a triangle onto one vertex of the other (needle with a sub-snap edge) → degenerate pair → out-of-bounds in `pm_touch_tri` (segfault in release). Two-pass snap (exact first, each target once) + degeneracy status. | fixed b7fef5b |
| B4 | high, silent | `bary_in` (contact test) used Gram-determinant barycentrics: on slivers the determinant cancels as thinness², a piercing of the base was missed → split skipped → value 1700× wrong. Cross-product barycentrics (condition 1/area). | fixed 8ee3f3a |
| B5 | medium, silent | point entry: on-plane test `\|w0\| ≤ 1e-13·diam` blind to coordinate rounding (triangle at offset 3, size 1e-6): S′ at the centroid returned the ±½N limit instead of the PV. Tolerance carries 64 ulp of the largest coordinate. | fixed 4e513fe |
| B6 | high, silent | near path at k·d ≳ 30: the remainder rule of T′ is capped at degree 40 but its check compared against the rule "6 degrees away" from the *uncapped* model degree (also 40) → est_rem = 0, value 10 % off at k·d 100 with est 1.4e-6, status 0. Fix: cap the model degree in `setup`, so the check measures 40 vs 34; k·d ≤ 24 unchanged (model degree < 46 there). Lifted copy at k·d 99, tol 1e-4: old est 8.5e-5/status 0, new est 1.7/status 5. The capped check is pessimistic (k·d 45: est 2.9e-5 for a true 8.6e-9) — honest side. | fixed |
| P1 | build | Linux build/test pipeline broken (see baseline) | fixed ⟂1 |
| P2 | build | loaders (`peakmom.py`, `peakmom_mex.c`) look for `*.dll` only | fixed ⟂1 |
| P3 | perf | AVX-512 library slower than AVX2 on far pairs; load policy "widest wins" | fixed: v4 built with `-mprefer-vector-width=256` (far 16.5 → 13.3 µs, now ≤ v3) |
| P4 | hygiene | stray artifacts in the tree: `kernel/pm_kinds.mod`, `kernel/pm_samples.txt`, `kernel/validation/pm_samples.txt`, `kernel/pec_sphere_rcs_L3_ka2.png` | fixed ⟂1 |

| B8 | medium, silent | touching strips padded the unused lanes with distance 1: for a growing kernel (Im k < 0, e.g. a pair of size 1e-6 at k·d = 2 − 0.4i → Im k = −4e5) e^{ik} overflowed there, and although the lanes weigh zero the ladder saw NaN: self pair est 0 (status 0), common edge est 1e308 (status 5). Found by the FPE-trapping sweep. Padding now repeats the last active distance. | fixed 6443cf7 |
| B7 | note | est covers the moments and L; the composed K of a needle pair sharing its short edge cancels at O(h) (both long axes ⊥ the short edge), so K carries the moments' error × 1/h (2e-4 of \|K\| for h = 1e-6 at tol 1e-8) while \|K\| ≈ 1e-7 \|L\|. Harness measures K against max(\|K\|, \|L\|). | noted |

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
| 1.6 | coverage build (`--coverage`) and a `coverage` target; record baseline line coverage | ☑ | gcovr mis-parses gfortran JSON → own 50-line `validation/linecov.py` over gcov text; baseline **94.7 %** (pm_near 75 %: thin-T′ path untested) |
| ⟂1 | commit "build: …", review | ☑ | |

### Phase 2 — stress harness ("bleed")
| # | step | status | notes |
|---|---|---|---|
| 2.1 | `validation/stress.py`: invariance sweeps (scale 1e-6..1e3 at fixed k·d, translation to 1e3, rotation, vertex permutation, swap symmetry L/K, reciprocity), complex k (Im k up to overflow edge), tol 1e-2..1e-14, p 1..3, caller tables, batch vs single bitwise, threads 1 vs 2 bitwise | ☑ | 17 checks, `--quick/--seed/--ref/--only`; truth = self-consistency, fixed orders, Arcioni closed forms (40-digit mpmath), independent numba integrator |
| 2.2 | geometry torture: slivers/needles/caps to the 1e-12 degeneracy edge, obtuse 179.9°, ε-shifted copies (1e-14..1e-2 d), gap just above/below `snap`, T-junctions, crossings, coplanar overlaps, piercing, hovering vertex, size ratios 1e3 | ☑ | found B3, B4; h ≤ 1e-11 "errors" are input conditioning (height known to ε·\|x\|/h) — tolerance follows it; h = 1e-9 slivers/caps in touching configurations return status 3 (NaN) → to investigate |
| 2.3 | electrical-size torture: k·d 0.001..200 on all classes; est honesty (status 0 ⇒ err ≤ tol, err ≤ 10·est) | ☑ | found B1 (touching, absolute \|k\|) and B6 (near, k·d ≳ 30) |
| 2.4 | point/plane-wave entries: points on vertices, edges, interior, grazing, far; directions non-unit (reject), huge batches | ☑ | found B5; jump relations verified to O(h/dist-to-edge) |
| 2.5 | memory/UB: Debug `-fcheck=all -fsanitize=address,undefined` over tests + reduced stress; valgrind on test_api | ☑ | `-fcheck=all` quick suite clean after B3; valgrind `--track-origins` on test_api: 0 errors (post-B2); `-finit-real=snan` clean; ASan+UBSan (scratch build, -O1): test_api/test_accuracy/test_c clean, quick stress suite clean; FPE-trapping build (MXCSR unmasked invalid/zero): found B8, the rest are deliberate overflow tests and masked unselected `merge` branches (guarded in a5dce45) |
| 2.6 | thread safety: concurrent batched calls from several caller threads (pool-busy path), TSan build of runtime | ☑ | 3 caller threads × inner pools of 4 on 240 mixed pairs: bitwise identical to the single-threaded run (release); TSan build: test_api and the concurrent driver report no races |
| 2.7 | file every finding above as B*n* with a 5-line reproducer | ☑ | B1–B6 above; reproducers in each regression test of `test_api.f90` |
| ⟂2 | commit "test: …", review | ☑ | stress harness committed (435f911) |

### Phase 3 — fixes (one commit per bug, regression test with each)
| # | step | status | notes |
|---|---|---|---|
| 3.1 | B1: active-lane Miller start degree, 1e150 rescaling, forward recurrence for κ ≥ 2n_d+40; regression test = scale invariance at \|k\| 2.4e6 | ☑ | a189ae4 |
| 3.2 | B2–B5 fixed with regression tests (one commit each) | ☑ | be69c51 b7fef5b 8ee3f3a 4e513fe |
| 3.2b | B6: honest remainder estimate at the degree cap | ☑ | regression: lifted copy k·d 99 → status 5 |
| 3.2c | status 3 (NaN) for h = 1e-9 slivers/caps in touching configurations | ☑ | empty rule piece (45ea558); the nearly coincident sliver copies sharing an edge return status 5 (honest) |
| 3.4 | coverage ≥ 95 % | ☑ | **96.9 %** (`make coverage`); added tests: sliver source near pair (thin route), common edge at k·d 97 (forward recurrence); uncovered: Miller rescale guard (unreachable in double for these rules), error-path lines |
| 3.3 | regressions guarded by ctest | ☑ | added to `test_api.f90` (each verified to fail on the old source) |
| ⟂3 | commit(s), review | ☐ | |

### Phase 4 — performance (black-box and accuracy unchanged; bitwise thread determinism kept)
| # | step | status | notes |
|---|---|---|---|
| 4.1 | profile on Linux per class | ☑ | callgrind on C drivers (instruction counts, load-independent): far = far_core3 (eik 18 %, strips 45 %, scatter 20 %); vertex = kernel_strip 75 %; near = potentials 37 %, static closed forms 30 %; sphere fill (320 tri): far 45 %, touching 37 % |
| 4.2 | build-level flags | ☑ | LTO + `-fno-semantic-interposition`: no measurable gain (dropped); v4 `-mprefer-vector-width=256`: fixes P3 |
| 4.3 | `pm_eik`: shorter minimax sin/cos/exp kernels | ☐ (dropped) | Taylor 9+9 terms → minimax 7+7 would save ~2 % of far time for last-bit changes everywhere; not worth it |
| 4.4 | far ladder | ☑ | study of 218 random far pairs vs degree 40: the ladder started 2 rules below the model and ended 2–3 rules above the need (3–4 evaluations, result 3800× below tol). Now starts at the model rule against the rule below: 2 evaluations, same estimate, margins kept (10 % quantile 160× below tol), 0 status-0 pairs above tol. Far −20 % (k·d 2.4) to −56 % (k·d 24); sphere fill −18 % instructions |
| 4.5 | touching ladder | ☑ (analysed) | simulation on 150 pairs with per-order errors: finer or shifted rung sequences cost more or lose honesty (accidental agreement of close orders); the doubling sequence stays. Micro: Miller rescale guard only for \|κ\| < 0.02 (−4 %), plain sqrt in strips (−2 %), constant node table (near −7 %) |
| 4.6 | bench table before/after | ☑ | see the table below; `reports/bench.md` |
| 4.7 | fill overhead | ☑ | fixed cost per pair of a fill 19k → 11k instructions: all far pairs batched (exact distance in the classifier, strips full), tri_dist with shared normals, contiguous job arrays; sphere fill instructions (320 tri, SSE2 build) 8.36G → 4.82G |
| 4.8 | touching ladder in fills | ☑ (analysed) | sphere pairs end at n₁+1 (2 evaluations) at tol 1e-6/1e-8 — the minimum for an estimate; starting one order lower saves ≈ 5 % at best. Not changed. |

Performance, 1 thread, µs per pair (loader's library; baseline = pristine v3 on this host):

| case | baseline | now |
|---|---|---|
| self, k·d 2.4, tol 1e-6 | 11.8 | 11.7 |
| edge | 132 | 127 |
| vertex | 201 | 197 |
| near (lifted copy at 0.1 d) | 1010 | 880–1020 (noise) |
| far | 16.4 (v4: 20.9) | 12.3 |
| far, k·d 2.4, tol 1e-8 | — | 21.6 |
| far, k·d 24, tol 1e-8 | 754 (v4: 1240) | 330–390 |
| sphere 1280 tri, ka 4.5, tol 1e-6, L sym | 2.16 | 2.15–2.24 |
| sphere, L | 4.0 | 4.14 |
| sphere, L\|nK | 8.9 | 7.56 |

The sphere fill at this size is 38 % touching pairs (unchanged by design) and small far rules; larger k·d or tighter tolerances gain 2×.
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
- `-fcheck=all` reports array temporaries at `pm_near.f90` thin_static argument `x` and `pm_moments.f90` far_block call: candidates for Phase 4.
- Measured on a noisy 2-vCPU cloud box: bench numbers are ≈2× the i7-12850HX figures of the textbook; compare relative changes only.
