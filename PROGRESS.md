# PEAKMOM hardening and performance — progress tracker

Repo: `peakmom/` (git, initial commit = pristine 1.0.0 zip). Host: Linux x86-64 (AVX-512), gfortran 13.3, 2 vCPU, 7 GB.
Commit format: `<area>: <summary>` (lower case), prose body stating mechanism and measured effect, then the trailer `Claude-Session: <url>` (handbook §1.3). No co-author lines.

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

1.0–1.2 only; from B14 on see handbook ch. 5 (bug record).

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
| B7 | note | est covers the moments and L; the composed K of a needle pair sharing its short edge cancels at O(h) (both long axes ⊥ the short edge), so K carries the moments' error × 1/h (2e-4 of \|K\| for h = 1e-6 at tol 1e-8) while \|K\| ≈ 1e-7 \|L\|. Harness measures K against max(\|K\|, \|L\|). | noted (tex limits, handbook §9) |
| B9 | medium (status 3) | `pm_sinh_rule` divided by the length of an empty piece: slivers of h = 1e-9 in touching arrangements returned NaN. | fixed 45ea558 |
| B11 | medium, silent | the moments scale with the areas, known to ε·d²/2A from the vertices: a self pair of a cap of height 1e-6 d was 2e-11 off with est 1e-16 at tol 1e-13 (found by the static check at tol 1e-13 on random slivers). Every estimate is floored at 4.4e-16 × the larger d²/2A. | fixed 9d3179a |
| B12 | high, silent | the composed K/nK (D edge terms) and nL (B edge terms) blocks of a thin test or source triangle cancel by its aspect ratio: with a cap of height 3e-5 d as the source the K block was 6e-7 of L off at tol 1e-8 with est 8e-9 (found by the swap check; ordinary shapes amplify ≤ 45× and stay within tol). `tested_direct` composes the blocks also from the edge moments of the rung before, takes the change as the block estimate and refines the edge moments once at tol/amplification. L\|nK fills +3 %. | fixed 9d3179a |
| B13 | critical, silent | the composed K/nK/nL blocks of a pair in contact (T-junction, vertex on a face, piercing) are sums over the pieces whose edge terms cancel by the aspect ratio of a thin piece, and `pieces_pair` returned no rung before, so the composed-block estimate of B12 never saw them: a needle (aspect 4e5) with its vertex on the edge of a thin triangle returned K 120 % off at tol 1e-6 with est 1.7e-7 and status 0; on 240 random contact pairs with thin shapes 99 had a block above tol with status 0 (58 above 10 max(est, tol)). Fix (7.3): the rungs before are summed through the pieces into the ladders, the second pass takes the pieces again at tol over the amplification: 0 of 240 above tol with status 0, the rest status 5. Found with the fixed-order reference at tol 1e-15 (at the case tol the reference's own remainder rule hides it). | fixed |
| B10 | high, silent | `rel_change` judged A against 1e-3 of the sum of all families; C/A ~ 1/diam, so in small units A was judged at a scale above its own: not scale invariant, two nearly coincident caps reported est 4e-6 at tol 3e-5 with A 1e-4 off. A at its own scale, C at least at 1e-3 Σ\|A\|/diam (unit-consistent). Regression test 5840f5c. | fixed 2fe4112 |

| R1 | harness | `reference.py` (the independent integrator) splits the inner triangle about the projection of the field point into three signed sub-triangles, which cancel by the aspect ratio of a thin inner triangle: D of a cap of d²/2A = 3e4 was 19× off while the library agreed with the point-potential route to 5e-9 (the first complete `--ref` run showed 81 "silent" cases, all caps of d²/2A ≥ 2e4). Its outer tanh-sinh rule about the shared vertex also misses an edge grazing the face 9° away (A 8e-5, C 20 % off, moving with the resolution; the library agrees with a graded composite rule over its point potentials to 6e-8). The reference check now draws well-shaped triangles, runs the integrator at two resolutions and sets aside the cases whose references disagree beyond tol/10. | fixed d71f0f2 (harness) |

## Checklist

Legend: ☐ pending · ◐ in progress · ☑ done · ☒ declined or closed by measurement · ⟂ checkpoint (commit, review, fresh session)

### Phase 1 — pipeline: clean → build → test → bench → validate
| # | step | status | notes |
|---|---|---|---|
| 1.1 | CMake portability: PIC core objects; `-static*` link flags Windows-only; `winmm` Windows-only; portable presets (`release`, `debug`, `coverage`) next to the Windows ones (`*-tdm`) | ☑ | warning-free under full `-Werror`; `lib/` created at configure |
| 1.2 | root-fix the two `-Werror` warnings (initialize `ao`/`ai`, `v1r`/`v1i`) | ☑ | false positives of gfortran 13; zeroing costs nothing measurable |
| 1.3 | platform-aware library lookup in `peakmom.py` and `peakmom_mex.c` (`.so`/`.dylib`/`.dll`), `PEAKMOM_DLL` override kept | ☑ | mex already handled `.so`; `.dylib` added |
| 1.4 | one driver `Makefile` (repo root): `clean build test bench validate coverage all`; tables land in `reports/` | ☑ | `bench`/`validate` reuse the existing scripts |
| 1.5 | remove stray artifacts (Q2) | ☑ | `pm_kinds.mod`, 2× `pm_samples.txt`, the PNG; the rsps files (`README_RSPS.md`, `unit_scaling_excerpt.cpp`, `build_peakmom.sh`) removed in 1.2.0 once B1 was fixed |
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
| 3.5 | B11, B12 from the final full stress run (swap/static findings on slivers and caps) | ☑ | 9d3179a; sphere and almond fills 0 NOT_MET, thin stress pairs met or status 5 |
| ⟂3 | commit(s), review | ☑ | a189ae4 … 2fe4112, 9d3179a, tests 7359bdd, 5840f5c |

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
| 4.9 | geometric credit for the touching ladder (tip needles reach order 32 with est 1e-6–2e-5 in C while the true error is ~1e-9) | ☑ (rejected) | simulation on the 150-pair per-order data: safety ×10 cuts the vertex cost 37 % with every accepted error ≤ tol, but est < error in 6–8 % of the accepted cases (min est/err 0.21), the same at ×20/×30; ×3 passes 2 % above tol. The plain change stays; recorded in the handbook §3.2 |

Performance, µs per pair, medians of three alternating `bench.py` passes on the quiet box (1.0.0 = pristine v3, 1.1.0 = v4 the loader picks; columns k·d 2.4 tol 1e-6 / 2.4 tol 1e-8 / 24 tol 1e-8):

| case | 1.0.0 | 1.1.0 |
|---|---|---|
| self | 9.1 / 9.6 / 14.2 | 9.5 / 9.5 / 11.5 |
| common edge | 90 / 118 / 436 | 100 / 114 / 339 |
| common vertex | 168 / 206 / 2000 | 157 / 197 / 1740 |
| near (0.1 d gap) | 829 / 1210 / 31600 | 721 / 1110 / 20700 |
| far (3 d) | 14.4 / 23.5 / 594 | 10.2 / 14.9 / 347 |
| sphere 1280 tri, ka 4.5, tol 1e-6: L sym (1 / 2 threads) | 1.79 / 0.91 | 1.58 / 0.81 |
| L | 3.36 / 1.69 | 2.87 / 1.54 |
| L\|nK | 7.29 / 3.76 | 6.09 / 3.13 |

Instruction counts (callgrind, SSE2 build, 20 pairs): touching classes −2…−4 % through the series, +2…+3 % back with the composed-block estimate (B12); sphere fill 8.36 G → 4.81 G (320 triangles). The box varies ±10 % between passes: compare relative changes only.
| ⟂4 | commit(s), review | ☑ | dd47725 … 669b9ad |

### Phase 5 — validation against established benchmarks
| # | step | status | notes |
|---|---|---|---|
| 5.1 | PEC sphere (Mie): EFIE/MFIE/CFIE levels 2–3, ka 1, 2.744, 4.493 (interior resonances); dielectric sphere PMCHWT | ☑ | `reports/sphere.md`, `dielectric_sphere.md`: L2 far-field error ≈ 4× down per level; CFIE cond 72–210 through the resonances (EFIE to 3.2e3, MFIE degrades at ka 2.744); PMCHWT ε_r 4: 0.08 dB RMS at level 3; 0 NOT_MET. Levels ≥ 4 / ka 8 need more than this box (dense solve) |
| 5.2 | EMCC targets: NASA almond (1.19 GHz) and ogive (1.18 GHz), parametric meshes with tip slivers (and `--uniform` needles), EFIE/MFIE/CFIE monostatic HH/VV | ☑ | `validation/emcc.py` (3479bcb), `reports/emcc.md`: EFIE–CFIE ≤ 0.1 dB RMS on the fine meshes, MFIE ≤ 0.5; needle-tipped uniform meshes give the same curves within their coarser discretization with 0 NOT_MET; levels follow the published curves (almond HH −27/−16 dBsm at 0°/90°, ogive −43/−13); NOT_MET only tip common-vertex pairs in the K fill, est ≤ 2.2e-5, true error ~3.5e-9. No digitized Woo-1993 data available here (GitHub API off): overlay hook `validation/data/<target>_<pol>.csv` |
| 5.3 | performance tables on these fills | ☑ | handbook ch. 8 (bench on the final library) |
| ⟂5 | commit, review | ☑ | 3479bcb |

### Phase 6 — documentation
| # | step | status | notes |
|---|---|---|---|
| 6.1 | `docs/HANDBOOK.md`: numbered chapters/equations/algorithms, data-structure decisions, metrics, pickup notes | ☑ | 10 chapters; tables from `reports/` of the final `make all` |
| 6.2 | update `peakmom.tex` / `PEAKMOM_KERNEL.md` where behaviour or numbers changed; version bump (Q3) | ☑ | tex: Miller/B1/B8, near cap, far model constants and ladder, classification, rel_change, data flow, stress/EMCC paragraph, limits, Linux build; README: 1.1, far rows, v4, validation tools; version 1.1.0 (d5c0712) |
| ⟂6 | final commit, review | ☑ | full `stress.py --ref` on the final library (handbook §6.2), `make all` green, scratchpad cleaned |

## Open questions for Klearchos (answered 2026-10-07: all defaults accepted)
| id | question |
|---|---|
| Q1 | EMCC scope: almond 1.19 GHz + ogive 1.18 GHz (≈1 λ, dense solve fits this box). Do you have digitized Woo-1993 measured curves to drop in, or shall I search/digitize published data (±1 dB)? Your 7 GHz almond needs ≈20k unknowns → not solvable densely here. |
| Q2 | Delete the stray artifacts (P4) and the rsps-specific `README_RSPS.md`/`unit_scaling_excerpt.cpp` once B1 is fixed? |
| Q3 | Version 1.0.0 → 1.1.0 at the end (ABI unchanged)? |
| Q4 | Handbook as `docs/HANDBOOK.md` beside the textbook `peakmom.tex`? |
| Q5 | Coverage ≥ 95 % measured over `kernel/src` lines with gcov; agreed? |
| Q6 | OK to pursue the embedded far-pair estimate (4.4) only under the no-regression rule, otherwise drop it? |
| Q7 | License for the public repository? (answered 2026-10-08: whichever suits integration into larger EM codes best → BSD 3-Clause) |

### Phase 7 — 1.2 series (autonomous follow-up of the review list)
| # | step | status | notes |
|---|---|---|---|
| 7.1 | `make bench-instr`: callgrind instruction counts per class and for a sphere fill (load-independent gate) | ☑ | `reports/instr.md`; baseline 1.1.0: self 119.2 k, edge 1492 k, vertex 2393 k, near 10850 k, far 214 k (k·d 2.4, tol 1e-6); fill 182.9 k/pair |
| 7.2 | classification handed down to `pm_mom_pair`; edge ladders extended instead of restarted in the second pass; `pm_pair`/`pm_edge_ladder` types (A2, A3, R1, R2) | ☑ | moments bitwise identical to 1.1.0 on 240 random cases; tested blocks differ only where the second pass runs (ladders continued from their rung: errors vs order 32 equal or smaller, est on the honest side); instructions −1.3 % self, −0.9 % edge/vertex, −0.3 % fill; quick stress 0 silent / 0 errors, over and not-met counts equal to 1.1.0. Found on the way: the rung count of an unrequested ladder was unset and `pm_edge_more` spun on it (stress hang on an `L\|K` needle pair); fixed, `make memcheck` added (fails without the fix) |
| 7.3 | composed-block estimate for contact and overlap pairs (A1) | ☑ | B13 found and fixed; `contact/blocks` stress check (fixed order 32 at tol 1e-15 as the reference) catches it on 1.1.0 (4 silent in quick mode) and is clean now; Fortran regression test; instruction counts unchanged (no contact pairs in the classes or the fill); quick stress 0 silent / 0 errors; memcheck clean |
| 7.4 | `fixed_order = -1` reports an estimate (A8) | ☑ | `est = tol` (the value the a-priori orders were chosen for) with the rounding floor and a near remainder still applied; the model's own margin was tried and dropped: at the rounded degree it is no bound (touching rungs miss it 10–200×, far rules beat it), so the design tolerance is the honest number. Test, stress `fixed_order` check and docs updated |
| 7.5 | series instead of Miller for small \|κ\| strips (P2) | ☒ declined | callgrind by line (vertex pair, k·d 2.4, tol 1e-6): the strip is 55 % of the pair, of which the Lagrange contractions Σ_d l(d) ga/gc(d, ml) are 21 points, Miller 14, normalisation 4, `pm_eik` 4. A series for every l(d) ≤ nd (nd = 3–5 at p = 1) needs ≈ 120 terms per lane against ≈ 40 Miller flops: 2–3× the cost. Not implemented |
| 7.6 | 16-lane strips of the touching and point paths in the AVX-512 library (P1, P6) | ☒ declined | measured first: the v4 library with `-mprefer-vector-width=512` is slower on this host on every class (self +18 %, edge +8 %, vertex +18 %, near +10 %, far +15 %, medians of 7 alternating runs of 2000 pairs), so a 16-lane strip would run on 256-bit vectors and only trade the per-strip overhead (≈ 4 % of a vertex pair) for padding waste. Not implemented |
| 7.7 | far needles at tight tolerance: in-plane extent in the degree model (A6) | ☒ closed by measurement | 720 far cases (random, cap and needle shapes × k·d 0.3, 2.4, 12 × p 1, 2 × tol 1e-8, 1e-10, 1e-12) against degree 40: no needle above tol with status 0; two random-shape cases at 2.1 and 1.3 tol (k·d 0.3, tol 1e-10), within the suite's band. The 1.1 ladder and credit removed the 1.0 miss; nothing to change |
| 7.8 | small-angle common-vertex pairs (A4) | ☑ | root cause found with per-level order scans (not the panel layout, which never depended on the order): for two slivers sharing a vertex with nearly parallel long edges the near set is a ridge vθ ≈ o through the (θ, v) patch; the middle level's sinh map was centred at the 3-D closest patch point (θ = 1) while the integrated θ-feature is where the ridge crosses the far end v = ℓ (θ ≈ o), and at small o no kink exists and the level ran a plain rule against a pole-like peak 0.04 wide. `face_rule` now picks each piece's map from the closest approach, the far-end minimum and the kinks (width + distance smallest). Middle level of the almond pair 9e-5 → 9e-13 at order 8; all six fine-almond pairs meet tol (0 not met, was 6); full stress 0 silent / 0 errors with 16 more pairs meeting tol; instruction counts unchanged; `vertex/side-by-side` added to the reference corpus. Handbook §4.5 |
| 7.9 | p = 2, 3 tested-block tests; status-5 detail entry (C3, C4) | ☑ C4, ☒ C3 | `prefine` in `test_api`: the RWG functions carried as order-2 and order-3 caller tables reproduce the order-1 blocks of all four operators on a common-edge, a near and a far pair (the m = 6 and 10 compose kernels of L, nL, K, nK and their far G forms, previously covered only by the cubic Python check). C3 declined: a per-pair reason code needs a new output and so a second set of entry points for a value that the remaining status-5 pairs make inferable from `est` and the geometry (needle floors, near pairs beyond k·d 30, cancelling blocks); revisit on demand |
| 7.10 | reference integrator: Duffy split of thin inner triangles, outer rule graded to the closest approach (C1); frozen regression corpus of the stress reproducers | ☑ | inner: tensor scheme for a triangle seen from more than 1.5 heights outside (Duffy about the sharpest vertex, sinh maps in both directions, the t pieces split where the far edge passes closest) — agrees with the library's point potentials to ≤ 6e-13 on caps, needles and slivers (the signed-piece scheme was 19× off). Outer: the surface rule is cut along the projection of the nearest edge of the other triangle (else fanned about the closest point) and the edge rules split at the closest approaches of the other triangle's edges — grazing pairs now agree between resolutions to 1e-10 and with the library to 3e-11 (were 1e-4–1e-1 apart). Thin shapes admitted to the `--ref` check; corpus regenerated (old entries moved ≤ 1e-11). It exposed a touching-path weakness (a cap folded about half its base, edge block 3.3e-6 off to order 32, status 5) fixed in a5d60ca. Frozen reproducer corpus not added: every finding already has its regression test in `test_api.f90` |
| 7.11 | PGO build option measured (P3); far groups across the tile and a separating-axis pre-filter measured (P4, P5) | ☒ closed by measurement | PGO (`-fprofile-generate` on the five classes and the sphere fill, then `-fprofile-use`): instruction counts within ±0.5 % and timings within the noise (medians of 7 alternating runs) — no option added. Far groups: the far batch has no measurable per-group cost (N(17) − N(16) = N(2) − N(1) = 214.3 k instructions on the far class), so fuller groups across the tile would gain nothing; the sphere fill's groups average 8.7 of 16 pairs. Pre-filter: `tri_dist` is 1.1 % of the fill's instructions (classification 1.7 %), so a separating-axis test could save at most 0.5 %. Fill profile (320 triangles, L\|nK, tol 1e-6): far core 55 % (`pm_eik` 16 %), touching 37 % (strips 20 %), composition 3 % |
| 7.12 | install rule, package config, CI workflow (C5, C6); docs, handbook, version 1.2.0; GitHub | ☑ | install rule and `peakmomConfig.cmake` (`find_package(peakmom 1.2)` → `peakmom::peakmom`, checked by a consumer build), `.github/workflows/ci.yml` (build, test, memcheck, quick stress, install); root `README.md`, `CHANGELOG.md`, `LICENSE` (BSD 3-Clause, Q7), `.gitattributes`; the rsps files removed (Q2); swapped folded-cap test (66 checks, covers the mirrored halving); final `make all` green, full stress 0 silent / 0 errors (table in the handbook §6.2), `--ref` 321 cases 0 silent / 0 over / 32 not met / 39 set aside (99 min), coverage 98.0 %, memcheck clean, bench-instr equal to 1.1.0 within 0.1 % (fill −0.1 %), six alternating `bench.py` passes against the 1.1.0 library: equal within the box's spread; handbook, textbook, README and PDF updated; version 1.2.0; pushed to github.com/kleasama/PEAKMOM (9345cfa); the first CI run failed in the quick stress for want of `mpmath` on the runner (the `static` closed forms), fixed in the workflow; tag `v1.2.0` (9345cfa) pushed by the owner with the GitHub release; 1.1.0 stays untagged (owner) |

## Final state (1.2.0)

| item | state |
|---|---|
| `make all` | green: 10/10 tests (66 API checks, 27 reference pairs), `reports/{bench,sphere,dielectric_sphere,emcc}.md`; `make coverage memcheck bench-instr` |
| coverage | 98.0 % of `kernel/src` lines (`make coverage`; 97.5 % in 1.1.0, 94.7 % in 1.0.0) |
| stress (seed 0) | 16 checks: 0 silent failures, 0 errors; `--ref`: 321 cases, 0 silent, 0 over, 32 honest status 5, 39 set aside by the two-resolution guard (handbook §6.2) |
| bugs | B1–B6, B8–B13 fixed with regression tests; B7 folded into B12; P1–P4 fixed |
| performance | instruction counts equal to 1.1.0 within 0.1 % on every class, fill −0.1 %; timings equal within the box's spread (handbook ch. 8) |
| validation | PEC and dielectric spheres against Mie, EMCC almond and ogive: 0 pairs not met (the fine almond's 6 of 1.1.0 meet tol) |
| documentation | `README.md`, `CHANGELOG.md`, `docs/HANDBOOK.md`, `docs/peakmom.tex`/`.pdf`, `kernel/PEAKMOM_KERNEL.md`; BSD 3-Clause `LICENSE` |
| repository | github.com/kleasama/PEAKMOM, branch `master`; CI on every push; tag `v1.2.0` (9345cfa) |
| open | geometric credit for the touching ladder rejected (4.9); a status-5 reason code declined (7.9); needle far pairs at tol ≤ 1e-10 can miss tol 2× with status 0 (handbook ch. 9); no macOS build; no digitized EMCC measurements in the tree (`validation/data/<target>_<pol>.csv` hook). Since closed: far silent failures up to 40 tol found and fixed (B14, 1.3 series); macOS built in CI (I6) |

## Notes
- `-fcheck=all` reports array temporaries at `pm_near.f90` thin_static argument `x` and `pm_moments.f90` far_block call (fixed-order path); harmless, not on the hot paths.
- Measured on a noisy 2-vCPU cloud box: bench numbers are ≈2× the i7-12850HX figures of the textbook and vary ±10 % between passes; compare relative changes only.

## 1.3 series (opened 2026-10-08)

Six parallel threads, each on its own branches through small pull requests reviewed by the
coordinator before merge. A thread edits only the files it owns and its own sub-section here.

| thread | owns | docs |
|---|---|---|
| Kernel | `kernel/src`, `kernel/peakmom.h`, `kernel/exports.def`; bindings only in a PR that adds an API entry | handbook 2, 4, 5, 8; textbook mathematics and implementation chapters |
| Build and infrastructure | CMake, presets, Makefile, `.github`, `pyproject.toml`, `kernel/peakmom.f90`, `kernel/peakmom.py`, `kernel/peakmom_farfield.py`, `kernel/peakmom_mex.c`, `kernel/build_mex.m`, `kernel/examples`, `kernel/run_*_demo.py`, README, CHANGELOG | handbook 1, 10; textbook tutorial, build and limits chapters; `kernel/PEAKMOM_KERNEL.md` |
| Benchmark and validation | `kernel/test`, `kernel/validation` except `kernel/validation/external/` and `kernel/validation/calibration/`, reference data | handbook 3, 6, 7 |
| Research | `docs/RESEARCH.md` | handbook 9 |
| Competitive benchmarking | `docs/BENCHMARKS.md`, `kernel/validation/external/` | `docs/BENCHMARKS.md` |
| Calibration | `docs/CALIBRATION.md`, `kernel/validation/calibration/` (from F2) | handbook chapter 11 (F10) |

One exception: the pull request whose change moves an instruction count saves `kernel/validation/data/instr.json`
again (`instr.py --save`) in the same commit, whichever thread owns it.

### 1.3.1 Kernel

Baseline: master 06d174f on the 4-vCPU AVX-512 host, gfortran 13.3. Thousand instructions per `L|nK`
RWG pair of the SSE2 library under callgrind (k·d 2.4 at tol 1e-6 / 2.4 at 1e-8 / 24 at 1e-8):

| case | 1.2.0 | where the instructions go (k·d 2.4, tol 1e-6) |
|---|---|---|
| self | 118.5 / 125.0 / 197.1 | `add_face` 31 %, Gauss tables 21 % (once per process), strip 16 % |
| common edge | 1487.8 / 1697.5 / 6707.2 | `add_face` 43 %, `kernel_strip` 28 %, Miller 11 % |
| common vertex | 2393.3 / 3117.2 / 31364.5 | Lagrange contractions 21 %, Miller 14 %, v-moments 11 %, `v_shapes` and q contraction 10 %, normalisation 5 %, `pm_eik` 5 % |
| near | 10841.0 / 16997.2 / 414428.1 | remainder rule 32 %, static closed forms 32 %, `pm_eik` 12 %, copy of the 46 KB pair context 3 %, `dist2` calls 3 % |
| far | 214.3 / 382.9 / 9530.6 | far core 50 %, `pm_eik` 17 % |
| fill, 320 triangles, ka 4.5 | 182.8 per pair | far core 41 % (C and G strips 17 %), `pm_eik` 15 % (`maxval(abs(r))` 2 %), touching 32 %, compose 4 % |

Every step K*n* is one pull request and checkpoint ⟂K*n* from `claude/kernel-byu6en`, restarted from
master after each merge, with callgrind counts per class and fill and best-of `bench.py --repeat` timings
before and after, `test_accuracy`, the full `stress.py`, bitwise equality across thread counts and
batching, and the documentation in the same request. "Bitwise" steps leave every result bitwise equal
to the old build; "numerics" steps also run `stress.py --ref`. No class count may rise.

| # | step | kind | status | notes |
|---|---|---|---|---|
| K1 | this checklist; `pm_runtime.c` builds off x86 (the CPU probes answer 0) and off Linux (CPU count from `sysconf`); stale wording (`peakmom.dll`, `pm_far_class`, the `fixed_order` comment of `peakmom.h`) | build, docs | ☑ | x86 libraries byte-identical; arm64 suites pass under qemu |
| K2 | `pm_eik`: the largest distance by a plain loop instead of `maxval(abs(r))`, which gfortran does not vectorise | perf, bitwise | ☑ | instructions: fill −1.0 %, far −1.5 to −2.1 %, near −0.8 to −2.0 %; time (v4, median of 3): far −4 to −8 %, fills −3 to −6 % |
| K3 | near: no copy of the pair context in `remainder_check`, the distance inlined in `potentials` | perf, bitwise | ☐ | 6 % of a near pair |
| K4 | touching: Miller's recurrence for real k as one real recurrence (the unnormalised moments alternate between real and imaginary) | perf, bitwise | ☐ | Miller 14 % of a vertex pair |
| K5 | touching: `v_shapes`, `local_shapes` and the per-lane set-up of `add_face` trimmed and hoisted | perf, bitwise | ☐ | |
| K6 | touching: v-moments of the Legendre moments before the Lagrange contraction (the lane work 2.1–2.5× smaller) | perf, numerics | ☐ | 31 % of a vertex pair |
| K7 | touching: Miller's start degree from an error bound instead of nd + 8 + κ/2 | perf, numerics | ☐ | |
| K8 | far: C and G strips accumulated over the order-(p + 1) nodal basis (p = 1: 12 accumulations per point pair become 6) | perf, numerics | ☐ | 17 % of the fill |
| K9 | near at large k·d: the remainder rule from the symmetric rules (294 points at degree 40 against 441), checked against the model | perf, numerics | ☐ | near at k·d 24 |
| K10 | sym fills: only the upper-triangular tiles dispatched | perf, bitwise | ☐ | measured first; declined if below 0.1 % |
| K11 | one set of reduction constants (π/2, ln 2) and shared `strip`, `min_width`, `max_extra`; `feik` and `eikr` of `pm_point` replaced by `pm_eik` (their cosine stops at degree 14: 1.0e-15 at π/4, against 2e-18) | refactor, numerics (points) | ☐ | the Windows sampler stays (owner's tool) |
| K12 | hardening: `stat=` on the point and plane-wave allocations (status 2, no abort), `OMP_NUM_THREADS` by `strtol` with range checks and a thread cap, `pm_fpenv` on AArch64 (FPCR: round-to-nearest, no flush-to-zero), one macro for the x86 guard of `pm_runtime.c`, pool spawn failure and the `table_ready` ordering documented, regression tests | fix | ☐ | two pull requests if the diff runs past a screen |
| K13 | the 20 "over" cases of the ladder check (status 0 at up to 8.1 tol, 1.2.0 report): reproduce, root-cause, fix; sharpen the thin-source floor (B17) | fix | ☐ | the near pairs of `stress.py far` (≤ 2.9 tol) and case 7 of Note 8 (C 1.31 tol, the outer rule over a needle) are near-ladder estimate misses of this family; the floor 1e-15 γσ of a source kept on its closed forms is two decades above its loss in the median on the 29 sweep runs B17 turned to status 5, and its threshold γ > 100 is measured on the gate's overlap and piercing pairs, not derived; the lossy piercing pair of the convergence suite (k = 2 + 4i, tol 1e-12) reports est 1.8e-12 since B14 for an error near 1e-13 (order 40 within 1.7e-14, orders 32 and 36 2e-11 and 1.8e-12 from it) |
| K14 | 512-bit vectors and 16-lane strips re-measured on this host after K6 | perf | ☐ | declined in 1.2 on a 2-vCPU host |
| K15 | next in the profile: far strips, near potentials, `pieces_pair`; the research proposals the coordinator forwards | perf | ☐ | |
| K16 | B15: a fixed order above 40 keeps a far pair and its far edges on the far rules, capped at degree 40 (orders 41–64 went to the near route: A 1.8e-10, B 1.1e-9 off against 1.7e-12 at 40, found by the validation thread) | fix | ☑ | `fixed_order_far_top` fails on 1.2.0 in the three libraries; default options bitwise equal, counts equal |
| K17 | P7: `compose_l` compiles on gfortran 16 (Homebrew, MSYS2 UCRT64), which took `bd` as maybe used uninitialised under `-Werror` | build | ☑ | `bd` zeroed per source function; bitwise equal, counts within 0.01 % |
| K18 | B14: far ladders below distance ratio 1 decide on two changes (guard rung), credit at the rate of a side-on pair, no credit onto the plateau of a thin pair, far edges there on two changes (Note 1, A1–A4; found by the research thread); from ratio 1 a far pair that is not thin starts at the least rule whose rule below an a-priori bound puts within tol and credits its previous change over its own span (B1–B3) | fix, perf, numerics | ☑ | `stress.py far`: 21 silent → 0, 311 above tol → 21 (14 near pairs below `far_ratio`, untouched, ≤ 2.9 tol; 7 far ≤ 1.8 tol); 20 000 random far pairs: 87 above tol → 9 (≤ 1.6 tol); each at or below its error in 1.2.0; the six contract checks of V14; `far_guard_mixed` (batch): a far ladder shared across ratio 1 equals the single calls, and fails when the joining pair skips its rule; instructions far −33 / −44 / 0 %, fill −4.8 %, the guard rungs of far edges vertex +0.6–0.8 %, contact +0.3–1.3 %, piercing +0.3–1.6 % |
| K19 | B17: a near source whose closed forms lose tol/10 through the static series with a shape growth γ = (d′d/2\|T′\|)^(p+1) above 100 takes exact ray moments, any other carries that loss in its floor (Note 8, found by the research thread) | fix, numerics | ☑ | Note 8: ten pairs at 1.0–13.6 tol within 0.14 tol, case 7 to K13; sweep of 2160 runs (60 random near pairs, k·d 2.4–24, p 1–3, tol 1e-6–1e-12): status 0 above tol 16 → 0 (2 to status 5), status 0 → 5 on 31 at tol 1e-9 and 1e-12, 29 of them within tol before (9 at γ > 10, which cost overlap and piercing at k·d 24 13 % and 3 %); the four `contract` checks of V15; instructions within 0.5 % (near +0.03 %) |
| K20 | B25: near levels' sinh rules in chunks of whole pieces within their 432-point arrays; thin rays and touching levels in arrays of their bound | fix, numerics | ☑ | lifted overlaps (h 1e-6–1e-9): status 5 with A 30–46 % off → status 0 within tol; bitwise equal to 4608-point arrays on SSE2, to ≤ 3.9e-16 on v3/v4 (kernel/b25/); instructions: none rises (≤ −0.08 %); an overlapping pair touches 510 → 573 KB of a painted stack |

Open bugs:

| id | symptom | status |
|---|---|---|
| B16 | a far pair whose degree model exceeds 40 (strong loss, Im k·d ≫ 1, or k diam 60) goes to the near route: moments up to 1e25 times too large under status 5 with est 0.1–1.9 | queued |
| B18 | plane-wave moments at status 0 are wrong above \|k\| diam 3.7e3 | queued |
| B19 | point potentials at \|k\| diam 1e4 take 58 s for one point | queued |
| B20 | touching ladders at tol 1e-3 end at status 0 above tol (44 of 150 random edge and vertex pairs, up to 21 tol); fix: rung 4's middle order 3 after rung 3 where n₁ = 3 | queued |
| B23 | NULL outputs of the point entry crash the caller | queued |
| B28 | `pm_fpenv_enter` loads x87 control word 0x037F (64-bit precision), not the stated 53-bit | queued |

### 1.3.2 Build and infrastructure

Branch `claude/build-o2p4gi`, restarted from `master` after each merge; one step per pull request.
Baseline on `master` (06d174f, this host, Octave 8 installed): `make build` fails, the gateway
does not compile on glibc (`Dl_info` needs `_GNU_SOURCE`); without Octave 10/10 tests pass.

| # | step | status | notes |
|---|---|---|---|
| I1 | this checklist | ☑ | ids I1–I20, checkpoints ⟂I1–⟂I5 |
| I2 | gateway compiles on glibc (`_GNU_SOURCE`); `make build` green with Octave present | ☑ | `example_octave` is the regression test (it fails to build on the old source) |
| I3 | stale docs: textbook title 1.2; `pm_far_class` → `pm_classify` (tex :288, 1290, 1346); single classification in `pm_mom_pair` (tex :1352–1355); `pm_shape_count` private (tex :278); install/wheel limit (tex :1732); platform-neutral library wording (`PEAKMOM_KERNEL.md`, `peakmom.py`) | ☑ | source comments (`pm_compose.f90:54`, `pm_api.f90:1`, `peakmom.h:1`) fixed by the kernel thread in 3cfb1cb |
| ⟂I1 | review | ☑ | I1–I3 merged |
| I4 | installed Python module finds its libraries (`<prefix>/lib`, `bin` on Windows); ctest installs to a temporary prefix and imports from there | ☑ | `install` and `install_py`; the import fails on the old install rule |
| I5 | Python package: `pyproject.toml` (scikit-build-core over the CMake build, the three libraries inside the package), `pip install .`, wheel; examples import without `sys.path.insert`; ctest sets `PYTHONPATH` | ☑ | wheel `py3-none-linux_x86_64` with the three libraries; `plate.py` from a fresh venv: 10.2295 dB at 0°; the `sys.path.insert` of the validation scripts stays with the validation thread |
| ⟂I2 | review | ☑ | I4–I5 merged |
| I6 | CI matrix: Ubuntu, macOS, Windows (MSYS2 UCRT64), build and test; Octave on Ubuntu; caching only where it pays | ☑ | Ubuntu 24.04 with Octave (gateway, I2), memcheck label, quick stress, venv package; macOS arm64 builds the portable library alone (`PM_V3`/`PM_V4` default to x86-64 hosts), `-z nodelete` off macOS; Windows MSYS2 UCRT64; no caching (builds take a few minutes); ctest Ubuntu 131/131, macOS 68/68, Windows 130/130 |
| I7 | coverage job with the 95 % gate (`make coverage`) | ☐ | |
| I8 | instruction-count gate: `instr.py` compare mode against a tracked baseline | ☑ | `instr.py --compare` called directly in CI (a job of its own since I19) (exit 1 or 2 fails the job); every count within 0.01 % of the baseline on this host (74 s on 4 CPUs) and on the runner (3 m 12 s); Ubuntu job 6 m 23 s → 9 m 47 s, 12 s of it `python3-scipy` |
| I9 | nightly workflow: full `stress.py`, `stress.py --ref`, coverage; reports as artifacts; v4 suites on an AVX-512 runner or under Intel SDE | ☐ | |
| ⟂I3 | review | ☐ | |
| I10 | C++ example `examples/plate.cpp` (`std::complex` through `peakmom.h`), run by ctest | ☑ | `example_cpp` where CMake finds a C++ compiler, `-std=c++11 -Wpedantic -Werror`, every status an exception; prints the 10.2295 dB of the other tutorials; 287/287 with Octave on this host |
| I11 | gateway: interleaved complex (`mxGetComplexDoubles`, `-R2018a`), `snprintf` with truncation checks; MATLAB build script | ☑ | outputs created first and written in place by the library (no `mxCalloc` buffers or element copies); `build_mex.m` run by ctest under Octave; floor MATLAB R2018a, Octave 8.4 (CMake skips the gateway below 8.4, `build_mex.m` errors); `-Wall -Wextra` over mkoctfile's CFLAGS, `-Werror` in CI; every command bitwise equal to the old gateway on master f9efdb2 (Octave 8.4); 420/420 with Octave on this host |
| I12 | Fortran interface installed as a compiled module and as source; `peakmom.pc` for pkg-config; consumer builds of both checked by ctest | ☐ | |
| I13 | examples check every return code (`plate.c`, `plate.f90`) | ☐ | |
| I14 | Windows presets from the `PATH` or `PEAKMOM_TDM`, no hard-coded `../thrdpt` | ☐ | |
| ⟂I4 | review | ☐ | |
| I15 | release tag `v1.2.0` (9345cfa) | ☑ | pushed by the owner with the GitHub release; 1.1.0 stays untagged (owner); git pushes of tags are refused to the sessions, so the owner tags `v1.3.0` at release |
| I16 | British spelling sweep (comments, messages, docs; never identifiers, files, ABI); `CONTRIBUTING.md` from handbook §1.3 | ☐ | after the coordinator's word |
| I17 | release: `CHANGELOG.md` from 1.3.1–1.3.4, tracked PDF rebuilt | ☐ | |
| I18 | layout proposal for integrators (not applied unasked) | ☐ | |
| I19 | CI time: memcheck and the instruction-count gate in jobs of their own; memcheck one process per check | ☑ | runner: `linux` 3 m 16 s, `gate` 3 m 39 s, `memcheck` 11 m 57 s (1257 s of valgrind over 629 s, both runner cores busy; longest check `scale.similar_piercing` 227 s), so CI 17 m → 12 m; here memcheck 5 m 41 s on 4 CPUs against at least 7 m 23 s for the symmetry suite in one process |
| I20 | CI `concurrency` per ref: a new push to a pull request cancels its run in progress; a master run is never cancelled, a master run still queued behind it is replaced by the newer push, so the tip is always checked | ☑ | a superseded pull-request run bills only up to its cancellation, against 36 billed minutes for a full run (Ubuntu 1×, Windows 2×, macOS 10×) |
| ⟂I5 | review | ☐ | |

### 1.3.3 Benchmark and validation

Each step Vn is one pull request followed by its checkpoint ⟂Vn: CI green, coordinator review, merge,
fresh context. Every new test is shown once to fail on a deliberately broken kernel or a wrong reference
before it merges.

| # | step | status | notes |
|---|---|---|---|
| V1 | split `test_api.f90` into themed suites, one `ctest` test per check from the default options; `make memcheck` through `ctest` | ☑ | six suites on one driver module `test_common.f90`, 68 checks in 60 tests (187 with three libraries): the 66 assertions of `test_api.f90` and the common-edge pair of the B1 and B8 regressions, each shown to fail on its bug (the B1 start degree from the padding lanes without the rescale, the B8 padding lanes at distance 1); three descriptions corrected (the old B1/B8 and forward-recurrence checks run the self pair with rotated vertices); expected-zero outputs filled with ones and the two sides of agreement checks filled apart; the stacked and symmetric fills on four threads; configure fails on a case line outside the label grammar (shown on four malformed lines); the trusted-floor check takes the cap its comment names; coverage 97.9 %, equal to master on this host; memcheck clean |
| V2 | `instr.py --compare`: tracked baseline of counts per class and column and of the fill; exit 1 when a count rises above its tolerance | ☑ | `--save`, `--compare`, `--tol` (0.5 %); `validation/data/instr.json` (20 pairs, level 2) saved on master after K2 (5b132c2), which fails the 1.2.0 counts with exit 2 (near −0.8 to −2.0 %, far −1.5 to −2.1 %, fill −1.0 %); the 1.2.0 counts were reproduced within 0.01 %; exit 2 when a count falls by more than tol (baseline stale); checks the baseline's library; runs in parallel, longest first, 2 m 9 s → 46 s; `touch_c` 4.6 → 4.0 fails it with exit 1 (tol 1e-8 columns +7.9 % self 24 to +73.5 % vertex 2.4, near 24 −32 %), the unchanged library passes; build thread wires it into CI |
| V3 | contact, overlap and piercing pairs, point potentials and plane-wave moments in `bench.py` and `instr.py` | ☑ | baseline saved again with the five new classes (handbook §6.4); `max_sinh_step` 2.5 → 1.5 in `pm_point` fails the gate on the point class alone (+87 % at tol 1e-8), which no class of V2 sees; `pieces_pair` is the dearest path: a piercing pair costs 34 near pairs and an overlapping one 54 (k diam 2.4, tol 1e-6; 0.37 G and 0.58 G instructions); each class meets its estimate against tol 1e-12 or fixed order 40; for the kernel thread (reproducers in the PR): the piercing pair at k diam 24 reports status 5 with errors 40–64× below its estimate, and the point potentials cost 27 % more at tol 1e-6 than at 1e-8 for the same result (ladder 6, 8, 10 against 8, 10 Gauss points) |
| V4 | reciprocity and swap symmetry of every block family and pair class, contact included | ☑ | suite `symmetry`: 18 tests, 90 checks (9 classes; moments at orders 1–3, C of near and far; L, nL, K, nK, i4K and i4nK of the four family pairs of RWG and n × RWG; k 2 and 2 − 0.4i; tol 1e-10, 1e-8 for the piercing pair), 5.8 s CPU; on SSE2 they fail on the D transposes dropped (moments, 9 of 9 classes), on L with 1e-6 of a cross-component term (blocks, 72 of 72), on one K term scaled by 1 + 1e-6 (edge, vertex, both vertex contacts, piercing), on row 1 of K, nK or nL (far) or of i4nK (self) scaled by 1 + 1e-6, on one far A term scaled by 1 + 1e-7 at order 1 or at order 3 alone, on far C column 1 scaled by 1 + 1e-6 (the C check) and on row 1 of a contact piece's A scaled by 1 + 1e-6 (both vertex contacts, piercing, overlap); nL of an RWG source has no swap partner (it keeps the edge line charges that L of an n × RWG source omits, 0.9–1.8 of its scale), so nL is checked for an n × RWG source; `memcheck.symmetry` clean in 359 s, the longest memcheck test (508 s with the piercing pair at 1e-10) |
| V5 | invariance under scale, rotation and translation per class; the B1 and B8 regressions on a common-vertex pair | ☑ | suite `scale`: 13 more tests, 46 more checks: `similar_<class>` for the nine pair classes of `symmetry` (moments at order 2, RWG blocks with $i_4$), `similar_point` and `similar_pw` under $x \to s(Rx + t)$, $k \to k/s$ (s 1e-6 and 1e6, k 2 and 2 − 0.4i, tol 1e-10), and `vertex_k2e6`, `vertex_lossy_k2e6` (B1 and B8 on a common-vertex pair); the partner of `vt` per class is `partner` in `test_common`, shared with `symmetry`; fails on B1 or B8 reverted (the three k2e6 pairs, similar self and vertex_on_face), on the relative change of `rel_change` taken absolutely (all nine classes at s 1e6, the contacts and split pairs at 1e-6 too), on the classifier's distance ratio taken absolutely (near at 1e6), on the point rule picked at the absolute distance (point at 1e6) and on the plane-wave order from $\|k\|$ instead of $\|k\|$ diam (pw at 1e6); `memcheck.scale` clean in 225 s |
| V6 | closed forms and identities: $k = 0$ closed forms, Green identities, the RWG Gram matrix, $\mathcal K$ self blocks, $k = 0$ plane-wave moments | ☑ | suite `identity`: 9 tests, 9 checks at tol 1e-12: Gauss and Green identities of the point potentials (orders 1–3) and of the pair moments (sum of C per face and node, orders 1–3; the order-1 representation through A and C) on the closed octahedron at k = 0, over its self, common-edge, common-vertex and far pairs; Arcioni closed forms of the static self pair (four shapes and `vt`); the RWG Gram matrix as the identity terms of the self pair and its mirror, K and nK zero; k = 0 plane-wave moments; agree to 1e-14 of the summed magnitudes; fail on `coplanar_tol` 1e-2 in `pm_point` (points), on the test normal in place of the source normal of the touching double layer (pairs), on the static radial rule one node short (Arcioni), on the identity-term rule of degree 2p − 1 (Gram) and on the plane-wave order three points short (pw); `memcheck.identity` clean in 7 s |
| V7 | convergence in $p$ and tol; $k \to 0$ continuity; lossy $k$ with Im $k \gg 0$; caller tables of order 2 and 3 with `nbf` to 20 | ☑ | suite `convergence`: 19 tests, 67 checks: orders 1 and 2 contracted from orders 2 and 3 for the nine pair classes, the point potentials and the plane-wave moments (k 2.4, tol 1e-10, within 10 tol); tol 1e-4 to 1e-10 met or reported against 1e-12 per class at k 2.4 and 2 ± 4i; the static limits of A (k 0.01, nine classes) and of C (k 0.1, the seven off the plane of `vt`) within closed-form bounds; $M(-\bar k) = \overline{M(k)}$ at k 2 ± 20i (moments and RWG blocks at tol 1e-4, potentials, plane waves; to 1e-13); caller tables of orders 2 and 3 with 20 and 13 functions (L and K reciprocal, the RWG columns equal to the built-in blocks); `nodes` moves to `test_common`; every check fails on one of ten broken kernels (an order-3 shape scaled by 1 + 1e-7 on the touching, static, near, far, point or plane-wave route; the ladder estimates divided by 1e3; the sign of Im g or of the ik term of the far gradient; Re k < 0 taken as 0 in $e^{ikR}$; caller divergences scaled by 1 + 1e-6), and the two sides of every comparison are pre-filled apart, so the moments or point entry writing nothing and the plane-wave moments zeroed fail the ladders and the conjugate checks; the strong-loss checks of B16 (open; far pair at k = 2 + 30i and 2 + 40i, tol 1e-8 to 1e-12, fails on master) ship with its fix; `memcheck.convergence` clean in 236 s |
| V8 | geometry extremes: aspect ratios to $10^{-12}$, needles, caps, 12 contact points, coplanar and near-degenerate overlaps, $\|k\|\,d$ to $10^8$ | ☑ | suite `extremes`: 9 tests, 18 checks: caps, needles and slivers of height 1e-3 to 1e-9 in far, near, common-vertex and common-edge pairs, both roles, against a graded point-route truth (status 5 at the rounding floor from 1e-9); the degeneracy limit 2A = 1e-12 d² (status 5 above, 4 below); the hexagram and a nested copy by split additivity; the copy 1e-9 diam above and below against the self pair and the jump $C = \mp M/2$; the self pair at k diam 1e6 and 9.9e7 against $iM/(2k) + E/(2\pi k^2)$; every check fails on one of eight broken kernels (the thin-source route off, touching A scaled by 1 + 1e-6, the degeneracy at 1e-13, the rounding floor 1e4 lower, one overlap piece's shapes scaled by 1 + 1e-6, the piece map transposed, the solid angle scaled by 1 + 1e-6 or zero below height 1e-8); 12 contact points cannot occur (six, the hexagram, is the most); for the kernel and research: piercings at 0.1 rad or less are status 5 even at tol 1e-4 (0.5–4 s), in-plane copies within 1e-2 diam cost 0.4–4.5 s; at k diam 1e4 and 1e6 every pair class is status 5 (B16, B18, B19 open); `memcheck.extremes` clean in 141 s |
| V9 | status contract of every entry; status handling of `peakmom.py` (status 5 of a single call passes through) | ☑ | suite `contract`: seven tests, 70 checks, in place of eleven single rejections: every entry on each input error of handbook §3.8 (p, parts, ops, family, nbf and counts out of range, null requested outputs, each option out of range, snap 0 and −1 taken as the default, NaN and infinite vertices, k and directions, a non-unit direction, repeated and collinear vertices, tables not tangential, L at k = 0, overflow of the plane-wave moments, k diam 2e8) with its last error; the batches over points, directions and pairs ("n of m items", the first status other than 0 and 5, status 5 with its est, a degenerate test row of a 3 × 3 grid on four threads, the sym rules); `peakmom_get_last_error` at buflen 64, 10, 1 and 0; `stress.py` api: status 5 of a single call returned, the message of an error raised; every check fails on one of 36 broken kernels (each range, finiteness and area test, the colon rule of the message and a message left unwritten, the count, worst-status and grid-index rules, NaN-unsafe option tests, the unit-direction tolerance, the truncation; listed with the checks each fails in `/mnt/project-files/validation/v9-mutants.md`) and the two binding checks on a binding raising at status 5 or cutting the message; for the kernel (frozen patches): the plane-wave message counts chunks of 64 directions, the errors of `peakmom_eval_tested_pair` carry the name `peakmom_eval_tested_pairs`, NULL outputs of the point and plane-wave entries crash the caller (B23); status 6 (a degenerate overlap polygon) reached by no test; `memcheck` of the seven clean in 4 s |
| V10 | concurrent batched callers from several threads, bitwise against serial | ☑ | `stress.py` api: four threads on a pool of four through the tested blocks, tested pairs, point and plane-wave entries at a $k$ each, bitwise against one caller at a time, then 500 input errors each, each its own message; fails on a shared last error, a static pair, point or plane-wave job and a bypassed pool lock, 1.2's check on the pair job alone (`/mnt/project-files/validation/v10-mutants.md`); api 7.1 → 10.2 s in the quick run |
| V11 | handbook §7.1 and §7.2 tables measured; `stress.py` report lists every "over" case | ☑ | §7.1 PEC sphere (EFIE, MFIE, CFIE; levels 2–3; ka 1, 2.744, 4.493) and §7.2 PMCHWT sphere ($\epsilon_r$ 4; ka 1, 2) measured: far-field error second order in $h$ except the MFIE at its resonance 2.744, no status 5; the stress findings list every status-0 case above tol with err/tol and reproducer, those above 10 tol tagged silent: 24 in the full run on master (similarity 1, ladder 20, points 1, fixed_order 2); the 25th of 1.2.0, the B15 far pair at gap 76 $d$ at order 64 (error 13), is judged at $10^{-6}$ with the orders from 32 and flagged silent on the pre-fix library |
| V12 | EMCC almond and ogive measurements (Woo 1993): tabulated data if obtainable, `validation/data/<target>_<pol>.csv` and RMS in `emcc.py` | ☐ | else report what exists |
| V13 | nightly reports: full `stress.py`, `--ref` and coverage as Markdown for a CI upload | ☐ | build thread owns the workflow |
| V14 | far pairs at small gap ratios (research, kernel thread): six `contract` checks against order 40, five by A, B, C, D (needle above its copy at gap/d 0.26 and 0.297, small triangle facing an edge at 0.276, 0.28, 0.295) and one by the RWG blocks (needle, 0.26); `stress.py far`, the first rung at gap/d 0.20–1.00 on needle, edge-facing and side-on pairs, moments and blocks | ☑ | fail on 1.2.0: the six checks (11–40 tol), and the sweep: moments 14 silent and 244 over of 2592, nL 1 and 26, K 1 and 11, nK 5 and 30 of 1296 each, L none (quick: 5 and 84 of 2016); order 40 within 4e-11 of `reference.py`, B of the small triangle at gap/d ≤ 0.3 within 1.6e-10; shipped with B14 (K18) |
| V15 | near pairs of a thin triangle by an edge (research Note 8, kernel thread): four `contract` checks, cases 0, 1, 3, 4 (diam²/2A 150–2.7e5, r < 0.25, $k\,d$ 7.2, tol $10^{-3}$, $10^{-6}$, $10^{-9}$, $10^{-9}$) against tol $10^{-12}$, within tol at status 0 or 10 est at status 5 | ☑ | fail on master: all four on SSE2 ($D$ 13.6, 4.1, 2.7 tol, $B$ 2.05 tol), cases 1 and 4 on v3 and v4 (case 0 there status 5 within 4.4 est, case 3 0.71–0.82 tol); tol $10^{-12}$ within 2.3e-11 of `reference.py` (1.5e-12 for the cases at $10^{-9}$); pass on all three with thin sources on the ray route; ship with B17 |
| V16 | lifted overlaps and a near pair (kernel thread): four `extremes` checks against the graded references of `lifted-overlap-reference.json`, `lifted_part` and `lifted_tilt` (h 1e-6–1e-9, tol 1e-12), `lifted_copy` (tol 1e-6, 1e-8), `near_cap` (D, tol 1e-6); A within 10 tol at status 0 or 10 est at status 5 | ☑ | fail on master: status 5 with A 30–46 % off (the copy 39 %), the near pair D 36 % off; the silent cap restored on the rays, the u-levels or the edges of `pm_near_edge` is caught; ship with B25 |

### 1.3.4 Research

Branch `claude/research-ln9s7e`, restarted from `master` after each merge; one note of
`docs/RESEARCH.md` per pull request (problem, mathematics, prototype evidence, expected gain, risk,
hand-off). Prototypes (NumPy, mpmath, the library through `peakmom.py`) stay outside the tree; the
kernel thread receives a specification through the coordinator, never a patch to `kernel/`. Every
step is one pull request and its checkpoint; each note refreshes the proposal table at the top of
`docs/RESEARCH.md` and handbook chapter 9.

| # | step | status | notes |
|---|---|---|---|
| N0 | this checklist | ☑ | state of the art surveyed first (singular and near-singular Galerkin integrals on triangles, error control, fast Helmholtz kernels) |
| N1 | Note 1: far degree model from the extremal function of each triangle instead of the diameter (eq. 3.3); worst-case search for far needles at tol ≤ 1e-10 | ☑ | every triangle converges at asinh(2r) side-on to an edge middle, needle or not; 1.2.0 ends 6 of 3240 adversarial far pairs and 21 cases of validation's `check_far` at status 0 above 10 tol (up to 40; two rules sharing their error): step A (guard rung, edge-rate credit, previous change in `edge_run`, no credit on a needle's plateau) on the ladders below r = 1 removes them in A, C, G, B, D with no new case above tol; step B (two-term start, span credit) on the far pairs from r = 1; scratch build: `instr.py` fill +3.7 % (A), −4.4 % (A + B), far pair −33 to −43 % (A + B), vertex, contact, piercing +0.3 to +1.6 %; replay and pair lists in /mnt/project-files/research/note1/; handbook 9 row restated, handbook 10 item 5 points to the proposal table; steps A and B landed as K18; B2 corrected (B14): thin pairs keep the start of 1.2.0; of 19,863 random far pairs, status 0 above tol 87 → 9 (Table 1.6) |
| N8 | Note 8: low tolerance: the far pair's fixed cost, a start set by tol, distance gating, near pairs to the far route when the model allows, the near route's cost by gap | ☑ | sphere fill (1920 RWG, tol 1e-3 / 1e-6): leaner far pair −22 % / −11 % instructions, with Note 1's start in the form (8.2) −26 % / −45 %, with distance gating −28 % / −46 %, time 0.69 / 0.63 of master (AVX-512); near pairs with D ≤ 16 sent far: the near set at 1e-3 in 0.80 of its time, at most 0.40 tol against `reference.py`; the near cost grows in the outer rule (Note 2); a near-edge case at 13.6 tol, status 0, also on master, sent to kernel and validation; prototypes in /mnt/project-files/research/note8/ |
| N2 | Note 2: near pairs by homogeneity (parallel and tilted planes), the near remainder once per pair, touching ladders at loose tol, the self pair's tie, K against L | ☑ | offset pair of Table 8.5 (gap 0.1–0.001 d): 6.3–28.8 times fewer instructions, outer points as ln(1/g); 83 random parallel pairs: medians 3.0–18.2 times by distance, worst 0.075 tol, est ≥ 1.16 error; tilted pairs with κ(c) ≤ 4 (65 % below 0.01 d, 43 % above): 1.3–8.9 times priced, est ≥ 1.18 error (δ of (3.1) against the error of `stress.py`); remainder of A and C once per pair: 4.0 → 0.41 M on the near pair of `instr.py` at k·d 2.4, tol 1e-6, judged by Note 9's (9.5) to k·d_max 7.5 (at k·d 24 a rule of degree 40 errs by 2.4e-8 at tol 1e-8); touching at tol 1e-3: 44 of 150 random edge and vertex pairs at status 0 above tol (2 above 10 tol), none with order 4 first (T1: sphere fill +8.1 %, the ladder check's bow-tie 6 → 12 cases above tol, ≤ 5.9 tol, algebraic convergence), to be superseded by the kernel's B20 (queued); self pair tied to the graded rule −31 / −37 / −55 % at tol 1e-3 / 1e-6 / 1e-8; K costs a rung more than L through C (error constant 6–13 times A's); hand-off H1–H4, T2; prototypes and pair lists in /mnt/project-files/research/note2/ |
| N9 | Note 9: piercing pairs by homogeneity about their common segment, a snapping floor, the near remainder judged on both rules | ☑ | 51 piercing pairs: master silent on 27 runs (C off by 0.88–2.5 \|C\|, p = 1, 2), est up to 1e8 below the error at status 5; X1, homogeneity about the midpoint of the common segment: 22–10,650 times fewer instructions at tol 1e-6, the gate's piercing pair 373 / 562 M → 3.3 / 5.9 M at k·d 2.4, to k·d_max 7.5 (remainders judged on both rules by (9.5)); X2 snapping floor; H1 corrected (49 of 160 unequal near runs at status 0 above tol under remainder_check, 30 above 10 tol; none under (9.5)); deposit /mnt/project-files/research/piercing/ |
| N3 | Note 3: far estimate from one evaluation (embedded or null rule, or an a-priori bound) instead of the lower rung | ☐ | far pairs: 99 % of the pairs and 75 % of the time of a fill; the lower rung is 24 % of a far pair at k·d 2.4, tol 1e-6 (callgrind) |
| N4 | Note 4: e^{ikR} in the far strips: range reduction, recurrences over rule points, 16 lanes at 512 bit; triangle tables once per distinct triangle within a call | ☐ | per-triangle geometry, nodes and tables 1.2 % and classification 1.9 % of a far pair (callgrind); strips 45 % of a far pair; 512-bit vectors and 16-lane strips measured slower on this host and declined (Phase 7 row 7.6, P3): the note argues against the recorded penalty |
| N5 | Note 5: near-pair remainder above k·d ≈ 30 | ☐ | 24 ms per near pair at k·d 24, tol 1e-8 (handbook 8); the remainder is 94 % of the near pair of `instr.py` there (382 of 406 M instructions), that of A and C 363 M, where one product rule of degree 40 errs by 2.4e-8 at tol 1e-8 (Note 9); the subtracted series is 2.5e5 \|A\| at k·d 24, and at a gap of 0.001 d the library ends at status 5 with est 4.9e-2 for tol 1e-12 |
| N6 | Note 6: shape order above 3 inside the black-box contract | ☐ | |
| N7 | Note 7: lossy media (Im k·d ≫ 1): degree model, decay credit, floors | ☐ | reduced to a review of B16 (open; far route at any degree from far_ratio), errata if nothing is left |

### 1.3.5 Competitive benchmarking

Branch `claude/compete-ioc8jy`, restarted from `master` after each merge. Each step C*n* is one pull request
and its checkpoint ⟂C*n*: CI green, coordinator review, rebase merge. Host (as `lscpu` reports it): Intel Xeon
Processor @ 2.80 GHz, 4 vCPU under KVM, AVX-512, 15 GB; gfortran 13.3.0; PEAKMOM `master`, the library the
loader picks. Competitors are built from pinned sources outside the tree by scripts in
`kernel/validation/external/`; commercial codes enter with published figures only, each with its hardware and
source. Error measures (`docs/BENCHMARKS.md`): a block against a high-precision reference,
$\max|Z - Z_\text{ref}|/\max|Z_\text{ref}|$; a far field against Mie or measurement, RMS dB over angle and the
relative $L^2$ error. Cost: µs per pair on one thread; fill wall time per matrix entry, $t/N^2$, on 1 and 4 threads;
normalisation per core and clock only where defensible, labelled indicative. Findings about PEAKMOM go to the
coordinator as bug reports.

| # | step | status | notes |
|---|---|---|---|
| C1 | this checklist | ☑ | ids C1–C10, checkpoints ⟂C1–⟂C10 |
| C2 | `docs/BENCHMARKS.md` opened: the field (EMK, Feko, WIPL-D, HFSS IE, CST, Bempp, DIRECTFN, DEMCEM, SCUFF-EM, the singular-integration literature), what each publishes, the measures and the comparability rules | ☑ | EMK = Cilliers' electromagnetic kernel library (Stellenbosch, PhD 2023) |
| C3 | `external/pairs.py`: the standard singular and near-singular test pairs (the DIRECTFN triangles, the `bench.py` classes, near gaps 0.5 to 0.001 d) with references agreed by two independent routes; PEAKMOM's error against cost per class, tol $10^{-3}$ to $10^{-12}$ | ☑ | self, edge, vertex, four near gaps and a far pair (`bench.py`'s contact, piercing and overlap classes have no competitor counterpart); routes agree to $6\times10^{-15}$ or better (PEAKMOM's reference at its floor on near and far pairs); every block meets its tol |
| C4 | DIRECTFN and DEMCEM built from pinned commits; a driver computing the same RWG EFIE and MFIE entries; error against cost per order on the touching C3 pairs | ☑ | ST, EA and VA only; the near gaps fall to C5. PEAKMOM leads on $\mathcal L$ at every target; DEMCEM leads on EA $\mathcal K$ up to $10^{-8}$, DIRECTFN on VA $\mathcal K$ and $\hat n\times\mathcal K$ at $10^{-3}$ |
| C5 | Bempp-cl (numba): its singular and regular rules at each order on the C3 pairs | ☑ | and SCUFF-EM (it builds) on all eight pairs. PEAKMOM leads Bempp-cl on ST and EA at every target (1.8 to 1,800 times); Bempp-cl leads on VA, the gaps $0.5d$ and $0.1d$ and the far pair at loose targets (up to 8.4 times, 5.1 on the far pair at $10^{-3}$ after B14) and does not converge on nearer pairs (defaults off by 3.5 to 14 %). SCUFF-EM: PEAKMOM 2.6 to 3,400 times faster at one frequency; with SCUFF-EM's static-integral cache filled it costs a flat 30 µs per gap pair, 25 to 186 times below PEAKMOM at gaps $0.1d$ to $0.001d$ |
| C6 | fill throughput: PEC sphere 1280 and 5120 triangles, RWG EFIE and EFIE + MFIE, PEAKMOM against Bempp-cl on 1 and 4 threads; published fill figures of EMK, Feko, WIPL-D and the papers beside them | ☑ | `fill.py`; EFIE + MFIE as the EFIE with $\langle f, \mathcal K f\rangle$, identity left out; leads below 1.34 are ties. EFIE: Bempp-cl 1.4 to 1.8 at $10^{-3}$, PEAKMOM 1.5 at $10^{-4}$ (three ties) and 3.0 to 4.2 at $10^{-6}$; with $\mathcal K$: tie, then PEAKMOM 1.9 to 3.0. Whole fill at $10^{-3}$: 5.6 to 26 times EMK's published models (13 and 18 against the nearest in size), 0.55 to 0.82 times Feko's (indicative). Table 3.1 re-timed after B14 |
| C7 | full-solve accuracy: PEC sphere against Mie on the same meshes, PEAKMOM against Bempp-cl, tol swept until the discretisation error dominates; published solver accuracies on the same targets | ◐ | `fill.py --rcs`: EFIE, only the matrix differs (far fields agree to $7.3\times10^{-11}$ at order 10 against tol $10^{-10}$); CFIE stays `sphere.py`'s: Bempp-cl's MFIE takes only the SNC dual (on RWG cond $10^5$ to $10^6$, 5 to 10.5 dB off Mie); tol $10^{-1}$ and $10^{-2}$ give tol $10^{-3}$'s entry error (a-priori start); EMK publishes accuracy against Feko only |
| C8 | EMCC almond and ogive, and the Austin RCS suite where its data are public: PEAKMOM against published solver and measured curves | ☐ | measured data routed to V12; the Austin suite's data sit behind IEEE DataPort (DOI 10.21227/tbn0-sv67), its GitHub mirror is empty |
| C9 | grade table at the top of `docs/BENCHMARKS.md`: accuracy and cost per class of comparison, with its caveats | ☐ | |
| C10 | ranked gaps posted here for the kernel and research threads | ☐ | |

### 1.3.6 Calibrated mode

Branch `claude/calib-8liyxn`, restarted from `master` after each merge. Each step F*n* is one pull request and
its checkpoint ⟂F*n*: CI green, coordinator review, rebase merge. Design, tables and evidence in
`docs/CALIBRATION.md`; the harness in `kernel/validation/calibration/` (from F2); data under
`/mnt/project-files/calibration/`. No `kernel/src` edits: the kernel thread receives specifications through the
coordinator.

| # | step | status | notes |
|---|---|---|---|
| F1 | `docs/CALIBRATION.md`: parameters, error and acceptance, populations, the option, cost model, hand-off; this checklist | ☑ | pilot: 2,592 far pairs at 14 degrees and 5 $k\,d$, sphere fill by mode (callgrind); certificate 26 % of the $10^{-3}$ fill, fixed work 6.6 k of a 7.5 k far pair; the owner chose the calibrated default at ⟂F1 |
| F2 | harness: populations by seed, references, error (3.1), cell maxima and table (3.2)–(3.5), the mode emulated through `peakmom.py` by per-order groups of pairs | ☐ | |
| F3 | far tables: $\bar L$ = 3, 4, 6, 8, both block families, $\kappa_d$ to 60, $r_s$ from 0.25, two $\kappa$ classes, lossy cells; cell size from the margin (3.5); $r_s$ against exact $r$ decided on cost | ☐ | a held-out failure adds optimiser starts over orientation and shape at its cell's corner |
| F4 | touching tables: self, common edge, common vertex, angle from 5° | ☐ | Note 2's random edge and vertex pairs above tol (§2.8, `/mnt/project-files/research/note2/touch-over-1e-3.json`) need orders up to 5, 9, 13 at $\bar L$ = 3, 6, 8, the sphere's own 3, 6, 8 (`touch_need.py`, /mnt/project-files/calibration/f1-pilot/): cells by what sets the order, else Table 6.1's coarse column |
| F5 | acceptance by emulation: held-out populations, the corpora and the known worst cases of Table 4.1; the tables into `docs/CALIBRATION.md` | ☐ | no pair above $10^{-\bar L}$ or its `est` |
| F6 | icosphere fills against Mie (levels 2–4, $ka$ 1.2–19) by emulation: calibrated, certified and EMK's rules | ☐ | far-field RMS dB and relative $L^2$ error by mode |
| F7 | hand-off specification H1–H5 to the kernel thread through the coordinator | ☐ | |
| F8 | the kernel's items verified here: blocks bitwise against the emulation, the contract on the corpora | ☐ | kernel PRs, ids from the kernel thread; the PR that lands the mode adds its status 0 to handbook §3.8 |
| F9 | cost by mode: instructions and ns per entry on the 1280- and 5120-triangle spheres, 1 and 4 threads; a held-out subset per row as a `ctest` case (registered by the build thread) | ☐ | target about 118–146 ns per entry at $10^{-3}$ (projection, §6) |
| F10 | handbook chapter 11; figures to the competitive thread for `docs/BENCHMARKS.md`, its trusted rows relabelled; the default switch to calibrated | ☐ | the changes of −1 and of the default in the 1.3.0 CHANGELOG |
