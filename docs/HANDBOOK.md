# PEAKMOM developer handbook

Version 1.2.0, with the unreleased 1.3 series on master (Chapter 5 marks its changes 1.3). The textbook `peakmom.tex` holds the theory and the algorithms of every path; this handbook
holds what a developer needs to pick the project up: the layout and the pipeline, the control flow and the
data structures, the accuracy contract as it is implemented, the kernels that changed in 1.1 and 1.2, the
bug record, the verification kit, and the measured tables of the Linux host of this release. Equations are
numbered (c.n) by chapter, algorithms likewise; `code` names a routine, a file or an option. Where a
section of the textbook covers a topic it is cited as "tex §x.y".

What 1.2 changed, in one table (the ABI is unchanged; results differ from 1.1.0 only where noted):

| area | change | where |
|---|---|---|
| contact pairs | B13: the composed $K$, $nK$, $nL$ of a T-junction, a vertex on a face or a piercing were judged by the piece estimates alone and could be 120 % off with status 0; now judged and refined as a whole like every other pair | §3.7, Chapter 5 |
| touching pairs | the panelled levels map every piece about its nearest feature (closest approach, kinks, the far end of the inner rays) and halve a piece with a feature at each end: the tip-fan and folded-sliver pairs that reached order 32 in status 5 now meet tol; 42 swap pairs, 22 geometry pairs and the 6 almond pairs of 1.1.0's status-5 lists meet tol | §4.5 |
| control flow | one classification per pair (`pm_pair`), edge ladders continued in the composed-block pass instead of restarted (`pm_edge_ladder`, `pm_edge_more`); −1 % instructions on touching pairs | §2.3, §3.7 |
| trusted mode | `fixed_order = −1` reports `est = tol` (the floors and a near remainder still apply) instead of −1 | §3.2 |
| verification | `make bench-instr`, `make memcheck`, the `contact/blocks` stress check, thin shapes in the reference check, the independent integrator made a reference for thin and grazing pairs, order-2 and order-3 compose kernels tested in Fortran, 27 reference pairs and 66 API checks (at 1.2.0; since split into the ten themed suites of §6.1), line coverage 98.0 % | Chapter 6 |
| build | install rule and package config (`find_package(peakmom)`), CI workflow | §1.2 |
| measured and declined | 512-bit vectors and 16-lane strips (slower here), a series for the small-κ strips (2–3× Miller), PGO (no change), far groups across the tile (no per-group cost), a pre-filter before `tri_dist` (1 % at most), a status-5 reason code (new entry points for an inferable value) | `PROGRESS.md` Phase 7 |

## 1. Repository, pipeline, conventions

### 1.1 Layout

| path | contents |
|---|---|
| `kernel/src/*.f90`, `*.inc`, `pm_runtime.c` | the library (Fortran 2018 + one C file); `pm_far_core.inc` and `pm_compose_*.inc` are included once per shape count |
| `kernel/peakmom.h`, `peakmom.f90`, `peakmom.py`, `peakmom_mex.c`, `build_mex.m` | C header, Fortran interface module, ctypes binding, MATLAB/Octave gateway (interleaved complex API: MATLAB R2018a or later, Octave 8.4 or later; no separate-complex path) and its build script |
| `kernel/test/` | `test_accuracy.f90` (27 reference pairs), the themed suites `test_<theme>.f90` on `test_common.f90` (373 contract, symmetry, invariance, identity, convergence, extremes and regression checks, §6.1), `test_c.c`, `reference*.txt`; `profile.f90`, `profile_sampler.c` (the `PM_PROFILE` fill for `profile.py`) |
| `kernel/validation/` | `bench.py`, `instr.py` with `instr.c` and the baseline `data/instr.json`, `sphere.py` with `mie.py`, `dielectric_sphere.py`, `emcc.py`, `stress.py`, `reference.py` (independent integrator), `tri_rules.py`, `linecov.py`, `profile.py` |
| `kernel/validation/external/`, `docs/BENCHMARKS.md` | the competitive benchmarks: `pairs.py` (the common test pairs), `build.sh`, `touching.cpp` and `touching.py` (DIRECTFN and DEMCEM on the touching pairs), `bempp_pairs.py`, `scuff.cpp` and `scuff_pairs.py` (Bempp-cl and SCUFF-EM on every test pair), `fill.py` (sphere fills against Bempp-cl, and their far fields against Mie) and the report that grades PEAKMOM against other codes |
| `docs/RESEARCH.md` | research notes and the ranked proposals |
| `docs/CALIBRATION.md` | design of the calibrated mode (`PROGRESS.md` §1.3.6): table parameters, error and acceptance, populations, cost model, kernel hand-off |
| `kernel/PEAKMOM_KERNEL.md` | kernel notes: conventions, API, methods, build |
| `kernel/exports.def` | Windows export list |
| `kernel/peakmom_farfield.py`, `kernel/run_*_demo.py` | far field and the plate, sphere and dielectric-sphere demos |
| `kernel/examples/` | the PEC plate in C, C++, Fortran, Python, MATLAB (run by `ctest`) |
| `kernel/CMakeLists.txt`, `CMakePresets.json` | build; presets `release`, `debug`, `coverage` (compilers from the `PATH`), `release-tdm`, `debug-tdm` (Windows, bundled TDM-GCC) |
| `lib/` | built libraries `peakmom` and, on x86, `peakmom_v3`, `peakmom_v4` (+ `_debug`) with the platform suffix; `peakmom.mex` where Octave 8.4+ is found |
| `Makefile`, `pyproject.toml` | the pipeline (§1.2); the Python package build |
| `reports/` | tables written by the pipeline (not tracked) |
| `docs/peakmom.tex` (`.pdf`) | textbook |
| `docs/logo/` | logo |
| `README.md`, `CHANGELOG.md`, `LICENSE`, `docs/HANDBOOK.md`, `PROGRESS.md` | the entry page, the release notes and the BSD 3-Clause license; this handbook; the progress tracker of the 1.1, 1.2 and 1.3 series |
| `.github/workflows/ci.yml` | for every push to master and every pull request (a new push to a pull request cancels its run in progress; a master run is never cancelled, a queued one is replaced by the newer push): build and test on Ubuntu 24.04 (with Octave, quick stress, the package config and the package from a venv; memcheck and the instruction-count gate of §6.4 in jobs of their own on the same image), macOS (Homebrew GCC, arm64: the portable library alone) and Windows (MSYS2 UCRT64) |

### 1.2 Pipeline

| target | does | leaves |
|---|---|---|
| `make clean` | removes `kernel/build`, `lib/peakmom*`, `reports/`, `__pycache__` | — |
| `make build` | `cmake --preset release && cmake --build --preset release` | three libraries in `lib/` (x86; `peakmom` alone elsewhere), `peakmom.mex` with Octave 8.4+ |
| `make test` | `ctest --preset release`: 430 tests on a host that runs the three libraries (per library the accuracy suite and one test per themed check, then the C caller, the tutorial in C and Fortran and, where found, in C++, Python and Octave (`octave-cli` and `mkoctfile`, Octave 8.4 or later: the example and `build_mex.m`), the install into `build/release/inst` and the import of its Python package), 432 with Octave; `ctest -L <theme>` or `-R <check>` selects | — |
| `make bench` | `validation/bench.py`: µs per pair by class (eight, contact and overlap included), per point potential and per plane-wave direction, and a sphere fill, 1 and all threads | `reports/bench.md` |
| `make bench-instr` | `validation/instr.py`: callgrind instruction counts of the SSE2 library per pair by class, per point and per direction as `bench.py`, and for a 320-triangle sphere fill; load-independent; `--compare validation/data/instr.json` exits 1 on a rise and 2 on a fall above 0.5 % (§6.4) | `reports/instr.md` |
| `make memcheck` | the `ctest` label `memcheck`, left out by the test presets: valgrind over the SSE2 accuracy suite, every themed check in a process of its own and the C caller, in parallel; exit 1 on any error | — |
| `make validate` | `sphere.py` (Mie: EFIE/MFIE/CFIE, levels 2–3, ka 1, 2.744, 4.493), `dielectric_sphere.py` (PMCHWT), `emcc.py` (almond, ogive) | `reports/sphere.md`, `dielectric_sphere.md`, `emcc.md`, RCS curves `*.csv` |
| `make all` | `clean build test bench validate` | the above |
| `cmake --install kernel/build/release --prefix <dir>` | the libraries the host built, `peakmom.h`, `peakmom.f90` under `share/peakmom/`, the Python package `peakmom` beside the libraries (`PYTHONPATH=<dir>/lib`; `bin` on Windows), and the package config: `find_package(peakmom 1.2)` gives `peakmom::peakmom` | an install tree, tested by `ctest` (`install`) |
| `pip install .`, `python -m build` | scikit-build-core (`pyproject.toml`) runs the CMake build with `SKBUILD` set: the libraries alone, no suites, nothing copied to `lib/`, installed with the binding as the package `peakmom` | the package; a `py3-none-<platform>` wheel |
| `make coverage` | coverage preset (baseline library, `--coverage`), its tests, `linecov.py` over gcov text; fails below 95 % | `reports/coverage.md` |
| `python3 kernel/validation/stress.py [--quick] [--seed N] [--ref] [--only a,b]` | the adversarial suite (§6.2); exit 1 on a silent failure | Markdown report on stdout |
| `python3 kernel/validation/external/pairs.py [--repeat N]` | PEAKMOM's error against µs per pair on the common test pairs, tol $10^{-3}$ to $10^{-12}$ (`docs/BENCHMARKS.md` ch. 3) | Markdown table on stdout |
| `kernel/validation/external/build.sh`, then `python3 kernel/validation/external/touching.py [--repeat N]` | builds DIRECTFN, DEMCEM and SCUFF-EM from pinned commits and their drivers in `$PEAKMOM_EXTERNAL` (default `~/.cache/peakmom-external`), then times the touching pairs against PEAKMOM at matched accuracy (`docs/BENCHMARKS.md` ch. 4) | the driver; Markdown table on stdout |
| `python3 kernel/validation/external/bempp_pairs.py`; `build.sh`, then `python3 kernel/validation/external/scuff_pairs.py` | Bempp-cl's error and µs per pair at each order of its rules, SCUFF-EM's with a fresh and a filled cache, on the common test pairs (`docs/BENCHMARKS.md` ch. 5) | Markdown tables on stdout |
| `python3 kernel/validation/external/fill.py [--level L --ka K --threads T --repeat N --tols 1e-3,1e-4 --orders 3,4,6 --rcs]` | PEAKMOM's fills at each tol and Bempp-cl's (OpenCL) at each order of the EFIE matrix, and of it with $\langle f, \mathcal K f\rangle$, on the PEC sphere of `sphere.py`: entry error and ns per entry, with PEAKMOM's time in its calls (`docs/BENCHMARKS.md` ch. 6); `--rcs`: EFIE only, plus the RMS dB and L2 far-field error against Mie of each fill, the reference included | Markdown table on stdout |

Build flags (`PM_FFLAGS`): `-std=f2018 -ffree-line-length-90 -frecursive -fstack-arrays -Wall -Wextra -Wpedantic
-Werror`, Release `-O3 -fno-tree-loop-distribute-patterns`, Debug `-O0 -g -fcheck=all -fbacktrace`; `peakmom_v3`
adds `-march=x86-64-v3`, `peakmom_v4` `-march=x86-64-v4 -mprefer-vector-width=256`. C: `-std=gnu11 -O2`, same
warnings. Every library is copied to `lib/` under a temporary name and renamed, so a process that loads
`lib/` during a build never sees a half-written file. The loaders (`peakmom.py`, the gateway)
take the widest library whose `peakmom_cpu_v4()`/`peakmom_cpu_v3()` answers 1; `PEAKMOM_DLL` overrides. `test_c.c`
links the baseline objects and checks that `peakmom_cpu_v3()` answers 0. `peakmom.py` falls back to `peakmom_debug` in a debug tree and names the directories it searched when none holds a library.

### 1.3 Conventions

| item | rule |
|---|---|
| commit message | `<area>: <summary>` (`fix`, `perf`, `test`, `build`, `ci`, `validation`, `benchmarks`, `research`, `docs`, `release`, `progress`, or a module name), a body that states the mechanism and the measured effect, the trailer `Claude-Session: <url>`; no co-author lines |
| source | 90 columns (`-ffree-line-length-90` under `-Werror`: check with `awk 'length > 90 && !/^ *!/' file`), modules private by default, `pure` everywhere below the API, scalars by `value`, calibration constants as named parameters at the top of the module, a banner comment per routine stating its contract, no narration in the code |
| tests | each fix carries a regression test, a case of the themed suite it belongs to (§6.1), that fails on the old source (verified with `git stash push -q src/<file>`); tests assert values, never mere finiteness; line coverage of `kernel/src` ≥ 95 % |
| results | accuracy and performance regressions are not accepted; a perf change is measured with instruction counts (callgrind, load-independent) and with `bench.py` |
| hygiene | scratch builds, datasets and probes live outside the tree and are deleted when their finding is recorded |

## 2. Control flow and data structures

### 2.1 Entry points

| C entry (`pm_api`) | work | parallel item |
|---|---|---|
| `peakmom_eval_moments_pair` | `pm_mom_pair`: A, B, C, D of one pair | — |
| `peakmom_eval_tested_pair` | `tested_batch` with one pair: the same path as a list | — |
| `peakmom_eval_tested_pairs` | `tested_batch(grid = false)`: pair i of two stacked lists | one pair |
| `peakmom_eval_tested_blocks` | `tested_batch(grid = true)`: every pair of two lists, `sym` for one list | a tile of 16 × 4 triangles |
| `peakmom_eval_point_moments` | `pm_mom_point` per point | one point |
| `peakmom_eval_pw_moments` | `pm_mom_pw` per chunk of 64 directions | one chunk |

All batched entries run `pm_parallel_for(n, nt, body, ctx)` (`pm_runtime.c`): the caller and up to `nt − 1`
parked pool threads take item indices from one atomic counter; each item is computed independently in a
fixed order of operations, so results are bitwise identical for any thread count and equal to the
single-pair entry. `pm_fpenv_enter` sets the x87 control word to 53-bit precision (B28: the code loads 0x037F) and the MXCSR to
round-to-nearest without FTZ/DAZ for the call on every thread (x86; elsewhere a no-op, and
`peakmom_cpu_v3`/`v4` answer 0). `nt ≤ 0` takes `OMP_NUM_THREADS`, else the CPUs of the affinity mask
(Linux, Windows) or the online CPUs (elsewhere), read once per process. A call that finds the pool in use by
another caller runs alone on its own thread. Pool threads have 8 MB stacks (every work
array is automatic: a tile keeps ≈ 170 KB, the touching faces 201 KB, the near path 105 KB); a calling
thread needs 600 KB (on a painted stack an overlapping pair touches 573 KB, a fill 490 KB; macOS gives
secondary threads 512 KB). The last error text is thread-local.

### 2.2 A tile of a fill

**Algorithm 2.1** (`tested_tile_i`, one work item of `tested_batch`: a tile of a grid job, one pair of a stacked one; `tile_t = 16`, `tile_s = 4`,
`far_size = 144`).

1. For each source triangle `is` of the tile: copy it into `ts`, build its family `fs` once (`side`: checks,
   normal, diameter, node tables).
2. For each test triangle `it` (first visit: copy into `tt(:, :, jt)`, build `ft(jt)`): call
   `pm_tested_pair`, which classifies the pair (Algorithm 2.2). A far pair is returned unevaluated as a
   `pm_far_pair` (rule degree, rate, local triangles) and queued; any other pair is evaluated at once
   (`tested_direct`) and stored.
3. Take the queued far pairs of this source triangle by rule degree, at most `⌊144/M²⌋` at a time, and
   integrate each group in one call (`pm_mom_far` → `far_block` → `pm_far_tri`: one source rule, one set of
   strips, every pair with its own ladder and estimate), then compose the blocks from A and G
   (`pm_tested_far`) and store.
4. With `sym`, the pair (it, is ≥ it) also writes its mirror: the transposes, `−i4k`.

The tile copies (`tt`, `ts`) and the `contiguous` attribute of the job's array views exist because passing
sections of a pointer array into `value`/explicit-shape dummies created copy-in temporaries per pair; the
fixed cost of a pair of the sphere fill went from 19 000 to 11 000 instructions with them and with step 3
applied to every far pair (1.0.0 queued only the pairs whose bounding spheres proved them far and
evaluated the rest one by one, with the strips of the far core partly empty).

### 2.3 Classification

With $c_T, c_{T'}$ the centroids, $\rho_T, \rho_{T'}$ the radii about them (`tri_radius`), $d_m$ the larger
diameter and `snap` the snapping option,

$$ r_s = \frac{|c_T - c_{T'}| - \rho_T - \rho_{T'}}{d_m} \tag{2.1} $$

**Algorithm 2.2** (`pm_classify`; the triangles are first translated by $p'_1$; the result is a
`pm_pair` record, §2.4).

1. If $|k| d_m > 10^8$: status 2.
2. If $r_s < 4$: snap every vertex of $T$ within $\text{snap}\cdot d_m$ of an unmatched vertex of $T'$
   onto it (two passes: exact matches first, each target once) and count the shared vertices $n_{sh}$. A
   triangle whose vertices are no longer distinct is status 4.
3. $r = r_s$ when $r_s \ge 4$, else $r = \text{tri\_dist}(T, T')/d_m$ (exact, Algorithm 4.2) when
   $n_{sh} = 0$.
4. $n_{sh} = 0$: read the degree model at $r$ (§3.3): $D$, rate $s$; kind far when $r \ge$ `far_ratio` and
   $D \le 40$ (`pm_far_maxdeg`) or `fixed_order` > 0 (B15), else near; an adaptive far pair from ratio 1 on that is not thin
   carries its start (§3.4) as its degree. $n_{sh} > 0$: kind touch.
5. $n_{sh} < 3$ and ($n_{sh} > 0$ or $r \le$ `snap`): kind overlap when the interiors are coplanar and
   overlap, else contact when `pm_contact_points` finds contact points beyond the shared vertices.

The classification is done once per pair: `pm_tested_pair` hands the record to the far batch or to
`tested_direct` → `pm_pair_moments`, and `pm_mom_pair` (the moment entry) is `pm_classify` followed by
`pm_pair_moments`, which dispatches on the kind:

| kind | path | routine | estimate |
|---|---|---|---|
| touch, $n_{sh} = 3$ | self | `pair_block` → `pm_touch_tri` | ladder (3.2) |
| touch, $n_{sh} = 1, 2$ | common vertex / edge | `pair_block` → `pm_touch_tri` | ladder |
| overlap | overlap | `overlap_pair` → `pm_overlap_pieces` → `pieces_pair` | sum of piece changes |
| contact (vertex on edge/face, crossing, piercing) | contact | `contact_pair` → `pm_split` → `pieces_pair` | sum of piece changes |
| far | far | `far_block` → `pm_far_tri` (A, C or G) | ladder (3.4) |
| near | near | `pair_block` → `pm_near_tri` | ladder + remainder check + floor |
| each $B^{(l)}$, $D^{(l)}$ | edge ladders | `edge_start`, `edge_run` → `pm_touch_edge` / `pm_near_edge` / `pm_far_edge` | as the pair |

An edge ladder is a `pm_edge_ladder` record (§2.4): `edge_start` classifies the edge (touching when an end
point is a vertex of $T'$, near when $r < $ `far_ratio` or, without a positive `fixed_order`, the model's far rule would exceed
degree 40,
else far, with a guard rung below ratio 1 of its own distance, §3.4) and `edge_run` takes it from its
current rung: the first rung, at least `more` further rungs, then rungs until the change is within tol or
the top is reached. `pm_edge_more` runs the six ladders of a pair once more (`more` = 1) at a tighter
tolerance, which is how the composed-block pass of §3.7 refines without restarting.

### 2.4 Data structures and the decisions behind them

| structure | where | fields | decision |
|---|---|---|---|
| `peakmom_opts` | `pm_api` (C ABI) | `tol`, `far_ratio`, `snap`, `fixed_order`, `threads` | one struct per call, defaults by `peakmom_opts_default`; unchanged in 1.1 (ABI) |
| `pairs_job` | `pm_api` | pointer views (`contiguous`) of the vertex lists, tables, blocks, `est`, `status`; `grid`, `sym`, `k`, `b = pm_far_b(tol)`, `o`, `p`, `ops`, `nt`, `ns`, the family codes `fam_t`, `fam_s` and counts `nbf_t`, `nbf_s` | one job per batched call, shared read-only by the threads; `b` computed once so no logarithm per pair |
| `pm_family` | `pm_compose` | `p`, `nbf`, node tables `fk`, `df`, `dnxf`, normal, diameter, conditioning $\kappa$, centroid sum, radius | built once per triangle of a tile; carries what the classifier and the floor (3.8) need so a pair costs one `max` of diameters |
| `pm_far_pair` | `pm_compose` | `deg`, `rate`, `r`, `cond`, `pt`, `ps` (pair-local) | the deferred far pair of Algorithm 2.1 step 2; `deg = 0` marks it done |
| `pm_pair` | `pm_moments` | local triangles `pt`, `ps`, `dm`, `cond`, `nsh`, `r`, `deg` (the start of an adaptive far ladder), `rate`, `kind` (far, near, touch, overlap, contact), contact points `cp(3, nc)` | the classified pair of Algorithm 2.2, computed once and handed down, so no path classifies twice |
| `pm_edge_ladder` | `pm_moments` | `b`, `b0` (last rung, rung before or credited rule below), `chg` (raw change of the last rung), `est`, `er`, `rate`, `l`, `i` (rungs taken; 0 = none), `deg`, `d0`, `d1`, `touch`, `near`, `guard`, `thin` | the state of one edge block's ladder, so a second pass continues the climb; all six of a pair have `i` set by `pm_pair_moments` whether requested or not (an unrequested ladder read with garbage `i` once looped `pm_edge_more`; `make memcheck` guards it) |
| `pair_tables` | `pm_touch` | per pair: $g_a, g_c$ weights (3.5 of tex), Lagrange nodes, $k$, $n_d$, `stat` | built once per pair and order, shared by all faces and strips |
| far strips | `pm_far` (`pm_far_core.inc`) | `strip_len = 32` observation points × `m` shapes, summed over the source rule; real and imaginary parts separate; 32-byte aligned | vectorization; the scatter into the pairs runs per observation point (§4.3) |
| `node_abc` | `pm_shapes` | constant table of the multi-indices (3, 10, 3) | replaced a routine that rebuilt the table per call (near −7 %) |
| Gauss and far-rule tables | `pm_quadrature`, `pm_far` | Gauss–Legendre nodes and the 12 tabled far rules with weighted shapes filled once by `pm_init`; Dunavant and orbit rules are constants | no per-pair table building |

Limits are in tex §4.3 (shape order 3, 20 basis functions, degree 40 rules, 12 contact points, 25 pieces,
$|k|\,\text{diam} \le 10^8$).

## 3. The accuracy contract

A block is returned with `est`, the library's estimate of its relative error, and status 0 when
`est ≤ tol`, 5 otherwise (values and estimate still returned). The contract the stress suite enforces: no
status 0 with an error above 10 tol ("silent failure"); status-0 errors above tol are counted and must stay
rare and small; `est` within an order of magnitude of the error above the arithmetic floor.

### 3.1 The relative change

Two evaluations $X^{(1)}, X^{(0)}$ of the leading $M\times M$ blocks give

$$ \delta = \max\!\left( \frac{\sum_{ij}|A^{(1)}_{ij} - A^{(0)}_{ij}|}{\sum_{ij}|A^{(1)}_{ij}|},\;
 \frac{\sum_{ij}|C^{(1)}_{ij} - C^{(0)}_{ij}|}{\max\!\big(\sum_{ij}|C^{(1)}_{ij}|,\; 10^{-3}\sum_{ij}|A^{(1)}_{ij}|/d_m\big)} \right) \tag{3.1} $$

(`rel_change`; $A$ always integrated and judged, the $C$ term only when $C$ is wanted; non-finite → huge).
$A$ is judged at its own scale; a near-null $C$ (coplanar pair) at the pair scale, where $1/d_m$ makes the
floor dimensionally a $C$ ($C$ carries one power of length less than $A$). The 1.0.0 form judged both against
the larger of the two sums and was not scale invariant (B10). The same rule, per family, scales the pieces
of a split pair (`pieces_pair`: `sz(3) = max(Σ|C|, 10⁻³ Σ|A| / max diam)`). Far pairs that return $G$ judge $G$
as one family at its own scale.

### 3.2 Touching and near ladder

$$ n_1 = \max\!\Big(3,\;\Big\lceil 4 + \frac{\log_{10}(1/\text{tol}) - 4.6}{1.15}\Big\rceil\Big),\qquad
 n_i = \min(32,\; n_1 + 2^{\,i-1} - 1) \tag{3.2} $$

**Algorithm 3.1** (`pair_block`). Evaluate at $n_1$; for $i = 2, 3, \dots$ while $n_{i-1} < 32$: evaluate at
$n_i$, `est` $= \delta(n_i, n_{i-1})$ by (3.1), stop when `est ≤ tol`. A near pair then takes
`est = max(est, remainder estimate, floor)` (§3.5). `fixed_order > 0` evaluates the order $\min(\text{fixed\_order}, 32)$ once
with `est = −1`; `fixed_order = −1` evaluates $n_1$ once with `est = tol` (1.2; was −1), the remainder and the
floors still applied.

Evidence (1.1): on a per-order dataset of 150 random touching pairs (three shapes including a sliver,
$k\,d \le 12$, $p = 1, 3$, tol $10^{-4}$–$10^{-12}$) the doubling sequence is honest in 100 % of the cases
(status 0 ⇒ error ≤ tol) with the actual rungs; finer or shifted sequences cost more or lose honesty through
accidental agreement of close orders. A geometric credit (estimating the tail from the ratio of the last two
changes, as the far ladder does from its model rate) was simulated on the same data:

| rule | vertex cost (model units) | status 0 with error > tol | accepted cases with `est` < error | min `est`/error |
|---|---|---|---|---|
| plain change (shipped) | 1624 | 0 % | 0 % | > 1 |
| credit, safety ×3 | — | 2 % | — | — |
| credit, safety ×10 | 1024 (−37 %) | 0 % | 6–8 % | 0.21 |
| credit, safety ×20 / ×30 | 1074 / 1119 | 0 % | 6 % | 0.19 |

The credit saves a third of the cost of the slow pairs but reports an estimate below the true error in 6 % of
the cases it accepts, whatever the safety factor, because the per-order ratio of a sinh-mapped level is not
monotone. The plain change stays. The cost of the conservatism was visible on the tip fans of the EMCC
meshes (§7.3) in 1.1: common-vertex pairs of small angle reached order 32 with the $C$ and $D$ families
still changing at $10^{-6}$ of themselves while the error of the solution was unaffected; §4.5 traced that
to the map of the middle level, and those pairs now meet tol.

### 3.3 Far degree model

With $r$ from Algorithm 2.2, $\kappa_d = |k| d_m$, $b = (\max(0, \log_{10}(1/\text{tol})) + c_1)\ln 10$
(`pm_far_b`, once per call), $c_0 = 0$, $c_1 = 1.5$, $\kappa = 0.4$, $\alpha = 4$ (`pm_far`):

$$ s = \min\!\Big(\operatorname{asinh}\big(\alpha\max(r, 10^{-3})\big),\;\big(1.5\,b/(\kappa\,\kappa_d)\big)^{1/3}\Big) \tag{3.3} $$

$$ D = \max\!\Big(2p + 2,\;\Big\lceil c_0 + \frac{b + \kappa\,\kappa_d\sinh s}{s}\Big\rceil\Big) \tag{3.4} $$

$s$ is the convergence rate in e-folds per degree (Bernstein ellipse through the nearest singularity), the
$\sinh s$ term the growth of $e^{ikR}$ on that ellipse. 1.0.0 had $c_0 = 1.5$, $\kappa = 0.3$ with a ladder
starting two rules below $D$; the constants were recalibrated when the ladder was made to start at $D$
(random far pairs of three shapes against degree 40, and sphere fills at $k\,d$ 0.7–3 so that the fill
does not climb).

### 3.4 Far ladder

The rule of degree $d$ is the Dunavant rule for $d \le 17$ (degrees 1, 2, 4, 5, 6, 8, 9, 10, 12, 13, 14,
17) and the orbit rule of the next even degree up to 40 (`pm_far_rule_degree`).

**Algorithm 3.2** (`far_block`, $n$ pairs of one source triangle, same start; `far_credit` $= 0.75$,
`far_floor` $= 3\cdot10^{-14}$, `far_guard` $= 1$, `thin_cond` $= 10$, `start_err` $= 0.1$).

1. $d_1 =$ the start of the pairs (below), else $\max(D, 2p + 2)$ snapped to a rule degree; $d_0 =$ the
   largest rule degree $\le d_1 - 2$.
2. Guard rung: evaluate the pairs with $r <$ `far_guard` at the rule below $d_0$ and at $d_0$, their change
   $\delta$ by (3.1) kept as $u_{\text{prev}}$, none leaving; evaluate the other pairs at $d_0$,
   $u_{\text{prev}} = 0$.
3. Loop: evaluate the active pairs at $d_1$; for each, $u = \delta(d_1, d_0)$ by (3.1) (with $G$ as a family
   when wanted), $\Delta = \max(u, u_{\text{prev}})$ and

$$ \text{est} = \max\!\big(\Delta\, w,\; 3\cdot10^{-14}\big),\qquad w = e^{-0.75\, \sigma\,(d_1 - d_0 - 1)}, \tag{3.5} $$

   $\sigma = s$ from `far_guard` on and $\sigma = \min\big(\operatorname{asinh}(2\max(r, 10^{-3})),\, s\big)$ below it
   (`credit_rate`), $w = 1$ on the rung to degree 20 of a guarded pair whose conditioning $d^2/2A$ (§3.6)
   reaches `thin_cond`. From `far_guard` on a pair below `thin_cond` takes instead
   $\text{est} = \max\big(u\,w,\; u_{\text{prev}}\,e^{-0.75\,s\,(d_1 - d_{-1} - 1)},\; 3\cdot10^{-14}\big)$, the
   previous change credited over its own span from $d_{-1}$, the coarser rule of the previous rung.
4. A pair leaves at `est ≤ tol` or $d_1 \ge 40$; the rest continue with $d_{-1} \leftarrow d_0$,
   $d_0 \leftarrow d_1$, $d_1 \leftarrow$ next rule $\ge d_1 + 2$, keeping $u$ as $u_{\text{prev}}$.

The start (`far_start`, adaptive mode, pairs from `far_guard` on below `thin_cond`) is the least rule degree
$d_1 \ge 2p + 2$ whose rule below, of degree $d_0$, an a-priori bound puts within tol after the credit of the
rung, or the rule of $\max(D, 2p + 2)$ if none below it does:

$$ 0.1\,\big(q^{\,n} + (\Phi/4)^n/n!\big)\, e^{-0.75\,s\,(d_1 - d_0 - 1)} \le \text{tol},\qquad
 n = d_0 + 1 - p,\quad q = e^{-\operatorname{asinh}(2\max(r, 10^{-3}))}, $$

$\Phi = |k| \max_{X = T, T'} \min\big(d_X,\; w_X + (\rho_T + \rho_{T'})^2/(2R_0)\big)$ the phase spread
(`phase_spread`; $d_X$ the diameter of $X$, $w_X$ its extent along the line of the centroids, $R_0$ their
distance, $\rho$ the radii of (2.1)): the geometric term of a side-on pair and the Taylor term of the phase
across the pair at the polynomial degree that the rule of degree $d_0$ leaves to the kernel. $D$ is
calibrated so that the first rung suffices on the worst shapes; the start lets the other pairs begin lower
(1.3). A thin pair keeps $D$: from the start, credited at $s$, a cap at $r = 1.14$ ($\kappa = 351$,
$k\,d = 8.2$, tol $10^{-8}$) ended at degree 13 at 1.2 tol.

A far edge ladder (`edge_run`) climbs the same rules from the rule of its own $D$. Below ratio 1 of its own
distance it takes the guard rung, $\sigma$ and the plateau rule and keeps the raw change of its previous rung
as $u_{\text{prev}}$; from ratio 1 on it takes the credited change of its last rung alone, as in 1.2.

A change is the error of the coarser rule; the finer one is credited with three quarters of $\sigma$ over
all but one of the degrees between them; the maximum over the last two steps keeps two rules that happen
to agree from ending the ladder. Below ratio 1 the rules of degree 28–32 of a needle or of a pair side-on
to an edge can agree far closer than their error, and a triangle side-on to the middle of an edge
converges at $\operatorname{asinh}(2r)$ ($s$ is that rate at twice the distance), so there the first
decision too takes two changes, credited at that rate (B14); the rules 14 to 20 of a needle share one error
plateau, so the rung onto it earns no credit. From ratio 1 on the previous change of a pair that is not
thin, credited over its own span, lets a pair that climbs from a low start stop a rung earlier; a thin
pair there keeps the ladder of 1.2.
`fixed_order = −1` evaluates the model rule once (`est = tol`, the design value of the rule, since the
model's own margin at the rounded degree is not an error bound: in that mode the touching rungs miss tol
by 10–200× while the far rules beat it).

Evidence: on 218 random far pairs against degree 40 the 1.0.0 ladder (start two rules below $D$, acceptance
at tol/8 below $D$) ended two or three rules above the need, 3–4 evaluations, results 3800× below tol; the
1.1 ladder gave the same estimates with 2 evaluations, the 10 % quantile of the result 160× below tol.
On 234 random far pairs (five shapes, tol $10^{-4}$–$10^{-12}$) no status-0 pair is above tol. The fill of the
1280-triangle sphere ended at the first rung for all its far pairs at tol $10^{-6}$ and $10^{-8}$ (1.1).

Evidence (1.3, B14): the far sweep of `stress.py far` (§6.2; 7776 first rungs at gap/$d$ 0.20–1.00 against
order 40) had 21 silent failures (up to 40 tol) and 311 status-0 results above tol in 1.2.0; with
Algorithm 3.2 it has none silent and 21 above tol, each at or below its error in 1.2.0: 14 at gap/$d$
0.20–0.24, below `far_ratio` on the near route and unchanged (at most 2.9 tol, 7.8 `est`), and 7 on the far
ladders at 0.26–0.30 (at most 1.8 tol, 2.2 `est`); status 5 on 158 cases against 128 (the 30 new at tol
$10^{-10}$, 11 of them silent before, with errors of at most 0.27 tol). On 20 000 random far pairs (five
shapes, $r$ 0.25–32, $k\,d \le 12$, $p$ 1–3, tol $10^{-4}$–$10^{-12}$, $A$, $B$, $C$, $D$ against degree 40; the
19 863 whose rules 38 and 40 agree within tol/10) status 0 above tol fell from 87 cases (at most 6.9 tol) to
9 (at most 1.6 tol, each at or below its error in 1.2.0), none silent in either, status 5 on 152 in both,
and every error above $10^{-12}$ is within 3.1 `est` (9.2 in 1.2.0). Instructions (§6.4): far pairs
−33.4 % and −43.6 % ($k\,d$ 2.4 at tol $10^{-6}$ and $10^{-8}$) and unchanged at $k\,d$ 24 (there $\Phi$ reaches
$|k|\,d$ and the start stays at $D$), the sphere fill −4.8 % (the guard rungs alone +3.7 %); the far edges of
common-vertex pairs and of the pieces of pairs in contact pay their guard rungs, vertex +0.6–0.8 %, contact
+0.3–1.3 %, piercing +0.3–1.6 %.

### 3.5 Near remainder rule and floor

The remainder rule on $T'$ (tex §3.7) has the degree

$$ D_r = \min\!\Big(40,\; p + \Big\lceil (L + 1)(1 + 0.07\,\kappa_x) + 0.46\,\kappa_x - 3\Big\rceil\Big),\quad
 L = \log_{10}(1/\text{tol}),\ \kappa_x = |k|\, d_{\max} \tag{3.6} $$

($d_{\max}$ the largest vertex distance of the pair). The rule is checked against the rule six degrees above it
(below, at 40) at the vertices of $T$ and the points of $T$ nearest the vertices of $T'$ (for an edge: its ends
and its point nearest $T'$); a change above tol/10 raises $D_r$ by four degrees per decade, at most to 40, and
is measured once more. The cap in (3.6) is applied in `setup`
(B6): applied only inside `remainder_rule`, a pair whose model asked for more than 40 compared the rule of
degree 40 with itself and reported a zero remainder. The floor of a near pair,

$$ \varepsilon = \max\!\Big(\tfrac{1}{10}\text{tol},\; 3\cdot10^{-14},\; 10^{-15}\max\big(1, (|k|d)^6/720\big),\;
 10^{-15}\gamma\,\sigma\Big),\quad \gamma = \big(d' d/2|T'|\big)^{p+1},\quad
 \sigma = \sum_{q=0}^{3}\frac{\kappa_x^{2q}}{(2q)!} \tag{3.7} $$

($d$ the larger diameter of the pair, $d'$ that of $T'$, $\kappa_x$ as in (3.6)) covers the arithmetic, the cancellation of the subtracted series and the cancellation $10^{-15}\gamma$
of the shapes of $T'$ in the closed forms, which the series grows by $\sigma$ ($\approx 10^3$ at
$|k|d = 7.2$, $10^5$–$10^6$ at 24). $T'$ takes the thin route (`thin_static`, exact ray moments), and the
last term drops out, when $10^{-15}\gamma$ passes $\text{tol}/10$ or $10^{-15}\gamma\,\sigma$ does with
$\gamma > 100$. Every rung shares the loss, so the ladder cannot see it (B17). The threshold 100 is
measured, not derived: from $\gamma > 10$ the thin pieces of the gate's overlap and piercing pairs
($|k|d = 24$, tol $10^{-8}$) took the thin route for 13 % and 3 % more instructions and nothing at the
pair. A source below it keeps its closed forms and reports $10^{-15}\gamma\,\sigma$, which overstates its
loss by two decades (median; K13).

### 3.6 Rounding floor of a thin triangle

The moments scale with the areas of the two triangles, and a cross product of two nearly parallel edges
determines an area (and a normal) only to $\epsilon\,\kappa$, $\kappa = d^2/2A$ (`tri_check` returns
it; the self pair of a cap of height $10^{-6}d$ is off by $2\cdot10^{-11}$ at any order, 0.02–0.35 of
$\epsilon\kappa$ over caps, needles and slivers of $h = 10^{-4}$–$10^{-7}$). Every estimate of a pair,
a point set or a plane-wave set is therefore at least

$$ \varepsilon_\kappa = 4.4\cdot10^{-16}\,\max(\kappa_T, \kappa_{T'}) \tag{3.8} $$

(`cond_eps`; the families and the deferred far pairs carry $\kappa$, so no fill pays for it). A sliver of
height $h$ cannot meet a tolerance below $4.4\cdot10^{-16} d/h$ and reports status 5.

### 3.7 Composed blocks

The tested blocks $Z^{nL}$, $Z^K$, $Z^{nK}$ contain the edge sums $\sum_l B^{(l)}(\dots)$ (edges of $T$) and
$\sum_l D^{(l)}(\dots)$ (edges of $T'$), whose three terms cancel: by a factor 4–45 for ordinary shapes
(the circulation of a smooth field), by the aspect ratio $\kappa$ of a thin triangle (its two long edges
carry nearly opposite terms). The outer rules of the three edge integrals are independent, so their
errors add where their values cancel: with a cap of $\kappa = 3\cdot10^4$ as the source, every $D^{(l)}$
was within its estimate ($10^{-10}$) while the $K$ block was $6\cdot10^{-7}$ of $L$ off at tol $10^{-8}$
(B12). `tested_direct` therefore judges the blocks it delivers:

**Algorithm 3.3** (`tested_direct`).

1. Volume moments ($A$, $C$) at tol; edge moments ($B$, $D$) at tol, their ladders kept (`pm_edge_ladder`:
   the block $b$ of the last rung and the block $b_0$ of the rung before of a touching or near ladder; for
   a far edge the rule below, moved by the credit $w$ of its last rung (3.5): $b_0 \leftarrow b + w\,(b_0 - b)$;
   a pair in contact sums the $b_0$ of its pieces' ladders and keeps no ladder).
2. Compose the blocks; compose them again from the previous edge moments, all edges at once ($e_2$, the
   change of the block by (3.1) with the scale $10^{-3}\sum_{ij}|A_{ij}|\,|f_i|\,|f'_j|/d_m$ for $K$, $nK$) and
   one edge at a time (the amplification $\alpha = \max(1, \max_l e_{2,l}/\delta_l)$ of an edge's own change
   $\delta_l$).
3. `est` $= \max(e_1, e_2)$. If $e_2 > $ tol while the moments met it, take every ladder at least one
   rung further and then to $\max(0.3\,\text{tol}/\alpha,\ 10^{-16})$ (`pm_edge_more`; a pair in contact takes its pieces
   again at that tolerance, their rungs before summed through the pieces as $b_0$) and repeat step 2;
   status 5 if the block is still above tol. Continuing the ladders instead of restarting them at the
   tighter tolerance (1.1.0) gives errors against order 32 that are equal or smaller on every case of the
   stress corpus where the pass runs, with `est` on the honest side.

On the sphere fills no pair ends in status 5 (the tip fan of the fine almond kept its six in 1.1, §4.5); the
second pass is taken by ordinary pairs whose edge terms cancel 10–40× when the first rung sits at the
margin, which costs a common-edge pair 3 % and a common-vertex pair 2 % of its instructions and the
320-triangle sphere fill 0.1 %. Thin pairs now meet tol or say so; needles of aspect $10^5$ sharing their
short edge have a $K$ that is zero to rounding and is reported as unknown (`est` $\approx 1$). Pairs in
contact (B13) are judged the same way since 1.2: on 240 random T-junctions, vertex-on-face and piercing
pairs with thin shapes, 99 blocks above tol with status 0 in 1.1.0 became 0, the rest status 5; a
T-junction whose $K$ needs the edge blocks of a needle to $10^{-15}$ relative is beyond double precision
and says so (`est` 0.4 at tol $10^{-8}$). The reference for this class is the fixed order 32 at tol
$10^{-15}$: at the case tolerance the reference's own remainder rule (§3.5) is the larger error.

### 3.8 Status semantics

| status | meaning | values |
|---|---|---|
| 0 | `est ≤ tol` | returned |
| 1 | null pointer for a requested output | — |
| 2 | invalid argument: order, parts/ops mask, family or `nbf`, a count below 1, options (`fixed_order` outside −1..64), a non-unit direction, caller tables not tangential, $L$ or $nL$ at $k = 0$, `sym` with unequal lists or families or with $nL$, $nK$; $\|k\|\,d > 10^8$ | — |
| 3 | non-finite input, or a non-finite result (overflow of a lossy kernel far away) | — |
| 4 | degenerate triangle ($2A \le 10^{-12} d^2$, or vertices not distinct after snapping) | — |
| 5 | `est > tol` | best values and `est` returned |
| 6 | degenerate overlap polygon of coplanar overlapping triangles, or more contact points than `pm_max_contacts` (12; two triangles have six at most) | — |

Every status other than 0 leaves the thread's last error, `entry: text` of the table or `entry: reason` where the
check names one (`bad p or parts`, `null requested output`); `peakmom_get_last_error(buf, buflen)` returns its
length and copies at most `buflen` − 1 characters and a NUL. An entry over points, directions or pairs returns
the first status other than 0 and 5 among them, else 5, as `entry: n of m items: text`, n the items not at status
0 (the plane-wave entry counts chunks of 64 directions until B24); the stacked and grid entries also return each
pair's status.

## 4. Kernels changed in 1.1

### 4.1 Legendre moments of a strip (B1, B8)

`kernel_strip` (tex §3.5) needs $l_d(\kappa) = \int_0^1 P_d(2t-1)e^{i\kappa t}dt$, $d \le n_d \le 8$, for a strip
of 8 lanes with $\kappa = k r_z$ per lane; the padding lanes beyond the $n_s$ active ones carry the last
active $r_z$ and zero weight.

**Algorithm 4.1.**

1. $l_0, l_1$ in closed form; lanes with $|\kappa| < 1/2$ take the Taylor series (17 terms, Horner over the
   whole strip, merged by lane).
2. Lanes with $|\kappa| \ge 2n_d + 40$ are marked forward: they take
   $l_{d+1} = l_{d-1} + (2d+1)\frac{2i}{\kappa}\, l_d$ from $l_0, l_1$, stable while $d < |\kappa|/2$.
3. The others take Miller's backward recurrence from the degree $d_s = n_d + 8 + \lceil \tfrac12 \max|\kappa| \rceil$
   over the **active non-forward lanes**, three steps per turn of the roles. After each turn, and only when
   some active lane has $10^{-10} \le |\kappa| < 0.02$ (the only lanes whose unnormalized recurrence can
   grow that far within $d_s$ steps), a lane past $10^{100}$ is scaled down by $10^{-100}$ together with
   what it has stored.
4. Each lane is normalized by whichever of $l_0, l_1$ is larger in modulus.
5. Lanes with $|\kappa| < 10^{-10}$ take $l_0 = 1 + i\kappa/2$, $l_1 = i\kappa/6$, $l_d = 0$ for $d \ge 2$.

1.0.0 took $d_s$ from all eight lanes with the padding lanes at $r_z = 1$, i.e. $|\kappa| = |k|$: for
$|k| \gtrsim 100$ the start degree grew with the absolute wavenumber (results depended on the unit of length;
status 0 with `est` 0 at $|k|$ 100–250, `est` $10^{308}$ at 300–900, non-finite from $10^3$) and the kernel
$e^{ik}$ of a growing kernel ($\text{Im}\,k < 0$) overflowed in those lanes even though they weigh zero,
turning the estimate into NaN (B8). The forward branch bounds the cost at any $|\kappa|$ (a common edge at
$k\,d = 97$ agrees with order 32 to $10^{-10}$); the independent reference agrees at $k\,d = 60$ and 100 to
$10^{-10}$.

### 4.2 Exact triangle distance

**Algorithm 4.2** (`tri_dist`). With the two unit normals $n_a, n_b$ computed once and the signed heights
$h_a(i) = (a_i - b_1)\cdot n_b$ of the vertices of $A$ over the plane of $B$ (and $h_b$ conversely): (i) for each
vertex $a_i$ whose projection lies in $B$, the candidate $|h_a(i)|$, and conversely; (ii) the nine edge–edge
distances (`seg_seg_at`); (iii) for each edge $(i, j)$ of $A$ with $h_a(i)h_a(j) < 0$, distance 0 if the piercing
point $a_i + \frac{h_a(i)}{h_a(i) - h_a(j)}(a_j - a_i)$ lies in $B$, and conversely. The minimum
is the distance. It agrees with the 1.0.0 form (six vertex–triangle tests each taking the normal again and
falling back to the edge distances, six piercing tests, nine edge–edge distances) to $4\cdot10^{-16}$ on
200 000 random pairs of every kind, with fewer operations; every pair below the sphere gap of 4 diameters
is classified by it (Algorithm 2.2).

### 4.3 Far rule scatter

`pm_far_core.inc` accumulates the strips into the pairs per observation point: for each point `ia` of the
strip, its pair `pr = i0 + ip(a0 + ia)` and the weighted test shapes `cs = s(ip)·nw(1:m, iq)` are formed
once and `a(1:m, j, pr) += cs·h(ia, j)` runs over the source shapes `j` (likewise `c` with `cw` and the three
components of `g`). 1.0.0 scattered per (point, i, j) with the pair index recomputed inside; the new order
is bitwise identical and costs 4.5 % fewer instructions on a far pair (the scatter was 20 % of its profile).
With the ladder of §3.4 and the vector width of `peakmom_v4` the far pair went from 14.4 to 10.2 µs at
$k\,d$ 2.4, tol $10^{-6}$, and from 594 to 347 µs at $k\,d$ 24, tol $10^{-8}$ (Chapter 8).

### 4.4 Smaller changes

| change | where | effect |
|---|---|---|
| Miller rescale check only when a lane has $\|\kappa\| < 0.02$ (threshold $10^{150} \to 10^{100}$ so that the square of the normaliser stays finite) | `kernel_strip` | common-vertex pairs −4 % instructions |
| `sqrt` of the sum of squares instead of `norm2` (which scales against overflow at three times the cost) in the kernel and remainder strips | `pm_touch`, `pm_near` | −2 % |
| node multi-indices as a constant table used directly by `pm_shape_eval` (it rebuilt the table at every call, a tenth of the near path) | `pm_shapes` | near −7 % |
| unselected `merge` branches of the stable logarithm forms divided by `max(·, tiny)` | `pm_static` | no FPE in the masked branch (found by the trapping build) |
| `pm_sinh_rule` returns an empty rule for `hi ≤ lo` | `pm_quadrature` | a piece of zero length (slivers of $h = 10^{-9}$ in touching arrangements) no longer divides by zero (B9) |
| padding lanes repeat the last active distance | `pm_touch` | B8 |
| far pairs classified by the exact distance and all batched | `pm_classify`, `pm_tested_pair` | strips full, rule setup shared; per-pair overhead of a fill −27 % |

### 4.5 Features of the panelled levels of a touching pair (1.2)

A touching pair is integrated in Duffy coordinates about the shared simplex: the radial $t$ analytically
(the Legendre moments of §4.1), then up to three numerical levels — the outer $o$ along the opposite edge of
one triangle, the middle $\theta$ along the opposite edge of the other, the inner $v = t'/t$ — each a
panelled Gauss rule sinh-mapped about the closest approach of the face image $z_p(o, \theta, v)$ to the
origin (`add_face`). The 1.1 maps took that approach from the 3-D minimum over the patch (`closest_patch`,
`closest_sweep`). Two slivers of a tip fan sharing a vertex with their long edges 7° apart (the fine EMCC
almond, §7.3; `vertex/side-by-side` in the reference corpus) showed where that is wrong: their near set is
not a point but a ridge $v\theta \approx o$ through the $(\theta, v)$ patch, the 3-D minimum sits where the
ridge meets the boundary ray $\theta = 1$, while the $\theta$-integrand after the inner integration peaks where
the ridge crosses the far end $v = \ell$ of the inner rays (at $\theta \approx o$, with the width
$|z_p(\theta, \ell)| / (\ell\,|z_4|)$), and for small $o$ no kink is found and the level fell back to a
plain rule against a pole-like peak 0.04 wide. The middle level then converged at half a decade per two
orders and A reached $5\cdot10^{-10}$ only at order 32 with `est` $10^{-6}$ (status 5).

`face_rule` now chooses the map of every piece between the kinks from three candidates — the 3-D closest
approach, the least distance of the far end $v = \ell$ over $\theta$ (or over $o$ on a two-level face, with
$\ell = 1 - l_{col}\,o$) and the kinks themselves, each with its own width — taking the one whose width plus
distance from the piece is least (later candidates win ties). Measured on the almond pair with the other
levels at order 32: the middle level went from $9\cdot10^{-5}$ at order 8 and $3\cdot10^{-10}$ at 32 to
$9\cdot10^{-13}$ at order 8; the full ladder meets tol $10^{-6}$ and $10^{-8}$ on all six almond pairs
(errors $8\cdot10^{-12}$ at $10^{-8}$) and the fine almond fill has no pair left in status 5. The
features are computed for every face but only used when the level is near (`on`), so the benchmark classes
and the sphere fill are unchanged in instruction count; the full stress suite is unchanged in its silent and
error counts, with 14 more geometry pairs, the snap pair and the api pair meeting tol. The outer level of a
three-level face (`closest_sweep`) keeps the single centre: it converged at a decade per two orders on the
same pairs.

A second form of the ridge came out of the independent integrator once it could handle thin shapes (§6.2):
a cap folded onto itself about half of its base (common edge, $\kappa = 860$), whose edge from the apex runs
beside the other triangle's edge. There the ridge enters a piece of the two-level outer rule at one end
(a kink, where the closest point of the inner ray leaves $v = 0$) and leaves at the other (the far end
$v = 1$); with the map about either end the level stalled at $3\cdot10^{-6}$ of the block up to order 32
(status 5 with `est` $5\cdot10^{-6}$ — honest, but the independent value was $3.3\cdot10^{-6}$ away). A
piece whose nearest feature sits at one end and that has a feature reaching within a tenth of its length
from the other end is now halved, each half about its own end: the block converges to $10^{-13}$ at order
12 and the pair meets tol $10^{-6}$ to $10^{-10}$. On the full stress suite 42 more swap pairs and 8 more
geometry pairs meet tol; the instruction counts of the benchmark classes are back at the 1.1.0 level
(+0.5 % on the touching classes against the first 1.2 form, the candidate bookkeeping of the levels that
are near; a level that is not near or has a single feature takes the plain path).

## 5. Bug record

All found by the stress suite or the trapping build unless stated; each fix is one commit with a regression
test in a themed suite (§6.1), named here by its message (B11 and B12 share a commit: both change the
estimate plumbing of `pm_mom_pair`).

| id | severity | mechanism | symptom | fix | regression test |
|---|---|---|---|---|---|
| B1 | critical, silent | Miller start degree from the padding lanes ($\|\kappa\| = \|k\|$), no overflow guard | touching pairs lost scale invariance for $\|k\| \gtrsim 100$ (status 0 with `est` 0; `est` $10^{308}$; NaN) | a189ae4: Algorithm 4.1 | `self pair, vertices rotated, at \|k\| = 2.4e6 …`, `common-edge pair at \|k\| = 2.4e6 …`, `common-vertex pair at \|k\| = 2.4e6 …`, `self pair at \|k\| = 2.4e6 …` |
| B2 | high, silent | `pieces_pair` read the unrequested families into `est` (uninitialised stack) | `est`/status of split and overlapping pairs depended on the thread count and the batching | be69c51 | `piercing contact, A alone: estimate independent of the stack and within tol` |
| B3 | crash | `snap_pair` could map two vertices of a triangle onto one vertex of the other (needle with a sub-snap edge) | degenerate pair → out-of-bounds in `pm_touch_tri` (segfault in release) | b7fef5b: two-pass snap, degeneracy status | `needle with a sub-snap tip edge touching at the tip: evaluated, swap-symmetric` |
| B4 | high, silent | contact test with Gram-determinant barycentrics, which cancel as thinness² on slivers | a piercing of the base missed, split skipped, value 1700× wrong | 8ee3f3a: cross-product barycentrics (condition 1/area) | `sliver base piercing a face at the shared apex: both roles agree` |
| B5 | medium, silent | point entry on-plane test $\|w_0\| \le 10^{-13} d$ blind to coordinate rounding | $S'$ at the centroid of a $10^{-6}$ triangle at offset 3 returned the $\pm\tfrac12 N$ limit instead of the PV | 4e513fe: tolerance carries 64 ulp of the largest coordinate | `centroid of a 1e-6 triangle at a 3 m offset: principal value` |
| B6 | high, silent | remainder check compared the capped rule (40) with the rule six degrees from the uncapped model degree (also 40) | near pairs at $k\,d \gtrsim 30$: `est_rem` 0, value 10 % off at $k\,d$ 100 with status 0 | 558ae10: cap in `setup`, (3.6) | `under-resolved near pair not met` |
| B7 | note → B12 | the composed $\mathcal K$ of two needles sharing their short edge cancels at $O(h)$ | $\mathcal K$ carries the moments' error × $1/h$ while $\|\mathcal K\| \approx 10^{-7}\|\mathcal L\|$ ($h = 10^{-6}$) | the special case of B12: since 9d3179a reported as status 5 (`est` $\approx 1$); the harness measures $\mathcal K$ against $\max(\|\mathcal K\|, \|\mathcal L\|)$ | — |
| B8 | medium, silent | padding lanes at distance 1 evaluated $e^{ik}$ of a growing kernel (Im $k = -4\cdot10^5$) | overflow in zero-weight lanes made the estimate NaN: self `est` 0 (status 0), common edge `est` $10^{308}$ | 6443cf7 | `self pair, vertices rotated, at k = (2 − 0.4i) 1e6 …`, `common-edge pair at k = (2 − 0.4i) 1e6 …`, `common-vertex pair at k = (2 − 0.4i) 1e6: A, C and the estimate of the unit-size pair` |
| B9 | medium (status 3) | sinh rule divided by the length of an empty piece | slivers of $h = 10^{-9}$ in touching arrangements returned NaN | 45ea558 | `sliver of height 1e-9 sharing a vertex: evaluated in both roles, at its floor` |
| B10 | high, silent | relative change of $A$ judged at the scale of $C$ when $C$ is larger ($C/A \sim 1/d$) | not scale invariant; two nearly coincident caps reported `est` $4\cdot10^{-6}$ at tol $3\cdot10^{-5}$ with $A$ $10^{-4}$ off | 2fe4112: (3.1) | `near pair at 1e-3 of its size: A, C and the estimate of the unit-size pair` |
| B11 | medium, silent | the moments scale with areas known to $\epsilon\kappa$ from the vertices | self pair of a cap of height $10^{-6}d$: $2\cdot10^{-11}$ off, `est` $10^{-16}$ at tol $10^{-13}$ | 9d3179a: (3.8) | `self pair of a cap of height 1e-6: estimate at the rounding floor of its area`, `sliver of height 1e-9 sharing a vertex: evaluated in both roles, at its floor` |
| B12 | high, silent | the edge terms of the composed $K$, $nK$, $nL$ cancel by the aspect ratio of a thin triangle, with independent outer errors | cap of $\kappa = 3\cdot10^4$ as source: $K$ block $6\cdot10^{-7}$ of $L$ off at tol $10^{-8}$, `est` $8\cdot10^{-9}$ | 9d3179a: Algorithm 3.3 | `K of a near pair with a cap source: the composed block within 10 tol of L` |
| B13 | critical, silent | the composed blocks of a pair in contact sum the edge terms of its pieces, which cancel by the aspect ratio of a thin piece, and `pieces_pair` returned no rung before, so Algorithm 3.3 never judged them | needle ($\kappa = 4\cdot10^5$) with its vertex on the edge of a thin triangle: $K$ 120 % off at tol $10^{-6}$, `est` $1.7\cdot10^{-7}$, status 0; 99 of 240 random contact pairs with thin shapes above tol with status 0 | 1.2: the rungs before summed through the pieces, second pass takes the pieces again at $0.3\,\text{tol}/\alpha$ | `K of a T-junction with a needle source: the composed block within tol`; stress `contact/blocks` |
| B15 | low, silent | `pm_classify` and `edge_start` tested the far degree against 40 after a fixed order had replaced it | a fixed order 41–64 (accepted) sent far pairs and far edges to the near route, whose order stops at 32 and whose remainder rule follows tol: a small triangle facing an edge at gap/$d$ 0.26, $k\,d$ 2.4, $p = 2$ came out $A$ $1.8\cdot10^{-10}$, $B$ $1.1\cdot10^{-9}$ off at orders 41–64 against $1.7\cdot10^{-12}$ at 40 (found by the validation thread) | 1.3: a fixed order keeps the far class, its rule capped at 40 as the touching and near orders are at 32 | `far pair at fixed order 64: A, B, C, D of the rule of degree 40` |
| B14 | high, silent | the far ladder took the change between its first two rules, credited at the model rate $s$, as the error of the finer one, and a far edge its last change alone: below distance ratio 1 the rules of degree 28–32 of a needle or of a pair side-on to an edge agree far closer than their error | far pairs at gap/$d$ 0.26–0.4 returned status 0 with errors of 11–40 tol (needle above its copy, $C$ 35 tol at tol $10^{-10}$; small triangle facing an edge, $D$ 24 tol; `stress.py far`: 21 silent and 311 above tol of 7776; found by the research thread) | 1.3: below ratio 1 a guard rung, credit at the rate of a side-on pair, no credit onto the plateau of a thin pair, far edges on two changes (Algorithm 3.2) | `far pair, needle above its copy at gap/d 0.260: A, B, C and D within 10 tol of order 40` and its five siblings (V14); `stress.py far`; `far pairs on both sides of distance ratio 1 in one block equal single calls` (batch) |
| B17 | high, silent | the switch of a near source to exact ray moments and the floor judged the cancellation $10^{-15}\gamma$ of its shapes in the closed forms alone, which the subtracted series grows by $\sigma$ (3.7) and every rung shares | near pairs returned status 0 above tol: ten of Note 8's random near set at $\lvert k\rvert d$ 7.2 at 1.0–13.6 tol ($D$ or $B$, sources of $\gamma$ 107 to $7\cdot10^{10}$; found by the research thread), 16 of the 2160 runs of a sweep (60 random pairs, $\lvert k\rvert d$ 2.4–24, $p$ 1–3, tol $10^{-6}$–$10^{-12}$) at 1.1–15 tol | 1.3: $10^{-15}\gamma\,\sigma$ in the floor, the thin route also from $10^{-15}\gamma\,\sigma > \text{tol}/10$ at $\gamma > 100$ (§3.5): the ten within 0.14 tol; of the sweep's 16, 14 within 0.22 tol and 2 status 5; 31 runs at tol $10^{-9}$ and $10^{-12}$ go from status 0 to 5 with `est` 1.0–140 tol above the error, 29 of them within tol before (9 at a threshold of 10, which cost the gate's overlap and piercing pairs 13 % and 3 %) | `near pair, thin triangle by an edge, Note 8 case 0: A, B, C and D within tol of tol 1e-12` and its three siblings (V15) |
| B25 | high (status 5) | `pm_sinh_rule` stopped at its 432-point arrays without a sign, dropping the rest of a level (up to 16 pieces of 288 points) | overlaps lifted by $10^{-6}$–$10^{-9}$: status 5, $A$ 30–46 % off against `est` $1.6\cdot10^{-4}$–0.37; a near pair lifted $1.9\cdot10^{-5}$: $D$ 36 % off | 1.3: near levels in chunks of whole pieces (`line_rule`), thin rays and touching levels in arrays of their bound (1152, 2880 points) | `lifted_part`, `lifted_tilt`, `lifted_copy`, `near_cap` (extremes) |
| P1 | build | presets hard-coded Windows paths; non-PIC objects; `-static-libgfortran` into a `.so`; two `-Werror` false positives | no Linux build | d7dabd9 | `ctest` |
| P2 | build | loaders looked for `*.dll` only | Python/mex failed on Linux | d7dabd9 | `example_py` |
| P3 | perf | AVX-512 library slower than AVX2 on far pairs, loader prefers it | far 20.9 vs 16.4 µs (1240 vs 754 at $k\,d$ 24) | 862f22b: `-mprefer-vector-width=256` | `bench.py` |
| P4 | hygiene | stray artifacts in the tree | — | d7dabd9 | — |
| P5 | build | glibc hides `Dl_info` and `dladdr` unless `_GNU_SOURCE` precedes the first system header | the gateway did not compile on Linux with Octave, `make build` stopped | PR #5: guarded define at the top of the gateway | `example_octave` |
| P6 | build | `peakmom.py` installed under `share/peakmom`, so its `../lib` was `share/lib` | `import peakmom` from an install tree failed | PR #9: the package `peakmom` beside the libraries, the loader searching its own directory, its parent and `../lib` | `install_py` |
| P7 | build | gfortran 16 (Homebrew on macOS, MSYS2 UCRT64 on Windows) takes `bd` of `compose_l3` as maybe used uninitialised: it is zeroed and read only under `if (line)`, a guard the compiler does not follow | `pm_compose.f90` did not compile under `-Werror` | PR #14: `bd` zeroed for every source function, results bitwise equal | `make build` with gfortran 16 (CI) |
| P8 | build | `profile_sampler.c` (Windows-only body) and `-Wl,-z,nodelete` (ELF-only) applied on every non-Windows host | `-DPM_PROFILE=ON` stopped on an empty translation unit under `-Wpedantic -Werror`; `-z nodelete` is foreign to the macOS linker | I6: sampler on Windows only (profiling stays x86-64, `PM_PROFILE_MARCH`), `nodelete` off Windows and macOS | `-DPM_PROFILE=ON` links `profile_peakmom` on Linux; CI `macos` |

Reproducers of the stress findings are printed in its report as one-line Python calls.

## 6. Verification kit

### 6.1 Test suite and coverage

`ctest` runs, for every library the host runs, `accuracy_<library>` (27 reference pairs, tol $10^{-11}$, every
relative error below $10^{-9}$) and the themed suites, one test per check named `<theme>.<check>.<library>`
with the labels `<theme>` and `<library>`; then `c` and the tutorial programs (C and Fortran; C++, Python and Octave where found). A suite program
`test_<theme>.f90` hands its checks to the driver of `test_common.f90` (the shared triangles, `partner` of `vt` per pair
class, `check`, the failure count), which runs those named on its command line, each from the default options, so that no check
sees the options or the outputs of another; CMake registers every `case` label of its `select`, so a new
check is a new case. A case line holds labels of `[a-z0-9_]` on one line, `case ('a', 'b_2')`, and configure
fails on any other. 373 checks in 140 tests:

| suite | checks |
|---|---|
| `contract` | version, default options, the status and last error of every entry on each input error of §3.8 (the ranges, null outputs, non-finite and degenerate inputs, $\|k\|\,d$ above $10^8$), the batches over points, directions and pairs (counts, worst status, status 5 with its `est`, the `sym` rules), the truncation of the last error, `est` of `fixed_order` 8 and −1, a far pair at `fixed_order` 64 equal to 40 (B15), the rounding floor on trust, an under-resolved near pair (status 5), far pairs at gap/$d$ 0.26–0.30 at their first rung, five by $A$, $B$, $C$, $D$ and one by the RWG blocks, within 10 tol of order 40 (B14), four near pairs of a thin triangle by an edge of its partner (research Note 8) within tol of tol $10^{-12}$ at status 0 (B17) |
| `operators` | the four blocks of a far pair against direct integration, caller tables of order 1–3 against RWG, the near and far paths of one pair, $nL$ and $nK$ against order 32, the composed $K$ of a cap source and of a T-junction, identity terms under permutation |
| `batch` | bitwise: 1 and 4 threads, batched and single, blocks and stacked pairs, a far ladder shared by pairs on both sides of distance ratio 1 (the guard rung of Algorithm 3.2 alone, then the other pair joining), threaded points and plane waves; the symmetric fill within 10 tol of the full one |
| `geometry` | snapping, a vertex on an edge or on the face, coplanar and nearly coincident overlaps, crossing faces, piercings, a sub-snap needle, slivers and caps at their rounding floor, tip fans, folded caps |
| `scale` | the self pair (vertices rotated), a common-edge and a common-vertex pair at $\|k\|$ $2.4\cdot10^6$ and Im $k = -4\cdot10^5$ against the unit-size pair, a near pair at $10^{-3}$ of its size, the forward recurrence at $k\,d = 97$; under $x \to s(Rx + t)$, $k \to k/s$ ($s = 10^{-6}, 10^6$, $R$ a quarter turn about $(1, 2, 2)/3$, $k$ 2 and $2 - 0.4i$, tol $10^{-10}$) the moments at order 2 and the RWG blocks with $i_4$ of every pair class of `symmetry` ($A \sim s^3$, the rest $\sim s^2$), the point potentials ($S \sim s$, $S'$ invariant, $\nabla S$ turned by $R$) and the plane-wave moments ($s^2 e^{ik\,(Ru)\cdot t}$) |
| `points` | lossy decay far away, the principal value on the surface, status 0 within 10 tol |
| `symmetry` | per pair class against `vt` (self with rotated vertices, common edge, common vertex, a vertex on an edge or on the face, piercing, coplanar overlap, near, far) at $k$ 2 and $2 - 0.4i$, tol $10^{-10}$ ($10^{-8}$ for the piercing pair): $A$, $B$ and $D$ at orders 1–3 under the swap, $C(T,T') = -C(T',T)^\mathsf T$ for near and far; for the four family pairs $(a, b)$ of RWG and $\hat n\times$ RWG, with $\bar a = \hat n\times a$ and $s = \pm1$ for $a$ RWG or $\hat n\times$ RWG, $Z^L$, $Z^K$ and $i_4^K$ against the transposes of the swapped pair with $(b, a)$ ($i_4^K$ negated), $Z^{nK} = s\,Z^K(T',T;b,\bar a)^\mathsf T$, $i_4^{nK} = -s\,i_4^K(T',T;b,\bar a)^\mathsf T$ and, for $b = \hat n\times$ RWG, $Z^{nL} = s\,Z^L(T',T;b,\bar a)^\mathsf T$ (an RWG source keeps in $Z^{nL}$ the edge line charges that $Z^L$ of an $\hat n\times$ RWG source omits); within 10 times the larger of tol and the estimates, every block on a scale of at least $10^{-3}$ of $Z^L$ |
| `identity` | at $k = 0$ on the octahedron $\|x\|_1 = 1$, orders 1–3: $\sum S' = -1$ inside and 0 outside and Green's representation $\sum (\mathbf n\cdot\nabla u)S - uS' = u$ of a harmonic polynomial of the order, at points inside, outside, $10^{-3}$ from a face and near an edge; per face and node $\sum_{T'} C_{ij} = -\tfrac12\int N_i$, and at order 1 the representation of $\mathbf c\cdot x$ through $A$ and $C$; the static self pair of four shapes and `vt` against the closed forms of Arcioni, Bressan and Perregrini; the identity terms of the self pair and of its mirror against the RWG Gram matrix, $K$ and $nK$ zero; the plane-wave moments at $k = 0$ against the integrals of the shapes |
| `convergence` | per pair class against `vt` at $k = 2.4$, tol $10^{-10}$: $A$, $B$, $C$, $D$ of orders 1 and 2 contracted from orders 2 and 3 ($X_{p-1} = T X_p T^{\mathsf T}$, $T_{ij} = N^{p-1}_i(\mathbf x^p_j)$), as are $S$, $S'$, $\nabla S$ at five points and the plane-wave moments in three directions; per class at $k$ 2.4 and $2 \pm 4i$, tol $10^{-4}$–$10^{-10}$ met or reported against tol $10^{-12}$; the static limit of every class at $k = 0.01$, $\mathrm{Im}\,A/k \in [1 - (kD)^2/6,\ 1]\,w$ and $\mathrm{Re}\,A - A_0 \in [-k^2D/2,\ 0]\,w$ with $w = \int N_i \int N'_j/(4\pi)$, $D$ the largest vertex distance, and of the classes off the plane of `vt` at $k = 0.1$, $\mathrm{Im}\,C_{ij}/k^3$ against $\int N'_j\,\lvert T\rvert(\sum_l h_l + h_i)/(144\pi)$, $h_l = \mathbf n'\cdot(\mathbf p_l - \mathbf p'_1)$, within $(kD)^2/10$ of the same with $\lvert h\rvert$; $M(-\bar k) = \overline{M(k)}$ at $k = 2 \pm 20i$ for the moments at order 2 and the RWG blocks of every class (tol $10^{-4}$), the potentials and the plane-wave moments, to $10^{-13}$; caller tables of orders 2 and 3, 20 test and 13 source functions, on the self, common-edge, common-vertex, near and far pairs: $Z^L$ and $Z^K$ reciprocal under the swap, the RWG functions in three columns equal to the built-in blocks, within 10 tol |
| `extremes` | the cap, needle and sliver over a unit base at heights $10^{-3}$, $10^{-6}$ and $10^{-9}$ with a far, near, common-vertex and common-edge partner at $k = 2.4$, tol $10^{-8}$, in both roles, against $\int_T N_i S_j$ by the point route over a graded Duffy rule (within $10^{-9}$); the cap of $2A = 1.01\cdot10^{-12} d^2$ in a self and a far pair (status 5 at its rounding floor) and of $0.99\cdot10^{-12} d^2$ (status 4); the hexagram (six edge crossings, the most two triangles have, so `pm_max_contacts` = 12 never fills) and a copy at 0.1 the size inside it: $A$, $B$, $C$ with the source split at its centroid, mapped and summed, against the whole at tol $10^{-6}$–$10^{-10}$; the copy of `vt` $10^{-9}$ diam above and below it (the snap is $10^{-10}$): $A$, $B$, $D$ against the self pair and $C$ against $\mp M/2$, the jump of the double layer, at tol $10^{-6}$ and $10^{-8}$; the self pair at $\|k\|$ diam $10^6$ and $9.9\cdot10^7$ against $iM/(2k) + E/(2\pi k^2)$, $M_{ij} = \int N_iN_j$ and $E$ its boundary integral, within $10/(k\,\mathrm{diam})^2$ more; the unit equilateral triangle under a triangle whose projection overlaps it, lifted by $h$ (or by $h$, $0.3h$ and $0.6h$ at its vertices), $h = 10^{-6}$–$10^{-9}$, at tol $10^{-12}$: $A$ against the point potentials of the upper triangle integrated on rules graded towards its projected edges; within 10 tol at status 0 or 10 est at status 5; a copy of that triangle at 0.3 its size, turned by 0.7 rad and lifted by $10^{-9}$, at $k = 16$: $A$ within 10 tol of the coplanar copy at tol $10^{-6}$ and $10^{-8}$; a near pair $1.9\cdot10^{-5}$ diam apart whose projections cross, at $k = 0.897$: $D$ met at tol $10^{-6}$ against such a reference |

Outside the suite, on master: two triangles piercing each other at 0.1 rad or less report status 5 even at tol $10^{-4}$ (0.5–4 s per pair), and a coplanar copy moved in-plane by $10^{-2}$–$10^{-9}$ diam meets tol in 0.4–4.5 s against 0.1–0.6 ms for the self pair. At $\|k\|$ diam $10^4$ and $10^6$ (`vt` pairs, tol $10^{-8}$) every pair class reports status 5, the self pair with est $3\cdot10^{-5}$ and $3\cdot10^{-7}$; the plane-wave moments and the point potentials return status 0, the first wrong above $\|k\|$ diam $3.7\cdot10^3$ (B18, open), the second after 58 s for one point at $10^4$ (B19, open); $\|k\|$ diam above $10^8$ is rejected (status 2).

Output buffers whose check expects zeros (an identity term, $C$ of a coplanar pair, $S'$ on the surface) are
filled with ones first, and the two sides of an agreement check (scale, tables, paths, threads) with different
values, so an entry that does not write them fails. `make coverage` reports the line coverage of `kernel/src`
(`linecov.py`, gate 95 %); the uncovered lines are error paths, the Miller rescale (unreachable in double for
these rules). 1.0.0 measured 94.7 %, 1.1.0 97.5 %, 1.2.0 98.0 %.

### 6.2 Stress suite

`validation/stress.py` runs 17 checks (`contact` includes `contact/blocks` since 1.2); `--ref` adds the
18th, `reference`, the independent integrator. Truth is never the library itself at the same orders: the same pair in another frame (scale with
$k/s$, rotation, translation, vertex order), the swapped pair, fixed order 40, closed forms (Arcioni–Bressan–
Perregrini in 40-digit arithmetic), the jump relations of the potentials, dense product rules, and
`reference.py` (a numba integrator without singularity subtraction).

| check | what |
|---|---|
| similarity | blocks and moments scaled by $s \in [10^{-9}, 10^6]$ ($[10^{-6}, 10^3]$ quick; $k/s$), rotated, translated, $\|k\|$ absolute to $10^6$ |
| permutation | vertex permutations of $T$, $T'$: rows/columns, signs of the $\hat n\times$ blocks and $i_4$ |
| swap | $A(T,T') = A(T',T)^T$, $B(T,T') = D(T',T)^T$ per edge, $Z^L$, $Z^K$ symmetric |
| tables | caller tables reproduce the built-in families; a cubic tangential basis composed in Python from the moments |
| static | $k = 0$ self pairs against the closed forms, slivers included |
| ladder | tolerance sweep $10^{-2}$–$10^{-14}$: errors against the tightest answer, honesty of `est` |
| electrical | $k\,d$ from $10^{-4}$ to 200, real and lossy (Im $k$ = 0.05 Re $k$), on every class, against the swap and the scaled frame |
| geometry | slivers, caps, needles to $h = 10^{-11}$, size ratios $10^3$ |
| contact | T-junctions, vertices on faces, crossings, piercings, coplanar overlaps, nearly coincident copies |
| snap | a shared vertex displaced across the snap threshold: continuity |
| points | jump relations across the surface, the limit onto it, scale, far field |
| pw | plane-wave moments against a dense product rule and the exact $k = 0$ integrals |
| identity | $i_4$ against the exact RWG Gram matrix; $\mathcal K$ self blocks vanish |
| api | bitwise identity single/stacked/grid/sym/threads, status isolation, argument rejection, status 5 of a single call returned and the message of an error raised, four concurrent callers through each batched entry at a $k$ of their own (bitwise against one at a time) and through an input error of their own (each its own message), large batches |
| far | the first rung of the far ladder at gap/$d$ 0.20–1.00: a needle above and beside its copy, an equilateral triangle facing its mirror image, a small triangle facing an edge; $k\,d$ 0.3 and 2.4, tol $10^{-8}$ and $10^{-10}$; $A$, $B$, $C$, $D$ at $p$ 1 and 2 and the RWG blocks against order 40, the first family at its own scale and the others at least at $10^{-3}$ of it per diameter. Order 40 is within $4\cdot10^{-11}$ of the independent integrator except $B$ of the small triangle at gap/$d \le 0.3$ ($1.6\cdot10^{-10}$), where an over at tol $10^{-10}$ may be the reference's |
| fixed_order | −1 and positive orders against the ladder; `est = tol` (or a floor above it) on trust, −1 at an order |
| complex-k | Im $k$ of both signs to the overflow edge; status 3 beyond |
| reference (`--ref`) | random pairs of every class including caps, needles and slivers, $p = 1$–3, $k \in \{0, 2 - 0.4i, 10\}$, tol $10^{-6}, 10^{-10}$ against the independent integrator, run at two resolutions; a case whose two references differ by more than tol/10 is set aside and counted. In 1.1 thin shapes were left out: the integrator's polar inner scheme (signed sub-triangles about the projection of the field point) cancelled by the aspect ratio of the inner triangle (a cap of $\kappa = 3\cdot10^4$ left its $D$ 19× off), and its outer tanh-sinh rule about the shared vertex missed an edge grazing the face 9° away ($A$ $8\cdot10^{-5}$, $C$ 20 % off). 1.2 gave the integrator a tensor scheme for an inner triangle seen from more than a height and a half outside (Duffy about the sharpest vertex, sinh maps in both directions, the $t$ pieces split where the far edge passes closest; it agrees with the library's point potentials to $6\cdot10^{-13}$ on caps, needles and slivers, with the signed scheme to $10^{-15}$ where both apply), cuts its outer surface rule along the projection of the nearest edge of the other triangle (or fans it about the closest point) and splits its edge rules at the closest approaches of the other triangle's edges: the grazing pairs now agree between the two resolutions to $10^{-10}$ and with the library to $3\cdot10^{-11}$, and the moments of thin pairs to $10^{-11}$ at the scale of each family. Where the two disagreed on a common-edge cap pair, a quad rule over the library's own point potentials arbitrated for the integrator (§4.5) |

Report columns: cases; silent (status 0, error > 10 tol); over (status 0, error > tol); not met (status 5); errors
(status ≥ 2 other than the expected rejections); worst error/tol; worst error/`est`. Below the table the findings
list every status-0 case above tol (err/tol given, those above 10 tol tagged silent) and every error status, worst
first by check, each with its reproducer, then the 20 worst status-5 cases whose error exceeds 10 max(`est`, tol).
Tolerances of the checks follow the conditioning of the input where that is the limit (a height known to
$\epsilon|x|/h$ on a sliver, the cap-triangle conditioning of a scaled point check). Final report of 1.2.0:

| check | cases | silent (err > 10 tol, status 0) | over (err > tol, status 0) | not met (5) | errors (status ≥ 2) | worst err/tol | worst err/est |
|---|---|---|---|---|---|---|---|
| similarity | 2760 | 0 | 1 | 84 | 0 | 1.3 | 1.6e+02 |
| permutation | 4320 | 0 | 0 | 0 | 0 | 0.014 | 0.098 |
| swap | 480 | 0 | 0 | 41 | 0 | 0.66 | 3.2 |
| tables | 24 | 0 | 0 | 0 | 0 | 0.0068 | 0.18 |
| static | 42 | 0 | 0 | 9 | 0 | 0.017 | 0.21 |
| ladder | 1680 | 0 | 20 | 449 | 0 | 8.1 | 8.3 |
| electrical | 540 | 0 | 0 | 161 | 0 | 0.23 | 2.6 |
| geometry | 252 | 0 | 0 | 70 | 0 | 0.15 | 3.4 |
| contact | 666 | 0 | 0 | 82 | 0 | 0.25 | 2.6e+06 |
| snap | 104 | 0 | 0 | 0 | 0 | 0.021 | 2.6e+05 |
| points | 1152 | 0 | 1 | 96 | 0 | 1.3 | 6.7e+10 |
| pw | 124 | 0 | 0 | 16 | 0 | 0.012 | 0.012 |
| identity | 45 | 0 | 0 | 0 | 0 | 0.12 | 0 |
| api | 48 | 0 | 0 | 0 | 0 | 0.0035 | 0.037 |
| fixed_order | 135 | 0 | 3 | 0 | 0 | 6.5 | 6.5e+02 |
| complex-k | 99 | 0 | 0 | 36 | 0 | 0.045 | 0.98 |
| reference | 321 | 0 | 0 | 32 | 0 | 0.7 | 3.4 |

(`make all` library, seed 0; at 1.2.0 the 16 checks took 7 min, the reference check 99 min on a loaded box with 39 of its
360 cases set aside because the two resolutions of the integrator disagreed beyond tol/10 (a common-edge pair at
$k = 0$ whose references differ by $4.7\cdot10^{-11}$ at tol $10^{-10}$, say); 1.1.0 ran 270 cases without thin
shapes, 45 set aside.) Reading the table: no silent failure and no error status anywhere; the "over" cases are
status 0 with an error between tol and 10 tol. `ladder`, 20 of 1680: 14 common-edge and common-vertex pairs at tol
$10^{-2}$ (1.0–4.8 tol) and one common-vertex pair at $k\,d$ 12, tol $10^{-10}$ (2.1 tol); the worst, 8.1 tol in
$C$, a near pair at gap $0.116\,d$, $k\,d$ 12, $p = 2$, tol $10^{-8}$, whose two references (the tol-$10^{-14}$
ladder and order 40) differ by 8.2 tol, so the reference is the limit there (against order 40 its $B$ is at 3.2
tol, its $C$ at 0.65), with its $p = 1$ companion at 1.02 tol; three of one far pair at gap $0.58\,d$ against
order 40 ($D$ 3.2 tol at $k\,d$ 0.3, tol $10^{-10}$; $C$ 1.7 and 1.1 tol at $k\,d$ 2.4 and $1 - 0.5i$, $p = 2$,
tol $10^{-8}$), of the family of B14. `fixed_order`: the a-priori mode, outside the contract, at 6.5 and 1.7 tol,
and the far pair at gap $76\,d$ at order 64 with an error of 13 (B15, fixed after 1.2.0 in 4b3b8c3; the orders
from 32 are now judged at $10^{-6}$, which reports it as silent). `similarity` and `points`: one case each at 1.3
tol; "not met" counts the honest status 5: the tolerance sweep at $10^{-13}$–$10^{-14}$, the thin shapes below
their floor (3.8), the needle pairs of §3.7 and, in the reference check, 32 cases whose status-0 companions have a
true error of at most 0.7 tol. Against 1.1.0 the status-5 lists of swap (83 → 41) and geometry (92 → 70) shrank
with §4.5 and those of snap and api emptied, with no new case above tol anywhere. The large worst error/`est`
ratios of snap and contact belong to continuity checks (a vertex displaced across the snap threshold, a copy
shifted by $\epsilon$) whose "error" is the expected $\delta\log\delta$ change of the moments, not an integration
error; those of geometry and points are status-0 cases at the rounding floor (both numbers below $10^{-12}$), the
known optimism of an estimate that measures rounding. The 1.0.0 library on the same suite: 12 silent failures in
swap and 2 in static (B11, B12), the overflow and scale-invariance failures of B1 and B8 (status 3 and `est`
$10^{308}$), and the crash of B3; 1.1.0 on the 1.2 suite: 4 silent failures of `contact/blocks` in quick mode
(B13).

### 6.3 Memory, threads, floating point

These builds live outside the tree; the recipes:

| check | recipe | result 1.1.0 |
|---|---|---|
| bounds, uninitialised | `cmake --preset debug` (`-fcheck=all`), with `-finit-real=snan` added to `PM_FFLAGS` by hand, run `ctest` and `stress.py --quick` | clean |
| ASan + UBSan | copy of `kernel/` built with `-O1 -g -fsanitize=address,undefined` on Fortran and C, `LD_PRELOAD` of libasan for the Python driver | tests and quick stress clean |
| valgrind | `make memcheck` (the SSE2 library: valgrind does not decode the VEX `vmovq` of the AVX2 build); `--track-origins=yes` by hand when it reports | 0 errors (1.2: caught the unset ladder count of §2.4 that the Fortran tests and `-finit-real=snan` could not, an integer) |
| TSan | `-fsanitize=thread` on `pm_runtime.c` and the Fortran, the themed suites and a driver with 3 caller threads × pools of 4 on 240 mixed pairs | no races; results bitwise equal to one thread |
| FPE trapping | in a copy, `pm_fpenv_enter` unmasks invalid and divide-by-zero (MXCSR 0x1D00, x87 control word 0x037A); a `SIGFPE` handler prints the backtrace; run tests and quick stress | found B8 and the masked `merge` branches of `pm_static`; the rest are deliberate overflow tests |
| determinism | `stress.py --only api`: single vs stacked vs grid vs sym vs 1/2 threads bitwise | identical |

### 6.4 Profiling

Instruction counts are load-independent on a shared box. `make bench-instr` (`validation/instr.py`, driver
`validation/instr.c`) counts them with callgrind on the SSE2 library: per class the difference between 40 and 20
identical `L|nK` pairs over 20 (4 and 2 for the piercing and overlap classes), so that the fixed cost of a call
drops out, the same per point for the potentials at a point $0.1\,d$ above the centroid and per direction for the
plane-wave moments, and a sphere fill of 320 triangles minus a one-pair call; the runs go in parallel, one per
CPU, the longest first. The counts per pair are a regression gate: `instr.py --compare
validation/data/instr.json` takes the pairs and level of that tracked baseline, refuses another library, prints baseline, now
and change per case and the cases with status 5, and exits 1 when a count rises by more than `--tol` (0.5 %) or a
case is added or removed, and 2 when a count falls by more than `--tol` (baseline stale). The tracked file
therefore never drifts: the pull request whose change moves a count, whichever thread owns it, saves the baseline
again with `--save` in the same commit. A kernel with the touching cut-off `touch_c` lowered from 4.6 to 4.0 fails
it with exit 1: at tol $10^{-8}$ ten touching, split and near cases rise by 5.3 % (piercing, $k\,d$ 2.4) to 73.5 %
(vertex, $k\,d$ 2.4), and near at $k\,d$ 24, contact at 2.4, piercing at 24 and overlap at 2.4 fall by 32, 24,
13.5 and 0.9 %; one with `max_sinh_step` lowered from 2.5 to 1.5 in `pm_point` fails it on the point class alone
(+87 % at $k\,d$ 2.4, tol $10^{-8}$), which no pair class sees. CI (the `gate` job on Ubuntu 24.04) calls the gate
directly, `python3 kernel/validation/instr.py --compare kernel/validation/data/instr.json`, since
`make bench-instr` pipes through `tee` without `pipefail`; it needs valgrind, a C compiler, numpy and scipy
(`sphere.py` imports scipy). The counts belong to the gfortran 13.3 and glibc 2.39 toolchain of ubuntu-24.04 and
to the SSE2 library; a new toolchain saves the baseline again. For a profile by routine build the SSE2 library
with `-g` into a scratch directory and run `valgrind --tool=callgrind --dump-instr=yes` on the same driver, then
`callgrind_annotate --inclusive=yes`. The 1.1.0 profile (one thread, `A` and `G`, tol $10^{-6}$):

| case | where the instructions go |
|---|---|
| far pair, $k\,d$ 2.4 | `far_core3`: `pm_eik` 18 %, strips 45 %, scatter 20 % (was 20 % before §4.3; now a few %) |
| common vertex | `kernel_strip` 75 % |
| near pair | potentials 37 %, static closed forms 30 % |
| sphere fill, 320 triangles | far 45 %, touching 37 %, classification and families < 10 %; 8.36 G → 4.82 G instructions over the series |

`reports/instr.md` of the two releases and the tracked baseline (thousand instructions per pair; columns $k\,d$ 2.4 at tol $10^{-6}$,
2.4 at $10^{-8}$, 24 at $10^{-8}$; the fill is `L|nK` at tol $10^{-6}$):

| case | 1.1.0 | 1.2.0 | master (`data/instr.json`) |
|---|---|---|---|
| self | 119.2 / 125.7 / 197.9 | 118.5 / 125.0 / 197.1 | 118.3 / 124.8 / 196.7 |
| common edge | 1492.1 / 1700.9 / 6705.8 | 1487.8 / 1697.5 / 6707.2 | 1484.9 / 1694.1 / 6691.5 |
| common vertex | 2393.0 / 3113.2 / 31328.8 | 2393.3 / 3117.2 / 31364.5 | 2402.3 / 3133.1 / 31494.7 |
| near | 10849.8 / 17005.9 / 414437.2 | 10840.9 / 16997.0 / 414429.2 | 10757.3 / 16819.6 / 406116.7 |
| far | 214.3 / 382.9 / 9530.6 | 214.3 / 382.9 / 9530.6 | 140.5 / 212.0 / 9334.0 |
| contact, a vertex on an edge | — | 10266.3 / 13752.9 / 46892.8 | 10270.2 / 13845.9 / 47375.1 |
| piercing | — | 373041.6 / 558700.1 / 614258.7 | 373185.5 / 561556.6 / 620816.5 |
| overlapping coplanar | — | 582628.7 / 666162.0 / 1622880.6 | 580623.3 / 663665.3 / 1605318.1 |
| point potentials, per point | — | 663.0 / 523.8 / 10361.2 | 658.3 / 519.8 / 10253.5 |
| plane-wave moments, per direction | — | 8.6 / 10.3 / 37.7 | 8.2 / 9.9 / 36.1 |
| sphere fill, per pair | 182.9 | 182.8 | 172.3 |

The 1.2 changes are neutral to the instruction count within 0.1 % except where they do work that 1.1.0 did
not: the per-piece features of §4.5 cost 0.1 % on the common-vertex class at $k\,d$ 24 (the fast path of
`face_rule` keeps the single-feature levels at the 1.1.0 count), and the continued ladders save 0.3–0.6 % on
the touching classes at $k\,d$ 2.4. The pairs split into pieces (`pieces_pair`) are the dearest: a piercing
pair costs 34 near pairs and an overlapping one 54 at $k\,d$ 2.4, tol $10^{-6}$. Each new class meets its
estimate against tol $10^{-12}$ (the piercing pair against fixed order 40, which agrees with order 32 to
$7\cdot10^{-11}$); the piercing pair at $k\,d$ 24 reports status 5 at tol $10^{-6}$ and $10^{-8}$ with errors 40
and 64 times below its estimate. The point potentials at $k\,d$ 2.4 cost 27 % more at tol $10^{-6}$ than at
$10^{-8}$ for the same result: the ladder starts at 6 Gauss points against 8, the change from 6 to 8 is
$1.9\cdot10^{-6}$, and both stop at 10.

## 7. Validation against benchmarks

### 7.1 PEC sphere against the Mie series

`validation/sphere.py` (icosphere levels 2 and 3: 480 and 1920 RWG unknowns; ka 1 and the lowest TM and TE
interior resonances of the sphere, 2.744 ($(x j_1(x))' = 0$) and 4.493 ($j_1(x) = 0$); tol $10^{-6}$;
`peakmom_v4`; at 3db9a38):

| level | N | ka | form | RMS dB | L2 far field | L2 current | cond1 | \|Z-Z^T\|/\|Z\| | NOT_MET |
|---|---|---|---|---|---|---|---|---|---|
| 2 | 480 | 1 | EFIE | 0.209 | 2.22e-02 | 3.37e-02 | 6.5e+02 | 8.2e-12 | 0 |
| 2 | 480 | 1 | MFIE | 0.221 | 2.26e-02 | 3.39e-02 | 1.4e+01 | 8.2e-12 | 0 |
| 2 | 480 | 1 | CFIE | 0.211 | 2.23e-02 | 3.35e-02 | 8.1e+01 | 8.2e-12 | 0 |
| 2 | 480 | 2.744 | EFIE | 0.276 | 3.44e-02 | 1.14e-01 | 5.0e+02 | 9.4e-12 | 0 |
| 2 | 480 | 2.744 | MFIE | 0.582 | 7.60e-02 | 1.22e-01 | 1.5e+02 | 9.4e-12 | 0 |
| 2 | 480 | 2.744 | CFIE | 0.334 | 4.09e-02 | 1.14e-01 | 4.0e+01 | 9.4e-12 | 0 |
| 2 | 480 | 4.493 | EFIE | 0.375 | 4.65e-02 | 1.84e-01 | 2.5e+02 | 1.6e-11 | 0 |
| 2 | 480 | 4.493 | MFIE | 0.713 | 1.02e-01 | 1.91e-01 | 1.4e+02 | 1.6e-11 | 0 |
| 2 | 480 | 4.493 | CFIE | 0.540 | 6.51e-02 | 1.84e-01 | 3.6e+01 | 1.6e-11 | 0 |
| 3 | 1920 | 1 | EFIE | 0.052 | 5.55e-03 | 1.61e-02 | 2.6e+03 | 3.2e-11 | 0 |
| 3 | 1920 | 1 | MFIE | 0.055 | 5.64e-03 | 1.60e-02 | 1.5e+01 | 3.2e-11 | 0 |
| 3 | 1920 | 1 | CFIE | 0.052 | 5.58e-03 | 1.60e-02 | 2.1e+02 | 3.2e-11 | 0 |
| 3 | 1920 | 2.744 | EFIE | 0.068 | 8.57e-03 | 5.53e-02 | 3.2e+03 | 1.6e-11 | 0 |
| 3 | 1920 | 2.744 | MFIE | 0.346 | 4.50e-02 | 6.04e-02 | 6.3e+02 | 1.6e-11 | 0 |
| 3 | 1920 | 2.744 | CFIE | 0.085 | 1.02e-02 | 5.52e-02 | 9.0e+01 | 1.6e-11 | 0 |
| 3 | 1920 | 4.493 | EFIE | 0.091 | 1.13e-02 | 8.83e-02 | 1.3e+03 | 2.3e-11 | 0 |
| 3 | 1920 | 4.493 | MFIE | 0.187 | 2.63e-02 | 8.90e-02 | 5.1e+02 | 2.3e-11 | 0 |
| 3 | 1920 | 4.493 | CFIE | 0.137 | 1.60e-02 | 8.81e-02 | 7.2e+01 | 2.3e-11 | 0 |

The $L^2$ far-field error falls 3.9–4.1× per level (second order in $h$) for every formulation and ka but the
MFIE at ka 2.744 (1.7×), and the $L^2$ current error 2.0–2.2× (first order, the RWG interpolation). At ka 2.744 the
MFIE degrades: 0.35 dB RMS at level 3 against 0.07 (EFIE) and 0.09 (CFIE), condition number $6.3\cdot10^2$
against 15 at ka 1. The EFIE condition number grows as $h^{-2}$ ($6.5\cdot10^2$ → $2.6\cdot10^3$ at ka 1), the
CFIE's stays at 36–210 throughout. $Z^L$ filled without `sym` is symmetric to $3\cdot10^{-11}$, and no pair
reports status 5.

### 7.2 Dielectric sphere, PMCHWT

`validation/dielectric_sphere.py` ($\epsilon_r = 4$, ka 1 and 2, levels 2 and 3, tol $10^{-6}$; `peakmom_v4`; N
counts the RWG functions, the unknowns are $2N$; at 3db9a38):

| level | N | ka | k2 a | RMS dB | L2 far field | cond1 | \|Z-Z^T\|/\|Z\| | NOT_MET |
|---|---|---|---|---|---|---|---|---|
| 2 | 480 | 1 | 2 | 0.324 | 3.65e-02 | 8.4e+02 | 6.8e-08 | 0 |
| 2 | 480 | 2 | 4 | 0.578 | 8.13e-02 | 3.8e+02 | 5.4e-08 | 0 |
| 3 | 1920 | 1 | 2 | 0.081 | 9.28e-03 | 3.0e+03 | 1.3e-07 | 0 |
| 3 | 1920 | 2 | 4 | 0.151 | 2.16e-02 | 9.9e+02 | 6.8e-08 | 0 |

The far-field error falls 3.8–3.9× per level and grows with $k_2 a$, the mesh resolving the interior wavelength,
half the exterior one. The asymmetry, the larger of the $L$ and $K$ blocks', is at most 0.13 tol, and no pair
reports status 5.

### 7.3 EMCC almond and ogive

`validation/emcc.py` meshes the NASA almond (length 9.936 in, 1.19 GHz) and the EMCC ogive (10 in, half
angle 22.62°, 1.18 GHz) parametrically (`almond_section`, `ogive_section`: the exact generating curves of
Woo et al., IEEE AP Magazine 35(1), 1993), rings of `npsi` points at axial stations whose spacing follows the
ring segment length between `hmin` and `h`, fans at the two ends, so that the tips carry slivers (minimum
angles of a few degrees); `--uniform` spaces the stations uniformly and makes the tip triangles needles. It
fills $Z^L$ and $Z^{nK}$ once per mesh (RWG, `tested_blocks` with `L|nK` in blocks of 64 rows, no `sym`) and solves EFIE, MFIE and
CFIE $= \tfrac12(Z^L + \eta Z^{nK\pm})$ for the monostatic RCS at 181 azimuths in the plane $z = 0$, HH and
VV. Results at a5d60ca (tol $10^{-6}$, `make validate` defaults $h = \lambda/8$ and $\lambda/16$):

| target | mesh (h/lambda, hmin/lambda or uniform) | triangles | N | min angle deg | NOT_MET | form | cond1 | pol | RCS dBsm at 0, 30, 60, 90, 120, 150, 180 deg | RMS dB vs CFIE |
|---|---|---|---|---|---|---|---|---|---|---|
| almond | 0.125, 0.02 | 400 | 600 | 5.5 | 0 | CFIE | 4.6e+03 | HH | -27.8, -20.5, -21.6, -15.9, -16.3, -19.3, -28.8 | 0.00 |
| almond | 0.125, 0.02 | 400 | 600 | 5.5 | 0 | CFIE | 4.6e+03 | VV | -39.0, -40.5, -31.8, -22.7, -31.7, -40.3, -38.9 | 0.00 |
| almond | 0.125, 0.02 | 400 | 600 | 5.5 | 0 | EFIE | 5.3e+05 | HH | -27.6, -20.3, -21.2, -16.0, -16.0, -19.0, -28.9 | 0.37 |
| almond | 0.125, 0.02 | 400 | 600 | 5.5 | 0 | EFIE | 5.3e+05 | VV | -38.9, -40.4, -31.8, -22.6, -31.7, -40.3, -38.9 | 0.12 |
| almond | 0.125, 0.02 | 400 | 600 | 5.5 | 0 | MFIE | 5.0e+03 | HH | -27.5, -20.3, -22.3, -15.6, -16.9, -19.2, -28.9 | 1.37 |
| almond | 0.125, 0.02 | 400 | 600 | 5.5 | 0 | MFIE | 5.0e+03 | VV | -38.8, -40.4, -31.7, -22.6, -31.6, -40.3, -38.8 | 0.14 |
| almond | 0.0625, 0.02 | 1360 | 2040 | 2.7 | 0 | CFIE | 4.9e+03 | HH | -27.2, -20.3, -21.1, -16.1, -16.0, -19.0, -28.3 | 0.00 |
| almond | 0.0625, 0.02 | 1360 | 2040 | 2.7 | 0 | CFIE | 4.9e+03 | VV | -38.4, -39.8, -31.9, -22.6, -31.8, -39.6, -38.4 | 0.00 |
| almond | 0.0625, 0.02 | 1360 | 2040 | 2.7 | 0 | EFIE | 1.1e+06 | HH | -27.1, -20.3, -21.0, -16.1, -15.9, -19.0, -28.3 | 0.08 |
| almond | 0.0625, 0.02 | 1360 | 2040 | 2.7 | 0 | EFIE | 1.1e+06 | VV | -38.4, -39.8, -31.9, -22.6, -31.8, -39.6, -38.4 | 0.03 |
| almond | 0.0625, 0.02 | 1360 | 2040 | 2.7 | 0 | MFIE | 6.2e+03 | HH | -27.1, -20.2, -21.4, -16.1, -16.2, -19.0, -28.3 | 0.46 |
| almond | 0.0625, 0.02 | 1360 | 2040 | 2.7 | 0 | MFIE | 6.2e+03 | VV | -38.4, -39.8, -31.9, -22.6, -31.7, -39.6, -38.3 | 0.04 |
| ogive | 0.125, 0.02 | 352 | 528 | 15.5 | 0 | CFIE | 8.5e+02 | HH | -43.9, -20.3, -18.5, -12.6, -18.5, -20.4, -44.0 | 0.00 |
| ogive | 0.125, 0.02 | 352 | 528 | 15.5 | 0 | CFIE | 8.5e+02 | VV | -43.9, -56.6, -25.3, -18.8, -25.3, -56.6, -44.0 | 0.00 |
| ogive | 0.125, 0.02 | 352 | 528 | 15.5 | 0 | EFIE | 5.3e+04 | HH | -43.7, -20.0, -18.0, -12.6, -18.0, -20.0, -43.7 | 0.34 |
| ogive | 0.125, 0.02 | 352 | 528 | 15.5 | 0 | EFIE | 5.3e+04 | VV | -43.7, -55.5, -25.1, -18.7, -25.1, -55.7, -43.7 | 0.32 |
| ogive | 0.125, 0.02 | 352 | 528 | 15.5 | 0 | MFIE | 1.8e+03 | HH | -43.7, -20.7, -17.9, -12.6, -17.9, -20.7, -43.7 | 0.77 |
| ogive | 0.125, 0.02 | 352 | 528 | 15.5 | 0 | MFIE | 1.8e+03 | VV | -43.7, -55.2, -25.3, -18.9, -25.3, -55.1, -43.7 | 0.36 |
| ogive | 0.0625, 0.02 | 616 | 924 | 11.5 | 0 | CFIE | 8.9e+02 | HH | -43.3, -20.2, -18.5, -12.5, -18.5, -20.2, -43.3 | 0.00 |
| ogive | 0.0625, 0.02 | 616 | 924 | 11.5 | 0 | CFIE | 8.9e+02 | VV | -43.3, -56.1, -24.9, -18.3, -24.9, -56.1, -43.3 | 0.00 |
| ogive | 0.0625, 0.02 | 616 | 924 | 11.5 | 0 | EFIE | 5.6e+04 | HH | -43.2, -20.0, -18.2, -12.6, -18.2, -20.0, -43.2 | 0.18 |
| ogive | 0.0625, 0.02 | 616 | 924 | 11.5 | 0 | EFIE | 5.6e+04 | VV | -43.2, -55.5, -24.8, -18.3, -24.8, -55.6, -43.2 | 0.17 |
| ogive | 0.0625, 0.02 | 616 | 924 | 11.5 | 0 | MFIE | 1.5e+03 | HH | -43.2, -20.3, -18.2, -12.6, -18.2, -20.3, -43.2 | 0.46 |
| ogive | 0.0625, 0.02 | 616 | 924 | 11.5 | 0 | MFIE | 1.5e+03 | VV | -43.2, -55.3, -24.9, -18.4, -24.9, -55.2, -43.2 | 0.20 |

Readings: EFIE and CFIE agree to ≤ 0.1 dB RMS on the finer almond mesh and ≤ 0.2 dB on the finer ogive mesh, MFIE to ≤ 0.5 dB (the MFIE needs the
finer mesh, as on the sphere); the uniform, needle-tipped meshes (`--uniform`: almond 160 and 640 triangles, minimum
angles 7.8° and 3.5°; ogive 112 and 330, 14.5° and 11.4°) give the same curves within their coarser discretization (≤ 0.4 dB at 0° and 90°, ≤ 1 dB
elsewhere against the 1360-triangle mesh) with no pair not met; the almond's HH/VV levels at 0° and 90° and
the ogive's −43 dBsm nose-on return follow the published measured curves (the almond nose-on HH ≈ −27 dBsm,
broadside ≈ −16; ogive nose ≈ −43, broadside ≈ −13).
No pair reports status 5. In 1.1.0 six common-vertex pairs of the tip fan of the fine almond (minimum
angle 2.7°) did in the $nK$ fill: their composed $K$ block (§3.7) was certified only to `est`
$9\cdot10^{-6}$–$6\cdot10^{-5}$ of itself with the edge ladders at order 32, while the true error was
$\le 4.4\cdot10^{-7}$ of the block and $\le 6\cdot10^{-9}$ of $L$; the per-piece features of §4.5 take
these pairs to tol at order 8–16.

To overlay digitized measurements, drop `kernel/validation/data/<target>_<pol>.csv` (two columns: azimuth
in degrees, dBsm; `target` ∈ `almond`, `ogive`, `pol` ∈ `HH`, `VV`): the table then reports the RMS
difference per formulation and mesh, and the CSV curves in `reports/` can be plotted against them.

## 8. Performance

Microseconds per pair, one thread, `L|nK` half-RWG pairs of diameter 1.2 (`bench.py`: 400 identical pairs, best
of `--repeat` calls in two runs, icosphere levels 3 and 4); `peakmom_v4` at 52ec4f7 on a 4-vCPU Intel Xeon at 2.10 GHz with AVX-512, gfortran
13.3, Linux; the two runs differ by up to 15 % per case, the self pair by up to 80 %.

| class, µs per pair, point or direction | $k\,d$ 2.4, tol $10^{-6}$ | $k\,d$ 2.4, tol $10^{-8}$ | $k\,d$ 24, tol $10^{-8}$ |
|---|---|---|---|
| self | 9.3 | 10.1 | 13.8 |
| common edge | 107 | 127 | 441 |
| common vertex | 168 | 225 | 1980 |
| contact | 686 | 916 | 3020 |
| piercing | 24600 | 37800 | 41100 |
| coplanar overlap | 37000 | 43500 | 106000 |
| near (gap 0.1 d) | 839 | 1290 | 26600 |
| far (3 d) | 7.7 | 9.9 | 350 |
| point potential | 72.9 | 55.3 | 1070 |
| plane-wave moments | 0.53 | 0.61 | 2.11 |

| sphere, ka 4.5, tol $10^{-6}$, µs per pair | 1280 triangles, 1 / 4 threads | 5120 triangles, 1 / 4 threads |
|---|---|---|
| `L`, `sym` | 1.41 / 0.380 | 1.10 / 0.255 |
| `L` | 2.33 / 0.753 | 1.49 / 0.383 |
| `L\|nK` | 4.97 / 1.33 | 3.06 / 0.792 |

Instruction counts per class (§6.4) are the load-independent record; the table below gives the effect of each
change.

| change | effect | commit |
|---|---|---|
| far ladder starts at the model rule (Algorithm 3.2), model recalibrated | far pairs −17 % instructions, −20 % time ($k\,d$ 2.4) to −56 % ($k\,d$ 24); sphere fill −18 % instructions; 13–18 % fewer rule points on 2850 pairs | dd47725, 90c2836 |
| far scatter per observation point (§4.3) | far pairs −4.5 % instructions | 5fe2119 |
| every far pair batched, exact distance in the classifier | per-pair overhead of a fill −27 % | 20572c1 |
| `tri_dist` with shared normals (Algorithm 4.2); tile copies, `contiguous` job arrays | with the above, the fixed cost of a pair of a fill 19k → 11k instructions | e2a4f14, 669b9ad |
| node table, plain `sqrt`, Miller guard | near −7 %, strips −2 %, touching −4 % | 3365873, 9434861, 1f3c04f |
| `-mprefer-vector-width=256` for `peakmom_v4` | far 16.5 → 13.3 µs on the 2-vCPU AVX-512 host of 1.1, now ≤ v3 | 862f22b |
| `pm_eik`: the largest distance by a vectorised loop instead of `maxval(abs(r))` | far −1.5 to −2.1 %, near −0.8 to −2.0 %, sphere fill −1.0 % instructions; far −4 to −8 %, fills −3 to −6 % time; results bitwise equal | 6477f31 |
| far ladder (Algorithm 3.2, B14): from ratio 1 the start of an a-priori bound and the span credit, thin pairs aside; below it the guard rung | far pairs −33 / −44 / 0 % instructions, −26 / −39 / +1 % time; sphere fill −4.8 % instructions (320 triangles), −26 to −28 % and −21 to −25 % time (1280 triangles, one thread and all threads of a ≥ 3-CPU host); the guard rungs of far edges: vertex +0.6–0.8 %, contact +0.3–1.3 %, piercing +0.3–1.6 % instructions | 53242e1, 956f20b |

Tried and dropped: LTO with `-fno-semantic-interposition` (no measurable gain); minimax $\sin/\cos/\exp$
kernels in `pm_eik` (≈ 2 % of far time for last-bit changes everywhere); `contiguous` on the `compose_*`
dummies (created copy-in temporaries: `pm_tested_far` 243 M instructions); an early exit of the far ladder
below the model rule (1.1; lost on the sphere fill; K18 now starts below it from an a-priori bound); starting the touching ladder one order lower (≈ 5 % at
best, sphere pairs already end at $n_1 + 1$); the geometric credit of §3.2.

## 9. Limitations and open items

| item | status |
|---|---|
| pairs at gap/$d$ 0.20–0.30 (needles, a small triangle facing an edge; at 53242e1, before B17) at tol $10^{-8}$–$10^{-10}$: 21 of the 7776 cases of `stress.py far` miss tol with status 0, 14 near pairs at gap/$d$ 0.20–0.24 (below `far_ratio`) by up to 2.9× and 7 far pairs at 0.26–0.30 by up to 1.8× | each at or below its error in 1.2.0, at most 7.8 `est` near and 2.2 far; the near ones are the near route's estimate, untouched by B14; none above 10 tol since B14 (1.2.0: 21, up to 40 tol) |
| composed $\mathcal K$ of needles sharing the short edge (B7) | the block is zero to rounding; since 9d3179a it is reported as unknown (status 5, `est` $\approx 1$) rather than silently |
| thin triangles ($\kappa \gtrsim 10^4$) in $K$/$nL$ fills at tol $\le 10^{-8}$ | the composed block needs the edge blocks to $\text{tol}/\kappa$, beyond double precision past $\kappa \approx 10^6$: status 5 with an honest `est` (§3.7) |
| `est` optimistic in ≈ 1 % of far cases at the noise floor (error within 10 `est`, both below $10^{-12}$) | arithmetic, not the ladder |
| touching pairs whose near set is a ridge along a direction no level follows | §4.5 covers the ridge through the far end and the one entering and leaving a piece; a ridge diagonal to all three levels at once (two nearly coincident triangles with no shared simplex are near pairs, not touching, so none has been seen) would fall back to the honest status 5 |
| thin-triangle inputs: a height known to $\epsilon\|x\|/h$ | input conditioning; the harness tolerances follow it |
| `reference.py` on nearly coincident pairs | the two-resolution guard still sets aside cases where the integrator's cuts do not follow a near set that is a whole face (stacked thin pairs at gaps below the tanh-sinh step); the library's point-potential route and the swap symmetry are the arbiters there (§6.2) |
| fills at loose tol ($\ge 10^{-4}$) | at tol $10^{-3}$ a far pair spends 62 % of its instructions outside its point evaluations and starts above the need, and near pairs stay near where the far model would accept them (`docs/RESEARCH.md` §8.2–8.5); fix specified in Note 8, owned by the kernel thread |
| near pairs as the gap closes | from a gap of $0.1\,d$ to $0.001\,d$ the outer points grow 6.8 times and the instructions 3.9 times at tol $10^{-3}$, 5.4 times at $10^{-6}$, all in the outer rule, each of whose points also integrates the remainder (`docs/RESEARCH.md` Table 8.5, §2.4); Note 2 specifies the remainder once per pair (H1, judged on both rules by Note 9's (9.5) to $k\,d_{\max} = 7.5$) and the static lanes by homogeneity on parallel and tilted planes (H2–H4), owned by the kernel thread |
| near edge of $T'$ against a thin $T$ at $k\,d = 7.2$ | ten pairs at status 0 up to 13.6 tol in $D$ (`docs/RESEARCH.md` §8.6) are within 0.14 tol since B17; the eleventh, $C$ at 1.31 tol, is the outer rule over a needle (K13) |
| touching pairs at tol $\ge 3.55\cdot10^{-4}$ | the ladders start at order 3 (3.2), and orders 3 and 4 agree by accident on a quarter of the common-edge and a third of the common-vertex pairs: at tol $10^{-3}$ 44 of 150 random such pairs end at status 0 above tol, 2 above 10 tol (up to 21 tol); B20 (rung 4's middle order 3 after rung 3, only where $n_1 = 3$; open, queued in the kernel) would remove them, superseding order 4 first (+8.1 % of the sphere fill, `docs/RESEARCH.md` §2.8, T1), owned by the kernel thread |
| touching edge of two needles meeting at a short edge, a long edge of each on one line (the bow-tie of `stress.py ladder`) | $B$ and $D$ converge algebraically, so no start or credit is honest: 6 cases at status 0 above tol at tol $10^{-2}$ (up to 4.8 tol), 12 with order 4 first (up to 5.9 tol); open (`docs/RESEARCH.md` proposal 18) |
| piercing pairs, shallow or with a vertex within `snap` of the other plane | where snapping moves that vertex into the plane, $C$ off by 0.88–2.5 $\lvert C\rvert$ at status 0; below a crossing angle of about 0.1 mostly status 5, its `est` up to $10^8$ below the error; Note 9 specifies a route by homogeneity about the common segment ($p = 1$, $k\,d_{\max} \le 7.5$) and a floor where snapping moves a contact point, owned by the kernel thread (`docs/RESEARCH.md` §9.6) |
| common-vertex pairs whose faces nearly overlap (tilted by $10^{-9}$ to $10^{-6}$ about the vertex) | status 5 at every tol from $10^{-4}$ to $10^{-12}$, $A$ off by 5–9$\cdot10^{-4}$ at $k\,d$ 2.4; homogeneity about the shared vertex meets every tol there; open (`docs/RESEARCH.md` §9.4, proposal 11) |
| Platforms | Linux, macOS (arm64, the portable library alone) and Windows built and tested in CI; install rule and package config since 1.2, `pip install .` and a wheel in the unreleased 1.3 series (verified on Linux) |

## 10. Pickup checklist

1. `make all` from the repository root; compare `reports/bench.md` with Chapter 8 (two runs
   differ by up to 15 %; compare relative changes) and `reports/*.md` with Chapter 7.
2. `python3 kernel/validation/stress.py` before and after any change under `kernel/src` that can move a
   result (`pm_moments`, `pm_compose`, `pm_touch`, `pm_near`, `pm_far`, `pm_contact`, `pm_geom`, `pm_quadrature`,
   `pm_static`, `pm_point`); `--ref` after a change to the integrators themselves.
3. A perf change: `python3 kernel/validation/instr.py --compare kernel/validation/data/instr.json` (§6.4), then `bench.py`; a
   result must stay bitwise identical unless the change is to the arithmetic, in which case
   `test_accuracy` and the stress similarity/swap checks are the gate. `make memcheck` after any change
   that adds state (a record, a work array).
4. A fix: a regression test that fails on the old source, one commit, a row in Chapter 5.
5. Candidates with measured headroom: the ranked proposal table of `docs/RESEARCH.md`.
