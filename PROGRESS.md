# PEAKMOM progress tracker

Steps of the 2.0 series. Releases 1.0.0–1.2.0: `README.md`. Fixed bugs: manual, Bug record.

Legend: ☐ open · ◐ in progress · ☑ done · ☒ declined · ⟂ checkpoint

## 2.0 series

Owner 2026-12-06: no defensive costs, no ladders; one frozen order table per route and |k|d band; a caller
order forces one order on every route. The open steps of the 1.3 series are void.

| # | step | status | notes |
|---|---|---|---|
| S1 | API: single pair, points of one source, one plane-wave direction; no options, batches, pool, last error | ◐ | |
| S2 | frozen order table; remove tol, `est`, status 5, ladders and checks | ☐ | accuracy target: owner |

## 1.3 series (void)

### 1.3.1 Kernel

Profile (master 06d174f, AVX-512, gfortran 13.3, k·d 2.4, tol 1e-6):

| case | instructions |
|---|---|
| self | `add_face` 31 %, Gauss tables 21 %, strip 16 % |
| common edge | `add_face` 43 %, `kernel_strip` 28 %, Miller 11 % |
| common vertex | Lagrange 21 %, Miller 14 %, v-moments 11 %, `v_shapes` 10 %, normalisation 5 %, `pm_eik` 5 % |
| near | remainder 32 %, static closed forms 32 %, `pm_eik` 12 %, context copy 3 %, `dist2` 3 % |
| far | far core 50 %, `pm_eik` 17 % |
| fill, 320 triangles | far core 41 %, `pm_eik` 15 %, touching 32 %, compose 4 % |

| # | step | status | notes |
|---|---|---|---|
| K1 | portable `pm_runtime.c`; stale wording | ☑ | |
| K2 | `pm_eik`: largest distance by plain loop | ☑ | fill −1.0 %, far −1.5 to −2.1 % |
| K3 | near: no pair-context copy in `remainder_check` | ☐ | 6 % of a near pair |
| K4 | touching: Miller's recurrence real for real k | ☐ | 14 % of a vertex pair |
| K5 | touching: trim and hoist `v_shapes`, `local_shapes`, `add_face` set-up | ☐ | |
| K6 | touching: v-moments before Lagrange contraction | ☐ | 31 % of a vertex pair |
| K7 | touching: Miller start degree from error bound | ☐ | |
| K8 | far: C and G strips on order-(p + 1) nodal basis | ☐ | 17 % of fill |
| K9 | near at large k·d: remainder from symmetric rules | ☐ | |
| K10 | sym fills: upper tiles only | ☐ | decline if below 0.1 % |
| K11 | one set of reduction constants; `pm_point` uses `pm_eik` | ☐ | |
| K12 | hardening: `stat=`, `OMP_NUM_THREADS` checks, AArch64 `pm_fpenv` | ☐ | |
| K13 | 20 "over" ladder cases; thin-source floor (B17) | ☐ | |
| K14 | 512-bit and 16-lane strips, after K6 | ☐ | |
| K15 | next profile items; research proposals | ☐ | |
| K16 | B15: fixed order above 40 stays far, capped at 40 | ☑ | |
| K17 | P7: `compose_l` builds on gfortran 16 | ☑ | |
| K18 | B14: far guard rung, edge-rate credit, start, span credit | ☑ | far −33 / −44 %, fill −4.8 % |
| K19 | B17: thin near source on exact ray moments when γ > 100 | ☑ | |
| K20 | B25: near sinh rules in whole-piece chunks | ☑ | |
| K21 | B28: x87 control word 0x027F | ☑ | |
| K22 | B22a: piece splits two deep | ☑ | |
| K23 | B30: est of piece pairs at `fixed_order` −1 | ☑ | |
| K24 | B32: static ray moments by Gauss–Legendre | ☑ | |
| K25 | B26: ray distance ρ² from ‖d × (x − c)‖²/‖d‖² | ☑ | |
| K26 | B35: composed block est at least 4.4e-16 α | ☑ | |
| K27 | T2: touching tie broken by level | ☑ | −31 to −55 % on self pair |
| K28 | B22b: lifted contacts | ☑ | |
| K29 | B38: `pieces_pair` est 0 with no family | ☑ | |
| K33 | B37: `fixed_order` −1 outside calibrated routes runs as 0 | ☑ | |

Open bugs:

| id | cause |
|---|---|
| B16 | far pair with model degree above 40 goes near; moments up to 1e25 off at status 5 |
| B18 | plane-wave moments wrong above \|k\| diam 3.7e3 at status 0 |
| B19 | point potentials at \|k\| diam 1e4: 58 s per point |
| B20 | touching ladders at tol 1e-3 end at status 0 above tol (44 of 150, up to 21 tol) |
| B21 | piercing pair near coplanar: C off 0.9–2.5× at status 0 |
| B22c | lifted overlaps with shared vertex: status 5, A up to 3.7 est off; fix by X3 |
| B24 | last-error messages: plane-wave chunk count, tested-pair name |
| B27 | contacts at tol 1e-8: status 5 on two thirds, est up to 122× below error; fix X3 |
| B29 | common edge folded 1.5e-5 rad: C 3.87 tol at status 0, tol 1e-12; fix X3 |
| B36 | B22a pair 4 sliver overlap misses a piece pair |
| B39 | contacts tilted beyond lifted band: status 4 |
| B40 | near route: non-finite A at fixed orders 17, 25, 30 on thin source |

### 1.3.2 Build and infrastructure

| # | step | status |
|---|---|---|
| I1 | this checklist | ☑ |
| I2 | gateway compiles on glibc (`_GNU_SOURCE`) | ☑ |
| I3 | stale docs | ☑ |
| ⟂I1 | review | ☑ |
| I4 | installed Python module finds its libraries | ☑ |
| I5 | Python package (scikit-build-core), wheel | ☑ |
| ⟂I2 | review | ☑ |
| I6 | CI: Ubuntu, macOS, Windows | ☑ |
| I7 | coverage job, 95 % gate | ☑ |
| I8 | instruction-count gate | ☑ |
| I9 | nightly: stress, reference, coverage | ☑ |
| ⟂I3 | review | ☐ |
| I10 | C++ example | ☑ |
| I11 | gateway: interleaved complex, MATLAB build script | ☑ |
| I12 | Fortran module, `peakmom.pc`, consumer tests | ☑ |
| I13 | examples check every return code | ☑ |
| I14 | Windows presets from `PATH` or `PEAKMOM_TDM` | ☑ |
| ⟂I4 | review | ☐ |
| I15 | tag `v1.2.0`; owner tags `v1.3.0` | ☑ |
| I16 | British spelling sweep; `CONTRIBUTING.md` | ☐ |
| I17 | manual PDF built by CI | ☑ |
| I18 | layout proposal for integrators | ☐ |
| I19 | CI: memcheck and gate in own jobs | ☑ |
| I20 | CI `concurrency` per ref | ☑ |
| I21 | Intel LLVM toolchain on Linux | ☑ |
| I22 | Intel toolchain on Windows | ☐ |
| I23 | sphere smoke in CI | ☑ |
| I24 | B31: `build_mex` loads its build's library | ☑ |
| ⟂I5 | review | ☐ |

### 1.3.3 Benchmark and validation

| # | step | status |
|---|---|---|
| V1 | `test_api.f90` split into themed suites; one ctest per check | ☑ |
| V2 | `instr.py --compare` with tracked baseline | ☑ |
| V3 | contact, overlap, piercing, point, plane-wave classes in `bench.py`, `instr.py` | ☑ |
| V4 | reciprocity and swap symmetry (`symmetry`) | ☑ |
| V5 | scale, rotation, translation invariance (`scale`) | ☑ |
| V6 | closed forms and identities (`identity`) | ☑ |
| V7 | convergence in p, tol; k → 0; lossy k (`convergence`) | ☑ |
| V8 | geometry extremes (`extremes`) | ☑ |
| V9 | status contract of every entry (`contract`) | ☑ |
| V10 | concurrent batched callers, bitwise against serial | ☑ |
| V11 | PEC and PMCHWT sphere tables; stress "over" list | ☑ |
| V12 | EMCC almond and ogive | ☒ no open data |
| V13 | nightly reports as Markdown | ☑ |
| V14 | far pairs at small gap ratios | ☑ |
| V15 | near pairs of a thin triangle | ☑ |
| V16 | lifted overlaps | ☑ |
| V17 | `fpenv` check on every x86 compiler | ☑ |

### 1.3.4 Research

| # | step | status |
|---|---|---|
| N0 | this checklist | ☑ |
| N1 | Note 1: far ladder rate | ☑ |
| N2 | Note 2: near pairs by homogeneity; touching ladders | ☑ |
| N3 | Note 3: far pairs on one rule | ☑ |
| N4 | Note 4: e^{ikR} in far strips; triangle tables | ☐ |
| N5 | Note 5: near pairs above k·d ≈ 30 | ☑ |
| N6 | Note 6: shape order above 3 | ☐ |
| N7 | Note 7: far pairs past model degree (B16) | ☑ |
| N8 | Note 8: low tolerance | ☑ |
| N9 | Note 9: piercing pairs | ☑ |
| N10 | Note 10: contacts by homogeneity | ☑ |

### 1.3.5 Competitive benchmarking

| # | step | status |
|---|---|---|
| C1 | this checklist | ☑ |
| C2 | field survey and comparability rules | ☑ |
| C3 | `external/pairs.py`: standard test pairs | ☑ |
| C4 | DIRECTFN, DEMCEM | ☑ |
| C5 | Bempp-cl, SCUFF-EM | ☑ |
| C6 | fill throughput | ☑ |
| C7 | full-solve accuracy against Mie | ☑ |
| C8 | EMCC, Austin RCS | ☒ no open data |
| C9 | grade table (manual Table 5.1) | ☑ |
| C10 | ranked gaps | ☑ |

Gaps (manual Table 5.1, §4.7; levers: `docs/RESEARCH.md` proposal ranks, step ids):

| rank | gap | fill share | levers |
|---|---|---|---|
| 1 | far pair: Bempp-cl 5.1, 6.6, 2.8 at tol 1e-3, 1e-4, 1e-6 | 99.0 % pairs, 70.5 % time | proposals 3, 4, 13, 15, 16; K8; 1.3.6 |
| 2 | common-vertex $\mathcal L$: Bempp-cl 1.6–4.1 | 0.69 % pairs, 24.8 % time | proposal 12; K4–K7 |
| 3 | near pairs: Bempp-cl 4.0 at gap 0.1d, 1e-3 | none on sphere | proposals 5, 8, 9; K3, K9 |
| 4 | common-edge $\mathcal K$: DEMCEM 1.6, 1.5 | MFIE, CFIE only | none |
| 5 | frequency sweeps: SCUFF-EM cache | later frequencies | none |

### 1.3.6 Calibrated mode

Void (2.0 series). Harness removed in S1.

| # | step | status | notes |
|---|---|---|---|
| F1 | design; this checklist | ☑ | |
| F2 | harness: populations, references, error, tables | ☑ | |
| F3 | far tables | ◐ | open: larger populations, κ_d 60 bin, ζ from random pairs, $\mathcal W_\text{t}$ with F4 |
| F4 | touching tables | ☐ | |
| F5 | acceptance by emulation | ☐ | |
| F6 | icosphere fills against Mie by mode | ☐ | |
| F7 | hand-off specification H1–H5 | ☐ | |
| F8 | kernel items verified against emulation | ☐ | |
| F9 | cost by mode | ☐ | |
| F10 | manual as measured; default to calibrated | ☐ | |
