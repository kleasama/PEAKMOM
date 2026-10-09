# PEAKMOM against the state of the art

Where PEAKMOM 1.2 stands among method-of-moments integrators and solvers, in accuracy and in cost. Codes that
build here run on this host with the same pairs, meshes and tolerances as PEAKMOM; commercial codes enter with
their published figures, each with its hardware and source. Chapters 3 to 8 and the grade table come one step
at a time (`PROGRESS.md` §1.3.5). Equations are numbered (c.n) by chapter; the operators are those of
`peakmom.tex` §Conventions and §Operators and tested blocks ($e^{-i\omega t}$, $g = e^{ikR}/(4\pi R)$).

Host: Intel Xeon Processor @ 2.80 GHz (as `lscpu` reports it), 4 vCPU under KVM, AVX-512, 15 GB; gfortran and
g++ 13.3.0, Python 3.13, NumPy 2.5; PEAKMOM `master`, the library the loader picks.

## 1. The field

### 1.1 Codes

| code | kind | touching and near pairs | accuracy control | publishes | enters |
|---|---|---|---|---|---|
| PEAKMOM 1.2 (BSD-3) | pair-integral library; RWG, $\hat n\times$RWG, nodal shapes to order 3; $\mathcal L$, $\mathcal K$ blocks and their moments | touching: Duffy coordinates about the shared simplex with sinh-mapped panelled levels; contacts and overlaps: conforming splits; near: collapsed sinh rules over exact potentials | `tol` per pair, every block with `est` and a status | µs per pair, fill per pair, sphere against Mie (`HANDBOOK.md` ch. 7–8, `peakmom.tex` §Measured cost) | measured |
| EMK (P. I. Cilliers, PhD, Stellenbosch University, March 2023, supervisor M. M. Botha [1]; not public) | C/C++ RWG EFIE MoM, symmetric fill (upper blocks), MKL Bunch–Kaufman, shared-memory threads, AVX2 with four source triangles per vector | $1/R$ and $R$ extracted, inner integrals analytic, outer Gauss for every pair including self; 7-point rule within about three edge lengths, 3-point beyond | fixed rules; four significant digits judged sufficient | fill and solve times against Feko on eight models, parallel speed-ups (i7-8700K; [1] Table 6.1, Fig. 6.4) | published |
| Feko (Altair, now Siemens) | RWG MoM, MLFMM, ACA, higher-order bases, GPU LU | not published | not published | total time and memory; no fill time | published |
| WIPL-D Pro | higher-order bases on quadrilaterals; CPU fill, GPU LU | not published | not published | CPU fill and GPU inversion times with hardware | published |
| HFSS-IE (Ansys) | integral-equation region, ACA, MLFMM | not published | adaptive mesh | total time | published |
| CST I-solver (Dassault) | MoM and MLFMM, elements to third order | not published | not published | total time | published |
| TICRA higher-order MLFMM | higher-order MoM and MLFMM, derived from GRASP | not published | expansion order | sphere RMS error against Mie with time and memory [2] | published |
| Bempp-cl 0.4.2 (MIT) | Galerkin BEM in Python (Numba, OpenCL); Maxwell RWG and SNC spaces | touching: Sauter–Schwab regularised Gauss; every other pair: the regular rule | fixed orders, default 4 (singular) and 4 (regular); no near class | assembly plots, no absolute times | measured |
| DIRECTFN (A. G. Polimeridis et al.; GPL-3, LGPL-3) | touching-pair integrator, triangles and quadrilaterals | fully numerical: singularity cancellation, then four 1-D Gauss rules | Gauss order $N$ per dimension | convergence against $N$ | measured on self, edge and vertex pairs |
| DEMCEM (Polimeridis, Mosig et al.; LGPL-3+) | touching-pair integrator | direct evaluation: the 4-D integral reduced to smooth 1-D (self) and 2-D (edge, vertex) integrals | Gauss order per dimension | convergence against order | measured on self, edge and vertex pairs |
| SCUFF-EM 0.96 (M. T. H. Reid; GPL-2+) | BEM library; RWG EFIE, PMCHWT | self pairs, and touching pairs at $\lvert k\rvert\rho > \pi$ ($\rho$ the larger panel radius): generalised Taylor–Duffy; other pairs within four panel radii: the first four terms of $e^{ikR}/R$ subtracted, their frequency-independent integrals (Taylor–Duffy when touching, adaptive cubature otherwise) cached per relative geometry, the rest by fixed cubature (`PanelPanelInteractions.cc` `GetPanelPanelInteractions` :58, :66, :449, :523–545, `GetPPIs_Cubature` :159; `FIPPICache.cc` `GetQIFIPPIData` :135–185; `QIFIPPICubature.cc` `ComputeQIFIPPIData` :465–478) | Taylor–Duffy to relative $10^{-10}$ in at most 1000 evaluations (`TaylorDuffy.cc` `InitTaylorDuffyArgs` :263–272); static integrals to relative $10^{-6}$ (`QIFIPPICubature.cc` :42); cubature fixed, 6 points per panel (`GetPPIs_Cubature` :274–277) | none for the pair integrals | measured |

### 1.2 Published reference results

| target | code | figure | hardware | source |
|---|---|---|---|---|
| PEC sphere, $r = 7.51\lambda$, monostatic cut | TICRA higher-order MLFMM, orders 5 / 6 / 7 | RMS error against Mie 3.1 / 0.4 / 0.1 %; 19,200 / 30,000 / 43,200 unknowns in 8 / 14 / 27 min | 2.6 GHz i7 laptop (2013) | [2], Table I |
| PEC sphere, $r = 6\lambda$, RWG at $\lambda/10$ (132,003 unknowns) | MLFMA, MFIE / CFIE | forward-scattering RCS error against Mie 3.59 / 2.17 % | not stated | [3], Table 1 |
| PEC sphere, 41.9 M unknowns | parallel MLFMA, RWG CFIE | relative $L^2$ RCS error against Mie 4.67 % (0–180°) | 16 processes (cluster not stated for this run) | [4] |
| fill, generic airplane, ~100k and ~200k unknowns | WIPL-D Pro | CPU fill 92.0 and 296.1 s: 9.2 and 7.4 ns per entry on 24 cores (higher-order entries, not RWG) | 2× Xeon E5-2650 v4, 2.2 GHz | [5], Table 2 |
| fill, plane model, 43,692 RWG unknowns | EMK / Feko | serial 35.7 s / 1148 s: 18.7 / 601 ns per entry; parallel, six-core machine (Feko six processes, EMK threads not stated) 5.9 s / 475 s: 3.1 / 249 ns; mean parallel speed-up of the fill 5.6 / 2.27 | i7-8700K, 6 cores at 3.7 GHz | [1], Table 6.1, Fig. 6.4 |
| fill, model C, 23,008 unknowns | WIPL-D Pro v17 | 70.01 s: 132 ns per entry on 4 cores | i7-4720HQ, 2.6 GHz | [6], Table 1 |
| EMCC almond, 1.19 / 7 / 9.92 GHz | HFSS 2025 R1 IE | "matches" the measurement; 4 min 48 s (HH) | 12 cores | [7], login only |
| EMCC almond | Serenity (RWG, ACA) | about 1.5 dB below the measurement over many angles | 2× Xeon E5-2690 v3 | [8] |
| Boeing 707 model, 10 and 17 GHz | Feko 7.0.2 / CST 2015 MLFMM | largest broadside error against measurement 2.3 and 5.0 dB / 4.1 and 5.0 dB | 12-core Xeon | [9], Tables 1–3 |

Commercial vendors publish total times that include many incidence angles, symmetry and higher-order bases,
seldom a fill time and no per-pair cost or integration error; their rows grade the solvers, not the
integrals. EMK's serial fill over the eight thesis models runs from 18.7 ns per entry (plane) to 36 (bowtie)
and 68 (sphere, 750 unknowns) [1, Table 6.1]. The EMCC targets publish their measurements as plots, and the
Austin RCS suite holds its reference data behind IEEE DataPort (DOI 10.21227/tbn0-sv67).

### 1.3 Singular and near-singular integration

| family | idea | where it runs here |
|---|---|---|
| singularity extraction (Wilton et al. 1984; Graglia 1993; Hänninen, Taskinen and Sarvas 2006; Järvenpää, Taskinen and Ylä-Oijala 2006) | $1/R$ (and $R$) subtracted and integrated in closed form over the inner triangle; the remainder and the outer integral by Gauss rules | EMK; SCUFF-EM near pairs |
| singularity cancellation (Duffy 1982; Khayat and Wilton 2005; Botha 2013; Vipiana, Wilton and Johnson 2013) | a change of variables whose Jacobian cancels $1/R$, inner and near integrals then smooth | PEAKMOM (touching pairs and its reference integrator) |
| regularised 4-D transforms (Sauter and Schwab; Taylor 2003) | the touching pair mapped onto hypercubes with analytic integrands; tensor Gauss | Bempp-cl |
| direct evaluation (Polimeridis and Mosig 2010; Polimeridis, Vipiana, Mosig and Wilton 2013) | the touching integral reordered and partly integrated in closed form: DEMCEM down to smooth 1-D (self) and 2-D (edge, vertex) integrals; DIRECTFN keeps four smooth dimensions, each with a 1-D Gauss rule | DEMCEM, DIRECTFN |
| generalised Taylor–Duffy (Reid, White and Johnson 2015 [10]) | Duffy-type reduction with the radial integral in closed form, for a family of kernels | SCUFF-EM |
| closed-form static part (Tihon and Craeye 2018 [11]) | $e^{ikR}$ expanded in powers of $ikR$; every term $R^{n-1}$ integrated over both triangles in closed form | — |
| rules for the residual singularity (Graglia and Lombardi 2008) | Gauss rules exact for the rational functions left after cancellation | — |
| adaptive, per-pair estimate (PEAKMOM) | sinh-mapped levels for touching pairs, collapsed sinh rules over exact potentials for near pairs, order ladders until the change meets tol | PEAKMOM |

Absolute per-pair costs are seldom published: Reid, White and Johnson [10] report more than 2 ms for 8 digits on a
common-vertex pair by Taylor–Duffy against 30 µs with singularity subtraction (a desktop workstation); Tihon and
Craeye [11] are 10 to 40 times faster than DEMCEM at $10^{-10}$ (i7-3770, one core) and publish no code. Chapter 4
times DEMCEM and DIRECTFN here, chapter 5 SCUFF-EM.

### 1.4 Sources

1. P. I. Cilliers, *Enhanced method of moments performance through efficient implementation and error
   estimation*, PhD, Stellenbosch University, March 2023, supervisor M. M. Botha.
   https://scholar.sun.ac.za/items/18e3b1c3-581a-458a-92a1-73830b11b313
2. O. Borries, E. Jørgensen, P. Meincke (TICRA), "Monostatic RCS analysis of electrically large structures using
   integral equations", EuCAP 2017.
   https://www.ticra.com/wp-content/uploads/2018/03/monostatic-rcs-analysis-of-electrically-large-structures-using-integral-equations.pdf
3. Ö. Ergül, L. Gürel, "On the accuracy of MFIE and CFIE in the solution of large electromagnetic scattering
   problems", EuCAP 2006.
4. Ö. Ergül, L. Gürel, "Efficient parallelization of the multilevel fast multipole algorithm for the solution of
   large-scale scattering problems", IEEE TAP 56(8), 2008.
5. WIPL-D, "Efficient usage of CPU and GPU hardware resources", 2018.
   https://wipl-d.com/wp-content/uploads/2019/03/MISC_006_WIPL-D_Efficient_Usage_of_CPU_and_GPU_Hardware_Resources_2018.pdf
6. WIPL-D, "What is new in WIPL-D Pro v17", 2020. https://wipl-d.com/wp-content/uploads/2020/09/What_is_New_in_Pro_v17.pdf
7. Ansys HFSS 2025 R1 help (v251), getting-started example "NASA almond parametric"; behind the Ansys help login.
   https://ansyshelp.ansys.com/public/Views/Secured/Electronics/v251/en/Subsystems/HFSS/Content/GettingStarted/NasaAlmondParametric.htm
8. Tripoint Industries, lucernhammer EMCC benchmark pages.
   https://lucernhammer.tripointindustries.com/benchmark_data/EMCC/3d_shapes/3d_shapes.html
9. C. Pienaar, J. W. Odendaal, J. C. Smit, J. Joubert, J. E. Cilliers, "RCS results for an electrically large
   realistic model airframe", ACES J. 33(1), 87–90, 2018.
   https://aces-society.org/includes/downloadpaper.php?of=ACES_Journal_January_2018_Paper_14&nf=18-1-14
10. M. T. H. Reid, J. K. White, S. G. Johnson, "Generalized Taylor–Duffy method for efficient evaluation of
    Galerkin integrals in boundary-element method computations", IEEE TAP 63(1), 2015; arXiv:1312.1703.
11. D. Tihon, C. Craeye, "All-analytical evaluation of the singular integrals involved in the method of moments",
    IEEE TAP 66(4), 2018; arXiv:1911.12660.

## 2. Measures and rules

### 2.1 Pair blocks

For the $3\times3$ half-RWG block $Z \in \{\mathcal L, \mathcal K, \hat n\times\mathcal K\}$ of a triangle pair,

$$ \varepsilon_B = \frac{\max_{ij}|Z_{ij} - Z^\text{ref}_{ij}|}{\max_{ij}|Z^\text{ref}_{ij}|} \tag{2.1} $$

$Z^\text{ref}$ is accepted when two independent routes agree to $\varepsilon_B \le 10^{-13}$: PEAKMOM at
tol $10^{-14}$, and `kernel/validation/reference.py` (no singularity subtraction) or DIRECTFN at its top order. On
near and far pairs PEAKMOM's tol $10^{-14}$ ends at its floor (status 5, est about $3\times10^{-14}$); its block
stands as the reference there only through the agreement of the second route. A pair whose routes agree less well
than $10^{-13}$ is graded only at targets at least 100 times above their agreement.
Cost is µs per pair on one thread, the best of repeated calls on a batch of copies of the pair, each code timed
around its own per-pair entry.

### 2.2 Matched accuracy

A code of fixed rules cannot know its error; it is credited with the cheapest order that meets the target
$\varepsilon$ (an oracle its user does not have). PEAKMOM is shown twice: at tol $= \varepsilon$ (what a user
pays, with the error it achieves) and at the largest tol that still meets $\varepsilon$ (the oracle cost).
Where a code's error is not monotone in its order, it is credited with the cheapest order from which every higher
order tried meets $\varepsilon$; a sweep ends when the error falls below $10^{-13}$ or at the code's highest order,
which, reached unconverged, is not credited on its own.

### 2.3 Fills and solutions

Fill cost is the wall time of the whole matrix per entry, $t/N^2$, on 1 and 4 threads, from the same mesh and
with the same operators; LU and iterative solutions are excluded. Far fields are compared against the Mie series
or a measurement on a grid of $n$ angles $\theta_m$,

$$ e_\text{dB} = \Big(\frac1n\sum_m \big(20\log_{10}|F_m/F^\text{ref}_m|\big)^2\Big)^{1/2}, \qquad
 e_2 = \frac{\|F - F^\text{ref}\|_2}{\|F^\text{ref}\|_2} \tag{2.2} $$

(as `kernel/validation/sphere.py` computes them).

### 2.4 Rules

1. Same host, pairs, meshes, operators and accuracy targets for every code run here; each built from a pinned
   commit with `-O3 -march=native` outside the tree.
2. Competitor conventions are mapped onto PEAKMOM's blocks exactly (time sign, $4\pi$, basis order) and the
   mapping is checked against the reference of 2.1 to $\varepsilon_B \le 10^{-13}$ before any timing.
3. A published figure is quoted with its hardware and source, never extrapolated to another size or machine;
   derived quantities are plain arithmetic on published numbers.
4. Normalisation across machines (per core, per GHz) is indicative only and marked as such; fill is never
   compared with total time.
5. PEAKMOM stays a black box: the drivers pass coordinates, wavenumber and tol, nothing else.
6. Timings run one at a time on an otherwise idle host (a neighbouring job doubled a fill time here), every
   library held to the thread count stated, NumPy's BLAS and Numba's pool included.
7. Cost per pair is marginal. PEAKMOM's is the per-pair cost inside one batched pairs call (200 copies, 20 for the
   pairs it routes near) and SCUFF-EM's the cost of one call of its pair routine, both already marginal (PEAKMOM's
   within the 7 % spread of repeat runs); Bempp-cl's assemblers carry per-call costs of milliseconds, so it is
   charged the difference between calls on $4m$ and $m$ copies of the pair over the difference in pairs, $m$ sized so
   that the smaller call lasts about 0.05 s.

## 3. PEAKMOM on the test pairs

`kernel/validation/external/pairs.py` (NumPy, SciPy, Numba). The touching pairs come from DIRECTFN's examples
(`examples/Full_Paper_Examples/c++`), squares of side $d = 0.1$ at $k_0 = 2\pi$ ($\lambda/10$): the self pair ST
is T11 of `tri_vs_quad.cpp`, $(d,d,0), (0,0,0), (d,0,0)$; EA and VA pair it with a half of the square folded
into the plane $x = d$ of `ss_ea_one_N.cpp` and `ss_va_one_N.cpp`, $(d,d,0), (d,0,0), (d,0,d)$ across the edge
$x = d$ and $(d,d,0), (d,2d,d), (d,2d,0)$ at the vertex $(d,d,0)$. The gap pairs lift ST's triangle by $g\,d$
above its plane and shift it by $(0.3d, 0.2d)$ in it, $g = 0.5$ to $0.001$; the far pair shifts it by
$(3, 0.4, 0.7)\,d$. PEAKMOM routes the gap $0.5d$ far, the nearer gaps near. Block $\mathcal L$, error (2.1), µs
per pair on one thread, best of five calls on a batch of 200 copies (20 for the pairs routed near).

Table 3.1: µs per pair / $\varepsilon_B$ at each tol; the reference routes agree to the second column (†: PEAKMOM's
tol $10^{-14}$ at its floor, status 5, est $3\times10^{-14}$). Measured on 2026-10-09 with `peakmom_v4.so` built
from `master` at 5b12935, the gap $0.5d$ and far rows with the kernel of 82c372c (best of four runs), with which the
other rows cost the same within the spread of repeat runs.

| pair | routes | tol $10^{-3}$ | $10^{-4}$ | $10^{-6}$ | $10^{-8}$ | $10^{-10}$ | $10^{-12}$ |
|---|---|---|---|---|---|---|---|
| ST | 2e-16 | 11.4 / 1.1e-6 | 11.3 / 1.1e-8 | 11.4 / 1.0e-10 | 11.5 / 3.2e-12 | 14.0 / 7.6e-15 | 14.0 / 1.9e-16 |
| EA | 2e-16 | 33.9 / 1.2e-4 | 71.3 / 3.8e-7 | 110 / 8.7e-9 | 207 / 8.4e-13 | 269 / 2.2e-14 | 344 / 4.5e-16 |
| VA | 3e-16 | 27.3 / 3.3e-5 | 40.1 / 5.6e-8 | 89.9 / 2.2e-11 | 122 / 2.2e-12 | 313 / 2.9e-15 | 470 / 1.2e-16 |
| gap 0.5 d | 5e-16 † | 7.41 / 2.2e-7 | 12.4 / 3.7e-8 | 34.5 / 8.8e-9 | 111 / 8.9e-11 | 137 / 3.6e-13 | 373 / 1.5e-13 |
| gap 0.1 d | 2e-15 † | 258 / 3.7e-6 | 366 / 5.3e-8 | 746 / 4.2e-10 | 1050 / 4.5e-11 | 2090 / 3.6e-13 | 3200 / 9.7e-14 |
| gap 0.01 d | 1e-15 † | 871 / 3.0e-6 | 1380 / 7.9e-8 | 3010 / 7.6e-10 | 4330 / 4.0e-11 | 8700 / 1.8e-13 | 13400 / 3.0e-15 |
| gap 0.001 d | 6e-15 † | 1600 / 1.7e-5 | 2510 / 9.8e-7 | 5610 / 3.4e-9 | 8220 / 1.6e-10 | 16200 / 4.6e-13 | 24800 / 1.8e-14 |
| far | 3e-16 † | 2.47 / 8.1e-7 | 3.20 / 5.9e-9 | 3.98 / 9.1e-11 | 6.19 / 3.7e-13 | 10.8 / 2.5e-14 | 16.6 / 3.0e-16 |

Every block meets its tol, by a factor of 8 (EA) to over 4,000 (gap $0.5d$) at $10^{-3}$: the first rung of each
ladder is already finer than that tol asks, so loose tolerances buy little (the self pair costs 11.3 to 11.5 µs
from $10^{-3}$ to $10^{-8}$). Near pairs are the expensive class: a triangle $0.1d$ above another costs 23 times
the self pair at $10^{-3}$, and at $0.001d$ 1.6 to 25 ms. The self pair's cost depends on how rounding breaks the
tie between its two equal legs: the congruent $(0,0,0), (d,0,0), (0,d,0)$, ST turned by 90° in its plane, costs
16 µs at $10^{-3}$ (error $4.1\times10^{-6}$) and 24 µs at $10^{-8}$, against 11.4 and 11.5 µs for ST; a scalene
triangle turned in its plane keeps one cost and one error.

B14 (`docs/HANDBOOK.md` Algorithm 3.2) gives the far ladders a guard rung below distance ratio 1 and starts them at
an a-priori bound from ratio 1. Against 5b12935 (6.2, 10.9, 28.0, 54.4, 106 and 180 µs, best of three runs) the gap
$0.5d$, below ratio 1, costs 1.14 to 2.07 times as much, every error within its tol, and the far pair 20 % less at
$10^{-3}$ and as much elsewhere; a kernel change to recover the gap's cost is pending.

## 4. Touching pairs against DIRECTFN and DEMCEM

`kernel/validation/external/build.sh` builds DIRECTFN (e1fc43e) and DEMCEM (4b8e2c9) outside the tree with
`-O3 -march=native`, and `touching`, a driver that times one pair through either code. `touching.py` maps their
blocks onto PEAKMOM's ($e^{j\omega t}$ conjugated, DEMCEM's $4\pi$ removed) and credits each with its cheapest
Gauss order $N$ meeting the target (2.2). Blocks: $\mathcal L$ on the ST, EA and VA pairs of chapter 3;
$\mathcal K$ and $\hat n\times\mathcal K$ on EA and VA (on a flat self pair both vanish). The $\mathcal K$ and
$\hat n\times\mathcal K$ references are PEAKMOM at tol $10^{-14}$ and DIRECTFN at $N = 30$, which agree to
$2\times10^{-15}$ or better. Before any timing the driver checks both competitors at $N = 30$ against the reference
of every block (2.4.2): both agree with it to $2\times10^{-15}$ or better, and with each other to
$2.4\times10^{-15}$. DIRECTFN's $\mathcal L$ is its RWG weakly singular kernel plus its constant kernel, the two
timings summed. Cost: PEAKMOM as in chapter 3, best of 20 calls (`touching.py --repeat 20`) in one process; a competitor the best of 20 calls in
each of three processes (one process in 30 here runs about 30 % slower throughout, so any bias is against PEAKMOM).

Table 4.1: µs per pair at matched accuracy, PEAKMOM at tol = target / DEMCEM / DIRECTFN. Measured on 2026-10-09
with `peakmom_v4.so` built from `master` at 5b12935.

| pair | $10^{-3}$ | $10^{-4}$ | $10^{-6}$ | $10^{-8}$ | $10^{-10}$ | $10^{-12}$ |
|---|---|---|---|---|---|---|
| ST $\mathcal L$ | 11.3 / 205 / 676 | 11.3 / 273 / 2100 | 11.5 / 409 / 10600 | 11.5 / 550 / 33000 | 13.9 / 686 / 81100 | 14.0 / 819 / 166000 |
| EA $\mathcal L$ | 33.4 / 139 / 1630 | 70.9 / 218 / 3970 | 111 / 427 / 15200 | 200 / 697 / 41200 | 269 / 1060 / 91800 | 341 / 1710 / 241000 |
| EA $\mathcal K$ | 110 / 69.0 / 1420 | 237 / 154 / 7160 | 336 / 273 / 22900 | 667 / 515 / 81500 | 833 / 818 / 211000 | 1090 / 1210 / 458000 |
| EA $\hat n\times\mathcal K$ | 111 / 130 / 1510 | 239 / 199 / 3660 | 336 / 499 / 24100 | 659 / 946 / 85300 | 842 / 1530 / 223000 | 1080 / 2270 / 486000 |
| VA $\mathcal L$ | 27.0 / 45.9 / 58.2 | 39.8 / 107 / 179 | 89.7 / 362 / 888 | 121 / 573 / 1640 | 313 / 1240 / 4520 | 470 / 1690 / 6890 |
| VA $\mathcal K$ | 62.2 / 50.9 / 50.7 | 154 / 119 / 157 | 168 / 404 / 783 | 216 / 644 / 1460 | 533 / 979 / 2500 | 788 / 1880 / 6140 |
| VA $\hat n\times\mathcal K$ | 61.5 / 227 / 53.7 | 154 / 227 / 167 | 167 / 752 / 844 | 218 / 1220 / 1650 | 536 / 2530 / 4290 | 790 / 3500 / 6540 |

The competitors' orders run from $N = 3$ or 4 at $10^{-3}$ to 10 to 17 at $10^{-12}$; PEAKMOM meets every target at
tol = target. On $\mathcal L$ PEAKMOM is the fastest at every target: 18 to 59 times DEMCEM on ST, 3 to 5 on EA,
1.7 to 4.7 on VA. On $\mathcal K$ and $\hat n\times\mathcal K$ the competitors lead at loose targets: DEMCEM on EA
$\mathcal K$ by 1.5 to 1.6 times at $10^{-3}$ and $10^{-4}$ and 1.2 to 1.3 at $10^{-6}$ and $10^{-8}$, a tie at
$10^{-10}$; DEMCEM on EA $\hat n\times\mathcal K$ and VA $\mathcal K$ at $10^{-4}$ by 1.2 and 1.3; DIRECTFN on
VA $\mathcal K$ and $\hat n\times\mathcal K$ at $10^{-3}$ by 1.23 and 1.15, DEMCEM on VA $\mathcal K$ at $10^{-3}$ by
1.22. Everywhere else PEAKMOM leads, by 1.1 to 2.1 on EA $\mathcal K$ and $\hat n\times\mathcal K$ and 1.8 to 5.6 on
VA from $10^{-6}$. DIRECTFN is up to 12,000 times slower (ST at $10^{-12}$).

## 5. Bempp-cl and SCUFF-EM on the test pairs

`bempp_pairs.py` (bempp-cl 0.4.2) and `scuff_pairs.py` compute block $\mathcal L$ of the eight pairs of chapter 3
against its reference; `build.sh` builds SCUFF-EM (9c6d0cb) outside the tree with `-O3 -march=native` and `scuff`,
its driver.

Bempp-cl assembles the DP1 single layer, test space on P's triangle and trial space on Q's, whose nodal moments give
$\mathcal L$ as in `pairs.py`. Its singular order (touching pairs, Sauter–Schwab over 1-D Gauss rules to order 30)
runs until $\varepsilon_B < 10^{-13}$, its regular order (every other pair; it has no near class) to 20, the highest
of its triangle rules; both are credited by 2.2. Cost (2.4.7), test space on P's copies and trial space on Q's:
touching pairs through its singular assembler ($m$ pairs per call), the others through its dense assembler, whose one
regular rule serves all $m^2$ pairs and which finds no singular pair; best of three calls on its Numba backend, one
thread (its OpenCL backend, through PoCL on this CPU, costs 2.5 to 4.3 times more per touching pair even on 400
copies). Its top orders meet 2.4.2 on the touching and far pairs ($\varepsilon_B \le 9.2\times10^{-14}$).
(`api/utils/parameters.py` :27–28; `api/integration/gauss.py` `rule` :1048; `api/integration/triangle_gauss.py` :36;
`core/numba_assemblers.py` :125; `core/dense_assembler.py` `assemble_dense` :49–100; `core/singular_assembler.py`
:151–182; `api/__init__.py` :276–282.)

SCUFF-EM makes nine panel-panel calls per pair, one per half-RWG pair as its edge-edge assembly does
(`EdgeEdgeInteractions.cc` `GetEdgeEdgeInteractions` :156–187), on one thread (these routines hold no OpenMP
region), and $\mathcal L_{ij} = -ik\,l_i l_j H_0$. It has one accuracy (§1.1). Within four panel radii it
computes the frequency-independent integrals of the subtracted terms once per relative geometry and caches them,
so its cost is shown with a fresh cache (one frequency) and with the cache filled (the later frequencies of a
sweep, or a relative geometry met before); best of 20 calls in each of three processes. Its mapping meets 2.4.2 on
ST, which its Taylor–Duffy integrates to $5.6\times10^{-16}$.

Table 5.1: µs per pair at matched accuracy, PEAKMOM at tol = target (table 3.1) / Bempp-cl (order), Bempp-cl's
marginal cost between $m$ and $4m$ copies (2.4.7); —: no order qualifies. Measured on 2026-10-09.

| pair | $10^{-3}$ | $10^{-4}$ | $10^{-6}$ | $10^{-8}$ | $10^{-10}$ | $10^{-12}$ |
|---|---|---|---|---|---|---|
| ST | 11.4 / 84.4 (4) | 11.3 / 154 (5) | 11.4 / 652 (7) | 11.5 / 2880 (10) | 14.0 / 5590 (12) | 14.0 / 25300 (15) |
| EA | 33.9 / 59.7 (4) | 71.3 / 139 (5) | 110 / 584 (7) | 207 / 1170 (9) | 269 / 6180 (12) | 344 / 15100 (14) |
| VA | 27.3 / 9.85 (3) | 40.1 / 9.85 (3) | 89.9 / 57.5 (5) | 122 / 118 (6) | 313 / 118 (6) | 470 / 604 (9) |
| gap 0.5 d | 7.41 / 1.47 (4) | 12.4 / 1.47 (4) | 34.5 / 21.6 (10) | 111 / 136 (17) | 137 / — | 373 / — |
| gap 0.1 d | 258 / 63.8 (14) | 366 / — | 746 / — | 1050 / — | 2090 / — | 3200 / — |
| gap 0.01 d | 871 / — | 1380 / — | 3010 / — | 4330 / — | 8700 / — | 13400 / — |
| gap 0.001 d | 1600 / — | 2510 / — | 5610 / — | 8220 / — | 16200 / — | 24800 / — |
| far | 2.47 / 0.488 (2) | 3.20 / 0.488 (2) | 3.98 / 1.43 (4) | 6.19 / 5.28 (6) | 10.8 / 9.25 (8) | 16.6 / 22.2 (10) |

PEAKMOM leads on ST (7.4 to 1,800 times) and EA (1.8 to 44) at every target. Bempp-cl leads on VA at $10^{-3}$,
$10^{-4}$, $10^{-6}$ and $10^{-10}$ (2.8, 4.1, 1.6, 2.7; a tie at $10^{-8}$), on the gap $0.5d$ to $10^{-6}$ (5.0,
8.4, 1.6), on the gap $0.1d$ at $10^{-3}$ (4.0) and on the far pair to $10^{-10}$ (5.1, 6.6, 2.8, 1.2, 1.2); PEAKMOM
leads at the other targets or alone meets them. Repeat runs of five entries spread by up to 16 % (50 % on ST at order
12), so the far pair's leads of 1.2 lie within it. Bempp-cl's one regular rule does not converge on near
pairs, and its error there is erratic in the order: order 16 alone meets $10^{-4}$ at $0.1d$; orders 7 and 19 meet
$10^{-3}$ at $0.01d$, order 20 errs by $6.5\times10^{-3}$; orders 16 and 20 meet it at $0.001d$, orders 17 to 19 miss
it tenfold. At its default orders (4 and 4) Bempp-cl's error is $1.6\times10^{-4}$ (ST), $1.7\times10^{-4}$ (EA),
$1.1\times10^{-6}$ (VA), $3.3\times10^{-5}$, 3.5 %, 12 % and 14 % at the gaps $0.5d$ to $0.001d$ and
$8.1\times10^{-7}$ on the far pair.

Table 5.2: SCUFF-EM at its one accuracy, and PEAKMOM at the loosest tol of table 3.1 that meets it. Measured on
2026-10-09.

| pair | SCUFF-EM $\varepsilon_B$ | SCUFF-EM µs, fresh cache | SCUFF-EM µs, cache filled | PEAKMOM µs (tol) |
|---|---|---|---|---|
| ST | 5.6e-16 | 371 | 371 | 14.0 ($10^{-12}$) |
| EA | 1.2e-7 | 11400 | 30.5 | 110 ($10^{-6}$) |
| VA | 4.4e-7 | 103 | 32.9 | 40.1 ($10^{-4}$) |
| gap 0.5 d | 7.8e-8 | 41600 | 31.2 | 12.4 ($10^{-4}$) |
| gap 0.1 d | 3.9e-8 | 97100 | 30.2 | 746 ($10^{-6}$) |
| gap 0.01 d | 7.6e-8 | 93800 | 30.2 | 3010 ($10^{-6}$) |
| gap 0.001 d | 6.4e-8 | 92800 | 30.2 | 5610 ($10^{-6}$) |
| far | 8.1e-7 | 21.0 | 21.0 | 2.47 ($10^{-3}$) |

At one frequency PEAKMOM is faster on every pair: 26 times on ST, 104 on EA, 2.6 on VA, 17 to 3,400 on the gap pairs
and 8.5 on the far pair, where at tol $10^{-3}$ its block and SCUFF-EM's agree to $8\times10^{-13}$; SCUFF-EM's
adaptive cubature of the static integrals costs 42 to 97 ms per gap pair. With the cache filled SCUFF-EM's cost no
longer depends on the gap: about 30 µs at $\varepsilon_B$ of $4\times10^{-8}$ to $4\times10^{-7}$, 3.6 times below
PEAKMOM on EA, 1.2 on VA and 25, 100 and 186 times at the gaps $0.1d$, $0.01d$ and $0.001d$, while PEAKMOM's cost
grows as the gap closes (34.5 µs at $0.5d$ to 5.6 ms at $0.001d$, tol $10^{-6}$); PEAKMOM still leads on ST, the gap
$0.5d$ and the far pair. Singularity subtraction with cheap static integrals is the method to beat on close pairs.

## 6. Fill throughput on the PEC sphere

`fill.py`, on the icosphere of `kernel/validation/sphere.py` ($a = 1$ m): 1280 and 5120 triangles, 1920 and 7680 RWG
unknowns, $ka = 4.8$ and $9.6$, mean edge $\lambda/8.7$. Matrices: the EFIE $\eta\langle f, \mathcal L f\rangle$, and
it with $\langle f, \mathcal K f\rangle$ (Bempp-cl's magnetic-field operator with its SNC dual is
$-\langle f, \mathcal K f\rangle$; the MFIE's identity term is left out). PEAKMOM: chunks of 256 triangles, the EFIE
from the pairs on and above the diagonal (`sym`), blocks assembled by NumPy. Bempp-cl 0.4.2: every pair, on OpenCL
through PoCL 3.0 in double precision, singular and regular orders equal (its Numba backend is 27 times slower). Error
(2.1) against PEAKMOM at tol $10^{-10}$, which Bempp-cl's order 10 meets to $9.0\times10^{-10}$ (EFIE) and
$8.2\times10^{-8}$ ($\mathcal K$) on the smaller sphere, so the fills are graded to $10^{-6}$ and $10^{-4}$ (the
larger sphere's orders stop at 6). Cost (2.3): whole fill per entry, best of three fills (two at 5120 triangles on
one thread, five on four), each after the previous matrix is freed, Bempp-cl's kernels compiled.

Table 6.1: EFIE fill, ns per entry at matched error: PEAKMOM at tol = target (in its calls) / Bempp-cl (order).
2026-10-09, `peakmom_v4.so` from `master` at 661dfac (kernel of 82c372c).

| triangles, threads | $10^{-3}$ | $10^{-4}$ | $10^{-6}$ |
|---|---|---|---|
| 1280, 1 | 488 (396) / 350 (3) | 613 (549) / 745 (4) | 703 (640) / 2931 (6) |
| 1280, 4 | 199 (117) / 134 (3) | 239 (160) / 218 (4) | 259 (189) / 795 (6) |
| 5120, 1 | 380 (313) / 412 (3) | 409 (347) / 626 (4) | 553 (487) / 1767 (6) |
| 5120, 4 | 154 (90) / 86 (3) | 161 (99) / 189 (4) | 192 (130) / 585 (6) |

Table 6.2: EFIE and $\langle f, \mathcal K f\rangle$, as table 6.1.

| triangles, threads | $10^{-3}$ | $10^{-4}$ |
|---|---|---|
| 1280, 1 | 1739 (1483) / 1807 (4) | 2405 (2138) / 7142 (6) |
| 1280, 4 | 618 (426) / 537 (4) | 786 (580) / 1970 (6) |
| 5120, 1 | 1494 (1133) / 1394 (4) | 1659 (1304) / 4024 (6) |
| 5120, 4 | 642 (331) / 515 (4) | 674 (370) / 1284 (6) |

Errors: PEAKMOM's EFIE about $10^{-4}$, $3\times10^{-6}$ and $3\times10^{-8}$ at tol $10^{-3}$, $10^{-4}$ and
$10^{-6}$ ($8\times10^{-4}$ and $1\times10^{-5}$ with $\mathcal K$); Bempp-cl's $3\times10^{-4}$, $3\times10^{-5}$
and $3\times10^{-7}$ at orders 3, 4 and 6 ($6\times10^{-4}$ and $1.2\times10^{-5}$ at 4 and 6). Leads below 1.34, the
largest difference between repeat runs (34 % for Bempp-cl, 14 % for PEAKMOM), are ties.

- EFIE: Bempp-cl leads by 1.4 to 1.8 at $10^{-3}$ (a tie at 5120 triangles on one thread); PEAKMOM by 1.5 at
  $10^{-4}$ (5120, one thread; ties elsewhere) and by 3.0 to 4.2 at $10^{-6}$. From $10^{-3}$ to $10^{-6}$ PEAKMOM's
  fill grows 1.25 to 1.46 times, Bempp-cl's 4.3 to 8.4.
- With $\mathcal K$: a tie at $10^{-3}$; PEAKMOM leads by 1.9 to 3.0 at $10^{-4}$.
- PEAKMOM's EFIE computes half the pairs; per pair Bempp-cl's order 3 costs about half as much at 5120 triangles on
  four threads. The serial NumPy assembly is 9 to 24 % of PEAKMOM's fill on one thread and 26 to 48 % on four; its
  calls run 3.4 to 3.8 times faster on four threads than on one.

Table 6.3: PEAKMOM's whole fill at tol $10^{-3}$ on one thread (in its calls) against the published serial fills of
EMK and Feko ([1] Table 6.1, i7-8700K; indicative, 2.4.4).

| EMK model, unknowns | EMK ns | Feko ns | PEAKMOM / EMK | PEAKMOM / Feko |
|---|---|---|---|---|
| all eight, 750 to 43,692 | 18.7 to 67.6 | 597 to 695 | 5.6 to 26 (4.6 to 21) | 0.55 to 0.82 (0.45 to 0.66) |
| bowtie, 1545 (1280 triangles) | 36.4 | 661 | 13 (11) | 0.74 (0.60) |
| cow, 8555 (5120 triangles) | 20.6 | 617 | 18 (15) | 0.62 (0.51) |

EMK targets four digits; its rules reproduced on the smaller sphere (3 points per triangle beyond three edge lengths,
7 within, touching pairs exact) err by $2.8\times10^{-5}$, between PEAKMOM's $1.0\times10^{-4}$ at tol $10^{-3}$ and
$2.9\times10^{-6}$ at $10^{-4}$, so the $10^{-3}$ column favours PEAKMOM. One call over all the smaller sphere's
pairs, the form of this project's first estimates (443 and 1063 ns at $10^{-3}$ and $10^{-6}$), costs a tenth to a
fifth more than chunked calls. On one thread B14 leaves the fill unchanged at $10^{-3}$ (calls 390 and 400 ns at
5b12935 and 82c372c) and takes 23 % off at $10^{-6}$ (901 and 691). WIPL-D's fills, of higher-order entries, have no
RWG counterpart.
