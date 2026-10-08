# PEAKMOM against the state of the art

Where PEAKMOM 1.2 stands among method-of-moments integrators and solvers, in accuracy and in cost. Codes that
build here run on this host with the same pairs, meshes and tolerances as PEAKMOM; commercial codes enter with
their published figures, each with its hardware and source. Chapters 3 to 8 and the grade table come one step
at a time (`PROGRESS.md` §1.3.5). Equations are numbered (c.n) by chapter; the operators are those of
`kernel/PEAKMOM_KERNEL.md` ($e^{-i\omega t}$, $g = e^{ikR}/(4\pi R)$).

Host: Intel Xeon Processor @ 2.80 GHz (as `lscpu` reports it), 4 vCPU under KVM, AVX-512, 15 GB; gfortran and
g++ 13.3.0, Python 3.13, NumPy 2.5; PEAKMOM `master`, the library the loader picks.

## 1. The field

### 1.1 Codes

| code | kind | touching and near pairs | accuracy control | publishes | enters |
|---|---|---|---|---|---|
| PEAKMOM 1.2 (BSD-3) | pair-integral library; RWG, $\hat n\times$RWG, nodal shapes to order 3; $\mathcal L$, $\mathcal K$ blocks and their moments | touching: Duffy coordinates about the shared simplex with sinh-mapped panelled levels; contacts and overlaps: conforming splits; near: collapsed sinh rules over exact potentials | `tol` per pair, every block with `est` and a status | µs per pair, fill per pair, sphere against Mie (`kernel/PEAKMOM_KERNEL.md`) | measured |
| EMK (P. I. Cilliers, PhD, Stellenbosch University, March 2023, supervisor M. M. Botha [1]; not public) | C/C++ RWG EFIE MoM, symmetric fill (upper blocks), MKL Bunch–Kaufman, shared-memory threads, AVX2 with four source triangles per vector | $1/R$ and $R$ extracted, inner integrals analytic, outer Gauss for every pair including self; 7-point rule within about three edge lengths, 3-point beyond | fixed rules; four significant digits judged sufficient | fill and solve times against FEKO on eight models, parallel speed-ups (i7-8700K; [1] Table 6.1, Fig. 6.4) | published |
| Feko (Altair, now Siemens) | RWG MoM, MLFMM, ACA, higher-order bases, GPU LU | not published | not published | total time and memory; no fill time | published |
| WIPL-D Pro | higher-order bases on quadrilaterals; CPU fill, GPU LU | not published | not published | CPU fill and GPU inversion times with hardware | published |
| HFSS-IE (Ansys) | integral-equation region, ACA, MLFMM | not published | adaptive mesh | total time | published |
| CST I-solver (Dassault) | MoM and MLFMM, elements to third order | not published | not published | total time | published |
| TICRA higher-order MLFMM | higher-order MoM and MLFMM, derived from GRASP | not published | expansion order | sphere RMS error against Mie with time and memory [2] | published |
| Bempp-cl 0.4.2 (MIT) | Galerkin BEM in Python (Numba, OpenCL); Maxwell RWG and SNC spaces | touching: Sauter–Schwab regularised Gauss; every other pair: the regular rule | fixed orders, default 4 (singular) and 4 (regular); no near class | assembly plots, no absolute times | measured |
| DIRECTFN (A. G. Polimeridis et al.; GPL-3, LGPL-3) | touching-pair integrator, triangles and quadrilaterals | fully numerical: singularity cancellation, then four 1-D Gauss rules | Gauss order $N$ per dimension | convergence against $N$ | measured on self, edge and vertex pairs |
| DEMCEM (Polimeridis, Mosig et al.; LGPL-3+) | touching-pair integrator | direct evaluation: the 4-D integral reduced to smooth 1-D (self) and 2-D (edge, vertex) integrals | Gauss order per dimension | convergence against order | measured on self, edge and vertex pairs |
| SCUFF-EM 0.96 (M. T. H. Reid; GPL-2+) | BEM library; RWG EFIE, PMCHWT | self pairs, and touching pairs at $\lvert k\rvert\rho > \pi$ ($\rho$ the larger panel radius): generalised Taylor–Duffy; other pairs within four panel radii: the leading terms of $e^{ikR}/R$ subtracted (static integrals by Taylor–Duffy), the rest by fixed cubature | Taylor–Duffy adaptive to its own tolerance; cubature fixed | none for the pair integrals | measured |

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
tol $10^{-14}$, and `kernel/validation/reference.py` (no singularity subtraction) or DIRECTFN at its top order. A
pair whose routes agree less well is graded only at targets at least 100 times above their agreement.
Cost is µs per pair on one thread, the best of repeated calls on a batch of copies of the pair, each code timed
around its own per-pair entry.

### 2.2 Matched accuracy

A code of fixed rules cannot know its error; it is credited with the cheapest order that meets the target
$\varepsilon$ (an oracle its user does not have). PEAKMOM is shown twice: at tol $= \varepsilon$ (what a user
pays, with the error it achieves) and at the largest tol that still meets $\varepsilon$ (the oracle cost).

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
