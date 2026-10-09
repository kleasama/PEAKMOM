# PEAKMOM 1.2

Galerkin Method-of-Moments integrals for flat triangles, delivered as a self-contained C-ABI shared
library (`peakmom.so`, `.dylib` or `.dll`; Fortran 2018, no dependencies beyond the compiler runtime). A triangle pair,
a complex wavenumber, a basis and an operator mask go in; singular, near-singular and regular
integrals come out with an error estimate that is checked against the requested tolerance. Mesh
handling, assembly and solvers stay with the caller.

## Conventions

| Item | Definition |
|---|---|
| Time dependence | e<sup>−iωt</sup>; Green function g = e<sup>ikR</sup>/(4πR), any complex k |
| Triangle | 9 doubles, vertex by vertex; normal n̂ = (p₂−p₁)×(p₃−p₁)/‖·‖; edge l runs p<sub>l+1</sub>→p<sub>l+2</sub> |
| Nodal shapes | order p ≤ 3, M = (p+1)(p+2)/2; nodes: vertices, edge-l interior nodes from p<sub>l+1</sub>, interior (lexicographic) |
| Arrays | column-major, 0-based indices, complex outputs as `double _Complex` |
| A, C | ∫<sub>T</sub>N<sub>i</sub>∫<sub>T′</sub>g N<sub>j</sub>, ∫<sub>T</sub>N<sub>i</sub>∫<sub>T′</sub>∂g/∂n′ N<sub>j</sub> (M×M) |
| B<sup>(l)</sup>, D<sup>(l)</sup> | ∫<sub>∂lT</sub>N<sub>i</sub>∫<sub>T′</sub>g N<sub>j</sub>, ∫<sub>∂lT′</sub>N<sub>j</sub>∫<sub>T</sub>g N<sub>i</sub> (M×M×3) |
| Operators | ⟨t,𝓛b⟩ = −ik[∫∫t·b g − k⁻²∫∫(∇·t)(∇′·b) g]; n×𝓛 and n×𝒦 test with n̂×t; 𝒦b = ∫∇g×b dS′ |
| K jump | blocks return the principal value zk and i4 = ∫<sub>T</sub>t·(n̂′×b); K<sup>±</sup> = zk ∓ ½ i4 (i4 ≠ 0 only for T = T′); PMCHWT adds no i4, the jumps of the two media cancel |
| Point potentials | S<sub>j</sub>, S′<sub>j</sub> = ∫∂g/∂n′N<sub>j</sub> (principal value in plane), ∇S<sub>j</sub> (off the closed source triangle) |
| Plane-wave moments | P<sub>j</sub>(d̂) = ∫<sub>T′</sub>N<sub>j</sub> e<sup>ik d̂·r′</sup> dS′ (absolute coordinates) |

For a PEC scatterer with RWG t = b = f: η⟨f,𝓛f⟩ I = ⟨f,E<sup>inc</sup>⟩ (EFIE) and
(zk<sub>n×</sub> + ½ i4<sub>n×</sub>) I = ⟨f, n̂×H<sup>inc</sup>⟩ (MFIE, outward n̂).

## API

`peakmom.h` declares the entries and the status, family, part and operator constants.

```c
typedef struct { double tol, far_ratio, snap; int fixed_order, threads; } peakmom_opts;

int peakmom_version(int *major, int *minor, int *patch);
int peakmom_get_last_error(char *buf, int buflen);              /* this thread's last message */
int peakmom_opts_default(peakmom_opts *o);
int peakmom_basis_builtin(int family, const double *v9, int *p, int *nbf,
                          double *fk /*3,3,3*/, double *df /*3,3*/, double *dnxf /*3,3*/);
int peakmom_eval_moments_pair(const double *vt, const double *vs, double kre, double kim, int p, int parts,
                              const peakmom_opts *o, double _Complex *A, double _Complex *B,
                              double _Complex *C, double _Complex *D, double *est);   /* parts: 1 A,2 B,4 C,8 D */
int peakmom_eval_point_moments(const double *vs, double kre, double kim, int p, int npts, const double *pts,
                               const peakmom_opts *o, double _Complex *s, double _Complex *sp,
                               double _Complex *gs, double *est);
int peakmom_eval_pw_moments(const double *vs, double kre, double kim, int p, int ndir, const double *dirs,
                            const peakmom_opts *o, double _Complex *pmom, double *est);
int peakmom_eval_tested_pair(const double *vt, const double *vs, double kre, double kim,
                             int fam_t, int fam_s, int p, int nbf_t, int nbf_s,
                             const double *fkt, const double *dft, const double *dnxft,
                             const double *fks, const double *dfs, const double *dnxfs,
                             int ops, const peakmom_opts *o,                       /* ops: 1 L,2 nL,4 K,8 nK */
                             double _Complex *zl, double _Complex *znl, double _Complex *zk,
                             double _Complex *znk, double *i4k, double *i4nk, double *est);
int peakmom_eval_tested_pairs(int npairs, const double *vt /*9,n*/, const double *vs /*9,n*/, double kre,
                              double kim, int fam_t, int fam_s, int p, int nbf_t, int nbf_s,
                              /* tables (..,n) or NULL */ ..., int ops, const peakmom_opts *o,
                              /* blocks (nbf_t,nbf_s,n) */ ..., double *est /*n*/, int *status /*n*/);
int peakmom_eval_tested_blocks(int nt, const double *vt /*9,nt*/, int ns, const double *vs /*9,ns*/,
                               ..., /* tables (..,nt), (..,ns) or NULL */ ..., int ops, int sym,
                               const peakmom_opts *o, /* blocks (nbf_t,nbf_s,nt,ns) */ ...,
                               double *est /*nt,ns*/, int *status /*nt,ns*/);
```

| Field | Default | Meaning |
|---|---|---|
| `tol` | 1e-8 | target relative accuracy; `est` is the achieved estimate |
| `far_ratio` | 0.25 | distance/diameter below which a non-touching pair takes the near path |
| `snap` | 1e-10 | vertices of the two triangles within `snap`·diam are the same vertex (0: default) |
| `fixed_order` | 0 | > 0: one fixed quadrature order, capped at the top rule of the path (far degree 40, touching and near order 32), no estimate (`est` = −1); −1: the a-priori order of every path, one evaluation, `est` the tolerance it was chosen for (a rounding floor or a near remainder above it is still reported, status 5) |
| `threads` | 0 | threads for batched, point and plane-wave calls (0: `OMP_NUM_THREADS` if set, else the CPUs available to the process) |

`fixed_order` = −1 trades the accuracy contract for speed, and pays only at tight tolerances:
the symmetric L fill of the 1280-triangle sphere at tol 1e-6 goes 1090 to 834 ns a cell on one
thread (149 to 117 on 24) and the L|nK fill 4145 to 2741, while at tol 1e-3 it is 6% *slower* than
the ladder, which finds the rules two and four degrees below the model sufficient where the model,
calibrated on the worst shapes, will not say so. Its error is unbounded: over 400 random far pairs
against degree 40 it misses `tol` by 11 to 18 times between 1e-3 and 1e-6 and by 690 times at 1e-8,
against 0.18 `tol` for the ladder. Ask for one to one and a half decades tighter than the answer
needs.

Families: 0 caller tables (p ≤ 3, nbf ≤ 20; fk = f(p<sub>j</sub>), df = ∇·f, dnxf = ∇·(n̂×f) at the
nodes), 1 RWG, 2 n̂×RWG. Status: 0 ok, 1 null argument, 2 invalid argument (also |k|·diam > 1e8, `fixed_order` outside −1..64),
3 non-finite input or result, 4 degenerate triangle, 5 tolerance not met (best values and estimate
returned), 6 coplanar triangles with overlapping interiors whose overlap polygon is degenerate. Unrequested
outputs may be NULL. Pairs are independent and thread-safe; batched calls are bitwise identical for
any thread count. `peakmom_eval_tested_blocks` evaluates every pair of two triangle lists with
per-triangle tables; `sym` = 1 (one list, one family, ops within L and K) computes the pairs
(it, is ≥ it) and fills the rest with the transposes. Batched calls share one pool of parked threads, started on demand and safe at
process exit and from any calling thread; a batched call that finds the pool busy with another
thread's call runs on its own thread.

| Language | Binding | Tutorial program (the same PEC plate, the same RCS; run by `ctest`) |
|---|---|---|
| C, C++ | `peakmom.h` (`peakmom_complex` is `double _Complex` in C, `std::complex<double>` in C++) | `examples/plate.c`, `plate.cpp` |
| Fortran | `peakmom.f90`, an interface module compiled with the caller: whole arrays, optional outputs by keyword | `examples/plate.f90` |
| Python | `peakmom.py` (ctypes, NumPy; `pip install .` at the repository root) | `examples/plate.py` |
| MATLAB, Octave | `peakmom_mex.c`, the gateway `r = peakmom(cmd, ...)` (interleaved complex API: MATLAB R2018a or later, Octave 8.4 or later, no separate-complex path; `build_mex.m`); it loads the library next to itself | `examples/plate.m` |

The step-by-step tutorial is Chapter 2 of `../docs/peakmom.tex`.

## Integration

| Pair class | Method | Estimate |
|---|---|---|
| Self, common edge, common vertex (shared within `snap`·diam) | relative-coordinate pyramid maps, radial variable integrated exactly, panelled sinh maps about each face's closest approach | a-priori order and one more |
| Contact beyond the shared vertices (a vertex on an edge or face, edges crossing or piercing, within `snap`·diam) | both triangles split at the contact points into pieces that share them exactly; the moments of the pieces mapped through the parent shapes and summed | summed absolute changes of the pieces over the size of the sum |
| Coplanar overlap (a vertex inside the other triangle, or edges crossing properly) | the overlap polygon (clipping) fanned, the rest of each triangle swept about its centroid; every piece pair coincides, touches or is apart; C = 0, the identity term over the overlap | as for contact; a piece pair without a result (change above 1 or not finite) is left out and its reach counted |
| Near (distance < `far_ratio`·diam, or far degree > 40) | rules collapsed from the vertex of T farthest from T′ with sinh panels about the closest approaches of the rays to T′; inner potentials: even powers of ikR through the eighth in closed form (1/R … R⁵, w/R³ … wR⁵), smooth remainder by a rule of calibrated degree, checked against the rule six degrees away at the closest points and raised when it misses; a thin T′ (closed forms cancelling beyond tol/10, or beyond it through the k-series with the growth γ = (diam′ diam/2|T′|)^(p+1) of their shapes above 100) collapsed from its sharpest vertex with exact ray moments | a-priori order and one more, the remainder check and the floor of the potentials |
| Far | symmetric triangle rules (Dunavant to degree 17, node elimination for the even degrees 18 to 40: 67 to 294 points against the 100 to 441 of the collapsed product) starting against the rule two degrees below at the calibrated degree D (below distance ratio 1 after a guard rung from the rule below that) or, from ratio 1 for a pair that is not thin, at the least rule whose rule below an a-priori bound puts within tol, two degrees up at a time until met: two evaluations for most pairs | largest change of the last two steps, credited with the model rate (below distance ratio 1 the rate of a triangle side-on to an edge; from ratio 1 the previous change over its own span) |
| Far tested pairs | A and ∫∫N<sub>i</sub>∇g N<sub>j</sub> in one pass: 𝓛, n×𝓛, 𝒦, n×𝒦 need no edge integrals; every far pair of a tile (classified by the exact distance when the bounding spheres are closer than 4 diam) that shares the source triangle and the rule degree is integrated in one call, each with its own estimate | as far |
| Point potentials | decomposition about the closest point of T′, sinh maps, calibrated direct rules away from T′ | two successive orders |
| Plane-wave moments | collapsed Gauss at a calibrated order | `tol` |

Every estimate is at least 4.4e-16 · diam²/2A of the thinner triangle (the rounding of its area, which the
moments scale with), and the tested entries judge the composed nL, K and nK blocks themselves: their edge terms
cancel by the aspect ratio of a thin triangle, so each block is composed again from the edge moments of the rung
before, the change is its estimate, and the edge moments are refined once when it exceeds `tol`.
All computation is done in pair-local coordinates and no pair allocates; only the point and plane-wave entries
allocate, one array of estimates per call.
A grid call hands out tiles of up to 16 test by 4 source triangles, so a triangle is checked and its family built
once per tile (the family carries the normal and the diameter of its triangle); a pair gets the same values alone or
in a group, and the single-pair, stacked and grid entries stay bitwise equal.

## Measured

Against `validation/reference.py` (27 cases: k ∈ {0, 2−0.4i, 10}, p ≤ 3, all blocks; `test/reference.txt`), one thread, 1.2.0:

| | tol 1e-6 | tol 1e-8 | tol 1e-12 |
|---|---|---|---|
| Worst error, touching and far pairs | 1.7e-7 | 5.7e-9 | 2.3e-13 (status 5 on the side-by-side slivers: est 2.8e-11 at their rounding floor, error 1.8e-13) |
| Worst error, near pairs | 1.2e-8 | 5.3e-10 | 3.4e-13 (status 5 at k·diam = 12) |
| Status OK with error above 10 tol | 0 | 0 | 0 |

Far pairs (20000 random pairs of five shapes, ratios 0.25 to 32, k·diam ≤ 12, p = 1..3, A, B, C, D, tol 1e-4 to
1e-12) against degree 40, 1.3: 9 status-0 results above tol, at most 1.6 tol, each at or below its error in 1.2.0
(1.2.0: 87, at most 6.9 tol), every error above 1e-12 within 3.1× of `est`; of the 7776 cases of `stress.py far`
(needles, a small triangle facing an edge) 7 far pairs at gap/diam 0.26 to 0.3 up to 1.8 tol, and 14 near pairs
below 0.25 diam up to 2.9 tol (the near route's estimate).
Random pairs (2000 common-edge, common-vertex and near pairs of three shapes including a sliver, and 4280 near
pairs at gaps from 0.002 to 0.25 diam with random, hovering and offset placements; k·diam ≤ 12, p = 1 and 3,
tol 1e-4 to 1e-12) against fixed order 40: no block above 10 tol with status 0 (1.5 tol for the touching pairs),
`est` within 10× of the error (4× for the touching pairs). Coplanar overlaps (1000 random shifts and
rotations, p = 1..3) agree with the swapped evaluation to 1e-8 and with the near evaluation of the pair
lifted by 1e-6 diam to 3e-6; 3% report status 5 with the estimate within 5x of the error, none status 0
with an error above tol.
Near pairs with thin sources (60 random pairs of regular, needle and cap triangles of aspect up to 1e5 at gaps of
0.02 to 0.24 diam, k·diam 2.4 to 24, p = 1..3, tol 1e-6 to 1e-12; 2160 runs against exact ray moments), 1.3: no
status 0 above tol (1.2.0: 16, up to 15 tol); 31 runs at tol 1e-9 and 1e-12 report status 5, 29 of them within
tol, as a source kept on its closed forms reports 1e-15 γ σ, two decades above its loss in the median. Sharpening
that floor is K13's; the threshold γ > 100 is measured on the instruction gate's overlap and piercing pairs, whose
thin pieces took exact ray moments from γ > 10 for 13 % and 3 % more instructions, not derived.

Microseconds per L|nK half-RWG pair, diam 1.2, one thread, `peakmom_v3.dll` (`validation/bench.py`):

| pair | k·diam 2.4, tol 1e-6 | k·diam 2.4, tol 1e-8 | k·diam 24, tol 1e-8 |
|---|---|---|---|
| self | 6.8 | 7.1 | 10.0 |
| common edge | 74 | 85 | 309 |
| common vertex | 121 | 158 | 1450 |
| near (0.1 diam gap) | 493 | 820 | 21400 |
| far (3 diam) | 8.6 | 13.7 | 367 |

At k·diam 0.3 and tol 1e-6 the touching pairs cost 7.0, 73 and 246 µs and a near pair 468 (a mesh of lambda/20 elements is there): below
k·diam 0.5 every lane of a strip takes the small-argument series, and what is left above the k·diam 2.4 column is a
third ladder step on a common-vertex pair, whose C and edge moments improve every second order (a Gauss parity).

A point potential of that triangle costs 41 µs at 0.15 diam and 3.0 at 3 diam (tol 1e-6); its ray moments
run over strips of nodes. On the Linux host of the 1.1 and 1.2 series (2 vCPU with AVX-512, `peakmom_v4`) the
same pairs cost 9.4 / 98 / 154 / 744 / 9.8 µs at k·diam 2.4, tol 1e-6 in 1.2.0 (1.1.0: 9.5 / 100 / 157 / 721 /
10.2; 1.0.0: 9.1 / 90 / 168 / 829 / 14.4) and the 1280-triangle sphere L|nK fill 6.1 µs per pair on one thread
(1.1.0 6.1, 1.0.0 7.3); `../docs/HANDBOOK.md` chapter 8 has the tables and the instruction counts.

The 5120-triangle sphere (ka 4.5, 26 million pairs, almost all far, tol 1e-6): 2.6 µs per L|nK pair on one thread,
0.36 µs on 24 (8 performance and 8 efficiency cores), 0.090 µs for the symmetric EFIE fill; the thread pool reaches 88%
of the throughput of as many independent processes.
PEC sphere EFIE, MFIE and CFIE agree with the Mie series to the discretization error of the facets.

## Build

```sh
cmake --preset release && cmake --build --preset release && ctest --preset release
make -C .. all        # the whole pipeline from the repository root: clean, build, test, bench, validate
```

Toolchain: gfortran ≥ 13 and gcc (C11), CMake ≥ 3.21, Ninja, on Linux, macOS or Windows (presets `release`,
`debug`, `coverage` take the compilers from the PATH; `release-tdm`, `debug-tdm` the bundled TDM-GCC of
`../thrdpt` on Windows). The libraries are copied to `../lib/` with the suffix of the platform (`.dll`, `.so`,
`.dylib`): `peakmom` (portable; the only one off x86-64), `peakmom_v3` for AVX2/FMA with `PM_V3` (default on: dense fills
1.2–1.4× faster, far pairs of high degree 2×), `peakmom_v4` for AVX-512 with `PM_V4` (default on; built with
`-mprefer-vector-width=256`, with which it runs at or below the AVX2 time where 512-bit vectors made it 27–64% slower on far pairs), and `peakmom.mex` when `mkoctfile` is found (MATLAB or Octave by hand:
`build_mex.m`, `mex -R2018a`, the interleaved complex API: MATLAB R2018a or later, Octave 8.4 or later). `peakmom_cpu_v4()` and `peakmom_cpu_v3()` answer 1 when
their own library needs at most that instruction set and the CPU has it, so `peakmom.py`, the gateway and a C
caller load the widest that answers yes, else `peakmom` (`PEAKMOM_DLL` overrides). The libraries round
differently (FMA, wider accumulators), each is deterministic for any thread count; `ctest` runs the suites
of those the host can execute. `-DPM_MARCH=...` changes the baseline target. `make coverage` builds the
`coverage` preset and reports the line coverage of `src/` (`validation/linecov.py`, gcov). `../docs/peakmom.tex`
is the textbook: theory, algorithms, implementation notes and limits.
The Fortran sources keep every line within 90 columns (enforced by the build).
`test/reference*.txt` come from `validation/reference.py` (an independent integrator without
singularity subtraction); `validation/sphere.py` compares EFIE, MFIE and CFIE solutions of a PEC
sphere and `validation/dielectric_sphere.py` the PMCHWT solution of a penetrable sphere (ε<sub>r</sub>,
μ<sub>r</sub>, loss tangents; `--sym 1` rotates the magnetic unknowns by i into the complex symmetric sPMCHWT,
filled from the pairs s ≥ t alone and solved by LDL<sup>T</sup>) with the Mie series; `run_pec_sphere_demo.py`, `run_dielectric_sphere_demo.py`
and `run_pec_plate_demo.py` plot the solutions. `validation/stress.py` is the adversarial suite (invariances, geometry
and electrical-size torture, API contract, `--ref` against the independent integrator; a Markdown report with a
reproducer per finding) and `validation/emcc.py` solves the EMCC almond and ogive by EFIE, MFIE and CFIE.
`../docs/HANDBOOK.md` is the developer handbook: pipeline, control flow, data structures, the bug record of the 1.1 and 1.2 series,
the verification kit and the measured tables of this host.
`-DPM_PROFILE=ON` adds `profile_peakmom`, one single-threaded fill sampled at its program counter,
which `validation/profile.py` reports by routine and by line.
`cmake --install build/release --prefix <dir>` installs the libraries the host built, `peakmom.h`,
`peakmom.f90` (`share/peakmom/`), the Python package `peakmom` beside the libraries (`PYTHONPATH=<dir>/lib`,
`bin` on Windows) and a package config: `find_package(peakmom 1.2)` gives
the target `peakmom::peakmom` with its include directory (the CPU-specific libraries sit beside it for a
loader of the caller's own). `make memcheck` runs the SSE2 test binaries under valgrind and `make bench-instr`
counts their instructions per pair class under callgrind, the load-independent gate of a performance
change; `.github/workflows/ci.yml` builds and tests on Ubuntu (with Octave, the quick stress suite and the package
from a venv; memcheck and the instruction-count gate in jobs of their own), macOS and Windows.
