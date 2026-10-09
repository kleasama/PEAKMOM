# PEAKMOM calibrated mode

Quadrature orders from measured tables in place of the per-pair certificate: the parameters of the tables,
the error statistic that accepts them, the populations they are measured on, the option that selects them,
what the kernel must change and what it buys. Steps F1–F10 are in `PROGRESS.md` §1.3.6. Equations are
numbered (c.n) by chapter; "handbook (3.4)" and "handbook §3.4" refer to `HANDBOOK.md`, Note n and rank n to
`RESEARCH.md`; symbols are listed in §2.

Host: Intel Xeon Processor @ 2.10 GHz, 4 vCPU, AVX-512; gfortran 13.3.0, NumPy 2.5.3. Pilot of F1: the library
of e69f8d7, instructions of the SSE2 library under callgrind, the times of §6 of the AVX-512 library on one
thread; scripts, data, logs and `lscpu.txt` in `/mnt/project-files/calibration/f1-pilot/`.

## 1. Premise

### 1.1 Where the fill goes

Table 1.1. Instructions on the level-3 icosphere of `sphere.py` (1280 triangles, 1920 RWG functions, $ka = 4.8$,
$\kappa_d \le 0.79$; 810,910 far and 8,930 touching pairs), $\mathcal L$ by `peakmom_eval_tested_blocks`,
symmetric. The far pair is the fill less its touching pairs (run alone at the same options) over 810,910 pairs.

| tol | mode | fill, $10^9$ | far pair, $10^3$ | touching pair, $10^3$ |
|---|---|---|---|---|
| $10^{-3}$ | certified (`fixed_order` 0) | 14.02 | 13.6 | 337 |
| | `fixed_order` −1 | 11.47 | 12.2 | 179 |
| | `fixed_order` 4 | 10.35 | 10.4 | 213 |
| | `fixed_order` 2 | 7.37 | 7.5 | 143 |
| $10^{-6}$ | certified | 29.68 | 26.4 | 923 |
| | −1 | 29.93 | 32.3 | 419 |
| $10^{-8}$ | certified | 54.34 | 53.5 | 1223 |
| | −1 | 33.04 | 34.6 | 559 |

The far pairs at `fixed_order` 2, 4 and 5 give (`fit_far.py`, residuals below 2 instructions)

$$ \mathcal W_\text{far}(d) = \mathcal W_0 + \mathcal W_1\,|\mathcal Q_d|^2,\qquad \mathcal W_0 = 6555,\quad
 \mathcal W_1 = 107.2 \text{ instructions}. \tag{1.1} $$

1. At $10^{-3}$ the far pairs from $r_s = 1$ (98 %) are accepted on the rule of degree 4, the nearer ones
   higher. Every far pair ends at most $6.7\cdot10^{-6}$ from the reference, 150 times below tol (Table 3.2),
   every touching pair at most $2.0\cdot10^{-4}$, 5 times below (common vertex; self $2.0\cdot10^{-5}$, common
   edge $5.2\cdot10^{-6}$; `pilot_touch.py`). The certificate is 26 % of the fill: the lower rung and the
   ladder take 3.2 k of a far pair's 13.6 k, the lower touching order 124 k of a touching pair's 337 k.
2. One rule of degree 2, all the error needs from $r_s = 2$, costs 7.5 k, of which $\mathcal W_0$ = 6.6 k is
   fixed work no table removes: classification, family tables, node mapping, reduction, compose, store (Note 8,
   Table 8.1). Note 8's leaner pair and per-triangle tables take it to about 3.0 k (§6, §7).
3. The −1 mode of 1.2 (the model degree $D$ of handbook (3.4), the touching order $n_1$ of handbook (3.2),
   `est` = tol) is not fast at every tol: at $10^{-6}$ its far pairs cost more than certified ones, and its
   touching orders miss tol 10–200 times (handbook §3.4).

### 1.2 A-priori rules elsewhere

Table 1.2. What sets the rule of a pair that is not touching (codes read where public).

| code | rule | parameters | digits | evidence |
|---|---|---|---|---|
| EMK [1] | singular quadrature in contact, 7 points within about three edge lengths, 3 beyond | distance over edge | 4 | against FEKO on its models |
| BEM++ 3 [2] | order 4 to 2 sizes, 3 to 4, 2 beyond; singular order 6 | centroid distance over the larger size | — | none |
| bempp-cl [3] | order 4 (6 points) for every pair that shares no vertex | — | — | none |
| SCUFF-EM [4] | 6 points (degree 4) beyond 4 radii; 78 (degree 20) where $\|k\|\rho > \pi$; Taylor–Duffy with common vertices | centroid distance over radius, $\|k\|\rho$ | — | none |
| BEAST.jl [5] | Sauter–Schwab when touching; singularity extraction, 12–13 points, at a distance below $0.8\sqrt{\text{area}}$ and $0.2/\|k\|$; 3–4 points beyond | distance, area, $\|k\|$ | — | none |
| Bembel [6] | Gauss degree per pair from an analytic-kernel bound [7], the quadrature error held below the discretisation error | level, gap, operator order | set by the discretisation error | proof |
| FEKO, WIPL-D, CST | not published | — | — | — |

None publishes an error measured per cell or a margin; "three to four digits" is an assertion [8]. This mode
measures its table.

## 2. Parameters

From the handbook: the centroid $c_T$ and radius $\rho_T$ of a triangle, the larger diameter $d_m$ of a pair and
its bounding-sphere gap ratio $r_s$ (handbook (2.1)), the gap ratio $r$ by the exact distance (handbook Algorithm 2.2),
$\kappa_d = |k|\,d_m$ (handbook §3.3), the far degree $d$ (handbook §3.4), the touching order $n$ (handbook (3.2)),
$L = \log_{10}(1/\text{tol})$ (handbook (3.6)), the conditioning $\kappa = \max(\kappa_T, \kappa_{T'})$ and the rounding
floor $\varepsilon_\kappa$ (handbook (3.8)).
$r_s$ is a lower bound of $r$ from per-triangle data alone (no `tri_dist`).

Table 2.1. Symbols of this note.

| symbol | meaning | from |
|---|---|---|
| $\bar L$ | digit row of a tol | (2.1) |
| $\mathcal C$ | cell: route, $\bar L$, block family and one bin of each axis of Table 2.2 | Table 2.2 |
| $\text{err}$ | error of a block, $\text{err}_d$ of a pair at degree $d$, $\text{err}_{\mathcal C}$ of a cell | (3.1), (3.2) |
| $d_{\mathcal C}$, $n_{\mathcal C}$ | degree, touching order of a cell | (3.3) |
| $\zeta$ | margin of a table | (3.5) |
| $\mathcal Q_d$ | far rule of degree $d$, $\|\mathcal Q_d\|$ its points: 3, 6, 7, 12, 16 at $d$ = 2, 4, 5, 6, 8 | handbook §3.4 |
| $\mathcal W$ | instructions: $\mathcal W_\text{far}$ of a far pair, $\mathcal W_0$ and $\mathcal W_1$ its fixed and per-point-pair parts, $\mathcal W_\text{t}$ of a touching pair, $\mathcal W_\text{cert}$ of the pairs on the certified route, $\mathcal W$ of a fill | (1.1), (6.1) |

A tolerance takes the digit row

$$ \bar L = \min\big(\{3, 4, 6, 8\} \cap [L, \infty)\big), \tag{2.1} $$

the stricter between two rows; below $10^{-8}$ there is none.

Table 2.2. Axes of the tables.

| axis | values | reason |
|---|---|---|
| route | far ($r_s \ge 0.25$); touching: self, common edge, common vertex | the two routes of a conforming mesh (the sphere has no near pair, Note 8) |
| digits $\bar L$ | 3, 4, 6, 8 | 3 the engineering default, 4 EMK's, 6 for ill-conditioned systems, 8 the default tol, where the certificate costs most (Table 1.1); none beyond 8: a row's references lie two digits below it and $\varepsilon_\kappa$ is $4.4\cdot10^{-13}$ at $\kappa = 10^3$ |
| blocks | $\mathcal L$; $n\times\mathcal L$, $\mathcal K$, $n\times\mathcal K$ | the second family needs up to two rules more (Table 3.1); a request takes the larger |
| $p$ | 1 | RWG and $n\times$RWG; $p = 2, 3$ certified until calibrated |
| $\kappa_d$ | $[0, 0.35)$, then doubling bins to 60 | sets the degree at large $r_s$, through the phase |
| $r_s$ | 0.25, 0.5, 1, 2, 4, 8, 16, $\infty$ | sets the degree at small $r_s$ |
| $\kappa$ | below `thin_cond` = 10; 10 to $10^3$ | thin pairs need at most two rules more, one from $r = 1$ in 192 of 200 cells (pilot); merged where they agree |
| angle | touching from 5°: between the half-planes at a common edge (180° flat), at a common vertex the least angle there between a point of $T$ and one of $T'$ | a nearly folded pair keeps the certified route |
| orientation | none | face-on (a normal within 60° of the line of the centroids) against side-on moves a cell of regular pairs by at most one rule from $r = 1$, two below (pilot) |
| loss | $\operatorname{Im} k \le 0.3\,\|k\|$ | cells sampled at $\operatorname{Im} k/\|k\|$ = 0, 0.1, 0.3 |

Outside the domain a pair takes the certified route: a far pair below $r_s = 0.25$ the certified far route (960
of the sphere's 810,910), a touching pair below 5° the certified touching route, and likewise near, contact,
piercing and overlap pairs, $\kappa > 10^3$, $\kappa_d > 60$, $\operatorname{Im} k > 0.3\,|k|$, $p > 1$, tol
below $10^{-8}$ and a cell whose degree would exceed 40 or order 32.

## 3. Error and acceptance

The error of a block $Z$ against its reference is the max-norm measure of `check_far` in `stress.py`, not the
sum-norm change $\delta$ of handbook (3.1); $\text{err}_d$ of a pair at degree $d$ is the largest over the
blocks it requests:

$$ \text{err}(Z) = \frac{\max_{ij} |Z_{ij} - Z^\text{ref}_{ij}|}{\max\big(\max_{ij} |Z^\text{ref}_{ij}|,\;
 10^{-3} \max_{ij} |\mathcal L^\text{ref}_{ij}|\big)}, \tag{3.1} $$

without the second term for $Z = \mathcal L$. References: degree 40 for far pairs, with degree 38 within
$10^{-\bar L - 2}$; certified $10^{-12}$ for touching pairs, with `reference.py` within $10^{-\bar L - 2}$. For a
cell $\mathcal C$ and a far degree $d$ (touching cells likewise with the order $n$):

$$ \text{err}_{\mathcal C}(d) = \max_{(T, T') \in \mathcal C} \text{err}_d(T, T'), \tag{3.2} $$

$$ d_{\mathcal C} = \min\{d : \zeta\, \text{err}_{\mathcal C}(d) \le 10^{-\bar L}\}, \tag{3.3} $$

then $d_{\mathcal C}$ made non-increasing in $r_s$ and non-decreasing in $\kappa_d$, $\bar L$ and the block family,
and

$$ \text{est} = \max\big(\zeta\, \text{err}_{\mathcal C}(d_{\mathcal C}),\; \varepsilon_\kappa\big), \tag{3.4} $$

$$ \zeta = \max\Big(3,\ \text{99th percentile over the cells and degrees of }
 \frac{\max(\text{err}_{\mathcal C'}, \text{err}_{\mathcal C''})}
 {\min(\text{err}_{\mathcal C'}, \text{err}_{\mathcal C''})}\Big), \tag{3.5} $$

$\mathcal C'$, $\mathcal C''$ a random split of $\mathcal C$ into halves. The maximum, never the mean: the contract
is per pair, and a mean hides the tail that reaches a solution. Each cell is sampled at its worst corner, $r_s$
at its lower and $\kappa_d$ at its upper edge, with interior pairs as a check. A table is accepted when a
held-out population (fresh seeds, ten times each cell), the corpora and the known worst cases of Table 4.1 hold
no pair above $10^{-\bar L}$ and none above its `est`; a failure raises the cell's rule by (3.3), never drops the
case, and adds optimiser starts over orientation and shape at that cell's corner (F3). A cell whose population
costs more at $d_{\mathcal C}$ or $n_{\mathcal C}$ than certified at the same tol takes the certified route.

Table 3.1. Pilot: least far degree by gap ratio $r$ (exact distance), $\zeta = 3$, monotone in $r$; the 1,200
regular pairs of 2,592 random, thin and adversarial pairs against degree 40 (rules to degree 24).

| $\kappa_d$ | blocks | $\bar L$ | 0.25 | 0.5 | 1 | 2 | 4 | 8 | 16 |
|---|---|---|---|---|---|---|---|---|---|
| 0.72 | $\mathcal L$ | 3 | 6 | 4 | 4 | 2 | 2 | 2 | 2 |
| | | 4 | 8 | 6 | 4 | 4 | 4 | 4 | 4 |
| | | 6 | 14 | 9 | 6 | 5 | 5 | 5 | 5 |
| | | 8 | 20 | 12 | 9 | 8 | 6 | 6 | 6 |
| | all four | 3 | 10 | 6 | 4 | 4 | 4 | 4 | 4 |
| | | 8 | > 24 | 17 | 12 | 8 | 8 | 6 | 6 |
| 2.4 | $\mathcal L$ | 3 | 6 | 5 | 4 | 4 | 4 | 4 | 4 |
| | | 8 | 20 | 14 | 10 | 9 | 9 | 9 | 9 |
| | all four | 3 | 10 | 6 | 5 | 5 | 5 | 5 | 5 |
| 7.2 | all four | 3 | 10 | 10 | 10 | 10 | 10 | 10 | 10 |
| | | 8 | > 24 | 17 | 17 | 17 | 17 | 17 | 17 |

The $\mathcal L$ row at $\bar L = 3$ is EMK's rule; the certified ladder accepts degree 4 or 5 over a lower rung
(Note 8). At $\kappa_d = 7.2$ the phase sets the degree at every $r$. Lossy pairs ($k\,d_m = 2.4(1 + 0.3i)$) take
at most one rule more than $\kappa_d = 2.4$. The halves of the pilot's cells (about 46 pairs each) give the
ratio of (3.5) a median of 1.55 and a 99th percentile of 12.4: hence corners and cells of thousands of pairs.

Table 3.2. Largest error (3.1) of the sphere's far blocks by $r_s$, against certified $10^{-11}$.

| $r_s$ | < 0.25 | 0.25 | 0.5 | 1 | 2 | 4 | 8–16 |
|---|---|---|---|---|---|---|---|
| pairs | 960 | 4,500 | 10,440 | 27,870 | 91,230 | 308,250 | 367,660 |
| degree 2 | $1.7\cdot10^{-3}$ | $1.7\cdot10^{-3}$ | $9.5\cdot10^{-4}$ | $8.5\cdot10^{-4}$ | $3.4\cdot10^{-4}$ | $1.9\cdot10^{-4}$ | $6.2\cdot10^{-5}$ |
| degree 4 | $4.2\cdot10^{-5}$ | $4.1\cdot10^{-5}$ | $2.5\cdot10^{-5}$ | $4.8\cdot10^{-6}$ | $9.6\cdot10^{-7}$ | $6.2\cdot10^{-7}$ | $1.3\cdot10^{-7}$ |
| degree 6 | $5.9\cdot10^{-7}$ | $5.1\cdot10^{-7}$ | $1.5\cdot10^{-7}$ | $1.6\cdot10^{-8}$ | $7.3\cdot10^{-10}$ | $1.3\cdot10^{-10}$ | $3.5\cdot10^{-11}$ |
| certified $10^{-3}$ | $2.3\cdot10^{-7}$ | $1.9\cdot10^{-7}$ | $6.7\cdot10^{-6}$ | $4.8\cdot10^{-6}$ | $9.6\cdot10^{-7}$ | $6.2\cdot10^{-7}$ | $1.3\cdot10^{-7}$ |

Table 3.1's $\bar L = 3$ row meets $10^{-3}$ on the sphere, with a margin of 2.9 at $r_s = 2$ against the 3 of
(3.5): the cells must be binned by $r_s$, as the kernel will look them up.

## 4. Populations

Table 4.1. Each set is a deterministic function of its seed.

| set | content | use |
|---|---|---|
| far cells | per cell, at its corner: random triangles below `thin_cond` and thin ones (cap, needle, sliver, height $10^{-3}$–$10^{-1}$ of the base), turned at random, placed along a random direction at the cell's $r_s$; real $k$ and $\operatorname{Im} k/\|k\|$ = 0.1, 0.3 | (3.2), (3.5) |
| adversarial far | the four families of `check_far` (needle above and beside its copy, edge facing its mirror, small triangle facing an edge) at every $r_s$ bin | worst orientation |
| touching | self, common edge, common vertex; angle 5° to 180° (§2); shapes and $\kappa$ as above | the touching order per cell |
| held-out | fresh seeds, ten times each cell | acceptance |
| corpora | `stress.py` far and touching sweeps inside the domain, the classes of `instr.json`, icosphere fills of levels 2–4 at $ka$ 1.2–19 | acceptance, cost |
| known worst | B14's far-silent reproducers (`/mnt/project-files/research/far-silent-pairs.json`, `contract`'s `far_needle_*` and `far_side_*`), B16's pairs at strong loss and at $\kappa_d = 60$ (`strong-loss.patch`), the gate's `gap` class (`gate-far-below.patch`; both in `/mnt/project-files/validation/`) | acceptance: inside the domain a failure raises its cell by (3.3), never excused; outside, the certified route |

## 5. The option

`fixed_order` = −1 becomes the calibrated mode; the fields of `peakmom_opts` and `opts_ok` stay as they are.

Table 5.1. Modes.

| `fixed_order` | orders | `est` | status 0 asserts |
|---|---|---|---|
| 0, certified | ladders (handbook §3) | handbook (3.5) and floors | `est` ≤ tol by the pair's own ladder (else 5) |
| −1, calibrated | $d_{\mathcal C}$, $n_{\mathcal C}$ of the cell; the certified route outside the domain | (3.4); certified outside | the table's acceptance: no held-out or corpus pair above $10^{-\bar L}$ or its `est`, not a certificate of the pair (5 when $\varepsilon_\kappa$ exceeds tol); certified outside |
| > 0, fixed | that order | −1 | nothing |

Handbook §3.8 gains the calibrated meaning of status 0 with the PR that lands the mode. The change of −1 from
1.2's trusted mode (model orders, `est` = tol) is visible to callers: calibrated orders and estimates, and the
certified route below $10^{-8}$, where the model orders miss tol; the 1.3.0 CHANGELOG is to state it, and
`BENCHMARKS.md` relabels its trusted rows at F10. The owner chose the calibrated default at ⟂F1:
`peakmom_opts_default`, now certified, switches at F10, once the accepted table is in the kernel and F9 has
measured it; the CHANGELOG states that too.

## 6. Cost

$$ \mathcal W = \sum_\text{far} \mathcal W_\text{far}(d_{\mathcal C}) + \sum_\text{touching}
 \mathcal W_\text{t}(n_{\mathcal C}) + \mathcal W_\text{cert}. \tag{6.1} $$

Table 6.1. Sphere of Table 1.1, projected by (6.1) (`project.py`): far degrees of the $\mathcal L$ rows of Table
3.1 at $\kappa_d = 0.72$ by $r_s$; the 960 pairs below $r_s = 0.25$ certified; touching pairs by class at the least
orders at $\zeta = 3$ that the sphere's own pairs need (own; `pilot_touch.py`: 3; 6; 8 self, 7 edge and vertex)
or the most that Note 2's random pairs at $|k| = 6$ ($\kappa_d$ 0.8–2.1) need (coarse; `touch_need.py` on the 44 of
its 150 edge and vertex pairs above $10^{-3}$ at status 0, Note 2 §2.8, and their 88 self pairs: self 4, 8, 10, edge 4, 8,
11, vertex 5, 9, 13), a class on the certified route where that is cheaper (§3: coarse vertex pairs at
$\bar L = 6$, edge and vertex at 8); $\mathcal W_1 = 107.2$; instructions as a fraction of certified at the same
tol. $\mathcal W_0$ = 3.0 k is Note 8's far pair after its steps L1–L6 (Table 8.1, scratch, 9.96 k) less its strip
products, reduction and ladder line, its node mapping (H3) and the exact distance.

| $\bar L$ | today's $\mathcal W_0$ = 6.6 k: own, coarse | $\mathcal W_0$ = 3.0 k: own, coarse | touching share at 3.0 k: own, coarse |
|---|---|---|---|
| 3 | 0.56, 0.64 | 0.36, 0.43 | 32 %, 43 % |
| 6 | 0.50, 0.64 | 0.41, 0.54 | 31 %, 48 % |
| 8 | 0.54, 0.65 | 0.49, 0.59 | 19 %, 34 % |

The touching cells of F4 decide between the columns: own where they separate what sets the order, coarse where
nothing does. Target, measured at F9 and not promised: the $10^{-3}$ fill of the level-3 sphere at about 118–146
ns per entry on this host (0.36–0.43 of the certified fill's 329–339 ns in `pilot_fill.json` and
`probe_fill2.log`, instructions taken as time; ns per entry $t/N^2$, $N = 1920$, as `BENCHMARKS.md`), against
EMK's 18.7–36 on a 3.7 GHz i7-8700K [1]. The touching pairs are then 38–63 ns of it; parity with EMK needs them
several times cheaper (rank 12), beyond this mode.

## 7. Kernel hand-off

Requirements for the specification of F7, through the coordinator; the kernel thread designs and implements.

| # | requirement | from |
|---|---|---|
| H1 | the tables as named module parameters: bin edges, $d_{\mathcal C}$, $n_{\mathcal C}$, $\zeta\,\text{err}_{\mathcal C}$, the domain bounds | §2, §3 |
| H2 | the calibrated far pair: $r_s$ and the table lookup, one rule, no lower rung, ladder or start, `est` by (3.4) | §2, §3 |
| H3 | per-triangle tables once per call or tile (points and weights per degree used, centred vertices of Note 8's (8.1), diameter, $\kappa$, centroid, radius), written before the parallel loop or by their work item, read-only afterwards | rank 16 |
| H4 | recommendation, the kernel's choice: the far pairs of a tile grouped by rule across source triangles, several sources per vector as EMK's four | [1] §4.4 |
| H5 | the touching route at the calibrated order, no lower order; the angle of §2 for its domain | §2, §3 |

A pair's blocks are bitwise the same alone and inside any block or tile, whatever the call's composition and
thread count; the certified mode keeps its results and cost (H3 may lower its cost); no ABI change.

## 8. Risks

| risk | guard |
|---|---|
| a pair inside the domain unlike every calibrated pair | corners, adversarial families, the known worst cases, $\zeta$, held-out acceptance; the certified mode one field away |
| a kernel change moves the errors under a fixed table | a held-out subset replayed by `ctest` per row (F9) |
| overlap with research | rank 13 stays the certified one-rule estimate, this mode its calibrated counterpart; rank 16's triangle tables are H3 |
| −1 slower below $10^{-8}$ | intended: the model orders miss tol there |
| no parameter separates the touching orders (F4) | coarse cells under the cost rule of §3, Table 6.1's coarse column |

## References

1. Cilliers, P. I. (2023). *Enhanced method of moments performance through efficient implementation and error
   estimation.* PhD thesis, Stellenbosch University; §4.2, §4.4, Table 6.1.
2. BEM++ 3.x: `global_parameters.cpp`, `context.cpp`, github.com/bempp/bempp-legacy.
3. Betcke, T. and Scroggs, M. W. (2021). Designing a high-performance boundary element library with OpenCL and
   Numba. *Comput. Sci. Eng.* 23(4), 18–28; `parameters.py`, github.com/bempp/bempp-cl.
4. SCUFF-EM: `PanelPanelInteractions.cc`, `AssessPanelPair.cc`, github.com/HomerReid/scuff-em.
5. BEAST.jl: `doublenumwiltonsauterqstrat.jl`, github.com/krcools/BEAST.jl.
6. Dölz, J. et al. (2020). Bembel: the fast isogeometric boundary element C++ library. *SoftwareX* 11.
7. Harbrecht, H. and Schneider, R. (2006). Wavelet Galerkin schemes for boundary integral equations:
   implementation and quadrature. *SIAM J. Sci. Comput.* 27(4), 1347–1370.
8. Khayat, M. A. and Wilton, D. R. (2005). Numerical evaluation of singular and near-singular potential
   integrals. *IEEE Trans. Antennas Propag.* 53(10), 3180–3190.
