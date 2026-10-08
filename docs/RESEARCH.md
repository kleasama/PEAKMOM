# PEAKMOM research notes

Each note takes one question about the kernel from the problem to a specification the kernel thread
implements: the mathematics, the evidence of a prototype run outside the tree against the library's
fixed-order evaluations and an independent reference, the expected gain and the risk. Equations are
numbered (n.k) by note; (3.x), §x.y and Algorithm 3.x refer to `HANDBOOK.md`.

## Proposals

Ranked by expected effect and confidence; refreshed by every note.

| rank | proposal | note | effect, measured or expected | risk | state |
|---|---|---|---|---|---|
| 1 | far ladders below $r = 1$: guard rung, credit at the edge rate | 1 | removes the far silent failures of 1.2.0 (6 of 3240 adversarial pairs at 11–35 tol and 21 cases of `check_far` at up to 40 tol, §1.1) with no new case above tol; instructions: fill +3.7 %, vertex, contact and piercing pairs +0.3 to +1.6 %, other classes unchanged (Table 1.5) | none: estimates only grow | hand-off |
| 2 | far pairs from $r = 1$: start from the two-term error model, span credit | 1 | with rank 1: far pair −33 % / −43 % instructions at tol $10^{-6}$ / $10^{-8}$, fill −4.4 % (Table 1.5); far evaluations of the fills 0.74–0.79 of 1.2.0 | the span credit lowers estimates: no new case above tol on the sets of §1.5 or in `stress.py` | hand-off |
| 3 | honest credit for the touching and near ladders | 2 | up to −37 % of a common-vertex pair (§3.2); the lower rung is 44 % of a near pair and of a self pair | the 1.1 credit under-estimated 6–8 % of its cases | next |
| 4 | touching strips: $v$-moments contracted before the strip | — | `kernel_strip` is 75 % of a common-vertex pair | 16 lanes at 512 bit measured slower in 1.2 | open |
| 5 | near potentials above $k\,d \approx 30$: the remainder rule from the phase term | 5 | the remainder rule of degree 40 dominates, 24 ms per near pair at $k\,d$ 24, tol $10^{-8}$; degree $28 + p$ at $\Phi = 24$ would cost 0.34 of it | the floor of the subtracted terms grows as $(k\,d)^m/m!$ | open |
| 6 | far ladder of one rule: an a-priori bound or a null rule instead of the lower rung | 3 | the lower rung, 20–40 % of a far ladder, 24 % of a far pair at $k\,d$ 2.4, tol $10^{-6}$ | null rules on a rule's own points reach degree $0.55\,d$ and miss 19 % of pair errors; a nodewise bound held on 44 pairs at a median 165 times the error | open |
| 7 | $e^{ikR}$ in the far strips: range reduction, recurrences, 512 bit | 4 | strips 45 % of a far pair | 512 bit measured slower on this host | open |
| 8 | triangle tables once per distinct triangle within a call | 4 | at most 1–4 % of a far pair: per-triangle geometry 0.6 %, nodes and tables 0.6 %, classification 1.9 % | none: bitwise identical | open |
| 9 | far rule of a thin triangle along its long axis | 1 | needles converge in plateaus (§1.3) | a new rule family | open |
| 10 | the 60-point rule of degree 17 (Xiao and Gimbutas 2010) for Dunavant's 61 | — | −3.3 % of a rung on rule 17 | results move within tol | open |

## Note 1. Far ladder: the rate of a triangle, a guard rung and a two-term start

### 1.1 Problem

Algorithm 3.2 takes the change $\delta(d_1, d_0)$ between two rules as the error of the coarser one and
credits the finer one with $e^{-0.75\,s\,(d_1 - d_0 - 1)}$, $s$ the model rate (3.3). On 3240 adversarial far
pairs (Table 1.1: five configurations, $r \in [0.26, 1.2]$, $k\,d \in \{0.3, 2.4, 12\}$, $p \le 3$, tol
$10^{-8}$–$10^{-12}$) 1.2.0 returns status 0 above 10 tol six times and above 2 tol 39 times, against the
contract of Chapter 3. `check_far` of `stress.py` finds 21 such cases, up to 40 tol: 14 in the moments, of $A$
or $C$ and of $D$, whose edge ladders (`edge_run`) end the same way (Table 1.4), and 7 in the blocks $nL$,
$K$, $nK$. The check is in validation's `far-regressions.patch`, which ships with the B14 pull request: a
needle above and beside its copy, an equilateral triangle facing its mirror image and a small triangle facing
an edge, at gap/$d$ 0.20 to 1.00 by 0.01, $k\,d$ 0.3 and 2.4, $p$ 1 and 2, tol $10^{-8}$ and $10^{-10}$, the
moments $A$, $B$, $C$, $D$ and the blocks $L$, $nL$, $K$, $nK$ against fixed order 40. On the sphere and plate
fills every far pair ends at its first rung (§3.4): the start is above the need.

Table 1.1. Largest error/tol at status 0, library 1.2.0, reference of §1.5.

| configuration ($d = 1$) | $10^{-8}$ | $10^{-10}$ | $10^{-12}$ |
|---|---|---|---|
| needle of height $10^{-3}$ above a parallel needle | 11.2 | 35.2 | 1.7 |
| needle beside a parallel needle, coplanar | 3.8 | 7.7 | 4.6 |
| triangle of diameter 0.02 beside the middle of an edge | 1.0 | 18.1 | 0.7 |
| equal triangle above an edge, parallel | 2.1 | 1.3 | 5.1 |
| mirrored triangle facing an edge, coplanar | 0.2 | 0.8 | 0.6 |

### 1.2 Rate of a triangle

Let $\lambda_1, \lambda_2, \lambda_3$ be the barycentric coordinates of $T$, extended to the complexified
plane $\mathbb{C}^2$. The Siciak extremal function of the simplex is (Baran 1988)

$$ V_T(z) = \operatorname{acosh}\Big(\sum_{j=1}^{3} |\lambda_j(z)|\Big), \qquad z \in \mathbb{C}^2, \tag{1.1} $$

and for $f$ holomorphic in $\{V_T < \rho\}$ the best approximation by polynomials of degree $n$ on $T$
decays as $e^{-\rho n}$ (Bernstein–Walsh–Siciak); a rule of degree $d$ with positive weights errs by at most
$2|T|$ times that approximation. For $f = N_i/|x - y|$, $N_i$ of degree $p$ and $y$ at height $h$ above
the plane of $T$ with projection $y_\parallel$, the singular set is

$$ Z_y = \{\, a \pm i\,R(a)\,\tau(a) : a \in \mathbb{R}^2 \,\}, \qquad R(a) = \big(|a - y_\parallel|^2 + h^2\big)^{1/2},
 \quad \tau(a) \perp a - y_\parallel,\ |\tau| = 1, \tag{1.2} $$

so the rate is $\sigma_T(y) = \min_{Z_y} V_T$ and the error of the rule of degree $d$ behaves as

$$ \varepsilon_d \asymp K_d\, e^{-\sigma_T (d + 1 - p)}. \tag{1.3} $$

An edge $[P, Q] \subset T$ restricts every approximation, so $\sigma_T(y) \le
\operatorname{acosh}\big((|y - P| + |y - Q|)/|P - Q|\big)$, the prolate spheroidal coordinate with foci
$P, Q$. Side-on to the middle of the longest edge, at distance $r\,d_m$:

$$ \sigma_T \le \operatorname{asinh}(2r). \tag{1.4} $$

Minimising (1.1) over (1.2) numerically gives equality to three digits for equilateral, right, needle
($h = 10^{-3}$) and cap ($h = 10^{-3}$) triangles, in the plane and along the normal, for $r$ from 0.25 to 4
(the equilateral triangle in its plane falls 2 % below at $r = 2$ and 3 % at $r = 4$). The model rate
$\operatorname{asinh}(4r)$ of (3.3) is the rate of every triangle at twice the distance, not a property of
needles: 1.8× too high at $r = 0.25$, 1.45× at $r = 1$.

### 1.3 Why a change can miss

With $u = \delta(d_1, d_0) \approx \varepsilon_{d_0}$, the estimate (3.5) bounds $\varepsilon_{d_1}$ when

$$ \frac{K_{d_1}}{K_{d_0}}\, e^{-\sigma_T g} \le e^{-0.75\, s\,(g - 1)}, \qquad g = d_1 - d_0. \tag{1.5} $$

The rate alone breaks (1.5) only for $g \ge 4$ at $r \lesssim 0.3$. The constants break it on thin or
edge-facing pairs: consecutive rules share most of their error, and $u$ falls far below
$\varepsilon_{d_0}$. On the needle pair of Table 1.1 at $r = 0.26$, $\varepsilon_{30} = 4.2\cdot10^{-9}$ and
$\varepsilon_{32} = 3.5\cdot10^{-9}$ while $\delta(32, 30) = 1.6\cdot10^{-10}$; rules 14 to 20 sit on one
plateau of $10^{-5}$. The guard $\max(u, u_{\text{prev}})$ of Algorithm 3.2 catches a plateau of two
rules, but not on the first rung, and all six silent pairs ended on their first rung, at degree 24–32.
`edge_run` keeps no previous change, so for $B$ and $D$ two rules that agree end any rung.

### 1.4 Phase spread and a two-term model

With $c_T, c_{T'}$ the centroids, $R_0 = |c_T - c_{T'}|$, $\hat u = (c_T - c_{T'})/R_0$, $x = c_T + \xi \in
T$ and $y = c_{T'} + \eta \in T'$,

$$ |x - y| = R_0 + \hat u\cdot(\xi - \eta) + \frac{|(\xi - \eta)_\perp|^2}{2R_0} + O\big(d_m^3/R_0^2\big), $$

so on $T$ the kernel is $e^{ikR_0}\,e^{ik\,\hat u\cdot\xi}$ times a factor whose phase varies by at most
$|k|(\rho_T + \rho_{T'})^2/(2R_0)$, $\rho$ the radii of (2.1). Its phase spread on $T$ is

$$ \Phi_T = |k|\,\min\Big(d_T,\ w_T + \frac{(\rho_T + \rho_{T'})^2}{2R_0}\Big), \qquad
 w_T = \max_j \hat u\cdot P_j - \min_j \hat u\cdot P_j, \tag{1.6} $$

$P_j$ the vertices and $d_T$ the diameter of $T$ (on $T$, $|x - y|$ varies by at most $d_T$), and
$\Phi_{T'}$ alike. The best approximation of degree $n - 1$ of a plane wave of phase spread $\Phi$ errs by
$\approx 2\,(\Phi/4)^n/n!$ (Chebyshev coefficients of modulus $2\,|J_n(\Phi/2)|$). With $p = 1, 2, 3$ and
$n = d + 1 - p$, every rule of the ladder errs, wherever its error lies between $10^{-13}$ and 0.1, by at
most $0.74\,e^{-\sigma n}$ (median 0.03) for a point source (four shapes, thirteen families of source
points, sixteen distances per family) and by at most $1.1\,(\Phi/4)^n/n!$ (median 0.17) for a plane wave
(24 phase spreads, 16 directions). The start predicts the error of the rule of degree $d$ by a tenth of
both:

$$ \hat\varepsilon_d = 0.1\,\Big[\,e^{-\sigma n} + \frac{(\Phi/4)^n}{n!}\,\Big], \qquad
 \sigma = \operatorname{asinh}\big(2\max(r, 10^{-3})\big),\ \Phi = \max(\Phi_T, \Phi_{T'}),\ n = d + 1 - p.
 \tag{1.7} $$

### 1.5 Evidence

Per-degree blocks $Q_d$ of the library (`fixed_order` $= d$, the 24 rules from 1 to 40) and a reference
(the library's degree 40 where it agrees with degree 36 to $10^{-15}$, else the degree-20 orbit rule on
$4^L$ subtriangles of each triangle, $L = \max(1, \lceil\log_2(2/r)\rceil)$, at least 2 in Table 1.1, one
more level when $k\,d_m/2^L > 3$; the silent pairs of `far-silent-pairs.json` were taken at $L = 4$, which
agrees with $L = 3$ to $5\cdot10^{-16}$, and the library's degree 40 agrees with both to
$8\cdot10^{-12}$), for four sets ($d$ the mean diameter on the fills, else $d_m$; library 1.2.0, tag
`v1.2.0`):

| set | cases (pairs) | $k\,d$ | $p$ |
|---|---|---|---|
| fills: 50 pairs per octave of the bounding-sphere gap over $d_m$ from 0.25 to 64 (`default_rng(3)`), weighted by the octave's population over its picks, on the level-3 icosphere of `sphere.py` (1280 triangles) and the unit square in 40 × 40 cells, two triangles each | 8400 (700) | 0.3, 0.72, 2.4, 7.2 | 1, 2, 3 |
| adversarial: the configurations of Table 1.1 at $r = 0.26\,(1.2/0.26)^{j/11}$, $j = 0, \dots, 11$, to four digits | 240 (60) | 0.3, 2.4 | 1, 3 |
| random: `stress.random_tri` of a kind drawn from random, random, sliver, cap, needle, placed by `stress.place(…, 'far')` at a gap of $10^U$ diameters, $U$ uniform on $[\log_{10} 0.26, \log_{10} 8]$ (`default_rng(11)`) | 900 (150) | 0.3, 2.4, 12 | 1, 3 |
| sweep: the cases of `check_far` | 1296 (324) | 0.3, 2.4 | 1, 2 |

The replay script, the pair lists and the library's rules are in `/mnt/project-files/research/note1/`
(`README.md` there: commands, build, run times). Algorithm 3.2, `edge_run` and the specification of §1.6
run on these blocks (the edge ladders on the $B$ and $D$ blocks of each edge, $G$ by the library's rules)
with the floors of §3.4 and §3.6, leaving out the cases whose model degree exceeds 40 and the near pairs;
cost is the sum of $n_d^2$ over the rules evaluated ($n_d$ points of the rule of degree $d$). On the sweep
the replay of 1.2.0 gives the counts the library gives there (8 silent and 116 over in $A$ and $C$).

Table 1.2. Far evaluations relative to 1.2.0 and honesty of status 0, fills / adversarial / random.

| tol | step | evaluations | status 0 above tol | above 10 tol | largest error/tol |
|---|---|---|---|---|---|
| $10^{-8}$ | 1.2.0 | 1 / 1 / 1 | 0 % / 2.5 % / 0.6 % | 0 / 2 / 0 | 1.11 / 12.1 / 2.73 |
| | A | 1.01 / 1.30 / 1.28 | 0 % / 0 % / 0.1 % | 0 / 0 / 0 | 1.11 / 0.71 / 1.50 |
| | A + B | 0.79 / 1.29 / 1.22 | 0 % / 0 % / 0.1 % | 0 / 0 / 0 | 1.11 / 0.71 / 1.50 |
| $10^{-10}$ | 1.2.0 | 1 / 1 / 1 | 0 % / 5.8 % / 0.8 % | 0 / 1 / 0 | 1.15 / 35.2 / 3.03 |
| | A | 1.01 / 1.25 / 1.07 | 0 % / 0.8 % / 0.2 % | 0 / 0 / 0 | 0.89 / 1.68 / 1.06 |
| | A + B | 0.78 / 1.24 / 1.06 | 0 % / 0.8 % / 0.2 % | 0 / 0 / 0 | 0.89 / 1.68 / 1.06 |
| $10^{-12}$ | 1.2.0 | — / 1 / 1 | — / 3.3 % / 0.6 % | — / 1 / 0 | — / 14.4 / 1.85 |
| | A | — / 1.17 / 1.03 | — / 0.8 % / 0 % | — / 0 / 0 | — / 2.57 / 0.50 |
| | A + B | — / 1.16 / 1.03 | — / 0.8 % / 0 % | — / 0 / 0 | — / 2.57 / 0.50 |

At tol $10^{-6}$ the fills take 1.01 (A) and 0.74 (A + B). Every case at status 0 above tol after either step
is one 1.2.0 ends there too; on the fills these stay at most 1.24 tol in $A$, $C$ and 1.29 tol in $A$, $G$, on
pairs of total weight below 0.002 % and 0.005 %. Step A leaves the ladders with $r \ge 1$ as 1.2.0 runs them;
the guarded ones cost 1.56, 2.06 and 1.74 times 1.2.0 on the fills at tol $10^{-6}$, $10^{-8}$, $10^{-10}$,
which adds 0.7–1.2 % to a fill, and the adversarial and random sets, mostly below $r = 1$, pay 3–30 %. Step B
changes only the far pairs with $r \ge 1$: 0.73, 0.78 and 0.76 of 1.2.0 on the fills. A guard below $r = 0.5$
instead of 1 saves 1.1–1.2 % of A on the fills and leaves 1.97 tol (random, $10^{-8}$) and 1.15 tol (fills,
$10^{-10}$).

Table 1.3. Far evaluations per pair on the fills, 1.2.0 → A + B; the groups that rise do so on their
guarded pairs.

| tol, $k\,d$ | sphere $p = 1$ | $p = 2$ | $p = 3$ | plate $p = 1$ | $p = 2$ | $p = 3$ |
|---|---|---|---|---|---|---|
| $10^{-6}$, 0.3 | 206 → 142 | 386 → 294 | 538 → 505 | 189 → 89 | 225 → 205 | 414 → 418 |
| $10^{-6}$, 0.72 | 408 → 180 | 431 → 385 | 510 → 486 | 404 → 170 | 404 → 380 | 409 → 418 |
| $10^{-6}$, 2.4 | 675 → 399 | 675 → 511 | 1118 → 812 | 517 → 409 | 517 → 498 | 2220 → 1177 |
| $10^{-6}$, 7.2 | 2876 → 1480 | 2876 → 1873 | 2880 → 2312 | 2860 → 1791 | 2860 → 2278 | 2860 → 2576 |
| $10^{-10}$, 0.3 | 602 → 629 | 1321 → 943 | 3048 → 1641 | 448 → 460 | 560 → 504 | 2312 → 1183 |
| $10^{-10}$, 0.72 | 676 → 633 | 1250 → 1006 | 3720 → 2024 | 874 → 507 | 937 → 631 | 2406 → 1379 |
| $10^{-10}$, 2.4 | 2036 → 1432 | 2036 → 1816 | 2649 → 2491 | 2013 → 1624 | 2013 → 1854 | 2232 → 2106 |
| $10^{-10}$, 7.2 | 6337 → 4703 | 6337 → 5111 | 8577 → 6712 | 6287 → 5591 | 6287 → 5942 | 13008 → 8847 |

Table 1.4. The sweep in the replay, 1208 far cases per tol and family: status 0 above 10 tol / above tol /
largest error/tol, and evaluations of A relative to 1.2.0; A + B differs from A only on the 8 cases at
gap/$d$ 1.00, the sweep's only ones at $r \ge 1$.

| family | tol | 1.2.0 | A, A + B | evaluations |
|---|---|---|---|---|
| $A$, $C$ | $10^{-8}$ | 1 / 47 / 14.2 | 0 / 0 / 0.94 | 1.49 |
| | $10^{-10}$ | 7 / 69 / 35.2 | 0 / 4 / 1.54 | 1.42 |
| $A$, $G$ | $10^{-8}$ | 1 / 66 / 14.2 | 0 / 0 / 0.78 | 1.35 |
| | $10^{-10}$ | 4 / 62 / 35.1 | 0 / 5 / 1.54 | 1.23 |
| $B$ | $10^{-8}$ | 0 / 31 / 2.14 | 0 / 0 / 0.53 | 1.85 |
| | $10^{-10}$ | 0 / 67 / 3.58 | 0 / 0 / 0.66 | 1.82 |
| $D$ | $10^{-8}$ | 0 / 32 / 2.14 | 0 / 0 / 0.42 | 1.91 |
| | $10^{-10}$ | 11 / 101 / 24.1 | 0 / 0 / 0.89 | 1.91 |

At tol $10^{-10}$ status 5 rises from 4 to 6 ($A$, $C$), from 25 to 34 ($A$, $G$) and from 10 to 18
($B$): ladders that reach degree 40 where 1.2.0 stopped on a change. Order 40 errs by up to
$1.6\cdot10^{-10}$ on $B$ of the small triangle at gap/$d \le 0.3$ (validation), which the $B$ rows at
$10^{-10}$ carry. On the other sets no edge ladder ends above 10 tol, before or after; above tol, 1.2.0
ends 1–7 % of the adversarial edge ladders, at up to 8.6 tol, and step A only cases that 1.2.0 ends there
too, at up to 1.41 tol (random) and 1.38 tol (fills). Under A, which B leaves alone on the edges, the edge
ladders cost 1.005–1.007 of 1.2.0 on the fills, 1.46–1.82 on the adversarial set and 1.04–1.30 on the
random set.

A scratch build of §1.6 on master c1515b7, outside the tree, confirms the replay in the library. It ends
`check_far` (7776 cases) with no status 0 above 10 tol, where master ends 21 at up to 40 tol, and 19 cases
above tol, each ended there by master at the same or a larger error (the five largest, 2.5–2.9 tol, are near
pairs at gap/$d$ 0.20–0.24 that the specification does not change); status 5 stays at 16 at tol $10^{-8}$ and
rises from 107 to 137 at $10^{-10}$. Every other check of the full run of `stress.py` (seed 0, without
`--ref`) keeps every status and ends no new case above tol, and three far cases of `ladder` fall below tol;
ctest passes with validation's patch.

### 1.6 Hand-off specification

A ladder is guarded when $r < 1$: $r$ of the pair in `far_block` ($A$, $C$, $G$; `pm_pair`), $r$ of the
edge in `edge_run` ($B$, $D$), its distance to the other triangle over $d_m$ (`edge_start`). Step A
restores the contract on the guarded ladders and leaves every other ladder as 1.2.0 runs it; step B lowers
the start of the far pairs with $r \ge 1$ and is independent of step A.

A1. Credit rate. A guarded ladder credits (3.5) and the change of `edge_run` with

$$ \sigma_c = \min\Big(\operatorname{asinh}\big(2\max(r, 10^{-3})\big),\ \big(1.5\,b/(\kappa\,\kappa_d)\big)^{1/3}\Big), \tag{1.8} $$

the cap of (3.3) on the edge rate (1.4); $s$ of (3.3) still sets $D$ by (3.4).

A2. Guard rung. A guarded ladder also evaluates the rule $d_{-1} =$ `far_below`$(d_0)$ (degree 1 when $d_0
= 2$) and enters its loop with $u_{\text{prev}} = \delta(d_0, d_{-1})$, so that it never ends on a single
change. `far_block` batches by source and $D$, and its record `pm_far_pair` carries deg, rate, cond, pt,
ps: it gains the guard flag and $\sigma_c$, and the guard rule runs for the guarded pairs of a batch only.
The exit rule (est $\le$ tol or $d_1 \ge 40$) and the statuses are unchanged. The test is on $r$: $\sigma_c
< \operatorname{asinh} 2$ would also guard every pair whose rate the cap sets, above $\kappa_d \approx 21$
at tol $10^{-6}$ and 33 at $10^{-10}$; $r < 0.5$ leaves 2 tol (§1.5).

A3. Previous change in `edge_run`. A guarded edge ladder keeps the uncredited change of its last rung
across rungs and calls (`pm_edge_more`) and takes $\max(u, u_{\text{prev}})\,e^{-0.75\,\sigma_c (d_1 - d_0
- 1)}$, at least the floor, as `far_block` does; $b_0 \leftarrow b + e^{-0.75\,\sigma_c (d_1 - d_0 -
1)}(b_0 - b)$, $\sigma_c$ in place of the $s$ of §3.7 step 1.

A4. Thin pairs. When $\max(\kappa_T, \kappa_{T'}) \ge 10$ (§3.6), the guarded rungs from rule 17 or 18 to
rule 20 take no credit: their estimate is $\max(u, u_{\text{prev}})$, at least the floor. Rules 14 to 20
of a needle share one plateau (§1.3). No rung runs from 17 to 18: `far_below`(18) = 14, and the rule after
17 is 20.

Step B applies to the far pairs with $r \ge 1$ in `far_block`. The edge ladders keep the start and credit
of 1.2.0: there (1.7) raised groups of the sets by up to 2.7 % and ended one new case above tol.

B1. Phase spread $\Phi = \max(\Phi_T, \Phi_{T'})$ of (1.6), from the centroids and the radii of (2.1)
that `pm_classify` has.

B2. Start. With $d_{\text{mod}} =$ `pm_far_rule_degree`$(\max(D, 2p + 2))$, $d_1$ is the smallest rule
degree $d \ge 2p + 2$ below $d_{\text{mod}}$ with

$$ \hat\varepsilon_{d_0}\, e^{-0.75\,s\,(d - d_0 - 1)} \le \text{tol}, \qquad d_0 = \texttt{far\_below}(d), \tag{1.9} $$

$\hat\varepsilon$ of (1.7); $d_1 = d_{\text{mod}}$ when none passes. The $\sigma$ of (1.7) is the uncapped
edge rate by design: the cap of (3.3) stands for the growth of $e^{ikR}$ off the triangle, which (1.7)
carries in its second term. A scan down from $d_{\text{mod}}$ that stops at its first failure finds the
same $d_1$ on 83,160 grid cases ($r$ 1–64, $k\,d$ 0.01–60, tol $10^{-3}$–$10^{-12}$, $p$ 1–3, $\Phi$
0.3–1 of $|k|\,d_m$), at one or two tests per pair. `pm_classify` keeps $d_1$ as the pair's degree, so that
`far_block` batches by it; the fixed orders keep $D$.

B3. Span credit. Unless $\max(\kappa_T, \kappa_{T'}) \ge 10$, the previous change is credited over its own
span:

$$ \text{est} = \max\Big(u\, e^{-0.75\,s\,(d_1 - d_0 - 1)},\ u_{\text{prev}}\, e^{-0.75\,s\,(d_1 - d_{-1}
- 1)},\ 3\cdot10^{-14},\ \varepsilon_\kappa\Big), \tag{1.10} $$

$d_{-1}$ the lower rule of $u_{\text{prev}}$; a thin pair keeps (3.5).

Table 1.5. Instruction counts of `instr.py` (SSE2 library, callgrind) of the scratch build of §1.5 against
master: $k\,d$ 2.4 at tol $10^{-6}$ / 2.4 at $10^{-8}$ / 24 at $10^{-8}$; the fill is the level-2 sphere
at $ka$ 4.5, tol $10^{-6}$.

| class | A | A + B |
|---|---|---|
| self, edge, overlap, near, point, pw | 0 / 0 / 0 | 0 / 0 / 0 |
| vertex: its far edge, $r = 0.80$ | +0.67 / +0.81 / +0.69 % | +0.67 / +0.81 / +0.69 % |
| contact: guarded pieces and edges | +0.31 / +0.96 / +1.33 % | +0.31 / +0.96 / +1.33 % |
| piercing: guarded pieces and edges | +0.31 / +0.80 / +1.60 % | +0.31 / +0.80 / +1.60 % |
| far, $r = 2.03$ | 0 / 0 / 0 | −33.0 / −43.4 / 0 % |
| fill | +3.65 % | −4.44 % |

Every rise is the guard rung or the lower credit of a guarded ladder; the counts of the other classes move
by less than 0.02 %. In the fill, A + B pays for the guarded far pairs with those at $r \ge 1$.

Checks for the kernel and validation threads: the four pairs below at status 0 within 10 tol of order 40,
or status 5 (the contract tests of validation's patch); `check_far` and every other check of `stress.py`
with no new case at status 0 above tol, status 5 free to rise at tol $\le 10^{-10}$; the 27 pairs of
`test_accuracy` (tol $10^{-11}$; the test fails on an error above $10^{-9}$ or status 0 above 10 tol, not
on status 5) with their statuses kept, their far ladders ending within $9.6\cdot10^{-13}$, seven guarded
ones one or two rules higher; `instr.py` as in Table 1.5, its baseline saved again in the B14 pull request.

| pair | $T$ | $T'$ | $k$ | $p$ | tol | 1.2.0 error/tol |
|---|---|---|---|---|---|---|
| 1 | (0,0,0) (1,0,0) (1,10⁻³,0) | $T$ + (0,0,0.26) | 2.3999988000009 | 1 | $10^{-10}$ | 35.2 |
| 2 | (0,0,0) (1,0,0) (0.5,0.8660254037844386,0) | (0.49,−0.29367350269189624,0) (0.51,−0.29367350269189624,0) (0.5,−0.2763529946162075,0) | 0.3 | 1 | $10^{-10}$ | 18.1 |
| 3 | as 2 | (0.49,−0.31277350269189624,0) (0.51,−0.31277350269189624,0) (0.5,−0.2954529946162075,0) | 2.4 | 2 | $10^{-10}$ | 16.9 |
| 4 | as 1 | $T$ + (0,0,0.297) | 2.3999988000009 | 1 | $10^{-8}$ | 11.2 |

### 1.7 Risk

A credit on a change is not a bound: near a complex singularity the errors of consecutive rules turn in
phase, and a change can fall far below the error (Donaldson and Elliott 1972; Espelid and Sørevik 1989).
The guard rung and the edge rate make the estimate honest on the sets of §1.5, not in general. On guarded
ladders status 0 above tol remains at most 2.6 tol: 0.8 % of the adversarial pairs at tol $10^{-10}$ and
$10^{-12}$ and 4 or 5 of 1208 sweep cases at $10^{-10}$, nearly all at $r$ 0.26–0.31 on rungs from 26 → 28
to 38 → 40; on the others the cases of 1.2.0 stay, up to 1.5 tol (random, $10^{-8}$). A rule along the
long axis of a thin triangle (proposal 9) would remove the needle cases. At complex $k$ ($k\,d = 2.4i$,
$10i$, $2.4(1 + 0.3i)$, $10(1 + 0.3i)$; the random and adversarial pairs, $A$ with $G$) neither step ends a
ladder above 10 tol, where 1.2.0 ends four at up to 38 tol, nor above tol a case that 1.2.0 does not, the
largest at 1.7 tol; these sets, mostly below $r = 1$, cost 1.07–1.47 (A) and 1.06–1.45 (A + B) of 1.2.0.
The constant 0.1 of (1.7) was set on the fills and moves cost only.

## References

- Baran, M. (1988). Siciak's extremal function of convex sets in $\mathbb{C}^N$. *Ann. Polon. Math.* 48, 275–280.
- Donaldson, J. D. and Elliott, D. (1972). A unified approach to quadrature rules with asymptotic estimates of
  their remainders. *SIAM J. Numer. Anal.* 9, 573–602.
- Espelid, T. O. and Sørevik, T. (1989). A discussion of a new error estimate for adaptive quadrature. *BIT* 29,
  283–294.
- Xiao, H. and Gimbutas, Z. (2010). A numerical algorithm for the construction of efficient quadrature rules in
  two and higher dimensions. *Comput. Math. Appl.* 59, 663–676.
