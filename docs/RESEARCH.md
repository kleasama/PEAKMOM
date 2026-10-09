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
| 2 | far pairs from $r = 1$: start from the two-term error model, span credit | 1, 8 | with rank 1: far pair −33 % / −43 % instructions at tol $10^{-6}$ / $10^{-8}$, fill −4.4 % (Table 1.5); far evaluations of the fills 0.74–0.79 of 1.2.0; evaluated as (8.2), sphere fill −4.8 % at tol $10^{-3}$ and −37 % at $10^{-6}$ (§8.4) | the span credit lowers estimates: no new case above tol on the sets of §1.5 or in `stress.py` | hand-off |
| 3 | leaner far pair: real accumulation, reduction by pair, RWG compose, $e^{ikR}$ series cut at tol/1000 | 8 | sphere fill −22 % at tol $10^{-3}$, −11 % at $10^{-6}$; with rank 2 the far pair falls from 14.5 to 10.0 k instructions and from 48.2 to 22.0 k (Table 8.1); with ranks 2 and 4 the fill takes 0.69 and 0.63 of master's time | the cut series spends a factor 1000 of tol: blocks move by at most $1.2\cdot10^{-4}$ tol | hand-off |
| 4 | exact distance only where it can move the start | 8 | fill −3.1 % at tol $10^{-3}$, −0.4 % at $10^{-6}$ (§8.5) | none: blocks bit for bit, estimates of the gated pairs up to 1.26 times higher | hand-off |
| 5 | near pairs to the far route when the model degree is 16 or less | 8 | at tol $10^{-3}$ a pair sent far costs a median quarter of its near evaluation, the near set 0.80 of its time (Table 8.4); nothing at tol $\le 10^{-6}$ | rank 1's guarded estimate certifies it below $r = 0.26$, untested there: at most 0.40 tol on 1476 cases | hand-off |
| 6 | near route whose cost stays flat as the gap closes, certified: the static terms' outer integral by homogeneity, or an outer rule split along the projected edges | 2 | from gap $0.1\,d$ to $0.001\,d$ a near pair's outer points grow 6.8 times and its instructions 3.9 times at tol $10^{-3}$ (7.0 and 5.4 times at $10^{-6}$), all of it in the outer rule (Table 8.5) | the certificate must hold on the new outer rule | next |
| 7 | honest credit for the touching and near ladders | 2 | up to −37 % of a common-vertex pair (§3.2); the lower rung is 44 % of a near pair and of a self pair; touching pairs are 25 % of the sphere fill at tol $10^{-3}$ after ranks 2–4 | the 1.1 credit under-estimated 6–8 % of its cases | next |
| 8 | touching strips: $v$-moments contracted before the strip | — | `kernel_strip` is 75 % of a common-vertex pair | 16 lanes at 512 bit measured slower in 1.2 | open |
| 9 | far ladder of one rule: an a-priori bound or a null rule instead of the lower rung | 3 | the lower rung, 20–40 % of a far ladder, 24 % of a far pair at $k\,d$ 2.4, tol $10^{-6}$; 9 of 45 point pairs at tol $10^{-3}$ after rank 2 | null rules on a rule's own points reach degree $0.55\,d$ and miss 19 % of pair errors; a nodewise bound held on 44 pairs at a median 165 times the error | open |
| 10 | near potentials above $k\,d \approx 30$: the remainder rule from the phase term | 5 | the remainder rule of degree 40 dominates, 24 ms per near pair at $k\,d$ 24, tol $10^{-8}$; degree $28 + p$ at $\Phi = 24$ would cost 0.34 of it | the floor of the subtracted terms grows as $(k\,d)^m/m!$ | open |
| 11 | $e^{ikR}$ in the far strips: range reduction, recurrences, 512 bit | 4 | strip products 42 % / 70 % of a far pair at tol $10^{-3}$ / $10^{-6}$ after ranks 2 and 3 (Table 8.1), the range reduction and the quadrant left once the series is cut | 512 bit measured slower on this host | open |
| 12 | triangle tables once per distinct triangle within a call | 4 | node mapping and areas 7 % of a far pair at tol $10^{-3}$ after ranks 2 and 3 (Table 8.1), 1–4 % at $10^{-6}$ | none: bitwise identical | open |
| 13 | far rule of a thin triangle along its long axis | 1 | needles converge in plateaus (§1.3) | a new rule family | open |
| 14 | the 60-point rule of degree 17 (Xiao and Gimbutas 2010) for Dunavant's 61 | — | −3.3 % of a rung on rule 17 | results move within tol | open |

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

## Note 8. Low tolerance: the far pair's fixed cost, the start and the near route

### 8.1 Problem

On the level-3 icosphere of `sphere.py` (1280 triangles, 1920 RWG functions, $ka = 4.8$; $\mathcal L$ by
`peakmom_eval_tested_blocks`, symmetric, one thread) the 819,840 pairs $i \le j$ are 810,910 far pairs, 8,930
touching pairs and no near pair. The fill takes 1.15 s at tol $10^{-3}$ and 2.43 s at $10^{-6}$ on this host
(Xeon at 2.1 GHz nominal, AVX-512 library), 311 and 658 ns per entry, where EMK's serial fills run at 18.7–36 ns
per entry on an i7-8700K with fixed 3- and 7-point rules (`BENCHMARKS.md` §1.2). Far pairs take 82 % of the
fill's instructions at $10^{-3}$ and 83 % at $10^{-6}$, and every one ends on its first rung: the model (3.4)
starts 98 % of them at $(d_0, d_1) = (2, 5)$ at $10^{-3}$, the 3- and 7-point rules, and at $(6, 8)$ at
$10^{-6}$, the 12- and 16-point rules; at $10^{-3}$ their blocks end a median $10^{-5}$ tol from the reference
(Table 8.3). The time goes mostly to a fixed cost per pair and to a start above the need.

### 8.2 Where a far pair goes

Table 8.1. Instructions per far pair of the sphere fill (thousands; callgrind, SSE2 library of master 5b12935,
whose kernel is that of e1f4cae) and of the scratch build of §8.3–8.4: L1–L6 with steps A and B of Note 1, the
start in the form (8.2).

| part | $10^{-3}$, master | scratch | $10^{-6}$, master | scratch |
|---|---|---|---|---|
| classification (`pm_classify`) | 1.09 | 1.34 | 0.99 | 1.41 |
| entry checks (`pm_tested_pair`) | 0.28 | 0.29 | 0.28 | 0.29 |
| family tables (`side`) | 0.29 | 0.12 | 0.29 | 0.12 |
| node mapping and areas | 1.06 | 0.71 | 1.65 | 0.90 |
| strip products | 5.58 | 4.16 | 36.11 | 15.45 |
| of which $e^{ikR}$ (`pm_eik`) | 3.22 | 2.19 | 21.13 | 8.54 |
| reduction to the moments | 1.49 | 0.71 | 4.11 | 1.14 |
| ladder, finiteness, diameters (`pm_mom_far`) | 1.14 | 0.84 | 1.15 | 0.87 |
| compose (`pm_tested_far`) | 2.87 | 1.05 | 2.87 | 1.05 |
| store | 0.36 | 0.36 | 0.36 | 0.36 |
| tile bookkeeping | 0.38 | 0.37 | 0.39 | 0.38 |
| far pair | 14.54 | 9.96 | 48.19 | 21.97 |
| point pairs $n_{d_0}^2 + n_{d_1}^2$, mean | 61.4 | 48.4 | 409.6 | 172.9 |
| fill ($10^9$) | 14.41 | 10.68 | 46.93 | 25.66 |

At tol $10^{-3}$, 9.0 k of master's 14.5 k lie outside the strip products. `compose_l` contracts the $3 \times 3$
moments with the basis tables in complex arithmetic (2.87 k); the reduction multiplies real weights into complex
sums, which gfortran compiles as complex products (1.49 k); `pm_classify` spends half its 1.09 k on `tri_dist`
(3.1 k a call) for the 17 % of far pairs with $r_s < 4$ (2.1); a tile of 16 test by 4 source triangles builds the
test family tables once per four sources. `pm_eik` sums its sine and cosine series to $u^{17}$ and $u^{16}$ at
every tol: 55 instructions per point pair at $10^{-3}$, 53 at $10^{-6}$. The lower rung is 9 of the 58 point
pairs of $(2, 5)$. The touching pairs take $2.57\cdot10^9$ instructions at $10^{-3}$ and $7.80\cdot10^9$ at
$10^{-6}$ in every build here (Note 2).

### 8.3 A leaner far pair

Table 8.2. Fill instructions ($10^9$) at tol $10^{-3}$ after each step, each kept as it was added.

| step | change | fill | step |
|---|---|---|---|
| | master | 14.41 | |
| L1 | `compose_l`: real and imaginary parts accumulated apart | 14.03 | −2.6 % |
| L2 | far reduction by pair: real sums over its points, one complex update per moment | 13.44 | −4.1 % |
| L3 | source tiles of 16, finiteness by one sum per batch, diameters from the families, `snap_pair` only at $r_s \le$ snap | 12.99 | −3.3 % |
| L4 | $e^{ikR}$: sine and cosine series cut below tol/1000 | 12.61 | −2.9 % |
| L5 | $\mathcal L$ of two RWG families from four sums of the moments (8.1) | 11.43 | −9.4 % |
| L6 | normal offsets and the point-by-point loop only for $C$ and $G$; areas without `norm2` | 11.24 | −1.7 % |

The six steps take 22.0 % off the fill at tol $10^{-3}$ and 11.3 % at $10^{-6}$ (46.93 → 41.63). L1–L3 and L6
move a block by rounding (at most $8\cdot10^{-16}$ relative on the sphere); with L4 and L5 the blocks move by at
most $1.2\cdot10^{-7}$ relative at tol $10^{-3}$ and $3.9\cdot10^{-11}$ at $10^{-6}$, $1.2\cdot10^{-4}$ and
$3.9\cdot10^{-5}$ tol. For RWG functions $f_m = w_m (x - v_m)$ on $T$ and $f'_n = w'_n (y - v'_n)$ on $T'$, the
vertices about the centroids $\tilde v_i = v_i - c_T$, $\tilde v'_j = v'_j - c_{T'}$, $G_{ij} = \tilde v_i
\cdot \tilde v'_j$ and the moments $A_{ij}$ of the shapes,

$$ z_{mn} = -ik\, w_m w'_n \Big(P - T_n - U_m + G_{mn} S - \frac{4\,\delta}{k^2}\, S\Big), \qquad
 S = \sum_{ij} A_{ij},\ P = \sum_{ij} A_{ij} G_{ij},\ T_n = \sum_{ij} A_{ij} G_{in},\ U_m = \sum_{ij} A_{ij} G_{mj},
 \tag{8.1} $$

since $x - v_m = \sum_i N_i (\tilde v_i - \tilde v_m)$; $\delta = 1$ when both families have $\nabla \cdot f = 2w$,
0 for an $n \times$ RWG family, whose centred vertices are turned by $n \times$. About the centroids the four
sums stay of the order of $d_m^2 |S|$.

### 8.4 The start at loose tol

Step B of Note 1 starts a far pair with $r \ge 1$ at the smallest rule degree whose predicted error (1.9) meets
tol. On the sphere it moves 98 % of the far pairs from $(2, 5)$ to $(2, 4)$ at tol $10^{-3}$, the 3- and 6-point
rules, and 92 % from $(6, 8)$ to $(4, 6)$ or $(2, 5)$ at $10^{-6}$. Written as in the scratch build of Note 1
(`note1-ab-loggamma.diff` in the deposit of §8.7), with `log_gamma`, `asinh`, two `tri_diam`, three `exp` and a
`log` per pair, the start costs 1.17 k instructions per far pair with $r \ge 1$ (797,192 of the 810,910), all it
saves at $10^{-3}$ (fill 14.41 → 14.40). In the form

$$ e^{-\sigma n} = \big(2r + \sqrt{1 + 4r^2}\,\big)^{-n}, \qquad \frac{(\Phi/4)^n}{n!} = \prod_{j=1}^{n}
 \frac{\Phi}{4j}, \tag{8.2} $$

the powers multiplied up a scan from $2p + 2$ that stops at the first degree passing (1.9), $1/n!$ from a
table, the diameters from the families and one `exp` for the credit $e^{-0.75\,s}$, it costs 0.30 k at
$10^{-3}$ and 0.49 k at $10^{-6}$, gives the same degrees (identical fills) and takes the fill from 14.41 to 13.71
(−4.8 %) and from 46.93 to 29.47 (−37.2 %); with L1–L6, to 10.68 (−25.8 %) and 25.66 (−45.3 %).

The certificate keeps two rules: at $(2, 4)$ the lower rule is 9 of the 45 point pairs, and the floor $2p + 2$
of (3.4) holds the upper at degree 4 for $p = 1$ while the blocks end a median $10^{-4}$ tol from the reference
(Table 8.3). One rule in place of two, EMK's choice, needs a bound in place of the lower rung (proposal 9).

Table 8.3. Far blocks of the sphere fill against master at tol $10^{-12}$, relative to the block's largest
entry: error/tol at the median, the 99th percentile and the largest, and the median estimate/tol. The touching
blocks end at most 0.20 tol at $10^{-3}$ and 0.017 tol at $10^{-6}$ in both builds.

| tol | build | median | 99 % | largest | estimate |
|---|---|---|---|---|---|
| $10^{-3}$ | master | $1.2\cdot10^{-5}$ | $5.8\cdot10^{-4}$ | 0.004 | $2.0\cdot10^{-3}$ |
| | scratch | $8.8\cdot10^{-5}$ | $1.4\cdot10^{-3}$ | 0.007 | 0.032 |
| $10^{-6}$ | master | $2.9\cdot10^{-8}$ | $8.2\cdot10^{-4}$ | 0.009 | $1.7\cdot10^{-5}$ |
| | scratch | $4.7\cdot10^{-5}$ | $6.3\cdot10^{-3}$ | 0.009 | 0.11 |

### 8.5 Classification at loose tol

Exact distance. `pm_classify` calls `tri_dist` for every pair with $r_s < 4$: on the sphere 135,000 far pairs,
2.9 % of master's fill at tol $10^{-3}$ and 3.9 % of the scratch build's. The model degree (3.4) and the start
(1.9) do not rise with $r$, and

$$ r_s \le r \le r_c = |c_T - c_{T'}|/d_m, \tag{8.3} $$

so when $r_s \ge 1$ and the start at $r_s$ is the floor or equals the start at $r_c$, the exact distance cannot
move it: 113,610 of the 135,000 pairs at $10^{-3}$ and 73,230 at $10^{-6}$. Taking $r = r_s$ for them (C1 of
§8.7) leaves every block bit for bit as it was and takes 3.1 % and 0.4 % off the scratch build's fill (10.36 and
25.56); their estimates, credited at the rate (3.3) of $r_s$, rise by a factor 1.01–1.26 and none reaches tol.
All 284 tests of ctest (three libraries, e1f4cae's suites) pass on this build, which fills the sphere in 0.79 s at
$10^{-3}$ and 1.54 s at $10^{-6}$ (AVX-512, best of three passes alternating with master): 214 and 417 ns per
entry, 0.69 and 0.63 of master's time.

Far route below `far_ratio`. A pair with $r < 0.25$ is near whatever its model degree, and at loose tol that
degree is low well inside: at $10^{-3}$ it is 16 or less from $r = 0.18$ at $k\,d \le 0.72$, from $r = 0.2$ at
$k\,d = 2.4$ and from $r = 0.23$ at $k\,d = 7.2$; at $10^{-6}$ it is 20 or more below $r = 0.25$. Table 8.4
sends the near pairs with $D \le D_h$ to the far route, with the guard of Note 1.

Table 8.4. Near pairs ($r < 0.25$) sent far when $D \le D_h$; scratch build of Note 1 (steps A and B). 1476
cases at $k\,d$ 0.3, 2.4, 7.2 and $p$ 1, 3, the 1488 drawn less two random placements that land at $r$ 0.278
and 0.375: the configurations of Table 1.1 at $r$ 0.10–0.245, 200 random pairs
(`stress.random_tri`, `stress.place` at gaps of 0.1–0.245 diameters, `default_rng(8)`) and $T = (0,0,0),
(d,0,0), (0,d,0)$ against $T + (0.3, 0.2, g)\,d$ at $r$ 0.11–0.24 (also $k\,d = 0.89$). Time of $A$ (the far
route over the near route); error the largest of $A$, $B$, $C$, $D$ against the library at tol $10^{-13}$, and
against `reference.py` (two resolutions) for the 207 cases where either route ends above tol.

| tol | $D_h$ | sent far | time, median (largest) | time of the set | largest error/tol |
|---|---|---|---|---|---|
| $10^{-3}$ | 14 | 200 | 0.20 (0.84) | 0.92 | 0.39 |
| | 16 | 458 | 0.26 (1.43) | 0.80 | 0.40 |
| | 18 | 700 | 0.26 (1.43) | 0.67 | 0.72 |
| | 20 | 898 | 0.31 (2.02) | 0.57 | 1.67 |
| $10^{-6}$ | 20 | 10 | 0.55 (1.35) | 1.00 | 0.12 |
| | 24 | 324 | 0.56 (3.14) | 0.89 | 0.81 |

$D_h = 16$ acts at loose tol only (no pair of the set at $10^{-6}$, none at $10^{-9}$ up to $D_h = 24$) and ends at
most 0.40 tol; $D_h = 20$ ends a needle above a needle ($r = 0.147$, $k\,d$ 0.3 and 2.4) at 1.67 and 1.54 tol in
$C$. A pair sent far costs a median quarter of its near evaluation.

### 8.6 The near route

The near route subtracts the even powers of $ikR$ through the sixth, $R^{-1}, R, R^3, R^5$ (through the eighth,
$w/R^3$ to $w R^5$, for $C$), with inner integrals in closed form (`pm_static_eval`), and integrates the remainder
by a rule on $T'$ of degree (3.6). Its cost grows as the gap closes through the outer rule alone (Table 8.5): the
closed-form potentials are nearly singular along the projections of the edges of $T'$ on $T$, and the outer rule
panels each ray of $T$ with sinh maps about its closest approach to them, so the outer points grow 3.3 times from
$g = 0.1$ to 0.01 and 2.1 times from 0.01 to 0.001. The rungs (3.2) and the remainder degree (3.6) follow tol and
$k\,d$, not the gap.

Table 8.5. $T = (0,0,0), (d,0,0), (0,d,0)$ against $T + (0.3, 0.2, g)\,d$, $d = 0.1$, $k = 2\pi$, $\mathcal L$,
RWG, master (SSE2): outer points of the two rungs (calls of `pm_eik`, one per point and a few for the remainder
check) / instructions ($10^6$).

| tol | rungs $n$ | $g = 0.1$ | 0.01 | 0.001 |
|---|---|---|---|---|
| $10^{-3}$ | 3, 4 | 424 / 4.0 | 1,388 / 8.7 | 2,880 / 15.5 |
| $10^{-6}$ | 6, 7 | 1,403 / 9.6 | 4,672 / 27.0 | 9,752 / 52.3 |

An outer point costs 4.1–4.9 k instructions: 2.6–3.3 k for the closed forms over lanes of eight points (6–25 % of
them padding), 0.5–0.7 k for the $e^{ikR}$ of the remainder rule. A fixed outer rule after the same subtraction,
as in EMK, costs the same at every gap but cannot follow those edges, so its error grows as the gap closes. A near
route whose cost stays flat as $g \to 0$ and keeps the certificate needs the outer integral of the static terms
handled as well: reduced to integrals over edges by homogeneity (Lenoir 2006; Lenoir and Salles 2012), or an outer
rule split along the projected edges of $T'$. Note 2 tests both against the ladder.

On the set of Table 8.4 the near route itself ends 11 cases at status 0 above tol, all at $k\,d = 7.2$ on random
pairs, by up to 4.1 tol and once by 13.6 tol in $D$: an edge of $T'$ at $r < 0.25$ against a thin $T$ ($\kappa
\approx 3\cdot10^5$), on master and on the build of Note 1 alike (`near-edge-over.json` in the deposit of §8.7),
passed to the kernel and validation threads.

### 8.7 Hand-off specification

Steps L, S and C are independent; each keeps the contract. The scratch build is master 5b12935 with steps A and B
of Note 1, L1–L6, S and C1 (`combined.diff` and `gating.diff` in `/mnt/project-files/research/note8/`, with the
drivers and scripts of this note).

L1. `compose_l` (`pm_compose_l.inc`): the contractions in real and imaginary arrays, one complex result per entry.

L2. `far_core3/6/10`: the moments $A$ of a strip pair by pair, real sums over the pair's points of the weighted
shapes times the real and imaginary strip products, then one complex update scaled by the area; $C$ and $G$
point by point as now.

L3. `tile_s` = 16; `pm_mom_far` tests finiteness by one sum over the batch and falls back to `finite_block` per
pair only when that sum is not finite; `far_block` takes each pair's $d_m$ from `pm_far_pair` instead of two
`tri_diam`; `pm_classify` calls `snap_pair` only when $r_s \le$ snap (beyond, no vertex of $T$ lies within the
snapping distance of a vertex of $T'$).

L4. `pm_eik` with a level set once per call from tol: the sine and cosine series to $u^7/u^8$, $u^{11}/u^{10}$ and
$u^{13}/u^{14}$ for tol from $3.2\cdot10^{-4}$, $1.2\cdot10^{-7}$ and $2\cdot10^{-11}$ (truncation on $|u| \le
\pi/4$: $3.1\cdot10^{-7}$, $1.2\cdot10^{-10}$, $2\cdot10^{-14}$, below tol/1000), the full series below and at
fixed orders; one loop per level; far strips only.

L5. `pm_family` keeps the vertices about the centroid (turned for $n \times$ RWG), the weights $w$ and whether the
family is RWG and has $\nabla \cdot f = 2w$; `pm_tested_far` composes $\mathcal L$ of two RWG families by (8.1),
any other families by `compose_l`.

L6. `far_core3/6/10`: the normal offsets only when $C$ is wanted, the point-by-point loop only for $C$ or $G$,
the barycentric rows of the rule as contiguous arrays, the area by the square root of the sum of squares
(`norm2` scales).

S. B2 of Note 1 evaluated as (8.2), the form `far_start` already has in the kernel's B14 pull request, with its rule
for thin pairs: a pair with $\max(\kappa_T, \kappa_{T'}) \ge 10$ keeps the rule of $D$ (the scratch build starts
every pair with $r \ge 1$; on the sphere $\kappa \le 1.45$). The powers of $e^{-\sigma}$ and $\Phi/4$ multiplied up a
scan from `pm_far_rule_degree`$(2p + 2)$ that stops at the first degree passing (1.9), below $d_{\text{mod}}$, and
$e^{-0.75\,s}$ once per pair. Left: the diameters of $\Phi$ from the families in place of two `tri_diam` per pair.

C1. When $r_s \ge \max(1, \text{far\_ratio})$, `fixed_order` = 0 and $D(r_s) \le 40$, the start at $r_s$, and when
it is above the floor the start at $r_c$ (8.3); when they agree, or the first is the floor, $r = r_s$ with its $D$,
rate and start, and no `tri_dist`. The start is the kernel's: `far_start`, or the rule of $D$ for a thin pair, so a
thin pair compares $D(r_s)$ with $D(r_c)$.

C2. `pm_classify`: a pair is far when $r \ge$ far_ratio or $D \le 16$, and $D \le 40$. As for any far pair
below $r = 1$, its status 0 rests on the guarded ladder's own estimate: the guard rung, the credit at $\sigma_c$,
no credit on the rungs from 17 or 18 to 20 of a thin pair (A1–A4 of Note 1). The edge ladders keep `far_ratio`.
The documentation of `far_ratio` gains the exception.

Checks for the kernel and validation threads: the sphere fill within $10^{-15}$ relative per block of master
under L1–L3 and L6, within $2\cdot10^{-7}$ under L4 and L5 at tol $10^{-3}$, bit for bit unchanged by C1;
`instr.py`: the far class and the fill fall, the touching classes stay; `stress.py` with no new case at status 0
above tol; the near pairs of Table 8.4 at tol $10^{-3}$ and $10^{-2}$ against `reference.py`.

### 8.8 Risk

L4 spends a factor 1000 of tol on the series: a block whose strip products cancel by more than that would see the
series error reach tol; on the sphere the largest change is $1.2\cdot10^{-4}$ tol. C2 certifies a pair taken from
the near route by the guarded ladder alone, below the range Note 1 tested ($r \ge 0.26$): the 0.40 tol at most of
$D_h = 16$ on the 1476 cases of Table 8.4 is evidence on those shapes, not a bound, and $D_h = 20$ ends two needle
pairs above tol; near pairs of other shapes may need a lower $D_h$. C1 moves no block on the sphere; elsewhere the
lower credit of $r_s$ can add a rung, never an error.

## References

- Baran, M. (1988). Siciak's extremal function of convex sets in $\mathbb{C}^N$. *Ann. Polon. Math.* 48, 275–280.
- Donaldson, J. D. and Elliott, D. (1972). A unified approach to quadrature rules with asymptotic estimates of
  their remainders. *SIAM J. Numer. Anal.* 9, 573–602.
- Espelid, T. O. and Sørevik, T. (1989). A discussion of a new error estimate for adaptive quadrature. *BIT* 29,
  283–294.
- Lenoir, M. (2006). Influence coefficients for variational integral equations. *C. R. Math. Acad. Sci. Paris* 343,
  561–564.
- Lenoir, M. and Salles, N. (2012). Evaluation of 3-D singular and nearly singular integrals in Galerkin BEM for
  thin layers. *SIAM J. Sci. Comput.* 34, A3057–A3078.
- Xiao, H. and Gimbutas, Z. (2010). A numerical algorithm for the construction of efficient quadrature rules in
  two and higher dimensions. *Comput. Math. Appl.* 59, 663–676.
