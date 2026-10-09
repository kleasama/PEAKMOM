# PEAKMOM research notes

Each note takes one question about the kernel from the problem to a specification the kernel thread
implements: the mathematics, the evidence of a prototype run outside the tree against the library's
fixed-order evaluations and an independent reference, the expected gain and the risk. Equations are
numbered (n.k) by note; handbook (2.1), (3.x), §3.x and Algorithm 3.x refer to `HANDBOOK.md`, other § to these notes.

## Proposals

Ranked by expected effect and confidence; refreshed by every note.

| rank | proposal | note | effect, measured or expected | risk | state |
|---|---|---|---|---|---|
| 1 | far ladders below $r = 1$: guard rung, credit at the edge rate | 1 | removes the far silent failures of 1.2.0 (6 of 3240 adversarial pairs at 11–35 tol and 21 cases of `check_far` at up to 40 tol, §1.1) with no new case above tol; instructions: fill +3.7 %, vertex, contact and piercing pairs +0.3 to +1.6 %, other classes unchanged (Table 1.5) | none: estimates only grow | in master (B14) |
| 2 | far pairs from $r = 1$: start from the two-term error model, span credit | 1, 8 | with rank 1: far pair −33 % / −43 % instructions at tol $10^{-6}$ / $10^{-8}$, fill −4.4 % (Table 1.5); far evaluations of the fills 0.74–0.79 of 1.2.0; evaluated as (8.2), sphere fill −4.8 % at tol $10^{-3}$ and −37 % at $10^{-6}$ (§8.4) | the span credit lowers estimates: no new case above tol on the sets of §1.5 or in `stress.py`; (1.9) gives a thin cap a start 1.22 tol off, so thin pairs keep the start of 1.2.0 (Table 1.6) | in master (B14) |
| 3 | leaner far pair: real accumulation, reduction by pair, RWG compose, $e^{ikR}$ series cut at tol/1000 | 8 | sphere fill −22 % at tol $10^{-3}$, −11 % at $10^{-6}$; with rank 2 the far pair falls from 14.5 to 10.0 k instructions and from 48.2 to 22.0 k (Table 8.1); with ranks 2 and 4 the fill takes 0.69 and 0.63 of master's time | the cut series spends a factor 1000 of tol: blocks move by at most $1.2\cdot10^{-4}$ tol | hand-off |
| 4 | exact distance only where it can move the start | 8 | fill −3.1 % at tol $10^{-3}$, −0.4 % at $10^{-6}$ (§8.5) | none: blocks bit for bit, estimates of the gated pairs up to 1.26 times higher | hand-off |
| 5 | near pairs to the far route when the model degree is 16 or less | 8 | at tol $10^{-3}$ a pair sent far costs a median quarter of its near evaluation, the near set 0.80 of its time (Table 8.4); nothing at tol $\le 10^{-6}$ | rank 1's guarded estimate certifies it below $r = 0.26$, untested there: at most 0.40 tol on 1476 cases | hand-off |
| 6 | touching ladders at loose tol: order 4 first on common-edge and common-vertex pairs (T1), to be superseded by the kernel's queued B20; the self pair's tie to the graded rule | 2 | at tol $10^{-3}$ the 44 of 150 random edge and vertex pairs at status 0 above tol (2 above 10 tol) fall to none under B20's prototype, and under T1 for +8.1 % on the sphere fill (+45 % on its touching pairs; Tables 2.5, 2.6), kept as the record; a right isosceles self pair −31 %, −37 %, −55 % at tol $10^{-3}$, $10^{-6}$, $10^{-8}$ | T1: the ladder check's bow-tie, 6 cases above tol become 12, at most 5.9 tol | B20 queued (kernel, open); tie: hand-off |
| 7 | shallow piercing pairs: a floor where snapping moves a contact point | 9 | the 27 runs at status 0 with $C$ off by 0.88–2.5 $\lvert C\rvert$ ($p$ = 1, 2) end at status 5 ($\varepsilon_s$ 1.4–5.6); no status-0 run within 10 tol changes (§9.2) | none: estimates only grow | hand-off |
| 8 | near remainder by one product rule per pair, judged on both rules | 2, 9 | the remainder is 41 % of the near pair of `instr.py` at $k\,d$ 2.4, tol $10^{-6}$; judged by (9.5), the two rules take that of $A$ and $C$ from 4.0 to 0.41 M and cost 0.16–1.12 times master's remainder on unequal near pairs to $k\,d_{\max} = 7.5$ (§2.4, §9.4) | `remainder_check` alone: 49 of 160 unequal near runs at status 0 above tol (30 above 10 tol); (9.5): none, `est` at least 3.7 times the error; above $k\,d_{\max} = 7.5$ (the pair of `instr.py` at $k\,d$ 24) today's route | hand-off |
| 9 | near pairs by homogeneity: parallel planes by radial closed forms, tilted planes about their line | 2 | parallel: 6.3–28.8 times fewer instructions on the pair of Table 8.5, medians 3.0–18.2 by distance on 83 random pairs, points growing as $\ln(1/g)$ (Tables 2.2, 2.3); tilted with $\kappa(c) \le 4$ (65 % of the pairs below $10^{-2}\,d$, 43 % above): 1.3–8.9 times, priced (Table 2.4) | `est` at least 1.16 and 1.18 times the error on parallel and tilted pairs; the tilted pairs' higher $C$ lanes are untried; the near-parallel band keeps today's route | hand-off |
| 10 | piercing pairs by homogeneity about their common segment | 9 | 22–10,650 times fewer instructions on the 51 pairs of §9.1 at tol $10^{-6}$ (Table 9.3), each within tol at status 0 or at status 5 where rounding (9.4) exceeds tol; the piercing pair of `instr.py` from 373 and 562 M to 3.3 and 5.9 M at $k\,d$ 2.4, tol $10^{-6}$ and $10^{-8}$ | $p = 1$ and $k\,d_{\max} \le 7.5$ only; the references are the reduction's own convergence | hand-off |
| 11 | common-vertex and common-edge pairs near overlap: homogeneity about the shared vertex or edge (Lenoir and Salles 2012) | 9 | validation's lifted overlap that shares a vertex ends at status 5 on master with $A$ off by 5–9$\cdot10^{-4}$ at every tol; about the vertex it meets every tol from $10^{-4}$ to $10^{-12}$ at rung 2 or 3 (§9.4) | the common-edge case and $k\,d$ 24 untried | open |
| 12 | touching strips: $v$-moments contracted before the strip | — | `kernel_strip` is 75 % of a common-vertex pair | 16 lanes at 512 bit measured slower in 1.2 | open |
| 13 | far ladder of one rule: an a-priori bound or a null rule instead of the lower rung | 3 | the lower rung, 20–40 % of a far ladder, 24 % of a far pair at $k\,d$ 2.4, tol $10^{-6}$; 9 of 45 point pairs at tol $10^{-3}$ after rank 2 | null rules on a rule's own points reach degree $0.55\,d$ and miss 19 % of pair errors; a nodewise bound held on 44 pairs at a median 165 times the error | open |
| 14 | near potentials above $k\,d \approx 30$: the subtracted series and the remainder rule | 5 | the remainder of $A$ and $C$ is 363 M of the near pair of `instr.py` at $k\,d$ 24, tol $10^{-8}$, where one product rule even of degree 40 errs by $2.4\cdot10^{-8}$ (§9.4); the subtracted series is $2.5\cdot10^5$ times $\lvert A\rvert$ at $k\,d$ 24, and at a gap of $0.001\,d$ the library ends at status 5 with `est` $4.9\cdot10^{-2}$ for tol $10^{-12}$ (§2.4) | the floor of the subtracted terms grows as $(k\,d)^m/m!$ | open |
| 15 | $e^{ikR}$ in the far strips: range reduction, recurrences, 512 bit | 4 | strip products 42 % / 70 % of a far pair at tol $10^{-3}$ / $10^{-6}$ after ranks 2 and 3 (Table 8.1), the range reduction and the quadrant left once the series is cut | 512 bit measured slower on this host | open |
| 16 | triangle tables once per distinct triangle within a call | 4 | node mapping and areas 7 % of a far pair at tol $10^{-3}$ after ranks 2 and 3 (Table 8.1), 1–4 % at $10^{-6}$ | none: bitwise identical | open |
| 17 | far rule of a thin triangle along its long axis | 1 | needles converge in plateaus (§1.3) | a new rule family | open |
| 18 | touching edges of needles meeting at a short edge with collinear long edges | 2 | their $B$ and $D$ converge algebraically: the bow-tie of the ladder check, 6 cases above tol at tol $10^{-2}$ (12 under T1), at most 5.9 tol (§2.8) | no start or credit is honest on an algebraic rate | open |
| 19 | the 60-point rule of degree 17 (Xiao and Gimbutas 2010) for Dunavant's 61 | — | −3.3 % of a rung on rule 17 | results move within tol | open |

## Note 1. Far ladder: the rate of a triangle, a guard rung and a two-term start

### 1.1 Problem

Algorithm 3.2 of 1.2.0 took the change $\delta(d_1, d_0)$ between two rules as the error of the coarser one and
credited the finer one with $e^{-0.75\,s\,(d_1 - d_0 - 1)}$, $s$ the model rate (3.3). On 3240 adversarial far
pairs (Table 1.1: five configurations, $r \in [0.26, 1.2]$, $k\,d \in \{0.3, 2.4, 12\}$, $p \le 3$, tol
$10^{-8}$–$10^{-12}$) 1.2.0 returned status 0 above 10 tol six times and above 2 tol 39 times, against the
contract of Chapter 3. `check_far` of `stress.py` found 21 such cases, up to 40 tol: 14 in the moments, of $A$
or $C$ and of $D$, whose edge ladders (`edge_run`) ended the same way (Table 1.4), and 7 in the blocks $nL$,
$K$, $nK$. `check_far`, in master since B14, sweeps a
needle above and beside its copy, an equilateral triangle facing its mirror image and a small triangle facing
an edge, at gap/$d$ 0.20 to 1.00 by 0.01, $k\,d$ 0.3 and 2.4, $p$ 1 and 2, tol $10^{-8}$ and $10^{-10}$, the
moments $A$, $B$, $C$, $D$ and the blocks $L$, $nL$, $K$, $nK$ against fixed order 40. On the sphere and plate
fills every far pair ended at its first rung (§3.4): the start was above the need.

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
plateau of $10^{-5}$. In 1.2.0 the guard $\max(u, u_{\text{prev}})$ of Algorithm 3.2 caught a plateau of two
rules, but not on the first rung, and all six silent pairs ended on their first rung, at degree 24–32.
`edge_run` kept no previous change, so for $B$ and $D$ two rules that agreed ended any rung.

### 1.4 Phase spread and a two-term model

With $c_T, c_{T'}$ the centroids, $R_0 = |c_T - c_{T'}|$, $\hat u = (c_T - c_{T'})/R_0$, $x = c_T + \xi \in
T$ and $y = c_{T'} + \eta \in T'$,

$$ |x - y| = R_0 + \hat u\cdot(\xi - \eta) + \frac{|(\xi - \eta)_\perp|^2}{2R_0} + O\big(d_m^3/R_0^2\big), $$

so on $T$ the kernel is $e^{ikR_0}\,e^{ik\,\hat u\cdot\xi}$ times a factor whose phase varies by at most
$|k|(\rho_T + \rho_{T'})^2/(2R_0)$, $\rho$ the radii of handbook (2.1). Its phase spread on $T$ is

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
ps: it gains $r$, from which `far_block` takes the guard ($r < 1$) and $\sigma_c$ (`credit_rate`), and the guard rule runs for the guarded pairs of a batch only.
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

B1. Phase spread $\Phi = \max(\Phi_T, \Phi_{T'})$ of (1.6), from the centroids and the radii of handbook (2.1)
that `pm_classify` has.

B2. Start (corrected by B14). With $d_{\text{mod}} =$ `pm_far_rule_degree`$(\max(D, 2p + 2))$, $d_1$ is the
smallest rule degree $d \ge 2p + 2$ below $d_{\text{mod}}$ with

$$ \hat\varepsilon_{d_0}\, e^{-0.75\,s\,(d - d_0 - 1)} \le \text{tol}, \qquad d_0 = \texttt{far\_below}(d), \tag{1.9} $$

$\hat\varepsilon$ of (1.7); $d_1 = d_{\text{mod}}$ when none passes.
The $\sigma$ of (1.7) is the uncapped
edge rate by design: the cap of (3.3) stands for the growth of $e^{ikR}$ off the triangle, which (1.7)
carries in its second term. A scan down from $d_{\text{mod}}$ that stops at its first failure finds the
same $d_1$ on 83,160 grid cases ($r$ 1–64, $k\,d$ 0.01–60, tol $10^{-3}$–$10^{-12}$, $p$ 1–3, $\Phi$
0.3–1 of $|k|\,d_m$), at one or two tests per pair. `pm_classify` keeps $d_1$ as the pair's degree, so that
`far_block` batches by it; the fixed orders keep $D$. A thin pair, $\max(\kappa_T, \kappa_{T'}) \ge 10$, keeps
the start of 1.2.0, as in B3: on a thin cap (1.9) gives degree 13, whose rule errs 1.22 tol (Table 1.6).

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
to 38 → 40; on the others the cases of 1.2.0 stay, up to 1.5 tol (random, $10^{-8}$). B14 leaves 9 of 19,863
random far pairs at status 0 above tol, each at or below its error in 1.2.0; four are thin pairs at $r \ge 1$
(Table 1.6). A rule along the long axis of a thin triangle (proposal 17) would remove the needle cases. At
complex $k$ ($k\,d = 2.4i$, $10i$, $2.4(1 + 0.3i)$, $10(1 + 0.3i)$; the random and adversarial pairs, $A$ with
$G$) neither step ends a ladder above 10 tol, where 1.2.0 ends four at up to 38 tol, nor above tol a case that
1.2.0 does not, the largest at 1.7 tol; these sets, mostly below $r = 1$, cost 1.07–1.47 (A) and 1.06–1.45
(A + B) of 1.2.0. The constant 0.1 of (1.7) was set on the fills and moves cost only.

Table 1.6. B14 (956f20b) against its base (5bec22d, the far ladders of 1.2.0): 20,000 random far pairs
(`randfar.py`: five shapes, $r$ 0.25–32, $k\,d$ 0–12, $p$ 1–3, tol $10^{-4}$–$10^{-12}$), counted on the
19,863 whose rules 38 and 40 agree within tol/10 (`summary.log`), and a thin cap (`ladder12504.log`);
/mnt/project-files/kernel/b14-random-far/.

| | 1.2.0 | B14 |
|---|---|---|
| status 0 above tol | 87, at most 6.87 tol | 9, at most 1.63 tol |
| status 0 above 10 tol | 0 | 0 |
| status 5 | 152 | 152, no status changed |
| error/`est`, errors above $10^{-12}$ | at most 9.2 | at most 3.07 |
| thin cap: conditioning 351, $r$ 1.14, $k\,d$ 8.19, $p$ 1, tol $10^{-8}$ | start 17, error of $A$, $C$ $5.3\cdot10^{-4}$ tol | the same; (1.9) would start at 13, error of $A$, $C$ 1.22 tol |

## Note 2. Near pairs by homogeneity; touching ladders at loose tol

### 2.1 Problem

The near route (§8.6) costs 4.0, 8.7 and 15.5 M instructions at tol $10^{-3}$ for gaps of $0.1\,d$, $0.01\,d$ and
$0.001\,d$, and 9.6, 27.0 and 52.3 M at $10^{-6}$ (Table 8.5), the growth all in its outer rule on $T$, whose sinh
panels follow the projections of the edges of $T'$. SCUFF-EM, its static integrals cached, takes a flat 30 µs at
$\varepsilon_B \approx 10^{-7}$ where PEAKMOM takes 746, 3010 and 5610 µs at $10^{-6}$ (`BENCHMARKS.md` Table 5.2).
The remainder rule of (3.6) runs at every outer point of every rung: 41 % of the near pair of `instr.py` at $k\,d$
2.4, tol $10^{-6}$ (4.4 of 10.8 M per pair, 4.0 M of it in $A$ and $C$) and 94 % at $k\,d$ 24, tol $10^{-8}$ (382 of
406 M, 363 M; callgrind, SSE2, master 7da0323, `remshare.py`).

Algorithm 3.1 starts the touching ladder at $n_1 = 3$ for tol $\ge 3.55\cdot10^{-4}$ (3.2), outside its evidence (1.1:
tol $10^{-4}$–$10^{-12}$, $n_1 \ge 4$). The competitive thread asks why the common-edge pair's $\mathcal K$ costs 3.3
times its $\mathcal L$ at tol $10^{-3}$ where DEMCEM's $\mathcal K$ is cheaper than its $\mathcal L$ (`BENCHMARKS.md`
Table 4.1), and why a right isosceles self pair costs 16 or 11.4 µs by its turn in its plane (chapter 3 there).

### 2.2 Tilted pairs: homogeneity about the line of the planes

Let the planes $\Pi \ni T$ and $\Pi' \ni T'$ meet in the line $\ell$, and $c \in \ell$. The map $(x, y) \mapsto (c +
t(x - c),\ c + t(y - c))$ keeps each triangle's plane and takes $x - y$ to $t(x - y)$, so $R^q$ is homogeneous of
degree $\mu = q$ and $w R^q$, $w = (x - y)\cdot n'$, of degree $q + 1$. For $f$ homogeneous of degree $\mu$, Euler's
identity $\nabla_x\cdot\big((x - c) f\big) + \nabla_y\cdot\big((y - c) f\big) = (4 + \mu) f$ and the divergence
theorem on each triangle give (Lenoir 2006; Lenoir and Salles 2012)

$$ (4 + \mu)\int_T\!\!\int_{T'} f\,\mathrm dS_y\,\mathrm dS_x = \sum_{e \subset \partial T} h_e \int_e\!\int_{T'} f\,
 \mathrm dS_y\,\mathrm ds_x + \sum_{e' \subset \partial T'} h_{e'} \int_T\!\int_{e'} f\,\mathrm ds_y\,\mathrm dS_x,
 \qquad h_e = (x_e - c)\cdot\nu_e, \tag{2.1} $$

$\nu_e$ the outward unit normal of $e$ in its plane and $x_e \in e$. Call the right-hand side $B[f]$ ($B$, like $\rho$
of §2.3, is local to this note). With $s_i = N_i(c)$, $t_j = N'_j(c)$, $F_{ij} = B[N_i N'_j f]$, $\Omega = \sum_{ij}
F_{ij}$, $\Psi_j = \sum_i F_{ij} - t_j\Omega$ and $\Psi'_i = \sum_j F_{ij} - s_i\Omega$, the parts of $N_i N'_j$ of
degree 0, 1 and 2 about $c$ give, for $p = 1$,

$$ \int_T\!\!\int_{T'} N_i N'_j f = \frac{s_i t_j \Omega}{4 + \mu} + \frac{s_i \Psi_j + \Psi'_i t_j}{5 + \mu} +
 \frac{F_{ij} - s_i t_j \Omega - s_i \Psi_j - \Psi'_i t_j}{6 + \mu}. \tag{2.2} $$

The inner integrals of $B$ are potentials of one triangle at points of an edge of the other, in closed form:
`pm_static_eval` of $T'$ for the lanes of $A$ ($R^{-1}, R, R^3, R^5$) and of $C$ ($w R^q$, $q = -3, -1, 1, 3, 5$; $w$
is constant over $T'$) at the edges of $T$, of $T$ for $A$ at the edges of $T'$. For $C$ at the edges of $T'$, with
$n' = (n\cdot n')\,n + n'_\parallel$, the part along $n$ is $(n\cdot n')$ times the potentials of $T$ for its own
normal, and the in-plane part follows from $(x - y)\cdot n'_\parallel\,R^q = n'_\parallel\cdot\nabla_x R^{q+2}/(q +
2)$ by the divergence theorem on $T$: area and line potentials of $R^{q+2}$, $R^7$ among them for $q = 5$. The outer
integrals run over the six edges by Gauss panels sinh-graded about the closest approaches to the other triangle's
edges (width the distance) and about an end whose foot lies in the other triangle (width its height), at most 2.3 in
sinh length and $n$ points per panel: points grow as $n\ln(1/g)$.

The weights $h_e$ cancel when $c$ lies far from a triangle:

$$ \kappa(c) = \max_{\tau \in \{T, T'\}} \frac{1}{2|\tau|}\sum_{e \subset \partial\tau} |h_e|\,|e| \ \ge 1,
 \tag{2.3} $$

with equality for $c \in \tau$. The branch takes for $c$ the point of $\ell$ nearest the midpoint of the closest
points of $T$ and $T'$ and runs when $\kappa(c) \le 4$.

### 2.3 Parallel pairs: homogeneity in the plane

When $\Pi \parallel \Pi'$ at distance $g$, let $\hat x, \hat y$ be the in-plane coordinates of $x, y$ in one frame,
$\rho = |\hat y - \hat x|$ and $R = (\rho^2 + g^2)^{1/2}$. Scaling both triangles about an in-plane $c$ from $t = 0$
to 1 gives, for $W(\hat x, \hat y)$ homogeneous of degree $m$ about $(c, c)$,

$$ \int_T\!\!\int_{T'} W R^p = \sum_{e \subset \partial T} h_e \int_e\!\int_{T'} W K_{p,m}(\rho) + \sum_{e' \subset
 \partial T'} h_{e'} \int_T\!\int_{e'} W K_{p,m}(\rho), \qquad K_{p,m}(\rho) = \int_0^1 t^{3+m}\,(t^2\rho^2 +
 g^2)^{p/2}\,\mathrm dt. \tag{2.4} $$

$A$ takes $p = -1, 1, 3, 5$; $C$ is $\mp g$ times the lanes $p = -3, -1, 1, 3, 5$ ($w = \mp g$). With $a = \nabla
N_i$, $b = \nabla N'_j$, the weights split into homogeneous parts: when the zero lines of $N_i$ and $N'_j$ cross at an
angle whose sine is at least 1/2, $N_i N'_j$ has degree 2 about the crossing; otherwise, with $b = \lambda a +
\lambda_\perp a_\perp$, $o$ the mean of the six vertices, $u = a\cdot(\hat x - o)$, $v = a\cdot(\hat y - o)$, $\alpha
= N_i(o)$, $\beta = N'_j(o)$, $\gamma = -(\alpha + \beta/\lambda)/2$ and $\delta = \alpha - \beta/\lambda$,

$$ N_i N'_j = \lambda_\perp N_i\, a_\perp\cdot(\hat y - o) + \lambda\,(u - \gamma)(v - \gamma) - \frac{\lambda
 \delta^2}{4} + \frac{\lambda\delta}{2}\, a\cdot(\hat y - \hat x), \tag{2.5} $$

of degree 2 about $o - \alpha a/|a|^2$ and about $o + \gamma a/|a|^2$, of degree 0, and a gradient: $\int_T\int_{T'}
(\hat y - \hat x) R^p = -(p + 2)^{-1}\sum_{e \subset \partial T} \nu_e \int_e P_{p+2}$, $P_q(\hat x) = \int_{T'} R^q$.
The inner integrals are radial: with $d_{e'} = (\hat y_{e'} - \hat x)\cdot\nu_{e'}$,

$$ \int_{T'} F(\rho)\,\mathrm dS_{\hat y} = \sum_{e' \subset \partial T'} d_{e'} \int_{e'}
 \frac{Q(\rho)}{\rho^2}\,\mathrm ds, \qquad \int_{T'} (\hat y - \hat x)\,F(\rho)\,\mathrm dS_{\hat y} = \sum_{e'
 \subset \partial T'} \nu_{e'} \int_{e'} Q(\rho)\,\mathrm ds, \qquad Q(\rho) = \int_0^\rho r F(r)\,\mathrm dr,
 \tag{2.6} $$

and for $F = K_{p,m}$

$$ Q_{p,m}(\rho) = \frac{1}{p + 2}\int_0^1 t^{1+m}\Big[(t^2\rho^2 + g^2)^{(p+2)/2} - g^{p+2}\Big]\,\mathrm dt,
 \tag{2.7} $$

a combination of $R$, $R^3$, $R^5$, $R^7$, $(R + g)^{-1}$, $(R + g)^{-2}$, $(R + g)^{-3}$ and 1 with coefficients in
powers of $g$ (25 tables from SymPy). Along an edge at in-plane distance $d$ from $\hat x$, with $r_\perp = (d^2 +
g^2)^{1/2}$ and $l$ measured from the foot, these integrate in closed form through $\operatorname{asinh}(l/r_\perp)$,
$\tau = l/(R + r_\perp)$ and $\int_0^1 s^{2i}(1 + z s^2)^{-k}\,\mathrm ds$, $z = \big(d\tau/(r_\perp + g)\big)^2$
(series below $z = 0.05$, arctangent forms above). On a segment far to one side of the foot ($\tau_1\tau_2 > 0$,
$|\tau| \ge 0.9$ at both ends) the forms of $(R + g)^{-k}$ lose up to $2.4\cdot10^{-2}$ to the cancellation of their
end values; a 5-point Gauss rule in $\eta = 1 - |\tau|$ there brings every atom within $3.4\cdot10^{-13}$ of 30-digit
mpmath on 600 random segments ($d$, $g$ from $10^{-8}$ to 1) and moves the lanes by at most $3.5\cdot10^{-16}$. The
lanes agree with numerical inner integrals to $6.9\cdot10^{-13}$ ($p = -3$), $9.7\cdot10^{-12}$, $6.6\cdot10^{-11}$,
$3.7\cdot10^{-11}$ and $3.0\cdot10^{-11}$ ($p = 5$), the accuracy of those integrals. In C (`cf.c`, `-O3`) a point of
an edge costs 3.2 k instructions for every lane of $A$ and $C$ and both weight degrees, against 4.1–4.9 k for an outer
point of the near route; the edge rules are those of §2.2.

### 2.4 Remainder

What the static series leaves,

$$ \chi_k(R) = \frac{1}{R}\Big(e^{ikR} - \sum_{m=0}^{3}\frac{(ikR)^{2m}}{(2m)!}\Big), $$

begins with the polynomial $ik + (ik)^3R^2/3! + \dots$; its first other term, $(ik)^8R^7/8!$, is as smooth at any gap.
The library's rule of degree $D_r$ (3.6) on each triangle, Dunavant's to degree 17 and above it the conical Gauss
product of `pm_tri_product` ($21^2 = 441$ points at degree 40), integrates it once per pair with an error independent
of the gap (Table 2.1): $n_D^2$ point pairs, $n_D$ the points of the rule, at the 181–201 instructions per point pair
of the library's own loop for $A$ and $C$ (`remshare.py`), against $n_D$ points at every outer point of every rung
today. On the pair of `instr.py` at $k\,d$ 24, tol $10^{-8}$, the remainder of $A$ and $C$ would take 35 M
instructions ($441^2$ point pairs) in place of 363 M, and at $k\,d$ 2.4, tol $10^{-6}$, 0.05 M (Dunavant's degree 8,
16 points) in place of 4.0 M; the far route's orbit rule of degree 40 (294 points) would take 16 M, untried. Note 9
corrects both (§9.4): judged on both rules by (9.5), the pair at $k\,d$ 2.4 takes degree 14 and 0.41 M, and at
$k\,d$ 24 degree 40 errs by $2.4\cdot10^{-8}$.

Table 2.1. The remainder by the conical product rule of degree $2n - 2$ ($n^2$ points on each triangle): largest error
over $\max|A_{ij}|$ against the library at tol $10^{-12}$, and the remainder's moments over $\max|A_{ij}|$; ranges
over $g$ = 0.1, 0.01, 0.001, $10^{-4}$; parallel: $T = (0,0,0), (d,0,0), (0,d,0)$ and $T + (0.3, 0.2, g)\,d$; tilted:
that $T'$ turned by 20° about the $x$ axis through its centroid, lowest vertex at height $g\,d$; $d = 0.1$. At $k\,d$
6 the library ends at status 5 in all eight runs.

| pair | $k\,d$ | remainder | degree 2 | 4 | 6 | 8 | 10 |
|---|---|---|---|---|---|---|---|
| parallel | 0.6 | 0.16–0.19 | 4–5·10⁻⁴ | 3–4·10⁻⁷ | 1–2·10⁻¹⁰ | 6·10⁻¹³–2·10⁻¹¹ | 5·10⁻¹³–1·10⁻¹¹ |
| | 2.4 | 0.58–0.70 | 2–3·10⁻² | 3·10⁻⁴ | 2–3·10⁻⁶ | 2·10⁻⁸ | 4–5·10⁻¹⁰ |
| | 6 | 4.7–5.4 | 3 | 1–2·10⁻¹ | 2·10⁻³ | 5–6·10⁻⁵ | 2·10⁻⁶ |
| tilted | 0.6 | 0.18–0.22 | 5–6·10⁻⁴ | 4–5·10⁻⁷ | 2·10⁻¹⁰ | 2–3·10⁻¹³ | 6·10⁻¹⁵–1·10⁻¹⁴ |
| | 2.4 | 0.65–0.77 | 2–3·10⁻² | 3–4·10⁻⁴ | 3·10⁻⁶ | 2–3·10⁻⁸ | 6–7·10⁻¹⁰ |
| | 6 | 5.1–6.2 | 3 | 2·10⁻¹ | 2·10⁻³ | 6–7·10⁻⁵ | 2·10⁻⁶ |

At $k\,d$ 0.6 the parallel errors of degrees 8 and 10 are those of the static part subtracted from the reference. At
$k\,d$ 12 and 24 ($g = 0.1$) the rule errs by $8\cdot10^{-6}$, $4\cdot10^{-8}$ and $9\cdot10^{-10}$ at degrees 14, 20
and 26, and by $2\cdot10^{-2}$, $7\cdot10^{-5}$, $7\cdot10^{-7}$ and $1\cdot10^{-7}$ at degrees 14, 20, 26 and 32, the
last values the reference's own: the static series is $1.4\cdot10^3$ and $2.5\cdot10^5$ times $|A|$ there, and the
library ends status 5 at tol $10^{-12}$ (at $g = 0.001$ and $k\,d$ 24 with `est` $4.9\cdot10^{-2}$; proposal 14).

### 2.5 Certificate

Both branches run the ladder (3.2) on the order $n$ of their edge rules, $\delta$ of (3.1) between rungs, and report

$$ \text{est} = \max\big(3\,\delta,\ \varepsilon_r,\ \varepsilon\big), \tag{2.8} $$

$\varepsilon_r$ the remainder check of §3.5 doubled (a rule on each triangle; (9.5) under H1, Note 9) and
$\varepsilon$ the floor (3.7) with the larger $\gamma$ of the two triangles, both of which act as sources in (2.1) and
(2.4); a pair with a triangle on the thin route of §3.5 keeps today's route. The certificate is claimed in the
kernel's form: $\delta$ of (3.1), $A$ and $C$ together, against the error of `stress.py`, the larger of those of $A$
and $C$ in the max norm (`rungs31.py`). On the 83 random parallel pairs of §2.6, of 498 consecutive rungs $(n, n +
1)$, $n = 3$–8, 496 with an error above $10^{-12}$, $\delta$ alone fell below the error three times, at 0.39, 0.46 and
0.53 of it, and $3\delta$ never (at least 1.16 times the error); on $A$ and $C$ apart in the max norm, twice in 981 of
996 (0.91, 0.95; $3\delta \ge 2.72$).

### 2.6 Evidence

Prototypes (NumPy, and the kernel's closed forms through a scratch library) give the static moments $A$ and $C$ ($k =
0$, where the gap acts) against the library at tol $10^{-13}$, errors as in `stress.py` ($C$ at the scale of (3.1)). A
new branch is priced at 3.2 k instructions per edge point plus its remainder ($n_D^2 \times 201$); today's route is
counted by callgrind (SSE2; Table 8.5 for the offset pair, $\mathcal L$; master 661dfac for the random pairs, $A$ and
$C$).

Table 2.2. The pair of Table 8.5 by the parallel branch: rungs, `est` (2.8), error, edge points (today's outer
points), instructions in $10^6$ (today's).

| tol | $g$ | rungs | est | error | points | instructions | today/new |
|---|---|---|---|---|---|---|---|
| $10^{-3}$ | 0.1 | 3, 4 | $9.99\cdot10^{-4}$ | $1.8\cdot10^{-5}$ | 161 (424) | 0.52 (4.0) | 7.7 |
| | 0.01 | 3, 4, 6 | $1.3\cdot10^{-4}$ | $4.1\cdot10^{-8}$ | 429 (1,388) | 1.38 (8.7) | 6.3 |
| | 0.001 | 3, 4, 6 | $1.7\cdot10^{-4}$ | $5.3\cdot10^{-8}$ | 559 (2,880) | 1.80 (15.5) | 8.6 |
| $10^{-6}$ | 0.1 | 6, 7 | $2.1\cdot10^{-7}$ | $6.5\cdot10^{-9}$ | 299 (1,403) | 0.99 (9.6) | 9.7 |
| | 0.01 | 6, 7 | $8.7\cdot10^{-8}$ | $3.2\cdot10^{-9}$ | 429 (4,672) | 1.40 (27.0) | 19.3 |
| | 0.001 | 6, 7 | $1.0\cdot10^{-7}$ | $3.7\cdot10^{-9}$ | 559 (9,752) | 1.82 (52.3) | 28.8 |

The edge points are $23n$, $33n$ and $43n$ per order at the three gaps, growing as $\ln(1/g)$. From $0.1\,d$ to
$0.001\,d$ the branch grows 3.4 times at tol $10^{-3}$ (a third rung) and 1.8 times at $10^{-6}$, against 3.9 and 5.4
today.

Table 2.3. 90 random parallel pairs (`default_rng(31)`; $T$ by `stress.random_tri`, $T'$ a copy of $T$ above it, a
copy turned in its plane or a random triangle, 30 each, at plane gaps log-uniform in $[10^{-4}, 0.25]\,d$, the last
two offset in the plane by normal deviates of $0.4\,d$; $d = 0.1$, $k = 2\pi$, $p = 1$), 83 with a reference at status
0: instructions per pair in $10^6$, today's ($A$, $C$) → the branch's, medians, and their ratio, median (range); the 9
at distances of 0.21–0.59 $d$ are left out.

| distance/$d$ | pairs | tol $10^{-3}$ | ratio | tol $10^{-6}$ | ratio |
|---|---|---|---|---|---|
| $10^{-4}$–$10^{-3}$ | 19 | 21.3 → 2.09 | 10.4 (7.0–25.3) | 39.5 → 2.32 | 18.2 (9.3–39.0) |
| $10^{-3}$–$10^{-2}$ | 19 | 9.63 → 1.59 | 7.5 (2.1–12.7) | 21.4 → 1.86 | 12.8 (6.6–25.0) |
| 0.01–0.05 | 11 | 5.91 → 1.01 | 5.9 (2.8–16.6) | 11.5 → 1.28 | 9.0 (5.0–18.1) |
| 0.05–0.2 | 25 | 1.69 → 0.55 | 3.0 (1.0–5.2) | 4.68 → 0.87 | 5.2 (1.7–12.7) |

Every pair ends at status 0 within tol: the largest error is 0.038 tol at $10^{-3}$ and 0.075 tol at $10^{-6}$, the
smallest `est`/error 22 and 3.2. Three pairs at distances of 0.21–0.45 $d$ reach rung 10 at $10^{-3}$ (errors below
$3\cdot10^{-9}$ at order 9); above $0.25\,d$ today's far route is cheaper.

Two sets of 160 tilted pairs (`default_rng(5)`, distances $10^{-4}$–$10^{-2}\,d$; `default_rng(7)`, $0.01$–$0.24\,d$):
$T$ by `stress.random_tri` (random three times in six, sliver, cap, needle), $T'$ a random triangle or, two times in
five, a copy of $T$, turned by up to 0.4 rad and moved to the distance; dihedral angles 0.5°–89.6°, medians 47.3°
and 41.9°. $\kappa(c) \le 4$ holds for 104 and 69 of them; the near-parallel pairs fail most (5°–25°: 23 of 46 and 19
of 47 pass). On those, (2.8) with $\delta$ of (3.1) between orders $(n, n + 1)$, $n = 4$–7, never fell below the error
(416 and 276 rungs, smallest `est`/error 1.18 and 3.2; on $A$ and $C$ apart in the max norm 832 and 552, 1.37 and
7.51); tol $10^{-3}$ was met by every pair and $10^{-6}$ by 94 and 67 within order 8, none above tol.

Table 2.4. Tilted pairs with $\kappa(c) \le 4$: edge points / today's outer points at the same order $n$ (medians) and
the largest error at $n = 8$, branch / today's rule.

| distance/$d$ | pairs | $n = 4$ | $n = 6$ | $n = 8$ | error at $n = 8$ |
|---|---|---|---|---|---|
| $10^{-4}$–$10^{-3}$ | 56 | 160 / 474 | 240 / 1,065 | 320 / 1,892 | $7\cdot10^{-7}$ / $3\cdot10^{-6}$ |
| $10^{-3}$–$10^{-2}$ | 48 | 126 / 318 | 189 / 720 | 252 / 1,284 | $8\cdot10^{-6}$ / $1\cdot10^{-6}$ |
| 0.01–0.05 | 40 | 106 / 176 | 159 / 399 | 212 / 708 | $2\cdot10^{-7}$ / $2\cdot10^{-6}$ |
| 0.05–0.25 | 29 | 84 / 72 | 126 / 162 | 168 / 288 | $1\cdot10^{-7}$ / $3\cdot10^{-6}$ |

An edge point costs the closed forms of an outer point (2.6–3.3 k of its 4.1–4.9 k), so the branch would take about
1/4.4, 1/6.7 and 1/8.9 of today's instructions at $n = 4$, 6, 8 below $10^{-3}\,d$ and 1/1.3–1/2.6 from $0.05\,d$:
priced from points, not counted. Only the lanes $1/R$ and $w/R^3$ ran on these sets; the lanes $R$, $R^3$, $R^5$ and
the remainder ran on the pair of Table 2.1.

### 2.7 What did not work

| tried | result |
|---|---|
| outer rule on $T$ split along the projected edges of $T'$, fans graded towards the corners and the edge lines | offset pair at $g = 0.001$: 666 points against 1,032 at $n = 3$, but 2.6–26 times today's error in $A$ at equal $n$, about today's points at equal error; still 3.1 times the points from $g = 0.1$ to 0.001 (a two-dimensional rule) |
| numerical inner integrals in (2.4) | 25–76 inner points per edge point (offset pair); replaced by (2.6)–(2.7) |
| $\kappa(c) > 4$: reduction along rays from the closest points, sinh rule in the ray parameter | 5.4 times (distances below $10^{-2}\,d$) and 3.8 times today's points at equal order, larger errors ($A$ up to $3\cdot10^{-5}$ and $5\cdot10^{-4}$ at $n = 8$) |
| the $c \in \ell$ of least $\kappa(c)$ instead of the midpoint's | $\kappa(c) \le 4$ for 144 and 117 of 160 instead of 104 and 69; (2.8) held on the 40 and 48 pairs it adds (`est`/error at least 2.6 and 1.02 over 160 and 192 rungs), but on $A$ and $C$ apart in the max norm fell below the error once in 320 of the first set (0.58 of it: distance $9.7\cdot10^{-4}\,d$, $\kappa(c)$ 2.21, rungs 7, 8, $3\delta = 6.6\cdot10^{-6}$ for an error of $1.1\cdot10^{-5}$ in $A$) and never in 384 of the second (at least 1.23); open |

### 2.8 Touching ladders at loose tol

Table 2.5. 270 random touching pairs (`default_rng(7)`; diameter²/2·area below 4, 30, 300 in turn; $k\,d$ 0.6, 2.4, 6;
$p = 1$; $A$, $B$, $C$, $D$ against tol $10^{-13}$, each part's error over the larger of its largest entry and the
pair scale of (3.1)); the 240 with a reference at status 0 (30 common-vertex pairs have none) at tol $10^{-3}$:
status 0 above tol / above 10 tol / largest error over tol.

| pairs | master 661dfac | first order 4 (T1) | first rung (3, 5) |
|---|---|---|---|
| self (90) | 0 / 0 / 0.09 | 0 / 0 / 0.09 | 0 / 0 / 0.09 |
| common edge (90) | 23 / 0 / 7.7 | 0 / 0 / 0.22 | 0 / 0 / 0.16 |
| common vertex (60) | 21 / 2 / 21.2 | 0 / 0 / 0.12 | 0 / 0 / 0.41 |

At tol $10^{-6}$ and $10^{-9}$ ($n_1 \ge 6$) no build ends a pair above tol. On master the 44 cases are $D$ in 18, $B$
in 16, $A$ and $C$ in 5 each, at every dihedral angle and aspect class, error up to 23 times `est`: orders 3 and 4
agree by accident on a quarter of the edge pairs and a third of the vertex pairs, the effect 1.1 saw in finer and
shifted sequences. The geometric credit stays rejected: at loose tol the plain change is already below the error in
the median (1.17 and 1.22 times on edge and vertex pairs), and at tight tol 1.1 found it under the error in 6–8 % of
cases. The kernel's queued B20 (rung 4's middle order 3 after rung 3, applying only where $n_1 = 3$) is to remove the 44 cases
and supersede T1, whose floor stays as the measured record (Table 2.6).

Table 2.6. Instructions at tol $10^{-3}$ (callgrind, SSE2): the RWG blocks of the common-edge (EA) and common-vertex
(VA) pairs of `BENCHMARKS.md` chapter 3 ($10^3$) and the level-3 sphere fill of §8.1 ($\mathcal L$, $10^9$).

| case | master | first order 4 | first rung (3, 5) |
|---|---|---|---|
| EA $\mathcal L$ | 376 | 472 | 427 |
| EA $\mathcal K$ | 1,277 | 1,485 | 1,380 |
| VA $\mathcal L$ | 312 | 478 | 440 |
| VA $\mathcal K$ | 701 | 976 | 1,505 |
| sphere fill | 14.02 | 15.15 (+8.1 %) | 14.84 (+5.9 %) |

Its touching pairs take $2.51\cdot10^9$ on master 661dfac ($2.57\cdot10^9$ on 5b12935, §8.2) and $3.65\cdot10^9$
under T1 (+45 %); at tol $3\cdot10^{-4}$ and below ($n_1 \ge 4$) the builds agree (fill $16.58\cdot10^9$; at
$10^{-4}$ EA $\mathcal L$ 823 k, EA $\mathcal K$ 2,871 k, VA $\mathcal L$ 478 k, VA $\mathcal K$ 1,840 k). The rung
(3, 5) is cheaper on the fill but doubles VA $\mathcal K$.

The ladder check of `stress.py` (1680 cases, seed 0; the SSE2 library of 661dfac on an AVX-512 Xeon) ends 15 cases
above tol on master, none above 10 tol: six on a bow-tie at tol $10^{-2}$ (up to 4.8 tol), seven vertex and one edge
case at $10^{-2}$ (1.0–1.4 tol), one vertex case at $10^{-10}$ (2.1 tol). T1 ends 13: twelve on the bow-tie, up to
5.9 tol, and the vertex case at $10^{-10}$, which another host with the same library does not reach (14 and 12). The
bow-tie is two needles (aspect $1.3\cdot10^5$, long edges 1, shared short edge $7.75\cdot10^{-6}$) in one plane, a
long edge of each on one line; the $B$ and $D$ moments of that edge converge algebraically (error against order 32
$7.5\cdot10^{-2}$, $2.2\cdot10^{-2}$, $7.8\cdot10^{-3}$, $2.6\cdot10^{-3}$, $6.9\cdot10^{-4}$ at orders 3, 6, 10, 16,
24; $k\,d$ 0.3, $p = 3$), so that the change between consecutive orders is a fraction $\approx 2/n$ of the error and
no start or credit makes it honest; $A$ and $C$ converge geometrically (proposal 18).

Common-edge $\mathcal K$. The pair ladder of $\mathcal K$ carries $C$, whose error is 6–13 times that of $A$ at orders
2–6 (Table 2.7), so at tol $10^{-3}$ it ends at the rung (4, 6) where $A$ alone ends at (3, 4): 867 k against 369 k;
the edge ladders of $D$ add 382 k and the composition 28 k, together 1,277 k against 376 k for $\mathcal L$. At a
fixed order, $C$ adds 29 % to $A$. Neither the start nor the map is at fault: $C$ converges at nearly the rate of $A$,
from a larger constant, and starting at order 4 (T1) only adds to it (1,485 k).

Table 2.7. EA pair, fixed orders (master): largest error over the largest entry, against tol $10^{-13}$.

| order | 2 | 3 | 4 | 5 | 6 | 8 | 10 |
|---|---|---|---|---|---|---|---|
| $A$ | $7.3\cdot10^{-3}$ | $9.8\cdot10^{-4}$ | $1.5\cdot10^{-4}$ | $2.2\cdot10^{-5}$ | $3.1\cdot10^{-6}$ | $7.0\cdot10^{-8}$ | $1.7\cdot10^{-9}$ |
| $C$ | $4.2\cdot10^{-2}$ | $7.1\cdot10^{-3}$ | $1.3\cdot10^{-3}$ | $2.4\cdot10^{-4}$ | $4.0\cdot10^{-5}$ | $1.2\cdot10^{-6}$ | $3.5\cdot10^{-8}$ |
| $B$, $D$ | $9.1\cdot10^{-3}$ | $1.4\cdot10^{-3}$ | $2.7\cdot10^{-4}$ | $3.3\cdot10^{-5}$ | $5.2\cdot10^{-6}$ | $1.3\cdot10^{-7}$ | $3.6\cdot10^{-9}$ |

Self pairs. `add_face` grades a level by sinh panels about its closest approach and breaks it at the kinks when that
distance is below `near_ratio` = 0.5 of the level's longer side, else it takes one Gauss panel. On a right isosceles
triangle the middle level's test is an exact tie, $d = 0.5\max(|z_3|, |z_3 + z_4|)$, which rounding breaks by the
turn, the entry point and the ISA (on SSE2 the test's two sides differ by 0 or $-1.4\cdot10^{-17}$). The graded branch
is the cheaper: its rungs cost the same, and it meets tol a rung or two earlier, 118, 119 and 120 k instructions at
tol $10^{-3}$, $10^{-6}$, $10^{-8}$ against 171, 190 and 267 k for the plain one (2 rungs against 3 at $10^{-3}$ and 4
at $10^{-8}$), with errors $1.2\cdot10^{-6}$, $9.5\cdot10^{-11}$, $3.7\cdot10^{-12}$ against $3.9\cdot10^{-6}$,
$1.6\cdot10^{-8}$, $2.0\cdot10^{-12}$. With `near_ratio` $= 0.5 + 10^{-12}$ every turn takes it; the 270 pairs of
Table 2.5 and the checks ladder, similarity, permutation and swap of `stress.py` end exactly as on master, and the
static check's worst case moves from 0.017 to 0.015 tol.

### 2.9 Hand-off specification

H1 to H4 change the near route of $A$ and $C$ (`pm_near_tri`); its edge ladders ($B$, $D$, `pm_near_edge`) and the
fixed orders keep today's route. H1 stands alone; H2 and H3 need H1 and H4. T2 is independent; T1 is to be superseded by the
kernel's queued B20 and stays as the record. The prototypes, the SymPy tables and the drivers are in
`/mnt/project-files/research/note2/` (`README.md` there).

H1. Remainder (corrected by Note 9). The remainder $\chi_k$ by the product of the library's rules on $T$ and on $T'$
(Dunavant's to degree 17, the conical Gauss product `pm_tri_product` above), once per pair, its degree and
$\varepsilon_r$ by (9.5) of Note 9 in place of `remainder_check`, which judges the rule on $T'$ alone (§9.4), on near
pairs with $k\,d_{\max} \le 7.5$; today's route then keeps its outer rule for the static lanes only. Other near pairs,
and those whose $\varepsilon_r$ exceeds tol, keep today's route.

H2. Parallel branch. (2.4)–(2.7) for the lanes of $A$ and $C$: the weights of (2.5) per shape pair, at each edge point
the inner integrals $\int_{T'} K_{p,m}$ and $\int_{T'}(\hat y - \hat x) K_{p,m}$, $m = 0, 2$, by (2.6) from the atoms
of (2.7) (`atoms.json`, `cf.c`), the 5-point rule in $\eta$ on far one-sided segments; edge rules of §2.2.

H3. Tilted branch. (2.1)–(2.2) with $c$ the point of $\ell$ nearest the midpoint of the closest points; inner
potentials by `pm_static_eval` and, for $C$ at the edges of $T'$, the split of §2.2; edge rules of §2.2.

H4. Classification and certificate. A near pair with $p = 1$, `fixed_order` = 0 and neither triangle on the thin route
takes H2 when the heights of the vertices of $T'$ over $\Pi$, and of $T$ over $\Pi'$, differ from their mean $g$ by at
most $\text{tol}\cdot g/10$ ($R$ then moves by at most tol/10 of itself), else H3 when $\kappa(c) \le 4$ (2.3), else
today's route. Rungs (3.2) on the edge order $n$, `est` (2.8), statuses as Algorithm 3.1.

T1. Touching floor (to be superseded). `pair_block` with `near` false on triangles sharing fewer than three vertices, and
`edge_run` of a touching edge ladder on such triangles, take $\max(4, n_1)$ for $n_1$ in (3.2): rungs 4, 5, 7, 11, …
at tol $\ge 3.55\cdot10^{-4}$; self pairs and near pairs keep (3.2) (`touch-floor-4.diff`). The 44 cases of Table 2.5
are in `touch-over-1e-3.json` (vertices, $k$, tol, `est`, error per part). The kernel's queued B20 (rung 4's middle order 3
after rung 3, applying only where $n_1 = 3$) is to remove them and supersede T1, which stays as the measured record
(+8.1 % of the sphere fill).

T2. Self-pair tie. `near_ratio` $= 0.5 + 10^{-12}$ in `pm_touch` (`self-tie.diff`).

Checks for the kernel and validation threads: the pair of Table 2.2 at $g$ = 0.1, 0.01, 0.001, the 83 parallel pairs
(`parallel-pairs.txt`) and the 173 tilted pairs with $\kappa(c) \le 4$ (`tilted-pairs.txt`) at tol $10^{-3}$ and
$10^{-6}$ at status 0 within tol of tol $10^{-13}$, at $10^{-9}$ within tol or at status 5; `stress.py` with no new
case at status 0 above tol, the bow-tie of its ladder check excepted (proposal 18), `--ref` for the near checks;
`instr.py`: the near class falls at $k\,d$ 2.4 under H1 alone (its pair is a parallel copy at $0.1\,d$, which H2 takes
too), self, edge and vertex stay (T2 acts on ties, and the gate's self pair is scalene); the 44 cases of Table 2.5
within tol at status 0 (B20, once landed), and a right isosceles self pair at five turns at one instruction count (T2).

### 2.10 Risk

H2 and H3 are evidence on these sets, not a bound: in the kernel's form the margin of (2.8) is 1.16 on parallel and
1.18 on tilted pairs, and on a tilted pair only $1/R$ and $w/R^3$ were run in the branch; the lanes $wR^q$ above $q =
-3$ and the remainder of $C$ were not. The gains of H3 are priced from points. The near-parallel band (5°–25°) and
every pair with $\kappa(c) > 4$, 35 % of the tilted pairs below $10^{-2}\,d$ and 57 % above, keep today's route, and
the test of H4 for parallel planes was run on exactly parallel pairs only. $p = 2, 3$ keep today's route (the split
(2.2) extends by Taylor parts about $c$ up to degree $2p$, untried). H1 at $D_r = 40$ costs $441^2$ point pairs of the
conical product, cheaper than today at every outer count above 441; at $k\,d$ 24 it errs by $2.4\cdot10^{-8}$ against
tol $10^{-8}$ (Note 9, §9.4), so H1 stops at $k\,d_{\max} = 7.5$. T1 added 8.1 % to the sphere fill at tol $10^{-3}$
(+45 % on its touching pairs) to remove the silent cases and lifted the bow-tie of the ladder check from 6 to 12 cases
above tol, at most 5.9 tol: no start fixes an algebraic convergence. B20's cost and its ladder-check count are the
kernel's to report.

## Note 8. Low tolerance: the far pair's fixed cost, the start and the near route

### 8.1 Problem

On the level-3 icosphere of `sphere.py` (1280 triangles, 1920 RWG functions, $ka = 4.8$; $\mathcal L$ by
`peakmom_eval_tested_blocks`, symmetric, one thread) the 819,840 pairs $i \le j$ are 810,910 far pairs, 8,930 touching
pairs and no near pair. The fill takes 1.15 s at tol $10^{-3}$ and 2.43 s at $10^{-6}$ on this host (Xeon at 2.1 GHz
nominal, AVX-512 library), 311 and 658 ns per entry, one call over the whole mesh (blocks $\mathcal L$ without the RWG
assembly) per $N^2$; `BENCHMARKS.md` charges the whole fill (§2.3) and puts PEAKMOM's calls at 4.6–21 times EMK's
eight published serial fills (18.7–67.6 ns per entry on an i7-8700K, fixed 3- and 7-point rules) and 11 and 15 times
the two nearest in size (chapter 6). Far pairs take 82 % of the fill's instructions at $10^{-3}$ and 83 % at
$10^{-6}$, and every one ends on its first rung: the model (3.4) starts 98 % of them at $(d_0, d_1) = (2, 5)$ at
$10^{-3}$, the 3- and 7-point rules, and at $(6, 8)$ at $10^{-6}$, the 12- and 16-point rules; at $10^{-3}$ their
blocks end a median $10^{-5}$ tol from the reference (Table 8.3). The time goes mostly to a fixed cost per pair and to
a start above the need.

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
(3.1 k a call) for the 17 % of far pairs with $r_s < 4$ (handbook (2.1)); a tile of 16 test by 4 source triangles builds the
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
(Table 8.3). One rule in place of two, EMK's choice, needs a bound in place of the lower rung (proposal 13).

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

L3. `tile_s` = 16; `pm_mom_far` tests the batch by one sum in place of `finite_block` over every entry (the
per-pair fallback stays); `far_block` takes each pair's $d_m$ from `pm_far_pair` instead of two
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

S (in master, B14). B2 of Note 1 evaluated as (8.2) in `far_start`, with its rule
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

## Note 9. Piercing pairs by homogeneity about their common segment

### 9.1 Problem

Validation's hexagram (`near-coplanar.md`: $T = (0,0,0), (1,0,0), (\tfrac12, \tfrac{\sqrt3}2, 0)$ and its point
reflection in its centroid $g$, turned by $\theta$ about the line through $g$ along $x$), the copy $g + 0.3\,(T - g)$
and that copy moved by $(0.1, 0.05, 0)$, at 17 angles from $\theta = 1$ to $3\cdot10^{-10}$, give 51 piercing pairs.
Of master's 138 runs on those not coplanar by snap (7da0323, $k$ 2.4, $p = 1$, $A$ to $D$, tol $10^{-4}$, $10^{-6}$,
$10^{-8}$), 32 end at status 0 within tol, 89 at status 5 and 17 at status 0 with $C$ off by 0.88–2.5 $|C|$; $p = 2$
adds 10 such runs. The silent pairs have a vertex of $T'$ within snap of $\Pi$ and another beyond it (0.18–4.5 snap).
24 of the 89 runs at status 5 report `est` below the error, by up to $10^8$. A pair takes up to 35 s and 46 G
instructions (Table 9.3); the piercing pair of `instr.py` 373 M at $k\,d$ 2.4.

Table 9.1. Master against the references of §9.4 at tol $10^{-6}$: heights of the vertices of $T'$ over $\Pi$ in snap,
status, `est`, errors as in `stress.py` ($C$ at the scale of (3.1)), seconds.

| pair | $\theta$ | heights | status | est | $A$ | $C$ | $B$, $D$ | s |
|---|---|---|---|---|---|---|---|---|
| hexagram | 1 | $2.4$–$4.9\cdot10^9$ | 0 | $5.2\cdot10^{-7}$ | $2.5\cdot10^{-10}$ | $5.2\cdot10^{-9}$ | $1.3\cdot10^{-8}$ | 0.02 |
| | $10^{-2}$ | $2.9$–$5.8\cdot10^7$ | 5 | $2.5\cdot10^{-2}$ | $1.2\cdot10^{-5}$ | $1.0\cdot10^{-3}$ | $4.7\cdot10^{-8}$ | 1.5 |
| | $10^{-6}$ | $2.9$–$5.8\cdot10^3$ | 5 | $1.1\cdot10^{-1}$ | $4.8\cdot10^{-4}$ | $2.8\cdot10^{-2}$ | $4.5\cdot10^{-8}$ | 4.3 |
| | $10^{-9}$ | 2.9–5.8 | 5 | $8.3\cdot10^{-2}$ | $5.7\cdot10^{-4}$ | $4.0\cdot10^{-2}$ | $4.7\cdot10^{-8}$ | 4.3 |
| | $4\cdot10^{-10}$ | 1.2–2.3 | 5 | $1.6\cdot10^{-2}$ | $3.3\cdot10^{-4}$ | 1.4 | $4.7\cdot10^{-8}$ | 35 |
| | $3\cdot10^{-10}$ | 0.87–1.7 | 0 | $1.9\cdot10^{-7}$ | $3.6\cdot10^{-9}$ | 1.0 | $2.0\cdot10^{-8}$ | 0.11 |
| copy | 1 | $0.73$–$1.5\cdot10^9$ | 0 | $9.8\cdot10^{-7}$ | $6.1\cdot10^{-10}$ | $3.5\cdot10^{-8}$ | $3.7\cdot10^{-8}$ | 0.04 |
| | $10^{-5}$ | $0.87$–$1.7\cdot10^4$ | 5 | $1.4\cdot10^{-2}$ | $2.7\cdot10^{-6}$ | $2.9\cdot10^{-3}$ | $1.0\cdot10^{-7}$ | 2.0 |
| | $10^{-9}$ | 0.87–1.7 | 0 | $6.9\cdot10^{-7}$ | $1.3\cdot10^{-8}$ | 2.5 | $4.8\cdot10^{-9}$ | 0.02 |
| | $5\cdot10^{-10}$ | 0.43–0.87 | 0 | $2.1\cdot10^{-7}$ | $1.5\cdot10^{-8}$ | 1.0 (coplanar) | $7.2\cdot10^{-9}$ | 0.005 |
| moved copy | $10^{-3}$ | $0.37$–$2.2\cdot10^6$ | 5 | $9.9\cdot10^{-3}$ | $5.8\cdot10^{-6}$ | $7.8\cdot10^{-3}$ | $5.1\cdot10^{-8}$ | 1.6 |
| | $10^{-9}$ | 0.37–2.2 | 0 | $3.1\cdot10^{-7}$ | $2.9\cdot10^{-8}$ | 0.88 | $6.7\cdot10^{-8}$ | 0.04 |

Within snap the pair is coplanar and keeps $C = 0$, the mean of the one-sided limits $\pm J$, $J_{ij} = \tfrac12\int_O
N_i N'_j \operatorname{sign} h'$ ($O$ the overlap in the limit, $h'$ the height over $\Pi'$).

### 9.2 Cause

`pm_classify` sends a pair closer than snap, not coplanar, to `pm_contact_points` with $\varepsilon =$ snap $d_m$: a
vertex within $\varepsilon$ of the other triangle becomes a contact point, and an edge's piercing point is added only
when both its ends clear the other plane by $\varepsilon$. `pm_split` makes the contact points vertices of the pieces,
so a vertex near $\Pi$ moves into it and the piercing segment is lost: the copy at $\theta = 10^{-9}$ (vertices 0.87
snap below $\Pi$ and 1.7 above) gets one sign of $C$ over the whole overlap, an error of order $|C|$ on every rung.
With snap $2\cdot10^{-11}$ master returns the copy at $\theta = 7\cdot10^{-10}$ within tol and the copy at $10^{-9}$
at status 5.

$C$ of a piercing pair is ill-conditioned: the double layer jumps across the other triangle, and moving $\Pi'$ by
$\Delta h$ moves $S = T \cap T'$ (length $\ell_\times$) by $\Delta h/\sin\theta$, $\sin\theta = |n \times n'|$ for the
unit normals $n$, $n'$ of $\Pi$, $\Pi'$, so

$$ \sum_{ij}|\Delta C_{ij}| \approx \frac{|\Delta h|\,\ell_\times}{\sin\theta}, \tag{9.1} $$

$\sum_i N_i = \sum_j N'_j = 1$ on $S$. Relative to $\sigma_C =
\max\big(\sum_{ij}|C_{ij}|,\ 10^{-3}\sum_{ij}|A_{ij}|/d_m\big)$ of (3.1), (9.1) at $\Delta h =$ snap $d_m$ is 1.4–5.6
on the 27 silent runs, at least 0.96 of their errors; at $\Delta h = u\,d_m$, $u = 2^{-53}$, it is the floor of double
precision: four random shifts of the pair move $C$ by 0.05–0.61 of it (Table 9.4). Snapping moves $A$, $B$, $D$, and
$C$ of a disjoint pair, by $O(\text{snap})$ only.

### 9.3 Reduction about the common segment

For a piercing pair the line $\ell$ of (2.1) holds $S$, whose midpoint $c$ lies in both triangles: every $h_e \ge 0$
and $\kappa(c) = 1$ (2.3) at any $\theta$, and (2.1)–(2.2) give every lane of $A$ and $C$ from the six edges:

- at the edges of $T$, `pm_static_eval` of $T'$ at order 1: the lanes of $A$, the lane $q = -3$ of $C$ and, $w = (x -
  y)\cdot n' = h'(x)$ being constant over $T'$, the lanes $q \ge -1$ of $C$ as $h'(x)$ times those of $A$;
- at the edges of $T'$, where $y, c \in \Pi'$ make $w = (x - c)\cdot n'$, the weights of the lanes $q \ge -1$ of $C$
  are quadratic on $T$,

  $$ N_i(x)\,(x - c)\cdot n' = \sum_{k=1}^{6} N_i(x_k)\,(x_k - c)\cdot n'\; N^{(2)}_k(x), \tag{9.2} $$

  $x_k$ the vertices and edge midpoints of $T$, so `pm_static_eval` of $T$ at order 2 gives them and, through
  $N_i(x_k)$, the lanes of $A$ (6.98 k instructions per point against 3.05 k at order 1, `se.c`); $q = -3$ keeps the
  split of §2.2;
- $B$ and $D$ are the edge integrals of the lanes of $A$ before their weights $h_e$, plus their own remainders,

  $$ B^{(l)}_{ij} = \sum_{q} a_{q+1}\int_{e_l} N_i\!\int_{T'} N'_j R^q + \int_{e_l} N_i\!\int_{T'} N'_j\,\chi_k(R),
   \qquad a_n = \frac{(ik)^n}{4\pi\,n!}, \tag{9.3} $$

  $D$ likewise at the edges of $T'$; they cost only their remainder rules;
- the remainders $\chi_k$ of $A$ (§2.4) and $w\,\chi'_k$ of $C$ (its series less the powers $R^{-3}$ to $R^5$) by
  product rules once per pair: both kink along $S$, where $R$ vanishes ($a_8R^7$ and $wR^7$ first), so the rules
  converge algebraically and take their degree from (9.5).

Edge rules: Gauss panels sinh-graded about the closest approaches to the other triangle's edges (width the distance),
cut where the edge crosses the other triangle; §2.2's grading about an end costs the copies 1.9–5.7 times the points
at $\theta \le 10^{-2}$ for no accuracy. The distance to an edge line comes from a cross product (the difference of
squares lost $10^{-7}$ near contacts). The solve for $c$ has condition $1/\sin\theta$, but (2.1) depends on $c$ only
through its heights $h_c$, $h'_c$ over $\Pi$ and $\Pi'$: off $\ell$, $B[f]$ moves by $-\int_T\int_{T'}(h'_c n' - h_c
n)\cdot\nabla f$, $O(u)$ for a computed $c$.

### 9.4 Evidence

References (`ref24.json`): the reduction with the edge rules of §2.2 at order 16 and remainder degree 42, $k$ 2.4, on
the 51 pairs, checked as below; $3\delta$ is at least 5.1 times the error of its rung on all 599 rungs above $10^{-13}$,
the references' floor (`ladder9.py`).

| check of the references | largest difference |
|---|---|
| edge order 12, degree 30 | $6\cdot10^{-14}$ |
| master at tol $10^{-12}$, $\theta = 1$ | $6\cdot10^{-14}$ |
| static references of the piercing deposit (six pairs) | $1.6\cdot10^{-15}$ |
| a second $c$ on $\ell$, a quarter apart (lifted pairs, $\kappa$ 1.0–2.3) | $2\cdot10^{-15}$ |
| edge rules of §9.3 at order 14 | $4.7\cdot10^{-15}$ |

Remainders, on the piercing pair of `instr.py`, the hexagram at $\theta = 1$ and $10^{-4}$ and the copy at $10^{-4}$,
$k\,d_{\max}$ 2.5–33, tol $10^{-4}$–$10^{-10}$ (144 cases, references of degree 70): the degree $D_r$ (3.6) alone
leaves 69 cases above tol; a check like `remainder_check` ($T'$'s rule against degree $+6$ at the vertices of $T$ and
the ends and midpoint of $S$) leaves 16 of the copy's 36 at status 0 above tol, `est` down to $3\cdot10^{-5}$ of the
error, because the rule on $T$ is never judged; (9.5), on the products of both rules, gives $\varepsilon_r \ge 1.95$
times the error in all 144 and meets every tol to $k\,d_{\max} = 7.5$ (Table 9.5). On the 51 pairs (9.5) ends at
degrees 11–24, errors below $8\cdot10^{-11}$, for 0.38–1.75 M instructions at tol $10^{-3}$–$10^{-8}$ and 4.4–11.6 M at
$10^{-10}$.

Table 9.2. The reduction on the ladder (3.2), edge rules of §9.3, remainders by (9.5): rungs, pairs that stop at the
second (of 51; the others at the third), the largest error over tol there, edge points and instructions of the rungs
run, priced as Table 9.3.

| tol | rungs | stop at rung 2 | error/tol | points | instructions ($10^6$, priced) |
|---|---|---|---|---|---|
| $10^{-3}$ | 3, 4 (6) | 51 | 0.027 | 140–2037 | 2.1–10.6 |
| $10^{-4}$ | 4, 5 (7) | 51 | 0.017 | 180–2619 | 1.2–13.7 |
| $10^{-6}$ | 6, 7 (9) | 51 | 0.0072 | 260–3783 | 2.1–19.9 |
| $10^{-8}$ | 7, 8 (10) | 47 | 0.045 | 300–7275 | 2.8–38.2 |
| $10^{-10}$ | 9, 10 (12) | 50 | 0.043 | 380–8587 | 13.4–47.3 |

Table 9.3. Instructions per pair at tol $10^{-6}$ ($A$ to $D$, $k$ 2.4): master by callgrind (SSE2); the reduction
priced at 3.05 k per point at the edges of $T$, 6.98 k at those of $T'$, and 201 per point pair of the two rules of
(9.5) (0.91 M).

| pair | $\theta$ | master | status | reduction | points | master/reduction |
|---|---|---|---|---|---|---|
| hexagram | 1 | 0.232 G | 0 | 10.5 M | 1911 | 22 |
| | $10^{-2}$ | 18.7 G | 5 | 12.9 M | 2392 | 1454 |
| | $10^{-9}$ | 46.3 G | 5 | 19.8 M | 3770 | 2338 |
| copy | 1 | 0.326 G | 0 | 2.3 M | 286 | 142 |
| | $10^{-4}$ | 12.8 G | 0 | 2.3 M | 286 | 5572 |
| | $10^{-9}$ | 0.229 G | 0 (silent) | 2.1 M | 260 | 108 |
| moved copy | 1 | 0.888 G | 5 | 2.3 M | 299 | 381 |
| | $10^{-6}$ | 23.4 G | 0 | 2.2 M | 273 | 10650 |

The piercing pair of `instr.py` stops at rung 2 at tol $10^{-6}$ and rung 3 at $10^{-8}$ (errors $1.4\cdot10^{-8}$,
$6.8\cdot10^{-12}$; remainder degrees 15, 17): 3.3 and 5.9 M instructions against master's 373 and 562 M at $k\,d$
2.4. At $k\,d$ 24 degree 40 leaves $\varepsilon_r = 2.8\cdot10^{-6}$ at tol $10^{-8}$ (master: status 5, error
$1.2\cdot10^{-8}$), and the pair keeps today's route.

Table 9.4. $C$ under rounding: the largest change of $\sum_{ij}|C_{ij}|$ over $\sigma_C$ under four random shifts of
the pair (coordinates up to $2\,d_m$), and its ratio to (9.1) at $\Delta h = u\,d_m$; $A$, $B$ and $D$ move by at most
$4.7\cdot10^{-15}$.

| pair | $\theta = 10^{-4}$ | $10^{-6}$ | $10^{-8}$ | $10^{-9}$ | $3\cdot10^{-10}$ |
|---|---|---|---|---|---|
| hexagram | $5.8\cdot10^{-12}$ (0.33) | $2.2\cdot10^{-10}$ (0.12) | $6.2\cdot10^{-8}$ (0.36) | $3.8\cdot10^{-7}$ (0.22) | $2.5\cdot10^{-6}$ (0.43) |
| copy | $1.0\cdot10^{-11}$ (0.39) | $6.2\cdot10^{-10}$ (0.24) | $1.3\cdot10^{-7}$ (0.49) | $1.3\cdot10^{-6}$ (0.49) | $4.2\cdot10^{-7}$ (0.05) |
| moved copy | $7.7\cdot10^{-12}$ (0.25) | $1.4\cdot10^{-9}$ (0.44) | $1.1\cdot10^{-7}$ (0.36) | $1.9\cdot10^{-6}$ (0.61) | $5.7\cdot10^{-7}$ (0.06) |

Table 9.5. (9.5) on the four pairs of the remainder test: the degree $\nu + 6$ it ends at, and in brackets the pairs
whose $\varepsilon_r$ meets tol.

| $k\,d_{\max}$ | tol $10^{-4}$ | $10^{-6}$ | $10^{-8}$ | $10^{-10}$ |
|---|---|---|---|---|
| 2.5 | 12 (4) | 14 (4) | 16 (4) | 19 (4) |
| 5 | 14 (4) | 16–22 (4) | 19 (4) | 28–34 (4) |
| 7.5 | 16 (4) | 19 (4) | 28 (4) | 31–40 (4) |
| 10 | 18 (4) | 21–27 (4) | 30–36 (4) | 40 (2) |
| 15 | 22 (4) | 32 (4) | 40 (2) | 40 (0) |
| 25 | 30–36 (4) | 40 (1) | 40 (0) | 40 (0) |
| 33 | 36–40 (4) | 40 (0) | 40 (0) | 40 (0) |

H1 of Note 2 has the same blind spot. On near pairs of unequal size ($T$ and a copy of 0.3 or 0.1 its size at gaps
0.02 and 0.1, tilts 0 and 0.3, $k\,d_{\max}$ 2.5–25, tol $10^{-4}$–$10^{-10}$: 160 runs), H1 as specified errs above
tol with `est` below tol in 49 runs, 21 of them at $k\,d_{\max} \le 7.5$ (up to 56 tol), the others up to 4300 tol;
master, against itself at tol $10^{-13}$, misses none. Under (9.5) none does and $\varepsilon_r \ge 3.7$ times the
error; all 96 runs to $k\,d_{\max} = 7.5$ meet tol, and 20 of the 64 above it fall back after two rules of up to 60 M
instructions. To 7.5 the two rules cost 0.16–1.12 times master's remainder on the 41 runs where they exceed a tenth of
master's pair (callgrind, `h1share.py`); the dearest run, at $k\,d_{\max}$ 5 and tol $10^{-6}$, where (9.5) steps from
$D_r = 10$ to 22, costs 5.8 % more than master. The near pair of `instr.py` takes degree 14 at $k\,d$ 2.4, tol
$10^{-6}$: 0.41 M (Note 2: 0.05 M; master: 4.0 M); at $k\,d$ 24, tol $10^{-8}$, degrees 36 and 40 err by
$1.4\cdot10^{-7}$ and $2.4\cdot10^{-8}$.

Validation's overlap that shares a vertex (tilted by $10^{-9}$–$10^{-6}$; master: status 5 at every tol, $A$ off by
5–9$\cdot10^{-4}$) does not pierce; the reduction about the shared vertex resolves it at $k\,d$ 2.4: edge orders 16
and 20 agree to $2.5\cdot10^{-15}$, a second $c$ on $\ell$ 0.25–0.47 away to $3.7\cdot10^{-15}$, $A$ moves from the
coplanar pair's by $1.5\,\theta$, and the ladder ends within tol at rung 2 or 3 at every tol from $10^{-4}$ to
$10^{-12}$ (1417–6697 edge points). At $k\,d$ 24 the subtracted series leaves a floor of $3\cdot10^{-10}$ and the
remainder at degree 42 one of $10^{-7}$ (proposal 11).

At $p = 2$ master returns the silent pairs with the same $C$. The copies lifted 0.5–3.1 snap above $\Pi$ (not
piercing) end on master within tol or at status 5 at every tol; their references agree at two points $c$.

### 9.5 Certificate

The ladder runs on the edge order, $\delta$ of (3.1) between rungs, and reports

$$ \text{est} = \max\big(3\,\delta,\ \varepsilon_r,\ \varepsilon,\ \varepsilon_\times\big),\qquad \varepsilon_\times =
 \frac{u\,d_m\,\ell_\times}{\sin\theta\;\sigma_C}, \tag{9.4} $$

$\delta$ the change (3.1) of $A$ and $C$ or of $B$ and $D$, $\varepsilon$ as in (2.8), $\varepsilon_\times$ for $C$
alone. With $R_\nu$ the remainders of $A$ to $D$ by the products of the library's rules of degree $\nu$ on $T$ and
$T'$ (Dunavant's to degree 17, `pm_tri_product` above; Gauss–Legendre of $\lfloor\nu/2\rfloor + 1$ points on the edges
for $B$ and $D$),

$$ \varepsilon_r = 2\,\delta(R_{\nu+6}, R_\nu),\qquad \nu = \min(D_r + 6j,\ 34),\quad j = 0, 1, \ldots, \tag{9.5} $$

until $\varepsilon_r \le \text{tol}/5$ or $\nu = 34$, $\delta$ relative to the moments; the result keeps $R_{\nu+6}$.
$\varepsilon_\times$ sends tol below $1.7$–$3.1\cdot10^{-6}$ to status 5 at $\theta = 10^{-9}$, and below
$1.7$–$3.1\cdot10^{-11}$ at $10^{-4}$.

### 9.6 Hand-off specification

X1 and X2 are independent; the H1 correction applies wherever H1 does. Deposit:
`/mnt/project-files/research/piercing/`.

X1. Piercing route. A pair that `pm_classify` sends to `pm_contact_points`, with $p = 1$, `fixed_order` = 0 and
$k\,d_{\max} \le 7.5$, whose triangles pierce, each with vertices strictly on both sides of the other's plane and $S$
of positive length, takes (2.1)–(2.2) about the midpoint of $S$ for $A$ and $C$ with the lanes of §9.3, $B$ and $D$ by
(9.3), the edge rules of §9.3, rungs (3.2) on the edge order and `est` (9.4), statuses as Algorithm 3.1, on the
triangles as given: no vertex is snapped. The remainders come first, by (9.5); where $\varepsilon_r$ exceeds tol the
pair keeps today's route, as do other contact pairs.

X2. Snapping floor. A pair whose triangles as given pierce, on today's route ($p = 2, 3$, $k\,d_{\max} > 7.5$, or handed
back), with a contact point that snapping moves (a vertex within snap $d_m$ of the other triangle, or two edges crossing
within snap $d_m$, as `pm_contact_points` finds them) and `fixed_order` = 0 reports at least $\varepsilon_s$, (9.4)'s
$\varepsilon_\times$ with snap in place of $u$, $\ell_\times$ and $\theta$ taken from the triangles as given: the 27
silent runs end at status 5 ($\varepsilon_s$ 1.4–5.6), as do the 19 such runs of the five pairs coplanar by snap
($\varepsilon_s$ 4.8–9.3), and no status-0 run within 10 tol changes.

H1 (Note 2) takes its degree and $\varepsilon_r$ from (9.5) on the remainders of $A$ and $C$, in place of
`remainder_check`, on near pairs with $k\,d_{\max} \le 7.5$; other near pairs, and those whose $\varepsilon_r$ exceeds
tol, keep today's route.

Checks for the kernel and validation threads: the 51 pairs of `ref24.json` at tol $10^{-4}$, $10^{-6}$, $10^{-8}$
within tol of the references at status 0, or at status 5 where $\varepsilon_\times$ exceeds tol; the piercing pair of
`instr.py` at $k\,d$ 2.4 within tol (`gate9.json`); the 12 lifted pairs (`exp9b.json`) as on master; the silent pairs
at $p = 2$ at status 5 (X2); the near pairs of `h1pairs.txt` (gaps 0.02 and 0.1) at $k\,d_{\max}$ 2.5–25, tol
$10^{-4}$–$10^{-10}$, with no case at status 0 above tol (H1); `stress.py` with no new case at status 0 above tol;
`instr.py`: the piercing class falls at $k\,d$ 2.4 (X1), the others stay.

### 9.7 Risk

X1 covers $p = 1$ and $k\,d_{\max} \le 7.5$; elsewhere piercing pairs keep today's status-5 estimates, 24 of 89 below
the error at $p = 1$ and 12 of them even under X2, by up to 3.9 times. Untried: lanes of $R^7$ and $R^9$ in
`pm_static_eval` (smoother remainders, a higher bound) and the Taylor parts about $c$ for $p = 2, 3$ (Note 2, §2.10).
The bound rests on four piercing and eight near pairs; H1 under (9.5) costs 5.8 % more than master on one of 96 near
runs. (9.5) was validated with conical products of degree $2n - 2$ ($n^2$ points) and $2n$ Gauss points on the edges,
not with Dunavant's rules and the $\lfloor\nu/2\rfloor + 1$ edge points of §9.5. The gains are priced from points. The
references are the reduction itself, checked by its convergence, by master where master converges, by the static
references and by two points $c$; no independent rule resolves heights of $10^{-10}\,d$. Below snap the coplanar
convention stays, and $C$ jumps by about $|J|$ across snap $d_m$, which X2 reports.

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
