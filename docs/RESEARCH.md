# PEAKMOM research notes

Each note takes a kernel question to a specification: question, result, the equations the manual does not carry,
hand-off. (n.k), §n.k and Table n.k are by note; (3.k), §3.k and Algorithm 3.k are the manual's (`docs/peakmom.tex`).
Deposits are under research/.

## Proposals

| rank | proposal | note | effect | risk | state |
|---|---|---|---|---|---|
| 1 | far ladders below $r = 1$: guard rung, credit at the edge rate | 1 | the far silent failures of 1.2.0 removed | none: estimates only grow | in master (B14) |
| 2 | far pairs from $r = 1$: two-term start, span credit | 1, 8 | sphere fill −4.8 % / −37 % at tol $10^{-3}$ / $10^{-6}$ | thin pairs keep the start of 1.2.0 | in master (B14) |
| 3 | leaner far pair (L1–L6) | 8 | sphere fill −22 % / −11 % at tol $10^{-3}$ / $10^{-6}$ | blocks move by at most $1.2\cdot10^{-4}$ tol | hand-off |
| 4 | exact distance only where it can move the start (C1) | 8 | fill −3.1 % / −0.4 % | none: blocks bit for bit | hand-off |
| 5 | near pairs of model degree 16 or less to the far route (C2) | 8 | the near set at tol $10^{-3}$ in 0.80 of its time | at most 0.40 tol on 1476 cases | hand-off |
| 6 | touching ladders at loose tol (B20); the self pair's tie (T2) | 2 | 44 of 150 random pairs at status 0 above tol at tol $10^{-3}$ removed; self pair −31 % to −55 % | order 4 first costs +8.1 % of the sphere fill | B20 queued; T2 hand-off |
| 7 | snapping floor for shallow piercing pairs (X2) | 9 | the 27 silent runs end at status 5 | none: estimates only grow | hand-off |
| 8 | near remainder once per pair, judged on both rules (H1) | 2, 9 | remainder of the near pair of `instr.py` at $k\,d$ 2.4, tol $10^{-6}$: 4.0 → 0.41 M | $k\,d_{\max} \le 7.5$ only | hand-off |
| 9 | near pairs by homogeneity on parallel and tilted planes (H2–H4) | 2 | 3.0–18.2 times fewer instructions on parallel pairs, 1.3–8.9 on tilted, priced | `est` at least 1.16 times the error on these sets, no bound | hand-off |
| 10 | piercing pairs by homogeneity about the common segment (X1) | 9 | 22–10,650 times fewer instructions on 51 pairs at tol $10^{-6}$ | $p = 1$, $k\,d_{\max} \le 7.5$ only | hand-off |
| 11 | contacts at a vertex and folded common edges by homogeneity about the touching point (X3; B27, B29) | 10 | every judged contact of validation's corpus at $k\,d$ 2.4 within tol, or at status 5 by the floor; 35–1849 times fewer instructions on folded contacts | $p = 1$, $k\,d_{\max} \le 7.5$ only | hand-off |
| 12 | touching strips: $v$-moments contracted before the strip | — | `kernel_strip` is 75 % of a common-vertex pair | 16 lanes at 512 bit measured slower in 1.2 | open |
| 13 | far pairs on one rule: an a-priori estimate (N3.1)–(N3.2) for the lower rung (O1–O3) | 3 | far pair −20 % to −30 %, fill −13 % instructions (`instr.py`); point pairs 0.64–0.82 of master on fills | `est` rests on the populations of Note 3 ($S = 20$, 1.4 times the largest ratio), none at status 0 above tol there | hand-off |
| 14 | near pairs above $k\,d \approx 30$: the remainder once per pair on pieces, the subtraction shortened by the floor (H5) | 5 | status 0 at $k\,d_m$ 48 from tol $10^{-6}$ and at 24 and 48 to $10^{-10}$, where master ends at status 5; at 24 the remainder of $A$ in 190 M at $10^{-8}$ (master's pair 405 M) | priced from point pairs, $A$ alone, one pair; 1.2–2.8 times master's instructions at $k\,d_m$ 48; $C$, small gaps, orbit rules untried | hand-off |
| 15 | $e^{ikR}$ in the far strips: range reduction, recurrences, 512 bit | 4 | strip products 42 % / 70 % of a far pair at tol $10^{-3}$ / $10^{-6}$ after ranks 2 and 3 | 512 bit measured slower on this host | open |
| 16 | triangle tables once per distinct triangle within a call | 4 | 7 % of a far pair at tol $10^{-3}$ after ranks 2 and 3 | none: bitwise identical | open |
| 17 | far rule of a thin triangle along its long axis | 1 | needles converge in plateaus | a new rule family | open |
| 18 | touching edges of needles meeting at a short edge, long edges collinear | 2 | 6 cases above tol at tol $10^{-2}$, up to 4.8 tol | no start or credit is honest on an algebraic rate | open |
| 19 | the 60-point rule of degree 17 (Xiao and Gimbutas 2010) for Dunavant's 61 | — | −3.3 % of a rung on rule 17 | results move within tol | open |
| 20 | far pairs past the model's degree on the far route (F1–F3; B16) | 7 | on 324 changed cases (strong loss, $k\,d$ 45–60) status 5 with the error above 10 `est` 148 → 0 (up to $2.7\cdot10^{73}$), status 0 53 → 168, none above tol | none on the sets of §7.3; `instr.py` bit for bit | hand-off |

## Note 1. Far ladder: the rate of a triangle

**1.1 Question.** Why did 1.2.0 end far pairs at status 0 above 10 tol on a first rung: 6 of 3240 adversarial pairs
($r$ 0.26–1.2, up to 35 tol), 21 cases of `check_far` (up to 40 tol)?

**1.2 Result.** A rule of degree $d$ on $T$ errs as $e^{-\sigma_T(d + 1 - p)}$, $\sigma_T(y)$ the least, over the
complex singular set of $1/|x - y|$, of the extremal function (Baran 1988)

$$ V_T(z) = \operatorname{acosh}\Big(\sum_{j=1}^{3} |\lambda_j(z)|\Big), \qquad z \in \mathbb{C}^2, \tag{1.1} $$

$\lambda_j$ the barycentric coordinates of $T$. An edge $[P, Q]$ bounds it, with equality to three digits side-on to the
middle of the longest edge at distance $r\,d_m$ for equilateral, right, needle and cap triangles at $r$ 0.25–4:

$$ \sigma_T(y) \le \operatorname{acosh}\frac{|y - P| + |y - Q|}{|P - Q|} = \operatorname{asinh}(2r). \tag{1.2} $$

**1.3 Hand-off.** Shipped as B14 (§3.8, Algorithm 3.3, (3.15)–(3.16)): A1 credit at the rate (1.2), A2 a guard rung
below $r = 1$, A3 the previous change in `edge_run`, A4 no credit onto a thin pair's plateau; B1 the phase spread, B2
the two-term start, B3 the span credit. Deposit research/note1/.

## Note 2. Near pairs by homogeneity; touching ladders at loose tol

**2.1 Question.** On $T = (0,0,0), (d,0,0), (0,d,0)$ against $T + (0.3, 0.2, g)\,d$ ($d = 0.1$, $k = 2\pi$, $\mathcal
L$, RWG; master 5b12935) the near route's outer points grow from 424 to 2,880 at tol $10^{-3}$ and from 1,403 to 9,752
at $10^{-6}$ as $g$ falls from 0.1 to 0.001; its remainder rule runs at every outer point, 41 % of the near pair of
`instr.py` at $k\,d$ 2.4, tol $10^{-6}$, and 94 % at $k\,d$ 24, tol $10^{-8}$ (master 7da0323).

**2.2 Reduction.** Let the planes $\Pi \ni T$ and $\Pi' \ni T'$ meet in the line $\ell$, $c \in \ell$, and $f$ be
homogeneous of degree $\mu$ under $(x, y) \mapsto (c + t(x - c), c + t(y - c))$ ($R^q$: $\mu = q$; $wR^q$, $w = (x -
y)\cdot n'$: $\mu = q + 1$). Euler's identity and the divergence theorem on each triangle give (Lenoir 2006; Lenoir and
Salles 2012)

$$ (4 + \mu)\int_T\!\!\int_{T'} f = \sum_{e \subset \partial T} h_e \int_e\!\int_{T'} f + \sum_{e' \subset \partial
 T'} h_{e'} \int_T\!\int_{e'} f, \qquad h_e = (x_e - c)\cdot\nu_e, \tag{2.1} $$

$\nu_e$ the outward unit normal of $e$ in its plane, $x_e \in e$. With $B[f]$ the right-hand side, $s_i = N_i(c)$,
$t_j = N'_j(c)$, $F_{ij} = B[N_i N'_j f]$, $\Omega = \sum_{ij} F_{ij}$, $\Psi_j = \sum_i F_{ij} - t_j\Omega$ and
$\Psi'_i = \sum_j F_{ij} - s_i\Omega$, for $p = 1$

$$ \int_T\!\!\int_{T'} N_i N'_j f = \frac{s_i t_j \Omega}{4 + \mu} + \frac{s_i \Psi_j + \Psi'_i t_j}{5 + \mu} +
 \frac{F_{ij} - s_i t_j \Omega - s_i \Psi_j - \Psi'_i t_j}{6 + \mu}. \tag{2.2} $$

The inner integrals are `pm_static_eval` potentials: of $T'$ at the edges of $T$ for the lanes of $A$ ($R^{-1}, R,
R^3, R^5$) and of $C$ ($wR^q$, $q = -3, \dots, 5$; $w$ constant over $T'$); of $T$ at the edges of $T'$ for $A$, and
for $C$ through $n' = (n\cdot n')\,n + n'_\parallel$ and $(x - y)\cdot n'_\parallel\,R^q = n'_\parallel\cdot\nabla_x
R^{q+2}/(q + 2)$. Edge rules: Gauss panels sinh-graded about the closest approaches to the other triangle's edges
(width the distance) and about an end whose foot lies in the other triangle (width its height), at most 2.3 in sinh
length; points grow as $n\ln(1/g)$. The weights cancel when $c$ lies far from a triangle,

$$ \kappa(c) = \max_{\tau \in \{T, T'\}} \frac{1}{2|\tau|}\sum_{e \subset \partial\tau} |h_e|\,|e| \ \ge 1,
 \tag{2.3} $$

with equality for $c \in \tau$; the tilted branch takes the point of $\ell$ nearest the midpoint of the closest points.

On parallel planes at distance $g$ ($\hat x, \hat y$ in-plane, $\rho = |\hat y - \hat x|$, $R = (\rho^2 +
g^2)^{1/2}$), scaling about an in-plane $c$ gives, for $W$ homogeneous of degree $m$ about $(c, c)$,

$$ \int_T\!\!\int_{T'} W R^p = \sum_{e \subset \partial T} h_e \int_e\!\int_{T'} W K_{p,m}(\rho) + \sum_{e' \subset
 \partial T'} h_{e'} \int_T\!\int_{e'} W K_{p,m}(\rho), \qquad K_{p,m}(\rho) = \int_0^1 t^{3+m}\,(t^2\rho^2 +
 g^2)^{p/2}\,\mathrm dt. \tag{2.4} $$

$A$ takes $p = -1, 1, 3, 5$; $C$ is $\mp g$ times the lanes $p = -3, \dots, 5$. $N_i N'_j$ has degree 2 about the
crossing of the zero lines of $N_i$ and $N'_j$ when they cross at a sine of at least 1/2; otherwise, with $a = \nabla
N_i$, $\nabla N'_j = \lambda a + \lambda_\perp a_\perp$, $o$ the mean of the six vertices, $u = a\cdot(\hat x - o)$,
$v = a\cdot(\hat y - o)$, $\alpha = N_i(o)$, $\beta = N'_j(o)$, $\gamma = -(\alpha + \beta/\lambda)/2$ and $\delta =
\alpha - \beta/\lambda$,

$$ N_i N'_j = \lambda_\perp N_i\, a_\perp\cdot(\hat y - o) + \lambda\,(u - \gamma)(v - \gamma) - \frac{\lambda
 \delta^2}{4} + \frac{\lambda\delta}{2}\, a\cdot(\hat y - \hat x), \tag{2.5} $$

the last term by $\int_T\int_{T'} (\hat y - \hat x) R^p = -(p + 2)^{-1}\sum_{e \subset \partial T} \nu_e \int_e
P_{p+2}$, $P_q(\hat x) = \int_{T'} R^q$. The inner integrals are radial, $d_{e'} = (\hat y_{e'} - \hat x)\cdot\nu_{e'}$:

$$ \int_{T'} F(\rho) = \sum_{e' \subset \partial T'} d_{e'} \int_{e'} \frac{Q(\rho)}{\rho^2}, \qquad \int_{T'} (\hat
 y - \hat x)\,F(\rho) = \sum_{e' \subset \partial T'} \nu_{e'} \int_{e'} Q(\rho), \qquad Q(\rho) = \int_0^\rho r
 F(r)\,\mathrm dr, \tag{2.6} $$

$$ Q_{p,m}(\rho) = \frac{1}{p + 2}\int_0^1 t^{1+m}\Big[(t^2\rho^2 + g^2)^{(p+2)/2} - g^{p+2}\Big]\,\mathrm dt,
 \tag{2.7} $$

a combination of $R, R^3, R^5, R^7, (R + g)^{-1}, (R + g)^{-2}, (R + g)^{-3}$ and 1 with closed-form edge integrals
(`atoms.json`, `cf.c`; a 5-point Gauss rule on segments far to one side of the foot of $\hat x$): within
$3.4\cdot10^{-13}$ of 30-digit mpmath on 600 random segments, 3.2 k instructions per edge point for all lanes.

**2.3 Remainder and certificate.** The static series leaves $\chi_k(R) = R^{-1}\big(e^{ikR} -
\sum_{m=0}^{3}(ikR)^{2m}/(2m)!\big)$, polynomial in $R^2$ but for $(ik)^8R^7/8!$ and higher terms: a product rule on
$T \times T'$ integrates it once per pair, at about 201 instructions per point pair. The rungs (3.18) run on the edge
order $n$, $\delta$ (3.17) between rungs, and

$$ \text{est} = \max\big(3\,\delta,\ \varepsilon_r,\ \varepsilon\big), \tag{2.8} $$

$\varepsilon_r$ by (9.5), $\varepsilon$ the floor (3.12) with the larger $\gamma$ of the two triangles.

**2.4 Result.** $A$ and $C$ against the library at tol $10^{-13}$; the branches priced at 3.2 k instructions per edge
point plus the remainder, today's route by callgrind (SSE2; master 5b12935 for the pair of §2.1, 661dfac otherwise).

Table 2.1. Parallel branch: instructions ($10^6$) of $A$ and $C$, today → branch, and ratio; the pair of §2.1 and 83
random parallel pairs (`parallel-pairs.txt`), medians (range) by distance.

| pairs | distance/$d$ | tol $10^{-3}$ | ratio | tol $10^{-6}$ | ratio |
|---|---|---|---|---|---|
| §2.1 | 0.1, 0.01, 0.001 | 4.0, 8.7, 15.5 → 0.52, 1.38, 1.80 | 7.7, 6.3, 8.6 | 9.6, 27.0, 52.3 → 0.99, 1.40, 1.82 | 9.7, 19.3, 28.8 |
| 19 | $10^{-4}$–$10^{-3}$ | 21.3 → 2.09 | 10.4 (7.0–25.3) | 39.5 → 2.32 | 18.2 (9.3–39.0) |
| 19 | $10^{-3}$–$10^{-2}$ | 9.63 → 1.59 | 7.5 (2.1–12.7) | 21.4 → 1.86 | 12.8 (6.6–25.0) |
| 11 | 0.01–0.05 | 5.91 → 1.01 | 5.9 (2.8–16.6) | 11.5 → 1.28 | 9.0 (5.0–18.1) |
| 25 | 0.05–0.2 | 1.69 → 0.55 | 3.0 (1.0–5.2) | 4.68 → 0.87 | 5.2 (1.7–12.7) |

Every parallel pair ends at status 0 within 0.075 tol, $3\delta$ at least 1.16 times the error. Of 320 random tilted
pairs, the 173 with $\kappa(c) \le 4$ keep (2.8) at least 1.18 times the error and meet tol $10^{-3}$, and $10^{-6}$
within order 8 on 161, at 1/4.4–1/8.9 of today's instructions below $10^{-3}\,d$ and 1/1.3–1/2.6 from $0.05\,d$. The
remainder by (9.5) takes the near pair of `instr.py` at $k\,d$ 2.4, tol $10^{-6}$ to degree 14 and 0.41 M.

**2.5 Touching ladders at loose tol.** The touching ladders start at order 3 for tol $\ge 3.55\cdot10^{-4}$ (3.18). On
270 random touching pairs (`default_rng(7)`; $k\,d$ 0.6, 2.4, 6; $p = 1$; $A$ to $D$; `touch-over-1e-3.json`) orders 3
and 4 agree by accident at tol $10^{-3}$ on a quarter of the common-edge and a third of the common-vertex pairs: 44 of
the 150 end at status 0 above tol, up to 21.2 tol (master 661dfac). Order 4 first (T1) removes them; B20 supersedes
it. The bow-tie of `stress.py ladder` (two needles meeting at a short edge, a long edge of each on one line) converges
algebraically in $B$ and $D$: 6 cases above tol at tol $10^{-2}$, 12 under T1 (proposal 18). A right isosceles self
pair meets `near_ratio` = 0.5 in an exact tie that rounding breaks by its turn; the graded branch costs 118–120 k
instructions at tol $10^{-3}$–$10^{-8}$ against 171–267 k.

**2.6 Tried and dropped.** These set H3's point $c$ and H4's bound $\kappa(c) \le 4$.

| tried | result |
|---|---|
| outer rule on $T$ split along the projected edges of $T'$, fans graded towards the corners and the edge lines | the pair of §2.1 at $g = 0.001$: 666 points against 1,032 at $n = 3$, but 2.6–26 times today's error in $A$ at equal $n$, about today's points at equal error; still 3.1 times the points from $g = 0.1$ to 0.001 (a two-dimensional rule) |
| numerical inner integrals in (2.4) | 25–76 inner points per edge point (the pair of §2.1); replaced by (2.6)–(2.7) |
| $\kappa(c) > 4$: reduction along rays from the closest points, sinh rule in the ray parameter | 5.4 times (distances below $10^{-2}\,d$) and 3.8 times today's points at equal order, larger errors ($A$ up to $3\cdot10^{-5}$ and $5\cdot10^{-4}$ at $n = 8$) |
| the $c \in \ell$ of least $\kappa(c)$ instead of the midpoint's | $\kappa(c) \le 4$ for 144 and 117 of the two sets of 160 tilted pairs of §2.4 instead of 104 and 69; (2.8) held on the 40 and 48 pairs it adds (`est`/error at least 2.6 and 1.02 over 160 and 192 rungs), but on $A$ and $C$ apart in the max norm fell below the error once in 320 of the first set (0.58 of it: distance $9.7\cdot10^{-4}\,d$, $\kappa(c)$ 2.21, rungs 7, 8, $3\delta = 6.6\cdot10^{-6}$ for an error of $1.1\cdot10^{-5}$ in $A$) and never in 384 of the second (at least 1.23); open |

**2.7 Hand-off.** In `pm_near_tri` for $A$ and $C$; edge ladders and fixed orders keep today's route. Deposit
research/note2/.

| step | change | needs |
|---|---|---|
| H1 | the remainder $\chi_k$ once per pair by the product of the library's rules on $T$ and $T'$, degree and $\varepsilon_r$ by (9.5), in place of `remainder_check`, on near pairs with $k\,d_{\max} \le 7.5$; the outer rule then carries the static lanes only; where $\varepsilon_r$ exceeds tol, today's route | — |
| H2 | parallel branch: (2.4)–(2.7) for the lanes of $A$ and $C$, the weights of (2.5) per shape pair, the edge rules of §2.2 | H1, H4 |
| H3 | tilted branch: (2.1)–(2.2) about the point of $\ell$ nearest the midpoint of the closest points, potentials as §2.2 | H1, H4 |
| H4 | a near pair with $p = 1$, `fixed_order` = 0 and neither triangle on the thin route takes H2 when the heights of each triangle's vertices over the other's plane differ from their mean $g$ by at most tol $g/10$, else H3 when $\kappa(c) \le 4$, else today's route; rungs (3.18) on the edge order, `est` (2.8), statuses as Algorithm 3.4 | — |
| T2 | `near_ratio` $= 0.5 + 10^{-12}$ in `pm_touch` (`self-tie.diff`) | — |

Checks: the pair of §2.1 at the three gaps, the 83 parallel and 173 tilted pairs (`tilted-pairs.txt`) at tol
$10^{-3}$ and $10^{-6}$ at status 0 within tol, at $10^{-9}$ within tol or at status 5; `stress.py` with no new case at
status 0 above tol (the bow-tie excepted); `instr.py`: the near class falls at $k\,d$ 2.4 under H1, the others stay; a
right isosceles self pair at five turns at one instruction count (T2).

## Note 3. Far pairs on one rule: an a-priori estimate for the lower rung

Equations (N3.k) are this note's; (3.k) stay the manual's.

**3.1 Question.** Algorithm 3.3 evaluates an adaptive far pair on two rules, $D_0$ and $D_1$ (three below $r = 1$): the
lower rung is 24 % of a far pair at $k\,d$ 2.4, tol $10^{-6}$, and far pairs are 99 % of a fill's pairs. Can an
a-priori bound certify one rule, honest on Note 1's populations?

**3.2 Result.** Not the start's bound (3.16) as it stands: where the line of the centroids runs along a normal (a copy
above, opposite sides of a sphere) the phase across $T$ is quadratic, $k|\xi_\perp|^2/2R_0$, and $e^{i\beta t^2} =
e^{i\beta/2}e^{i(\beta/2)T_2(t)}$ has Chebyshev coefficients $2|J_j(\beta/2)| \approx 2(\beta/4)^j/j!$ at degree $2j$,
half the rate of the plane wave that (3.16) carries. With that term,

$$ \hat\varepsilon_d = 0.1\Big[q^n + \frac{(\Phi/4)^n}{n!} + \frac{(\beta/4)^j}{j!}\Big],\qquad
 n = d + 1 - p,\ j = \lfloor n/2\rfloor,\ \beta = \frac{|k|\max(\rho_T, \rho_{T'})^2}{2R_0}, \tag{N3.1} $$

$q$ and $\Phi$ as in (3.16), $\rho$ the radii of (4.1), $R_0$ the distance of the centroids, one rule carries

$$ d^* = \min\{d \ge 2p + 2 : S\,\hat\varepsilon_d \le \text{tol}\},\qquad \text{est} = \max\big(S\,\hat\varepsilon_{d^*},\
 3\cdot10^{-14},\ \varepsilon_\kappa\big), \tag{N3.2} $$

Algorithm 3.3 where no rule to 40 qualifies. Populations (902 pairs on the far route below conditioning 10; 9,612
cases; tol $10^{-3}$, $10^{-4}$, $10^{-6}$, $10^{-8}$, $10^{-10}$, $10^{-12}$; 57,672 runs): fills, the level-3
icosphere and the plate of 40 × 40 cells, 50 pairs per octave of $r_s$ from 0.25 to 64 (`default_rng(3)`), weighted by
the octave's population, $k\,d$ 0.3, 0.72, 2.4, 7.2 ($d$ the mean diameter), $p$ 1–3; random, 150 pairs at gaps
0.26–8 $d$ (`stress.random_tri`, a third caps of conditioning 2–10; `default_rng(11)`), $k\,d$ 0.3, 2.4, 12, $p$ 1 and
3; adversarial, an equilateral triangle against its mirror facing an edge, a small triangle facing an edge, a copy above
an edge and a copy above, at gaps $0.26\cdot8^{j/12}$ ($j = 0, \dots, 12$), $k\,d$ and $p$ as random. Errors of $A$
and $C$ by (3.17) at every rule (fixed orders) against degree 40 where it agrees with 38 within $10^{-14}$, else
subdivision ($4^2$ pieces of $12^2$ points, 67 cases); $L$ and $nK$ at $p = 1$. Replay of Algorithm 3.3 and (N3.2) on
these blocks; the prototype (scratch build of 2d37d06) takes the replay's rule on 8,197 of 8,204 sampled one-rule runs
and its `est` within 5 % on 8,174, the rest at the edge of tol by the classifier's distance.

Table 3.1. Error over $\hat\varepsilon_d$ on the 64,259 rules whose error lies between $10^{-13}$ and 0.1; (N3.2) at $S
= 20$: runs at status 0 above tol, largest error/`est`.

| bound | largest error/$\hat\varepsilon_d$ | 99.9 % | median | status 0 above tol | error/`est` |
|---|---|---|---|---|---|
| (3.16), two terms | 6,227 (copy above), 3,862 (sphere, $r_s$ 8–16) | 57 | 0.27 | 31 | 152 |
| (N3.1) | 14.7 (random cap, rule 8) | 5.8 | 0.21 | 0 | 0.73 |

Under (N3.1), $S$ = 10, 15, 20, 30 leave 1 (1.05 tol), 0, 0, 0 runs at status 0 above tol; every error lies within 10
`est`, the $L$ and $nK$ blocks within tol at status 0. `est` over the error (errors above $10^{-13}$): median 78, 1 %
below 6.0 at $S = 20$, against 28 and 1.16 for master's ladder.

Table 3.2. Point pairs $\sum n_d^2$ under (N3.2), $S = 20$, over master's ladder (fills weighted): from `far_guard`
($r \ge 1$) / from $r = 0.25$.

| set | $10^{-3}$ | $10^{-4}$ | $10^{-6}$ | $10^{-8}$ | $10^{-10}$ | $10^{-12}$ |
|---|---|---|---|---|---|---|
| fills | 0.82 / 0.81 | 0.76 / 0.75 | 0.74 / 0.72 | 0.68 / 0.67 | 0.67 / 0.66 | 0.64 / 0.63 |
| random | 0.97 / 0.72 | 0.94 / 0.72 | 0.95 / 0.73 | 0.93 / 0.81 | 0.93 / 0.83 | 0.93 / 0.80 |
| adversarial | 1.00 / 0.68 | 0.98 / 0.68 | 0.99 / 0.71 | 0.98 / 0.79 | 0.98 / 0.86 | 0.98 / 0.86 |

Table 3.3. `instr.py` (callgrind, SSE2), the prototype at $S = 20$ against the baseline of 2d37d06.

| from | far, $k\,d$ 2.4, $10^{-6}$ | 2.4, $10^{-8}$ | 24, $10^{-8}$ | fill | other classes |
|---|---|---|---|---|---|
| `far_guard` | −20.3 % | −24.0 % | −29.7 % | −13.2 % | −0.08 % to 0 |
| $r = 0.25$ | −20.3 % | −24.0 % | −29.7 % | −17.9 % | piercing +0.56 %, +1.21 % at $k\,d$ 2.4 (its pieces' far pairs) |

`stress.py` (`far`, `ladder`, `electrical`; seed 0) ends the same cases above tol on both (19, 14, 0 of 7776, 1680,
540) and the same status 5.

**3.3 Hand-off.** From `far_guard`; below it the guard rung stays (a rise in the piercing class, Table 3.3).

| step | change |
|---|---|
| O1 | `pm_classify`: an adaptive far pair from `far_guard` below `thin_cond` takes $d^*$ and `est` of (N3.2), $S = 20$ (`single_safety`), $\beta$ from the radii and centroids it has, the three terms multiplied up as (3.16)'s; where no rule to 40 qualifies, `far_start` as today |
| O2 | `far_block`: a batch of such pairs evaluates the rule of $d^*$ once and returns that `est` (at least `far_floor`; `pm_mom_far` adds $\varepsilon_\kappa$) |
| O3 | `pm_pair` and `pm_far_pair` carry the one-rule flag and `est`; `far_block` batches by degree and flag (the prototype marks $d^* + 1000$ and keeps `est` in `rate`) |

Checks: `instr.py` as Table 3.3, the baseline saved again; the far blocks of the sphere fill within tol of master at tol
$10^{-12}$; `stress.py` with no new case at status 0 above tol; `test_accuracy`'s far pairs within their bound. Risk: the
bound rests on these populations, as the start's constant 0.1 does: $S = 20$ is 1.4 times the largest ratio seen; the
fixed orders and thin pairs keep their routes; `est` grows (median 78 times the error against 28).
## Note 5. Near pairs above $k\,d \approx 30$: a shorter subtraction and the remainder once per pair

**5.1 Question.** The near route subtracts the static lanes to $(ikR)^6/6!$ and integrates the remainder by a rule on
$T'$, capped at degree 40, at every outer point (§3.7). On the near pair of `instr.py` ($T = (0,0,0), (d,0,0),
(0.3d,0.8d,0)$, $T' = T + (0.1, 0.05, 0.1)\,d$, $d = 1.2$) master 3a116c8 (SSE2) gives:

Table 5.1. $A$ against `reference.py` at two resolutions (agreeing within $4.6\cdot10^{-13}$ at $k\,d_m$ 24 and
$5.8\cdot10^{-8}$ at 48); instructions of the pair in `instr.py`'s form ($\mathcal L$ and $n\mathcal K$, $k\,d_m$ 24
and 48, callgrind).

| $k\,d_m$ | tol | status | `est` | error | instructions |
|---|---|---|---|---|---|
| 24 | $10^{-6}$ | 0 | $4.0\cdot10^{-7}$ | $3.0\cdot10^{-8}$ | 105 M |
| | $10^{-8}$ | 0 | $3.4\cdot10^{-9}$ | $4.7\cdot10^{-11}$ | 405 M |
| | $10^{-10}$, $10^{-12}$ | 5 | $1.3\cdot10^{-9}$ | $7.2$, $4.8\cdot10^{-12}$ | |
| 48 | $10^{-6}$, $10^{-8}$ | 5 | $6.4\cdot10^{-5}$ | $2.1\cdot10^{-8}$, $8.3\cdot10^{-10}$ | 275 M, 571 M |
| | $10^{-10}$, $10^{-12}$ | 5 | $6.4\cdot10^{-5}$ | $8\cdot10^{-10}$ | |

**5.2 Cause.** The remainder $\chi_Q(R) = R^{-1}\big(e^{ikR} - \sum_{q \le Q}(ikR)^{2q}/(2q)!\big)$, $Q = 3$ today, keeps
the size of the subtracted lanes: its rounding and the floor (3.12) grow as $\sigma_Q(|k|\,d_m)$, $\sigma_Q(x) =
\sum_{q \le Q} x^{2q}/(2q)!$: $10^{-15}\sigma_Q$ is $2.8\cdot10^{-10}$, $1.4\cdot10^{-11}$,
$2.9\cdot10^{-13}$ at $k\,d$ 24 for $Q$ = 3, 2, 1 and $1.7\cdot10^{-8}$, $2.2\cdot10^{-10}$, $1.2\cdot10^{-12}$ at 48. And
the remainder check compares the rule of degree 40 with that of 34, which at $k\,d$ 48 resolves $e^{ikR}$ on $T'$ to
the $6.4\cdot10^{-5}$ it reports while the result errs by $10^{-8}$: honest, useless.

**5.3 Result.** H1 of Note 2 above $k\,d_{\max} = 7.5$: $\int_T N_i\int_{T'}\chi_Q N_j$ once per pair, by products of
$n \times n$ collapsed Gauss rules (degree $2n - 1$) on the $4^L$ congruent pieces of each triangle, against $L = 3$,
$n = 12$ (agreeing with $n = 9$ within the column "reference"); errors relative to $\sum|A|$.

Table 5.2. Error of the remainder over $\sum|A|$ by pieces $L$ and points $n$ (point pairs $(4^L n^2)^2$).

| $k\,d_m$, $Q$ | reference | $L$ 0, $n$ 12 ($2.1\cdot10^4$) | 1, 10 ($1.6\cdot10^5$) | 1, 12 ($3.3\cdot10^5$) | 1, 16 ($1.0\cdot10^6$) | 2, 8 ($1.0\cdot10^6$) | 2, 10 ($2.6\cdot10^6$) | 2, 12 ($5.3\cdot10^6$) |
|---|---|---|---|---|---|---|---|---|
| 24, 3 | $4.3\cdot10^{-12}$ | $1.6\cdot10^{-5}$ | $2.0\cdot10^{-8}$ | $2.7\cdot10^{-10}$ | $7.1\cdot10^{-12}$ | $9.4\cdot10^{-12}$ | $4.0\cdot10^{-12}$ | $2.3\cdot10^{-12}$ |
| 24, 2 | $6.4\cdot10^{-13}$ | $6.3\cdot10^{-5}$ | $1.8\cdot10^{-7}$ | $2.9\cdot10^{-9}$ | $5.0\cdot10^{-11}$ | $6.6\cdot10^{-11}$ | $2.1\cdot10^{-12}$ | $5.5\cdot10^{-13}$ |
| 24, 1 | $6.2\cdot10^{-14}$ | $2.3\cdot10^{-4}$ | $1.3\cdot10^{-6}$ | $2.9\cdot10^{-8}$ | $6.0\cdot10^{-10}$ | $5.7\cdot10^{-10}$ | $2.4\cdot10^{-11}$ | $4.4\cdot10^{-14}$ |
| 48, 3 | $5.0\cdot10^{-10}$ | $6.0\cdot10^{-2}$ | $1.8\cdot10^{-5}$ | $2.0\cdot10^{-7}$ | $2.3\cdot10^{-9}$ | $1.4\cdot10^{-8}$ | $4.1\cdot10^{-10}$ | $8.0\cdot10^{-10}$ |
| 48, 2 | $1.4\cdot10^{-11}$ | $6.6\cdot10^{-2}$ | $3.8\cdot10^{-5}$ | $5.3\cdot10^{-7}$ | $8.5\cdot10^{-9}$ | $2.1\cdot10^{-8}$ | $3.0\cdot10^{-10}$ | $2.0\cdot10^{-11}$ |
| 48, 1 | $5.5\cdot10^{-13}$ | $7.1\cdot10^{-2}$ | $7.5\cdot10^{-5}$ | $1.3\cdot10^{-6}$ | $2.7\cdot10^{-8}$ | $3.6\cdot10^{-8}$ | $1.0\cdot10^{-9}$ | $1.1\cdot10^{-12}$ |

With the certificate of (9.5) on the rungs $n \to n + 2$ at fixed $L$ ($\varepsilon_r = 2\delta \le$ tol/5) and the
largest $Q$ whose floor $10^{-15}\sigma_Q(|k|\,d_m)$ is at most tol/10, per tol (point pairs at 201 instructions,
Note 2; $\delta$ taken as the lower rung's error):

Table 5.3. The cheapest certified scheme per tol: $Q$, $L$, rungs, point pairs, instructions, error; master's pair
of Table 5.1 beside it ($\mathcal L$ and $n\mathcal K$ whole, against $A$'s remainder here).

| $k\,d_m$ | tol | $Q$, $L$, $n$ | point pairs | instructions | error | master |
|---|---|---|---|---|---|---|
| 24 | $10^{-6}$ | 3, 1, 10 → 12 | $4.9\cdot10^5$ | 99 M | $2.7\cdot10^{-10}$ | 105 M, status 0 |
| | $10^{-8}$ | 3, 1, 12 → 14 | $9.5\cdot10^5$ | 190 M | $6.7\cdot10^{-11}$ | 405 M, status 0 |
| | $10^{-10}$ | 1, 2, 12 → 14 | $1.5\cdot10^7$ | 3.0 G | $2.0\cdot10^{-13}$ | status 5 |
| 48 | $10^{-6}$ | 3, 1, 14 → 16 | $1.7\cdot10^6$ | 334 M | $2.3\cdot10^{-9}$ | 275 M, status 5 |
| | $10^{-8}$ | 2, 2, 10 → 12 | $7.9\cdot10^6$ | 1.6 G | $2.0\cdot10^{-11}$ | 571 M, status 5 |
| | $10^{-10}$ | 1, 2, 12 → 14 | $1.5\cdot10^7$ | 3.0 G | $1.6\cdot10^{-12}$ | status 5 |

Above $k\,d_m \approx 30$ the floor, not the rule, sets what tol is reachable: $Q$ falls with tol and $k\,d$, and the
remainder, less smooth by two powers of $R$ per lane dropped, needs more points. The gain is capability (status 0 at
$k\,d_m$ 24 and 48 to $10^{-10}$), not cost: the products grow as $(4^L n^2)^2$.

**5.4 Hand-off.** H5 extends H1 (Note 2) above $k\,d_{\max} = 7.5$, $p = 1$: the remainder of $A$ once per pair on
$4^L$ pieces of each triangle, $L = \max(0, \lceil\log_2(|k|\,d_m/16)\rceil)$, collapsed products of degree $2n - 1$ from $n =
8$, rungs $n \to n + 2$ with $\varepsilon_r = 2\delta$ until tol/5; the static lanes to $Q$ = the largest with
$10^{-15}\sigma_Q(|k|\,d_m) \le$ tol/10 ($Q = 3$ keeps today's lanes; fewer leaves the lanes $q > Q$ in $\chi_Q$), the
floor (3.12) with $\sigma_Q$; `est` (2.8). Untried: $C$'s remainder (the same points), gaps below $0.1\,d$, the
orbit rules in place of the collapsed products (a third fewer points at equal degree), the outer rule of the static
lanes at $k\,d$ 48. Checks: Table 5.1's pair within tol at status 0 at $k\,d$ 24 and 48, tol $10^{-6}$ and $10^{-8}$;
`stress.py electrical` with no new case at status 0 above tol; `instr.py`: the near class at $k\,d$ 24 falls.

## Note 7. Far pairs past the model's degree: strong loss and large $k\,d$ (B16)

**7.1 Question.** A pair at $r \ge$ `far_ratio` whose model degree $D$ (3.14) exceeds 40 goes to the near route
(`pm_classify`; `edge_start` alike). On the far pair of the convergence suite ($T$ = `vt`, $T' = T + (3, 0.4, 0.7)$,
$d_m = 1.22$, $r = 1.68$, $p = 1$) and on $T'$ moved along that line to $r$ 1.33 and 2.32, master 7fed425 (SSE2)
returns:

Table 7.1. Master, $A$ / $B$ / $C$ / $D$ against the reference of §7.3.

| $k$ | tol | $D$ | status | `est` | error | fixed order 40 |
|---|---|---|---|---|---|---|
| $2 + 30i$ | $10^{-8}$, $10^{-10}$ | 36, 39 | 0 | $3\cdot10^{-14}$ | $\le 8.5\cdot10^{-15}$ | $8.5\cdot10^{-15}$ |
| | $10^{-12}$ | 42 | 5 | 1.31 | $3.1\cdot10^{25}$ / $2.6\cdot10^{24}$ / $2.4\cdot10^{26}$ / $3.5\cdot10^{24}$ | |
| $2 + 40i$ | $10^{-8}$–$10^{-12}$ | 43–50 | 5 | 1.39–1.54 | $3.0\cdot10^{35}$ / $2.8\cdot10^{34}$ / $3.2\cdot10^{36}$ / $4.0\cdot10^{34}$ | $1.4\cdot10^{-14}$ |
| $k\,d_m = 60$, $r = 1.33$ | $10^{-6}$–$10^{-10}$ | 46–53 | 5 | 0.036–0.14 | 0.11 / 0.012 / 1.66 / 0.0076 | $1.1\cdot10^{-5}$ |
| $k\,d_m = 60$, $r = 2.32$ | | | 5 | 0.38–0.59 | 3.75 / 0.51 / 85.8 / 0.22 | $2.8\cdot10^{-5}$ |

**7.2 Cause.** The near route (§3.7) adds the closed-form lanes $(ik)^{2q}\int_{T'} R^{2q-1}N_j/(2q)!$, $q \le 3$,
to a rule of degree $D_r$ (3.11) on $T'$ of the remainder. Where $|e^{ikR}| = e^{-\operatorname{Im}k\,R}$ is small
the two cancel, and the result keeps their error:

$$ \frac{|\Delta A|}{|A|} \approx (u + \eta)\,\sigma(|k|\,R_{\max})\,e^{\operatorname{Im}k\,R_{\min}},\qquad
 \sigma(x) = \sum_{q=0}^{3}\frac{x^{2q}}{(2q)!}, \tag{7.1} $$

$R_{\min}$, $R_{\max}$ the least and largest distances of the pair, $u = 2^{-53}$, $\eta$ the error of the remainder
rule on the static lanes ($u$ alone gives $2.8\cdot10^{20}$ and $1.2\cdot10^{30}$ for Table 7.1's $3.1\cdot10^{25}$ and
$3.0\cdot10^{35}$: $\eta \approx 10^{-11}$). Every rung shares the remainder rule, so changes and remainder check see
noise of order one and `est` saturates near 1; the floor (3.12) holds $10^{-15}(|k|\,d_m)^6/720 = 3.4\cdot10^{-9}$.
At real $k\,d_{\max} = 180$ the remainder rule, capped at degree 40, does not resolve $e^{ikR}$. The far rules subtract
nothing: degree 40 errs by $10^{-14}$ under loss and by $10^{-5}$ at $k\,d_m = 60$. Under loss they also converge faster
than (3.14), which counts $\operatorname{Im}k$ as phase (Table 7.3).

**7.3 Result.** Prototype (scratch build of 7fed425, `proto.diff`): far at any $D$ from `far_ratio`, near edges only
below it; Algorithm 3.3 unchanged, from the rule of $\min(D, 40)$ to degree 40 and its credited change. Table 7.1's
pairs: status 0 within $1.4\cdot10^{-14}$ at every tol under loss; at $k\,d_m = 60$ status 5, `est`
$1.9$–$3.5\cdot10^{-4}$, errors $1.0$–$2.8\cdot10^{-5}$. Reference: each triangle cut into $4^L$ pieces, a collapsed
Gauss product of $n^2$ points on each, every piece pair summed ($L = 3$, $n = 10$ where $|k|\,d > 40$ or
$\operatorname{Im}k\,d > 30$, else $L = 2$, $n = 12$; within $9\cdot10^{-15}$ of $L = 3$, $n = 13$ on the closest
pairs at $k\,d$ 60 and $2 + 60i$, and of fixed order 40 where that converges).

Table 7.2. 13 random far pairs (`stress.random_tri` of the kinds random, random, sliver, cap, needle, placed by
`stress.place` at gaps 0.26–4 $d$, `default_rng(7)`; $d = 1$), $p$ 1 and 3, tol $10^{-6}$, $10^{-9}$, $10^{-12}$,
$A$ to $D$: the 324 of 468 cases whose result changes (none at $k\,d = 2 + 10i$, also run). Master: status 0, status 5
with the error above 10 `est`, largest error; prototype: status 0, largest error/`est`, largest error. No case of either
ends at status 0 above tol.

| $k\,d$ | cases | master | prototype |
|---|---|---|---|
| $2 + 30i$ | 12 | 6, 2, 130 | 6, 0.19, $3.6\cdot10^{-8}$ |
| $2 + 60i$ | 78 | 0, 78, $8.3\cdot10^{73}$ | 58, 0.35, $1.2\cdot10^{-7}$ |
| $30 + 30i$ | 78 | 26, 48, $4.3\cdot10^{35}$ | 63, 0.36, $3.3\cdot10^{-8}$ |
| 45 | 78 | 21, 5, 9.1 | 32, 1.93, $7.2\cdot10^{-7}$ |
| 60 | 78 | 0, 15, 220 | 9, 0.17, $4.6\cdot10^{-3}$ |

`stress.py` (`electrical`, `complex-k`, `far`; seed 0): no new case at status 0 above tol; status 5 falls from 157 to
145 and from 36 to 23 of 540 and 99 cases, `far` as on master.

Near pairs keep their route: on the near pair of the suites (`vt` and `vt` + (0.1, 0.05, 0.1)) at $k = 2 + 30i$,
$2 + 60i$ and 45 master ends at status 5 with `est` $1.3\cdot10^{-6}$, $2.9\cdot10^{-2}$ and $5.4\cdot10^{-3}$ above
errors of $5.8\cdot10^{-8}$, $8.6\cdot10^{-5}$ and $1.8\cdot10^{-5}$ (`reference.py`), tol $10^{-6}$–$10^{-12}$.

Table 7.3. Table 7.1's pair: start of Algorithm 3.3 / least rule within tol from there on ($A$, $C$ against degree 40).

| $k$ | tol $10^{-6}$ | $10^{-9}$ | $10^{-12}$ |
|---|---|---|---|
| $2 + 3i$ | 10 / 10 | 14 / 12 | 17 / 17 |
| $2 + 10i$ | 17 / 14 | 22 / 18 | 26 / 22 |
| $2 + 20i$ | 26 / 18 | 30 / 24 | 34 / 26 |
| $2 + 30i$ | 34 / 22 | 38 / 26 | 40 / 32 |
| $2 + 40i$ | 40 / 24 | 40 / 32 | 40 / 36 |

A decay credit in (3.14) would save rules only where $\operatorname{Im}k\,R_{\min} \gtrsim 20$, on blocks below
$e^{-20}$ of their static size; not proposed.

**7.4 Hand-off.** Three lines of `pm_moments`, the prototype's.

| step | change |
|---|---|
| F1 | `pm_classify`: far when $r \ge$ `far_ratio`, whatever $D$ (with C2 of Note 8: or $D \le 16$); `far_block` already starts at the rule of $\min(D, 40)$ and ends at 40 |
| F2 | `edge_start`: near only when $r <$ `far_ratio` |
| F3 | `fixed_order` $= -1$: a far pair or edge with $D > 40$ reports `est` $= \text{tol}\,e^{s(D - 40)}$, $s$ its rate (3.13), the model's own excess at degree 40: status 5 on Table 7.1's pairs with `est` $1.9\cdot10^{-11}$–$6.4\cdot10^{-7}$ under loss and $3.0$–$4.7\cdot10^{-4}$ at $k\,d_m = 60$, against errors of $10^{-14}$ and $10^{-5}$; master returns the near route, 1.6 to $5\cdot10^{36}$ off at `est` 0.05–0.26 |

Checks: validation's strong-loss checks (the far pair at $k = 2 + 30i$, $2 + 40i$, tol $10^{-8}$–$10^{-12}$) at status 0
within tol; the pairs at $k\,d_m = 60$ at status 5 with the error below `est`; Table 7.2's cases; the classes and the
fill of `instr.py` bit for bit (as in the prototype); `stress.py` with no new case at status 0 above tol.

## Note 8. Low tolerance: the far pair's fixed cost, the start and the near route

**8.1 Question.** The level-3 icosphere of `sphere.py` (1280 triangles, 1920 RWG, $ka = 4.8$, $\mathcal L$, one
thread) has 810,910 far, 8,930 touching and no near pairs $i \le j$; its fill takes 311 and 658 ns per entry at tol
$10^{-3}$ and $10^{-6}$ (AVX-512, Xeon at 2.1 GHz), 82 % of it in far pairs, each on its first rung. Where does a far
pair's cost go?

**8.2 Result.** At tol $10^{-3}$, 9.0 k of master's 14.5 k instructions per far pair lie outside the strip products.

Table 8.1. Thousands of instructions per far pair of the sphere fill (callgrind, SSE2): master 5b12935 and the scratch
build, L1–L6 of Table 8.2 with Note 1's steps A and B.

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

For RWG functions $f_m = w_m(x - v_m)$ on $T$ and $f'_n = w'_n(y - v'_n)$ on $T'$, with $\tilde v_i = v_i - c_T$,
$\tilde v'_j = v'_j - c_{T'}$ about the centroids, $G_{ij} = \tilde v_i\cdot\tilde v'_j$ and the moments $A_{ij}$ of
the shapes,

$$ z_{mn} = -ik\, w_m w'_n \Big(P - T_n - U_m + G_{mn} S - \frac{4\,\delta}{k^2}\, S\Big), \qquad S = \sum_{ij}
 A_{ij},\ P = \sum_{ij} A_{ij} G_{ij},\ T_n = \sum_{ij} A_{ij} G_{in},\ U_m = \sum_{ij} A_{ij} G_{mj}, \tag{8.1} $$

$\delta = 1$ when both families have $\nabla\cdot f = 2w$, else 0; the four sums stay of the order of $d_m^2|S|$.

The model degree (3.14) and the start (3.16) do not rise with $r$, and

$$ r_s \le r \le r_c = |c_T - c_{T'}|/d_m, \tag{8.2} $$

so where the start at $r_s$ is the floor or equals that at $r_c$, `tri_dist` cannot move it (113,610 of the 135,000
far pairs with $r_s < 4$ at tol $10^{-3}$); with C1 the scratch fill takes 214 and 417 ns per entry, 0.69 and 0.63 of
master's time. Near pairs ($r < 0.25$) sent far when their model degree $D \le 16$ (C2; 1476 cases at $k\,d$ 0.3, 2.4,
7.2, $p$ 1 and 3) stay within 0.40 tol of `reference.py` at tol $10^{-3}$; at $D \le
20$ the largest error is 1.67 tol, at $D \le 24$ and tol $10^{-6}$ 0.81 tol. On that set the near route ended 11
random pairs at $k\,d$ 7.2 at status 0 above tol, up to 13.6 tol in $D$: cases 0–10 of `near-edge-over.json`.

**8.3 Hand-off.** Independent steps, each within the contract. Deposit research/note8/, combined.diff, gating.diff.

Table 8.2. Sphere fill instructions ($10^9$) at tol $10^{-3}$, master 14.41, each step kept as added.

| step | change | effect |
|---|---|---|
| L1 | `compose_l`: contractions in real and imaginary arrays, one complex result per entry | 14.03 (−2.6 %) |
| L2 | `far_core3/6/10`: $A$ pair by pair, real sums of the weighted shapes times the real and imaginary strip products, one complex update per moment; $C$ and $G$ point by point | 13.44 (−4.1 %) |
| L3 | `tile_s` = 16; finiteness by one sum per batch, the per-pair test as fallback; $d_m$ from `pm_far_pair`; `snap_pair` only at $r_s \le$ snap | 12.99 (−3.3 %) |
| L4 | `pm_eik` on far strips: series to $u^7/u^8$, $u^{11}/u^{10}$, $u^{13}/u^{14}$ from tol $3.2\cdot10^{-4}$, $1.2\cdot10^{-7}$, $2\cdot10^{-11}$ (truncation below tol/1000 on $\lvert u\rvert \le \pi/4$); the full series below and at fixed orders | 12.61 (−2.9 %) |
| L5 | $\mathcal L$ of two RWG families by (8.1); `pm_family` keeps the centred vertices (turned for $n \times$ RWG), the weights and whether $\nabla\cdot f = 2w$ | 11.43 (−9.4 %) |
| L6 | normal offsets and the point loop only for $C$ and $G$; contiguous barycentric rows; areas without `norm2` | 11.24 (−1.7 %); L1–L6 −11.3 % at tol $10^{-6}$ |
| S | shipped in B14 (`far_start`, (3.16) as products); left: the diameters of $\Phi$ from the families in place of two `tri_diam` per pair | — |
| C1 | when $r_s \ge \max(1, \text{far\_ratio})$, `fixed_order` = 0 and $D(r_s) \le 40$: the start at $r_s$ and, above the floor, at $r_c$ (8.2); when they agree, or the first is the floor, $r = r_s$ with its $D$, rate and start, no `tri_dist`; a thin pair compares $D(r_s)$ with $D(r_c)$ | scratch fill −3.1 % (−0.4 % at tol $10^{-6}$) |
| C2 | `pm_classify`: far when $r \ge$ far_ratio or $D \le 16$, and $D \le 40$; below $r = 1$ status 0 rests on the guarded ladder (A1–A4 of Note 1); edge ladders keep `far_ratio`; the documentation of `far_ratio` gains the exception | near set at tol $10^{-3}$ in 0.80 of its time |

Checks: the sphere fill within $10^{-15}$ per block of master under L1–L3 and L6, within $2\cdot10^{-7}$ under L4 and L5
(at most $1.2\cdot10^{-4}$ tol), bit for bit under C1; `instr.py`: the far class and the fill fall, the touching
classes stay; `stress.py` with no new case at status 0 above tol; the C2 set at tol $10^{-3}$ and $10^{-2}$ against
`reference.py`.

## Note 9. Piercing pairs by homogeneity about their common segment

**9.1 Question.** On validation's 51 piercing pairs (`near-coplanar.md`: hexagram, copy and moved copy at 17 angles
$\theta$ from 1 to $3\cdot10^{-10}$), of master's 138 runs on those not coplanar by snap (7da0323; $k$ 2.4, $p = 1$,
$A$ to $D$, tol $10^{-4}$, $10^{-6}$, $10^{-8}$), 32 end at status 0 within tol, 89 at status 5 (24 with `est` below
the error, by up to $10^8$) and 17 at status 0 with $C$ off by 0.88–2.5 $|C|$, at up to 35 s and 46 G instructions a
pair.

**9.2 Cause.** A pair closer than snap $d_m$, not coplanar, goes to `pm_contact_points`: a vertex within snap $d_m$ of
the other triangle becomes a contact point and `pm_split` moves it into the plane, so the piercing segment $S = T \cap
T'$ is lost and $C$ takes one sign over the overlap. Moving $\Pi'$ by $\Delta h$ moves $S$ (length $\ell_\times$) by
$\Delta h/\sin\theta$, $\sin\theta = |n \times n'|$:

$$ \sum_{ij}|\Delta C_{ij}| \approx \frac{|\Delta h|\,\ell_\times}{\sin\theta}, \tag{9.1} $$

at $\Delta h$ = snap $d_m$ 1.4–5.6 times $\sigma_C = \max\big(\sum_{ij}|C_{ij}|,\ 10^{-3}\sum_{ij}|A_{ij}|/d_m\big)$
on the 27 silent runs, at least 0.96 of their errors.

**9.3 Reduction.** The line $\ell$ of (2.1) holds $S$, whose midpoint $c$ lies in both triangles: every $h_e \ge 0$,
$\kappa(c) = 1$ at any $\theta$, and (2.1)–(2.2) give $A$ and $C$ from the six edges:

- at the edges of $T$, `pm_static_eval` of $T'$ at order 1: the lanes of $A$, the lane $q = -3$ of $C$ and, $w = h'(x)$
  being constant over $T'$, the lanes $q \ge -1$ of $C$ as $h'(x)$ times those of $A$;
- at the edges of $T'$, $w = (x - c)\cdot n'$ makes the weights of the lanes $q \ge -1$ of $C$ quadratic on $T$,

  $$ N_i(x)\,(x - c)\cdot n' = \sum_{k=1}^{6} N_i(x_k)\,(x_k - c)\cdot n'\; N^{(2)}_k(x), \tag{9.2} $$

  $x_k$ the vertices and edge midpoints of $T$: `pm_static_eval` of $T$ at order 2 gives them and the lanes of $A$
  (6.98 k instructions per point against 3.05 k at order 1); $q = -3$ keeps the split of §2.2;
- $B$ and $D$ are the edge integrals of the lanes of $A$ before their weights $h_e$, plus their remainders,

  $$ B^{(l)}_{ij} = \sum_{q} a_{q+1}\int_{e_l} N_i\!\int_{T'} N'_j R^q + \int_{e_l} N_i\!\int_{T'} N'_j\,\chi_k(R),
   \qquad a_n = \frac{(ik)^n}{4\pi\,n!}, \tag{9.3} $$

  $D$ likewise at the edges of $T'$;
- the remainders $\chi_k$ of $A$ and $w\,\chi_k$ of $C$ by product rules once per pair, degree by (9.5).

Edge rules as §2.2, cut where an edge crosses the other triangle. (2.1) depends on $c$ only through its heights over
$\Pi$ and $\Pi'$, so the solve for $c$ (condition $1/\sin\theta$) moves $B[f]$ by $O(u)$, $u = 2^{-53}$.

**9.4 Result.** References (`ref24.json`): edge order 16 and remainder degree 42, within $6\cdot10^{-14}$ of order 12
and degree 30 and of master at tol $10^{-12}$ at $\theta = 1$. Every pair stops at rung 2 or 3 at tol
$10^{-3}$–$10^{-10}$ within 0.045 tol, $3\delta$ at least 5.1 times the error on all 599 rungs above $10^{-13}$.

Table 9.1. Instructions per pair at tol $10^{-6}$ ($A$ to $D$, $k$ 2.4): master 7da0323 by callgrind (SSE2); the
reduction priced at 3.05 k per point at the edges of $T$, 6.98 k at those of $T'$ and 201 per point pair of (9.5).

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

The piercing pair of `instr.py` takes 3.3 and 5.9 M against master's 373 and 562 M at $k\,d$ 2.4, tol $10^{-6}$ and
$10^{-8}$. Both remainders kink along $S$ and converge algebraically: a check on the rule on $T'$ alone leaves 16 of 36
runs of the copy at status 0 above tol, `est` down to $3\cdot10^{-5}$ of the error; (9.5) gives $\varepsilon_r$ at
least 1.95 times the error on 144 cases ($k\,d_{\max}$ 2.5–33, tol $10^{-4}$–$10^{-10}$) and meets every tol to $k\,
d_{\max} = 7.5$. Under (9.5) H1 leaves none of 160 unequal near runs (`h1pairs.txt`) at status 0 above tol, at
0.16–1.12 times master's remainder.

**9.5 Certificate.** The rungs run on the edge order, $\delta$ (3.17) between rungs, and

$$ \text{est} = \max\big(3\,\delta,\ \varepsilon_r,\ \varepsilon,\ \varepsilon_\times\big),\qquad \varepsilon_\times =
 \frac{u\,d_m\,\ell_\times}{\sin\theta\;\sigma_C}, \tag{9.4} $$

$\varepsilon$ as in (2.8), $\varepsilon_\times$ for $C$ alone. With $R_\nu$ the remainders of $A$ to $D$ by the
products of the library's rules of degree $\nu$ on $T$ and $T'$ (Dunavant's to degree 17, `pm_tri_product` above;
Gauss–Legendre of $\lfloor\nu/2\rfloor + 1$ points on the edges for $B$ and $D$),

$$ \varepsilon_r = 2\,\delta(R_{\nu+6}, R_\nu),\qquad \nu = \min(D_r + 6j,\ 34),\quad j = 0, 1, \ldots, \tag{9.5} $$

$D_r$ of (3.11), until $\varepsilon_r \le \text{tol}/5$ or $\nu = 34$, $\delta$ relative to the moments; the result
keeps $R_{\nu+6}$.

**9.6 Hand-off.** Independent steps. Deposit research/piercing/.

| step | change |
|---|---|
| X1 | piercing route: a pair that `pm_classify` sends to `pm_contact_points`, with $p = 1$, `fixed_order` = 0 and $k\,d_{\max} \le 7.5$, whose triangles as given pierce (each with vertices strictly on both sides of the other's plane, $S$ of positive length) takes §9.3 about the midpoint of $S$, unsnapped; rungs (3.18) on the edge order, `est` (9.4), statuses as Algorithm 3.4; remainders first, today's route where $\varepsilon_r$ exceeds tol |
| X2 | snapping floor: a pair on today's route whose triangles as given pierce, with a contact point that snapping moves and `fixed_order` = 0, reports at least $\varepsilon_s$, $\varepsilon_\times$ of (9.4) with snap for $u$ and $\ell_\times$, $\theta$ as given: the 27 silent runs end at status 5 ($\varepsilon_s$ 1.4–5.6), no status-0 run within 10 tol changes |
| H1 | of Note 2: degree and $\varepsilon_r$ by (9.5) |

Checks: the 51 pairs of `ref24.json` at tol $10^{-4}$, $10^{-6}$, $10^{-8}$ within tol at status 0, or at status 5
where $\varepsilon_\times$ exceeds tol; the piercing pair of `instr.py` at $k\,d$ 2.4 within tol (`gate9.json`); the
12 lifted pairs (`exp9b.json`) as on master; the near pairs of `h1pairs.txt` with no case at status 0 above tol (H1);
`stress.py` with no new case at status 0 above tol; `instr.py`: the piercing class falls at $k\,d$ 2.4, the others stay.

## Note 10. Contacts at a vertex and folded common edges by homogeneity about the touching point

**10.1 Question.** On validation's contacts (`near-coplanar-corpora.json`: 300 pairs sharing an edge or a vertex or
touching at a vertex, tilted by $1.2\cdot10^{-7}$–0.085 rad; $k\,d$ 2.4, tol $10^{-8}$ and $10^{-12}$, $p = 1$, $A$
to $D$) master ends most contacts at a vertex at status 5, at up to 14.5 s a call, and there its `est` is no bound:
below the error on 39 judged calls at tol $10^{-8}$, by up to 122 times, in $C$ (B27).

Table 10.1. Master 837eaca (SSE2, one thread), tol $10^{-8}$ / $10^{-12}$: calls at status 5; judged calls (reference
checked to tol/10) at status 5 with `est` below the error, largest error/`est`; seconds, medians (largest).

| contact | calls | status 5 | `est` below the error | error/`est` | seconds |
|---|---|---|---|---|---|
| common edge | 71 | 0 / 20 | 0 of 71 / 10 of 70 | — / 9.5 | 0.01 / 0.01 (0.05) |
| common vertex | 86 | 45 / 57 | 15 of 81 / 15 of 66 | 17 / 28 | 0.39 / 0.65 (3.0) |
| vertex on an edge | 79 | 53 / 60 | 10 of 79 / 13 of 74 | 122 / 8.9 | 0.88 / 1.17 (5.8) |
| vertex on the face | 64 | 55 / 59 | 14 of 64 / 15 of 56 | 41 / 4.1 | 1.15 / 1.70 (14.5) |

The failures follow the fold angle

$$ \varphi = \min_{u \in K,\ u' \in K'} \angle(u, u'), \tag{10.1} $$

$K$, $K'$ the cones of $T$, $T'$ at the touching point $c$: a sector at a vertex, a half-plane at a point of an edge,
the plane inside; for a common edge $\varphi$ is the angle between the half-planes; $\varphi = 0$ when the triangles
pierce. At tol $10^{-8}$, 146 of the 188 contacts at a vertex with $\varphi \le 0.03$ end at status 5 (judged errors up
to $9.5\cdot10^{-2}$), 7 of the 16 with $\varphi \in (0.03, 0.1]$, none of the 25 above.

Two common edges end at status 0 above tol at tol $10^{-12}$ (Table 10.2). On the first (B29) $C$ stalls at the top
rung, orders 32 to 64 returning the same value, and `est` is 0.24 of the error; with $T'$ in $z = 0$ the references
agree within $3\cdot10^{-16}$ while master's $C$ moves by $5\cdot10^{-13}$ (`b29.py`, `b29r.py`). The second is a
miss the contract counts (§3.13).

Table 10.2. The two common edges, master 837eaca, $k\,d$ 2.4.

| tilt | tol $10^{-12}$ | tol $10^{-13}$, $10^{-14}$ | error at fixed orders 16 / 24 / 32–64 |
|---|---|---|---|
| $-1.451\cdot10^{-5}$ (B29) | status 0, `est` 0.92 tol, $C$ 3.87 tol | status 5, `est` 1.24 and $1.61\cdot10^{-12}$, $C$ $3.87\cdot10^{-12}$ | $2.0\cdot10^{-11}$ / $2.6\cdot10^{-12}$ / $3.87\cdot10^{-12}$ |
| 0.04607 | status 0, `est` 0.94 tol, $D$ 1.03 tol | status 0, error $2.4\cdot10^{-15}$ | $2.1$ / $2.5$ / $2.4\cdot10^{-15}$ |

**10.2 Reduction.** (2.1)–(2.2) hold for any $c$ in both planes. At the touching point $\kappa(c) = 1$ and $h_e = 0$
on every edge through $c$, so the edges along which the pair folds drop out. Edges of $T$ and $T'$ kept: common vertex
1 and 1; common edge, about its midpoint, 2 and 2; vertex of $T'$ on an edge of $T$, 2 and 1; inside $T$, 3 and 1. $A$
and $C$ take the lanes of §9.3 on these, $B$ and $D$ (9.3) on all six, the remainders (9.5); rungs (3.18) on the edge
order, `est` (2.8), statuses as Algorithm 3.4. A vertex within snap of the other plane but off it is reduced about the
nearest point of both planes, every edge with $h_e \ne 0$ kept:

$$ c^* = v + N^{\mathsf T}(NN^{\mathsf T})^{-1}(b - Nv), \qquad N = \begin{pmatrix} n^{\mathsf T} \\ n'^{\mathsf T}
 \end{pmatrix},\quad b = \begin{pmatrix} n\cdot x_1 \\ n'\cdot y_1 \end{pmatrix}, \tag{10.2} $$

$n$, $n'$ the unit normals, $x_1$, $y_1$ vertices of $T$, $T'$.

**10.3 Result.** References: edge order 20 and remainder rules of $26^2$ points, judged where order 16 and $22^2$ agree
to tol/10; within 0.27 tol of master's 147 calls at status 0 within tol at $10^{-8}$, and within $10^{-13}$ about a
second point of $\ell$ on 261 of the 300 contacts.

Table 10.3. The route on the corpus (`tab103.py` on `corp10.json`; $k\,d_{\max}$ 2.4–3.4), tol $10^{-8}$ / $10^{-12}$,
priced as Table 9.1: judged calls at status 0, largest error/tol, instructions median (largest). No judged error exceeds
`est`; every status 5 is the floor (3.12) of master 837eaca above tol.

| contact | status 0 | error/tol | instructions (M) |
|---|---|---|---|
| common vertex | 81 of 81 / 62 of 66 | 0.03 / 0.10 | 10.9 (41.6) / 34.0 (70.1) |
| vertex on an edge | 79 of 79 / 61 of 74 | 0.10 / 0.12 | 10.0 (25.7) / 26.8 (65.6) |
| vertex on the face | 64 of 64 / 50 of 56 | 0.17 / 0.27 | 6.0 (20.5) / 26.0 (102.9) |
| common edge | 71 of 71 / 70 of 70 | 0.01 / 0.06 | 17.2 (27.7) / 41.8 (74.1) |

Table 10.4. Route over master (callgrind, 837eaca) by $\varphi$ at $k\,d$ 2.4: 97 random contacts at a vertex
(`sweep10.json`, `sweep10b.json`; $A$, $C$, $D$, tol $10^{-6}$–$10^{-10}$, every error below `est`) and the corpus's
common edges ($A$ to $D$, tol $10^{-8}$, $10^{-12}$).

| contact | $\varphi$ (rad) | pairs | route/master |
|---|---|---|---|
| common vertex | $\le 0.5$ | 15 | 0.0005–0.35 |
| | 0.5–2.0 | 24 | 0.18–1.6 |
| vertex on an edge | 0–2.0 | 29 | 0.0003–0.29 |
| vertex on the face | 0–2.0 | 29 | 0.0002–0.11 |
| common edge | $\le 10^{-3}$ | 45 | 0.079–0.49 |
| | $10^{-3}$–0.064 | 26 | 0.26–1.4 |

On the 11 folded contacts of `pickc.json` ($\varphi \le 0.06$, tol $10^{-8}$) master 837eaca takes 0.40–6.8 G
instructions, the route 2.7–14.3 M, 35–1849 times fewer per pair; on the pairs of `instr.py` ($A$, $C$, $D$, tol
$10^{-4}$–$10^{-12}$) the route takes 0.30–0.80 of master's instructions on the contact pair (vertex on an edge,
$\varphi = 1.18$), which master ends at status 5 at three of the five tol, and would take 1.1–2.1 times on the vertex
pair ($\varphi = 1.98$), outside X3's scope (`cmp10.py`). A vertex moved $h\,d$ off the other plane ($h = 10^{-12}$,
$10^{-10}$; six contacts) costs 1.03–1.75 times the in-plane route about $c^*$, errors below `est`; about the vertex
itself the error is 0.5–1.0 of the moments' change under the shift, up to $1.8\cdot10^{-5}$ (`offc3.py`, `offc4.py`).

**10.4 Hand-off.** Deposit research/note10/.

X3. Contact route. A pair with $p = 1$, `fixed_order` = 0 and $k\,d_{\max} \le 7.5$ that shares one vertex at $\varphi
\le 0.5$ or a common edge at $\varphi \le 10^{-3}$ (`pm_kind_touch`), or has one vertex on the other triangle's edge
or face at any $\varphi$ (`pm_kind_contact`, one contact point, no shared vertex), takes §10.2, about $c^*$ (10.2)
when that vertex lies off the other plane, and takes it before X1 where the triangles pierce (21 of the 97 sweep
contacts, their remainders judged by (9.5)), keeping three or four edges for $A$ and $C$ where X1 keeps six.
Remainders first, today's route where $\varepsilon_r$ exceeds tol; other pairs keep today's route. In its scope X3
fixes B27, B29 and validation's lifted overlap that shares a vertex (tilt $10^{-9}$–$10^{-6}$), which master 837eaca
ends at status 5 at every tol from $10^{-4}$ to $10^{-12}$ and the route meets at status 0 (`lifted10.py`).

Checks: the corpus at $k\,d$ 2.4 as Table 10.3, B29's common edge and the lifted overlap at status 0 within tol; at
$k\,d$ 24 no change; `instr.py`: the contact class falls at $k\,d$ 2.4, vertex, edge and $k\,d$ 24 stay; `stress.py`
with no new case at status 0 above tol. Untried: $p = 2, 3$ and contacts where two edges cross.

## References

- Baran, M. (1988). Siciak's extremal function of convex sets in $\mathbb{C}^N$. *Ann. Polon. Math.* 48, 275–280.
- Lenoir, M. (2006). Influence coefficients for variational integral equations. *C. R. Math. Acad. Sci. Paris* 343,
  561–564.
- Lenoir, M. and Salles, N. (2012). Evaluation of 3-D singular and nearly singular integrals in Galerkin BEM for thin
  layers. *SIAM J. Sci. Comput.* 34, A3057–A3078.
- Xiao, H. and Gimbutas, Z. (2010). A numerical algorithm for the construction of efficient quadrature rules in two and
  higher dimensions. *Comput. Math. Appl.* 59, 663–676.
