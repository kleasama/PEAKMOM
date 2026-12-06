# PEAKMOM research notes

(n.k), §n.k, Table n.k: this file. (3.k), §3.k, Algorithm 3.k: manual (`docs/peakmom.tex`).

## Proposals

| rank | proposal | note | effect | risk | state |
|---|---|---|---|---|---|
| 1 | far ladders below $r = 1$: guard rung, edge-rate credit | 1 | far silent failures removed | none | in master (B14) |
| 2 | far pairs from $r = 1$: two-term start, span credit | 1, 8 | sphere fill −4.8 % / −37 % at tol $10^{-3}$ / $10^{-6}$ | thin pairs keep old start | in master (B14) |
| 3 | leaner far pair (L1–L6) | 8 | sphere fill −22 % / −11 % at tol $10^{-3}$ / $10^{-6}$ | blocks move ≤ $1.2\cdot10^{-4}$ tol | hand-off |
| 4 | exact distance only where it moves the start (C1) | 8 | fill −3.1 % / −0.4 % | none: bitwise | hand-off |
| 5 | near pairs with $D \le 16$ to far route (C2) | 8 | near set at $10^{-3}$ in 0.80 of time | ≤ 0.40 tol on 1476 cases | hand-off |
| 6 | touching ladders at loose tol (B20); self-pair tie (T2) | 2 | 44 of 150 status-0-above-tol removed at $10^{-3}$; self pair −31 % to −55 % | order 4 first: +8.1 % sphere fill | B20 open; T2 in master |
| 7 | snapping floor, shallow piercing (X2) | 9 | 27 silent runs → status 5 | none | hand-off |
| 8 | near remainder once per pair (H1) | 2, 9 | `instr.py` near remainder 4.0 → 0.41 M | $k\,d_{\max} \le 7.5$ | hand-off |
| 9 | near pairs by homogeneity (H2–H4) | 2 | 3.0–18.2× fewer instructions parallel, 1.3–8.9 tilted | `est` ≥ 1.16× error, no bound | hand-off |
| 10 | piercing pairs by homogeneity (X1) | 9 | 22–10,650× fewer instructions, 51 pairs, $10^{-6}$ | $p = 1$, $k\,d_{\max} \le 7.5$ | hand-off |
| 11 | contacts by homogeneity (X3; B27, B29) | 10 | corpus within tol or status 5 by floor; 35–1849× fewer on folded contacts | $p = 1$, $k\,d_{\max} \le 7.5$ | hand-off |
| 12 | touching strips: $v$-moments before the strip | — | `kernel_strip` 75 % of vertex pair | 512 bit slower in 1.2 | open |
| 13 | far pairs on one rule, (N3.1)–(N3.2) (O1–O3) | 3 | far −20 % to −30 %, fill −13 %; point pairs 0.64–0.82 | $S = 20$, 1.4× largest ratio seen | hand-off |
| 14 | near pairs above $k\,d \approx 30$ (H5) | 5 | status 0 at $k\,d_m$ 24, 48 to $10^{-10}$; at 24, $10^{-8}$: 190 M against 405 M | $A$ only; 1.2–2.8× master at 48 | hand-off |
| 15 | $e^{ikR}$ in far strips: range reduction, recurrences, 512 bit | 4 | strips 42 % / 70 % of far pair at $10^{-3}$ / $10^{-6}$ | 512 bit slower here | open |
| 16 | triangle tables once per distinct triangle | 4 | 7 % of far pair at $10^{-3}$ | none: bitwise | open |
| 17 | far rule of a thin triangle along its long axis | 1 | needles converge in plateaus | new rule family | open |
| 18 | touching needles at a short edge, long edges collinear | 2 | 6 cases above tol at $10^{-2}$, up to 4.8 tol | algebraic rate | open |
| 19 | 60-point degree-17 rule (Xiao and Gimbutas 2010) | — | −3.3 % of a rung on rule 17 | results move within tol | open |
| 20 | far pairs past model degree on far route (F1–F3; B16) | 7 | 324 cases: status 5 error > 10 `est` 148 → 0 (up to $2.7\cdot10^{73}$), status 0 53 → 168 | none seen; `instr.py` bitwise | hand-off |

## Note 1. Far ladder: the rate of a triangle

**1.1 Question.** 1.2.0 far pairs at status 0 above 10 tol on a first rung: 6 of 3240 adversarial pairs ($r$ 0.26–1.2,
up to 35 tol), 21 `check_far` cases (up to 40 tol).

**1.2 Result.** A degree-$d$ rule on $T$ errs as $e^{-\sigma_T(d + 1 - p)}$; $\sigma_T(y)$ is the least, over the
complex singular set of $1/|x - y|$, of (Baran 1988)

$$ V_T(z) = \operatorname{acosh}\Big(\sum_{j=1}^{3} |\lambda_j(z)|\Big), \qquad z \in \mathbb{C}^2, \tag{1.1} $$

$\lambda_j$ barycentric coordinates. Edge bound, equal to three digits side-on to the longest edge's middle at $r\,d_m$
($r$ 0.25–4):

$$ \sigma_T(y) \le \operatorname{acosh}\frac{|y - P| + |y - Q|}{|P - Q|} = \operatorname{asinh}(2r). \tag{1.2} $$

**1.3 Hand-off.** Shipped as B14 (§3.8, Algorithm 3.3).

## Note 2. Near pairs by homogeneity; touching ladders at loose tol

**2.1 Question.** $T = (0,0,0), (d,0,0), (0,d,0)$ against $T + (0.3, 0.2, g)\,d$ ($d = 0.1$, $k = 2\pi$): outer
points 424 → 2,880 at tol $10^{-3}$, 1,403 → 9,752 at $10^{-6}$ as $g$ falls 0.1 → 0.001. Remainder: 41 % of the
`instr.py` near pair ($k\,d$ 2.4, $10^{-6}$), 94 % at $k\,d$ 24, $10^{-8}$.

**2.2 Reduction.** $\Pi \ni T$, $\Pi' \ni T'$ meet in $\ell$, $c \in \ell$; $f$ homogeneous of degree $\mu$ about
$(c, c)$ ($R^q$: $\mu = q$; $wR^q$, $w = (x - y)\cdot n'$: $\mu = q + 1$). Lenoir (2006), Lenoir and Salles (2012):

$$ (4 + \mu)\int_T\!\!\int_{T'} f = \sum_{e \subset \partial T} h_e \int_e\!\int_{T'} f + \sum_{e' \subset \partial
 T'} h_{e'} \int_T\!\int_{e'} f, \qquad h_e = (x_e - c)\cdot\nu_e, \tag{2.1} $$

$\nu_e$ outward in-plane normal, $x_e \in e$. $B[f]$ the right-hand side, $s_i = N_i(c)$,
$t_j = N'_j(c)$, $F_{ij} = B[N_i N'_j f]$, $\Omega = \sum_{ij} F_{ij}$, $\Psi_j = \sum_i F_{ij} - t_j\Omega$,
$\Psi'_i = \sum_j F_{ij} - s_i\Omega$; $p = 1$:

$$ \int_T\!\!\int_{T'} N_i N'_j f = \frac{s_i t_j \Omega}{4 + \mu} + \frac{s_i \Psi_j + \Psi'_i t_j}{5 + \mu} +
 \frac{F_{ij} - s_i t_j \Omega - s_i \Psi_j - \Psi'_i t_j}{6 + \mu}. \tag{2.2} $$

Inner integrals: `pm_static_eval` potentials; $C$ at the edges of $T'$ through $n' = (n\cdot n')\,n + n'_\parallel$
and $(x - y)\cdot n'_\parallel\,R^q = n'_\parallel\cdot\nabla_x R^{q+2}/(q + 2)$. Edge rules: sinh-graded Gauss
panels, at most 2.3 in sinh length; points grow as $n\ln(1/g)$. Weights cancel when $c$ is far from a triangle:

$$ \kappa(c) = \max_{\tau \in \{T, T'\}} \frac{1}{2|\tau|}\sum_{e \subset \partial\tau} |h_e|\,|e| \ \ge 1,
 \tag{2.3} $$

equality for $c \in \tau$. Tilted: $c$ = point of $\ell$ nearest the midpoint of the closest points.

Parallel planes at distance $g$, $\rho = |\hat y - \hat x|$, $R = (\rho^2 + g^2)^{1/2}$, $W$ of degree $m$:

$$ \int_T\!\!\int_{T'} W R^p = \sum_{e \subset \partial T} h_e \int_e\!\int_{T'} W K_{p,m}(\rho) + \sum_{e' \subset
 \partial T'} h_{e'} \int_T\!\int_{e'} W K_{p,m}(\rho), \qquad K_{p,m}(\rho) = \int_0^1 t^{3+m}\,(t^2\rho^2 +
 g^2)^{p/2}\,\mathrm dt. \tag{2.4} $$

$A$: $p = -1, 1, 3, 5$; $C$: $\mp g$ times lanes $p = -3, \dots, 5$. $N_i N'_j$ has degree 2 about the crossing of
their zero lines when the sine ≥ 1/2; else, with $a = \nabla N_i$, $\nabla N'_j = \lambda a +
\lambda_\perp a_\perp$, $o$ the mean of the six vertices, $u = a\cdot(\hat x - o)$, $v = a\cdot(\hat y - o)$,
$\alpha = N_i(o)$, $\beta = N'_j(o)$, $\gamma = -(\alpha + \beta/\lambda)/2$, $\delta = \alpha - \beta/\lambda$,

$$ N_i N'_j = \lambda_\perp N_i\, a_\perp\cdot(\hat y - o) + \lambda\,(u - \gamma)(v - \gamma) - \frac{\lambda
 \delta^2}{4} + \frac{\lambda\delta}{2}\, a\cdot(\hat y - \hat x), \tag{2.5} $$

last term by $\int_T\int_{T'} (\hat y - \hat x) R^p = -(p + 2)^{-1}\sum_{e \subset \partial T} \nu_e \int_e
P_{p+2}$, $P_q(\hat x) = \int_{T'} R^q$. Inner integrals, $d_{e'} = (\hat y_{e'} - \hat x)\cdot\nu_{e'}$:

$$ \int_{T'} F(\rho) = \sum_{e' \subset \partial T'} d_{e'} \int_{e'} \frac{Q(\rho)}{\rho^2}, \qquad \int_{T'} (\hat
 y - \hat x)\,F(\rho) = \sum_{e' \subset \partial T'} \nu_{e'} \int_{e'} Q(\rho), \qquad Q(\rho) = \int_0^\rho r
 F(r)\,\mathrm dr, \tag{2.6} $$

$$ Q_{p,m}(\rho) = \frac{1}{p + 2}\int_0^1 t^{1+m}\Big[(t^2\rho^2 + g^2)^{(p+2)/2} - g^{p+2}\Big]\,\mathrm dt,
 \tag{2.7} $$

closed-form edge integrals of $R, R^3, R^5, R^7, (R + g)^{-1}, (R + g)^{-2}, (R + g)^{-3}$, 1: within
$3.4\cdot10^{-13}$ of mpmath on 600 segments; 3.2 k instructions per edge point.

**2.3 Remainder and certificate.** Remainder $\chi_k(R) = R^{-1}\big(e^{ikR} - \sum_{m=0}^{3}(ikR)^{2m}/(2m)!\big)$
once per pair by a product rule on $T \times T'$, about 201 instructions per point pair. Rungs (3.18) on edge order:

$$ \text{est} = \max\big(3\,\delta,\ \varepsilon_r,\ \varepsilon\big), \tag{2.8} $$

$\varepsilon_r$ by (9.5), $\varepsilon$ the floor (3.12).

**2.4 Result.**

Table 2.1. Parallel branch, $10^6$ instructions: today → branch, ratio.

| pairs | distance/$d$ | tol $10^{-3}$ | ratio | tol $10^{-6}$ | ratio |
|---|---|---|---|---|---|
| §2.1 | 0.1, 0.01, 0.001 | 4.0, 8.7, 15.5 → 0.52, 1.38, 1.80 | 7.7, 6.3, 8.6 | 9.6, 27.0, 52.3 → 0.99, 1.40, 1.82 | 9.7, 19.3, 28.8 |
| 19 | $10^{-4}$–$10^{-3}$ | 21.3 → 2.09 | 10.4 (7.0–25.3) | 39.5 → 2.32 | 18.2 (9.3–39.0) |
| 19 | $10^{-3}$–$10^{-2}$ | 9.63 → 1.59 | 7.5 (2.1–12.7) | 21.4 → 1.86 | 12.8 (6.6–25.0) |
| 11 | 0.01–0.05 | 5.91 → 1.01 | 5.9 (2.8–16.6) | 11.5 → 1.28 | 9.0 (5.0–18.1) |
| 25 | 0.05–0.2 | 1.69 → 0.55 | 3.0 (1.0–5.2) | 4.68 → 0.87 | 5.2 (1.7–12.7) |

Parallel: status 0 within 0.075 tol, $3\delta$ ≥ 1.16× error. Tilted, 173 of 320 with $\kappa(c) \le 4$: (2.8)
≥ 1.18× error; tol $10^{-3}$ met, $10^{-6}$ within order 8 on 161; 1/4.4–1/8.9 of today's instructions below
$10^{-3}\,d$, 1/1.3–1/2.6 from $0.05\,d$. Remainder by (9.5), `instr.py` near pair: degree 14, 0.41 M.

**2.5 Touching ladders at loose tol.** Start at order 3 for tol $\ge 3.55\cdot10^{-4}$ (3.18). 270 random touching
pairs (`touch-over-1e-3.json`; $k\,d$ 0.6, 2.4, 6; $p = 1$): orders 3 and 4 agree by accident at $10^{-3}$; 44 of 150
at status 0 above tol, up to 21.2 tol. Order 4 first (T1) removes them; B20 supersedes T1. Bow-tie of `stress.py ladder`
converges algebraically in $B$, $D$: 6 cases above tol at $10^{-2}$, 12 under T1 (proposal 18). Right isosceles self
pair: exact tie at `near_ratio` = 0.5; graded branch 118–120 k instructions at tol $10^{-3}$–$10^{-8}$ against
171–267 k.

**2.6 Tried and dropped.**

| tried | result |
|---|---|
| outer rule on $T$ split along projected edges of $T'$ | 666 points against 1,032 at $n = 3$, but 2.6–26× error in $A$ |
| numerical inner integrals in (2.4) | 25–76 inner points per edge point |
| $\kappa(c) > 4$: reduction along rays | 5.4× and 3.8× points; $A$ errors up to $3\cdot10^{-5}$, $5\cdot10^{-4}$ at $n = 8$ |
| $c \in \ell$ of least $\kappa(c)$ | $\kappa(c) \le 4$ for 144 and 117 of 160 (against 104, 69); (2.8) below error once in 320 ($3\delta = 6.6\cdot10^{-6}$, error $1.1\cdot10^{-5}$); open |

**2.7 Hand-off.** `pm_near_tri`, $A$ and $C$.

| step | change | needs |
|---|---|---|
| H1 | $\chi_k$ once per pair by product rules, (9.5); replaces `remainder_check` for $k\,d_{\max} \le 7.5$ | — |
| H2 | parallel branch: (2.4)–(2.7), weights (2.5), edge rules §2.2 | H1, H4 |
| H3 | tilted branch: (2.1)–(2.2) about $c$ of §2.2 | H1, H4 |
| H4 | $p = 1$, `fixed_order` = 0, no thin triangle: H2 when heights within tol $g/10$ of mean $g$, else H3 when $\kappa(c) \le 4$; `est` (2.8) | — |
| T2 | `near_ratio` $= 0.5 + 10^{-12}$ in `pm_touch` | — |

## Note 3. Far pairs on one rule: an a-priori estimate for the lower rung

(N3.k): this note.

**3.1 Question.** Algorithm 3.3 uses two rules per far pair (three below $r = 1$); the lower rung is 24 % of a far
pair ($k\,d$ 2.4, tol $10^{-6}$). Can an a-priori bound certify one rule?

**3.2 Result.** Not (3.16): with centroids along a normal the phase is quadratic, $k|\xi_\perp|^2/2R_0$;
$e^{i\beta t^2} = e^{i\beta/2}e^{i(\beta/2)T_2(t)}$ has Chebyshev coefficients $2|J_j(\beta/2)| \approx
2(\beta/4)^j/j!$ at degree $2j$. With that term,

$$ \hat\varepsilon_d = 0.1\Big[q^n + \frac{(\Phi/4)^n}{n!} + \frac{(\beta/4)^j}{j!}\Big],\qquad
 n = d + 1 - p,\ j = \lfloor n/2\rfloor,\ \beta = \frac{|k|\max(\rho_T, \rho_{T'})^2}{2R_0}, \tag{N3.1} $$

$q$, $\Phi$ as (3.16), $\rho$ radii (4.1), $R_0$ centroid distance. One rule:

$$ d^* = \min\{d \ge 2p + 2 : S\,\hat\varepsilon_d \le \text{tol}\},\qquad \text{est} = \max\big(S\,\hat\varepsilon_{d^*},\
 3\cdot10^{-14},\ \varepsilon_\kappa\big), \tag{N3.2} $$

Algorithm 3.3 where no rule to 40 qualifies.

Populations: 902 pairs, 9,612 cases, 57,672 runs, tol $10^{-3}$–$10^{-12}$: fills (icosphere, 40 × 40 plate; $k\,d$
0.3–7.2; $p$ 1–3), random (150 pairs, gaps 0.26–8 $d$), adversarial (four edge-facing and copy-above families, gaps
$0.26\cdot8^{j/12}$, $j = 0, \dots, 12$).

Table 3.1. Error over $\hat\varepsilon_d$, 64,259 rules; (N3.2) at $S = 20$.

| bound | largest error/$\hat\varepsilon_d$ | 99.9 % | median | status 0 above tol | error/`est` |
|---|---|---|---|---|---|
| (3.16), two terms | 6,227 (copy above), 3,862 (sphere, $r_s$ 8–16) | 57 | 0.27 | 31 | 152 |
| (N3.1) | 14.7 (random cap, rule 8) | 5.8 | 0.21 | 0 | 0.73 |

$S$ = 10, 15, 20, 30: 1 (1.05 tol), 0, 0, 0 runs at status 0 above tol. `est`/error at $S = 20$: median 78, 1 % below
6.0; master 28 and 1.16.

Table 3.2. Point pairs under (N3.2) over master: from `far_guard` / from $r = 0.25$.

| set | $10^{-3}$ | $10^{-4}$ | $10^{-6}$ | $10^{-8}$ | $10^{-10}$ | $10^{-12}$ |
|---|---|---|---|---|---|---|
| fills | 0.82 / 0.81 | 0.76 / 0.75 | 0.74 / 0.72 | 0.68 / 0.67 | 0.67 / 0.66 | 0.64 / 0.63 |
| random | 0.97 / 0.72 | 0.94 / 0.72 | 0.95 / 0.73 | 0.93 / 0.81 | 0.93 / 0.83 | 0.93 / 0.80 |
| adversarial | 1.00 / 0.68 | 0.98 / 0.68 | 0.99 / 0.71 | 0.98 / 0.79 | 0.98 / 0.86 | 0.98 / 0.86 |

Table 3.3. `instr.py`, prototype at $S = 20$.

| from | far, $k\,d$ 2.4, $10^{-6}$ | 2.4, $10^{-8}$ | 24, $10^{-8}$ | fill | other classes |
|---|---|---|---|---|---|
| `far_guard` | −20.3 % | −24.0 % | −29.7 % | −13.2 % | −0.08 % to 0 |
| $r = 0.25$ | −20.3 % | −24.0 % | −29.7 % | −17.9 % | piercing +0.56 %, +1.21 % at $k\,d$ 2.4 |

**3.3 Hand-off.** From `far_guard`.

| step | change |
|---|---|
| O1 | `pm_classify`: $d^*$, `est` of (N3.2), $S = 20$, below `thin_cond` |
| O2 | `far_block`: rule $d^*$ once |
| O3 | one-rule flag in `pm_pair`, `pm_far_pair`; batch by degree and flag |

## Note 5. Near pairs above $k\,d \approx 30$: a shorter subtraction and the remainder once per pair

**5.1 Question.** Near route: static lanes to $(ikR)^6/6!$, remainder on $T'$ to degree 40 at every outer point
(§3.7). `instr.py` near pair: $T = (0,0,0), (d,0,0), (0.3d,0.8d,0)$, $T' = T + (0.1, 0.05, 0.1)\,d$, $d = 1.2$.

Table 5.1. Master, $A$ against `reference.py`; instructions ($\mathcal L$, $n\mathcal K$).

| $k\,d_m$ | tol | status | `est` | error | instructions |
|---|---|---|---|---|---|
| 24 | $10^{-6}$ | 0 | $4.0\cdot10^{-7}$ | $3.0\cdot10^{-8}$ | 105 M |
| | $10^{-8}$ | 0 | $3.4\cdot10^{-9}$ | $4.7\cdot10^{-11}$ | 405 M |
| | $10^{-10}$, $10^{-12}$ | 5 | $1.3\cdot10^{-9}$ | $7.2$, $4.8\cdot10^{-12}$ | |
| 48 | $10^{-6}$, $10^{-8}$ | 5 | $6.4\cdot10^{-5}$ | $2.1\cdot10^{-8}$, $8.3\cdot10^{-10}$ | 275 M, 571 M |
| | $10^{-10}$, $10^{-12}$ | 5 | $6.4\cdot10^{-5}$ | $8\cdot10^{-10}$ | |

**5.2 Cause.** The remainder $\chi_Q(R) = R^{-1}\big(e^{ikR} - \sum_{q \le Q}(ikR)^{2q}/(2q)!\big)$, $Q = 3$ today, keeps
the subtracted size; rounding and floor (3.12) grow as $\sigma_Q(|k|\,d_m)$, $\sigma_Q(x) =
\sum_{q \le Q} x^{2q}/(2q)!$. $10^{-15}\sigma_Q$: $2.8\cdot10^{-10}$, $1.4\cdot10^{-11}$, $2.9\cdot10^{-13}$ at
$k\,d$ 24 for $Q$ = 3, 2, 1; $1.7\cdot10^{-8}$, $2.2\cdot10^{-10}$, $1.2\cdot10^{-12}$ at 48. Remainder check (40 against
34) at $k\,d$ 48 reports $6.4\cdot10^{-5}$; true error $10^{-8}$.

**5.3 Result.** $\int_T N_i\int_{T'}\chi_Q N_j$ once per pair: $n \times n$ collapsed Gauss products (degree
$2n - 1$) on $4^L$ pieces; reference $L = 3$, $n = 12$.

Table 5.2. Remainder error over $\sum|A|$ by $L$, $n$ (point pairs).

| $k\,d_m$, $Q$ | reference | $L$ 0, $n$ 12 ($2.1\cdot10^4$) | 1, 10 ($1.6\cdot10^5$) | 1, 12 ($3.3\cdot10^5$) | 1, 16 ($1.0\cdot10^6$) | 2, 8 ($1.0\cdot10^6$) | 2, 10 ($2.6\cdot10^6$) | 2, 12 ($5.3\cdot10^6$) |
|---|---|---|---|---|---|---|---|---|
| 24, 3 | $4.3\cdot10^{-12}$ | $1.6\cdot10^{-5}$ | $2.0\cdot10^{-8}$ | $2.7\cdot10^{-10}$ | $7.1\cdot10^{-12}$ | $9.4\cdot10^{-12}$ | $4.0\cdot10^{-12}$ | $2.3\cdot10^{-12}$ |
| 24, 2 | $6.4\cdot10^{-13}$ | $6.3\cdot10^{-5}$ | $1.8\cdot10^{-7}$ | $2.9\cdot10^{-9}$ | $5.0\cdot10^{-11}$ | $6.6\cdot10^{-11}$ | $2.1\cdot10^{-12}$ | $5.5\cdot10^{-13}$ |
| 24, 1 | $6.2\cdot10^{-14}$ | $2.3\cdot10^{-4}$ | $1.3\cdot10^{-6}$ | $2.9\cdot10^{-8}$ | $6.0\cdot10^{-10}$ | $5.7\cdot10^{-10}$ | $2.4\cdot10^{-11}$ | $4.4\cdot10^{-14}$ |
| 48, 3 | $5.0\cdot10^{-10}$ | $6.0\cdot10^{-2}$ | $1.8\cdot10^{-5}$ | $2.0\cdot10^{-7}$ | $2.3\cdot10^{-9}$ | $1.4\cdot10^{-8}$ | $4.1\cdot10^{-10}$ | $8.0\cdot10^{-10}$ |
| 48, 2 | $1.4\cdot10^{-11}$ | $6.6\cdot10^{-2}$ | $3.8\cdot10^{-5}$ | $5.3\cdot10^{-7}$ | $8.5\cdot10^{-9}$ | $2.1\cdot10^{-8}$ | $3.0\cdot10^{-10}$ | $2.0\cdot10^{-11}$ |
| 48, 1 | $5.5\cdot10^{-13}$ | $7.1\cdot10^{-2}$ | $7.5\cdot10^{-5}$ | $1.3\cdot10^{-6}$ | $2.7\cdot10^{-8}$ | $3.6\cdot10^{-8}$ | $1.0\cdot10^{-9}$ | $1.1\cdot10^{-12}$ |

Table 5.3. Cheapest certified scheme per tol: rungs $n \to n + 2$, $\varepsilon_r = 2\delta \le$ tol/5; largest $Q$
with $10^{-15}\sigma_Q(|k|\,d_m) \le$ tol/10; 201 instructions per point pair.

| $k\,d_m$ | tol | $Q$, $L$, $n$ | point pairs | instructions | error | master |
|---|---|---|---|---|---|---|
| 24 | $10^{-6}$ | 3, 1, 10 → 12 | $4.9\cdot10^5$ | 99 M | $2.7\cdot10^{-10}$ | 105 M, status 0 |
| | $10^{-8}$ | 3, 1, 12 → 14 | $9.5\cdot10^5$ | 190 M | $6.7\cdot10^{-11}$ | 405 M, status 0 |
| | $10^{-10}$ | 1, 2, 12 → 14 | $1.5\cdot10^7$ | 3.0 G | $2.0\cdot10^{-13}$ | status 5 |
| 48 | $10^{-6}$ | 3, 1, 14 → 16 | $1.7\cdot10^6$ | 334 M | $2.3\cdot10^{-9}$ | 275 M, status 5 |
| | $10^{-8}$ | 2, 2, 10 → 12 | $7.9\cdot10^6$ | 1.6 G | $2.0\cdot10^{-11}$ | 571 M, status 5 |
| | $10^{-10}$ | 1, 2, 12 → 14 | $1.5\cdot10^7$ | 3.0 G | $1.6\cdot10^{-12}$ | status 5 |

Above $k\,d_m \approx 30$ the floor sets the reachable tol. Gain: capability, not cost.

**5.4 Hand-off.** H5: H1 above $k\,d_{\max} = 7.5$, $p = 1$; $L = \max(0, \lceil\log_2(|k|\,d_m/16)\rceil)$; from
$n = 8$; $Q$ and floor as Table 5.3; `est` (2.8). Untried: $C$, gaps below $0.1\,d$, orbit rules.

## Note 7. Far pairs past the model's degree: strong loss and large $k\,d$ (B16)

**7.1 Question.** A pair at $r \ge$ `far_ratio` with $D$ (3.14) above 40 goes near. Pair: $T$ = `vt`, $T' = T + (3,
0.4, 0.7)$, $d_m = 1.22$, $r = 1.68$ (also 1.33, 2.32), $p = 1$.

Table 7.1. Master, error $A$ / $B$ / $C$ / $D$.

| $k$ | tol | $D$ | status | `est` | error | fixed order 40 |
|---|---|---|---|---|---|---|
| $2 + 30i$ | $10^{-8}$, $10^{-10}$ | 36, 39 | 0 | $3\cdot10^{-14}$ | $\le 8.5\cdot10^{-15}$ | $8.5\cdot10^{-15}$ |
| | $10^{-12}$ | 42 | 5 | 1.31 | $3.1\cdot10^{25}$ / $2.6\cdot10^{24}$ / $2.4\cdot10^{26}$ / $3.5\cdot10^{24}$ | |
| $2 + 40i$ | $10^{-8}$–$10^{-12}$ | 43–50 | 5 | 1.39–1.54 | $3.0\cdot10^{35}$ / $2.8\cdot10^{34}$ / $3.2\cdot10^{36}$ / $4.0\cdot10^{34}$ | $1.4\cdot10^{-14}$ |
| $k\,d_m = 60$, $r = 1.33$ | $10^{-6}$–$10^{-10}$ | 46–53 | 5 | 0.036–0.14 | 0.11 / 0.012 / 1.66 / 0.0076 | $1.1\cdot10^{-5}$ |
| $k\,d_m = 60$, $r = 2.32$ | | | 5 | 0.38–0.59 | 3.75 / 0.51 / 85.8 / 0.22 | $2.8\cdot10^{-5}$ |

**7.2 Cause.** Near route: lanes $(ik)^{2q}\int_{T'} R^{2q-1}N_j/(2q)!$, $q \le 3$, plus a degree-$D_r$ remainder
rule. Under loss they cancel and keep their error:

$$ \frac{|\Delta A|}{|A|} \approx (u + \eta)\,\sigma(|k|\,R_{\max})\,e^{\operatorname{Im}k\,R_{\min}},\qquad
 \sigma(x) = \sum_{q=0}^{3}\frac{x^{2q}}{(2q)!}, \tag{7.1} $$

$u = 2^{-53}$, $\eta \approx 10^{-11}$ ($u$ alone: $2.8\cdot10^{20}$, $1.2\cdot10^{30}$ for $3.1\cdot10^{25}$,
$3.0\cdot10^{35}$). `est` saturates near 1; floor $10^{-15}(|k|\,d_m)^6/720 = 3.4\cdot10^{-9}$. At $k\,d_{\max} = 180$
degree 40 does not resolve $e^{ikR}$. Far rules subtract nothing: degree 40 errs by $10^{-14}$ under loss, $10^{-5}$ at
$k\,d_m = 60$; under loss faster than (3.14) (Table 7.3).

**7.3 Result.** Prototype: far at any $D$ from `far_ratio`, rule $\min(D, 40)$ to 40. Table 7.1 pairs: status 0
within $1.4\cdot10^{-14}$ under loss; at $k\,d_m = 60$ status 5, `est` $1.9$–$3.5\cdot10^{-4}$, errors
$1.0$–$2.8\cdot10^{-5}$. Reference: $4^L$ pieces, $n^2$-point products ($L = 3$, $n = 10$ where $|k|\,d > 40$ or
$\operatorname{Im}k\,d > 30$, else $L = 2$, $n = 12$; within $9\cdot10^{-15}$ of $L = 3$, $n = 13$).

Table 7.2. 13 random far pairs, gaps 0.26–4 $d$, $p$ 1, 3, tol $10^{-6}$–$10^{-12}$: 324 of 468 cases change. Master:
status 0, status 5 with error > 10 `est`, largest error. Prototype: status 0, largest error/`est`, largest error.

| $k\,d$ | cases | master | prototype |
|---|---|---|---|
| $2 + 30i$ | 12 | 6, 2, 130 | 6, 0.19, $3.6\cdot10^{-8}$ |
| $2 + 60i$ | 78 | 0, 78, $8.3\cdot10^{73}$ | 58, 0.35, $1.2\cdot10^{-7}$ |
| $30 + 30i$ | 78 | 26, 48, $4.3\cdot10^{35}$ | 63, 0.36, $3.3\cdot10^{-8}$ |
| 45 | 78 | 21, 5, 9.1 | 32, 1.93, $7.2\cdot10^{-7}$ |
| 60 | 78 | 0, 15, 220 | 9, 0.17, $4.6\cdot10^{-3}$ |

`stress.py`: status 5 157 → 145 of 540, 36 → 23 of 99.

Table 7.3. Table 7.1 pair: start / least rule within tol.

| $k$ | tol $10^{-6}$ | $10^{-9}$ | $10^{-12}$ |
|---|---|---|---|
| $2 + 3i$ | 10 / 10 | 14 / 12 | 17 / 17 |
| $2 + 10i$ | 17 / 14 | 22 / 18 | 26 / 22 |
| $2 + 20i$ | 26 / 18 | 30 / 24 | 34 / 26 |
| $2 + 30i$ | 34 / 22 | 38 / 26 | 40 / 32 |
| $2 + 40i$ | 40 / 24 | 40 / 32 | 40 / 36 |

Decay credit in (3.14): saves only where $\operatorname{Im}k\,R_{\min} \gtrsim 20$; not proposed.

**7.4 Hand-off.**

| step | change |
|---|---|
| F1 | `pm_classify`: far when $r \ge$ `far_ratio`, any $D$ |
| F2 | `edge_start`: near only when $r <$ `far_ratio` |
| F3 | `fixed_order` $= -1$, $D > 40$: `est` $= \text{tol}\,e^{s(D - 40)}$, $s$ rate (3.13); Table 7.1 pairs: `est` $1.9\cdot10^{-11}$–$6.4\cdot10^{-7}$ under loss, $3.0$–$4.7\cdot10^{-4}$ at $k\,d_m = 60$; master 1.6 to $5\cdot10^{36}$ off at `est` 0.05–0.26 |

## Note 8. Low tolerance: the far pair's fixed cost, the start and the near route

**8.1 Question.** Icosphere, 1280 triangles, $ka = 4.8$, $\mathcal L$, one thread: 810,910 far, 8,930 touching pairs;
fill 311 and 658 ns per entry at tol $10^{-3}$, $10^{-6}$, 82 % in far pairs. Where does far-pair cost go?

**8.2 Result.** At tol $10^{-3}$, 9.0 k of master's 14.5 k instructions per far pair lie outside the strip products.

Table 8.1. Thousands of instructions per far pair: master and scratch (L1–L6, Note 1 A, B).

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

RWG $f_m = w_m(x - v_m)$, $f'_n = w'_n(y - v'_n)$; $\tilde v_i = v_i - c_T$, $\tilde v'_j = v'_j - c_{T'}$;
$G_{ij} = \tilde v_i\cdot\tilde v'_j$:

$$ z_{mn} = -ik\, w_m w'_n \Big(P - T_n - U_m + G_{mn} S - \frac{4\,\delta}{k^2}\, S\Big), \qquad S = \sum_{ij}
 A_{ij},\ P = \sum_{ij} A_{ij} G_{ij},\ T_n = \sum_{ij} A_{ij} G_{in},\ U_m = \sum_{ij} A_{ij} G_{mj}, \tag{8.1} $$

$\delta = 1$ when both families have $\nabla\cdot f = 2w$, else 0. $D$ (3.14) and start (3.16) do not rise with $r$:

$$ r_s \le r \le r_c = |c_T - c_{T'}|/d_m, \tag{8.2} $$

so `tri_dist` cannot move the start when it is equal at $r_s$ and $r_c$ (113,610 of 135,000 far pairs with $r_s < 4$,
tol $10^{-3}$); with C1: 214 and 417 ns per entry, 0.69 and 0.63 of master. C2, near pairs ($r < 0.25$) far when
$D \le 16$ (1476 cases): within 0.40 tol at $10^{-3}$; $D \le 20$: 1.67 tol; $D \le 24$, $10^{-6}$: 0.81 tol. Near
route on that set: 11 pairs at $k\,d$ 7.2 at status 0 above tol, up to 13.6 tol in $D$ (`near-edge-over.json`).

**8.3 Hand-off.**

Table 8.2. Sphere fill instructions ($10^9$), tol $10^{-3}$, master 14.41, cumulative.

| step | change | effect |
|---|---|---|
| L1 | `compose_l`: real and imaginary arrays | 14.03 (−2.6 %) |
| L2 | `far_core3/6/10`: real sums, one complex update per moment | 13.44 (−4.1 %) |
| L3 | `tile_s` = 16; finiteness per batch; `snap_pair` only at $r_s \le$ snap | 12.99 (−3.3 %) |
| L4 | `pm_eik` far strips: series to $u^7/u^8$, $u^{11}/u^{10}$, $u^{13}/u^{14}$ from tol $3.2\cdot10^{-4}$, $1.2\cdot10^{-7}$, $2\cdot10^{-11}$ | 12.61 (−2.9 %) |
| L5 | $\mathcal L$ of two RWG families by (8.1) | 11.43 (−9.4 %) |
| L6 | point loop only for $C$, $G$; contiguous rows | 11.24 (−1.7 %); L1–L6 −11.3 % at tol $10^{-6}$ |
| S | shipped in B14 | — |
| C1 | $r_s \ge \max(1, \text{far\_ratio})$, `fixed_order` = 0, $D(r_s) \le 40$: skip `tri_dist` when start equal at $r_s$, $r_c$ (8.2) | scratch fill −3.1 % (−0.4 % at tol $10^{-6}$) |
| C2 | `pm_classify`: far when $r \ge$ far_ratio or $D \le 16$, and $D \le 40$ | near set at tol $10^{-3}$ in 0.80 of its time |

## Note 9. Piercing pairs by homogeneity about their common segment

**9.1 Question.** 51 piercing pairs (hexagram, copy, moved copy; $\theta$ 1 to $3\cdot10^{-10}$), 138 master runs:
32 status 0 within tol, 89 status 5 (24 with `est` below error, by up to $10^8$), 17 status 0 with $C$ off by
0.88–2.5 $|C|$; up to 35 s and 46 G instructions per pair.

**9.2 Cause.** Snapping moves a vertex into the plane; the piercing segment $S = T \cap T'$ is lost. Moving $\Pi'$ by
$\Delta h$ moves $S$ (length $\ell_\times$) by $\Delta h/\sin\theta$, $\sin\theta = |n \times n'|$:

$$ \sum_{ij}|\Delta C_{ij}| \approx \frac{|\Delta h|\,\ell_\times}{\sin\theta}, \tag{9.1} $$

at $\Delta h$ = snap $d_m$: 1.4–5.6 $\sigma_C$, $\sigma_C = \max\big(\sum_{ij}|C_{ij}|,\
10^{-3}\sum_{ij}|A_{ij}|/d_m\big)$, on the 27 silent runs; ≥ 0.96 of their errors.

**9.3 Reduction.** $c$ = midpoint of $S$: every $h_e \ge 0$, $\kappa(c) = 1$; (2.1)–(2.2) on the six edges:

- edges of $T$: order-1 potentials of $T'$; $C$ lanes $q \ge -1$ are $h'(x)$ times those of $A$;
- edges of $T'$: weights of $C$ quadratic on $T$,

  $$ N_i(x)\,(x - c)\cdot n' = \sum_{k=1}^{6} N_i(x_k)\,(x_k - c)\cdot n'\; N^{(2)}_k(x), \tag{9.2} $$

  $x_k$ vertices and edge midpoints of $T$ (order 2: 6.98 k instructions per point, order 1: 3.05 k);
- $B$, $D$: edge integrals before weights $h_e$, plus remainders,

  $$ B^{(l)}_{ij} = \sum_{q} a_{q+1}\int_{e_l} N_i\!\int_{T'} N'_j R^q + \int_{e_l} N_i\!\int_{T'} N'_j\,\chi_k(R),
   \qquad a_n = \frac{(ik)^n}{4\pi\,n!}, \tag{9.3} $$

  $D$ likewise at the edges of $T'$;
- remainders once per pair, degree by (9.5).

(2.1) depends on $c$ only through its heights: the solve for $c$ moves $B[f]$ by $O(u)$, $u = 2^{-53}$.

**9.4 Result.** Every pair stops at rung 2 or 3 at tol $10^{-3}$–$10^{-10}$ within 0.045 tol; $3\delta$ ≥ 5.1×
error on all 599 rungs above $10^{-13}$.

Table 9.1. Instructions per pair, tol $10^{-6}$, $k$ 2.4; reduction priced.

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

`instr.py` piercing pair: 3.3 and 5.9 M against master's 373 and 562 M (tol $10^{-6}$, $10^{-8}$). Remainders kink
along $S$: a check on $T'$ alone leaves 16 of 36 copy runs at status 0 above tol. (9.5): $\varepsilon_r$ ≥ 1.95× error
on 144 cases; every tol met to $k\,d_{\max} = 7.5$. H1 under (9.5): 0 of 160 near runs above tol; 0.16–1.12× master's
remainder.

**9.5 Certificate.**

$$ \text{est} = \max\big(3\,\delta,\ \varepsilon_r,\ \varepsilon,\ \varepsilon_\times\big),\qquad \varepsilon_\times =
 \frac{u\,d_m\,\ell_\times}{\sin\theta\;\sigma_C}, \tag{9.4} $$

$\varepsilon_\times$ for $C$ only. $R_\nu$: remainders by degree-$\nu$ product rules:

$$ \varepsilon_r = 2\,\delta(R_{\nu+6}, R_\nu),\qquad \nu = \min(D_r + 6j,\ 34),\quad j = 0, 1, \ldots, \tag{9.5} $$

$D_r$ of (3.11), until $\varepsilon_r \le \text{tol}/5$ or $\nu = 34$; result keeps $R_{\nu+6}$.

**9.6 Hand-off.**

| step | change |
|---|---|
| X1 | piercing route ($p = 1$, `fixed_order` = 0, $k\,d_{\max} \le 7.5$): §9.3 unsnapped, `est` (9.4) |
| X2 | snapping floor: `est` ≥ $\varepsilon_\times$ with snap for $u$; 27 silent runs → status 5 ($\varepsilon_s$ 1.4–5.6) |
| H1 | of Note 2: degree and $\varepsilon_r$ by (9.5) |

## Note 10. Contacts at a vertex and folded common edges by homogeneity about the touching point

**10.1 Question.** 300 contacts (tilt $1.2\cdot10^{-7}$–0.085 rad, $k\,d$ 2.4, $p = 1$): master ends most vertex
contacts at status 5, up to 14.5 s; `est` below error on 39 judged calls at $10^{-8}$, by up to 122×, in $C$ (B27).

Table 10.1. Master, tol $10^{-8}$ / $10^{-12}$; seconds median (largest).

| contact | calls | status 5 | `est` below the error | error/`est` | seconds |
|---|---|---|---|---|---|
| common edge | 71 | 0 / 20 | 0 of 71 / 10 of 70 | — / 9.5 | 0.01 / 0.01 (0.05) |
| common vertex | 86 | 45 / 57 | 15 of 81 / 15 of 66 | 17 / 28 | 0.39 / 0.65 (3.0) |
| vertex on an edge | 79 | 53 / 60 | 10 of 79 / 13 of 74 | 122 / 8.9 | 0.88 / 1.17 (5.8) |
| vertex on the face | 64 | 55 / 59 | 14 of 64 / 15 of 56 | 41 / 4.1 | 1.15 / 1.70 (14.5) |

Failures follow the fold angle

$$ \varphi = \min_{u \in K,\ u' \in K'} \angle(u, u'), \tag{10.1} $$

$K$, $K'$ cones of $T$, $T'$ at touching point $c$; $\varphi = 0$ when they pierce. At $10^{-8}$: status 5 on 146 of 188
with $\varphi \le 0.03$ (errors up to $9.5\cdot10^{-2}$), 7 of 16 in $(0.03, 0.1]$, 0 of 25 above.

B29: $C$ stalls at the top rung (orders 32–64 equal), `est` 0.24 of error; with $T'$ in $z = 0$ master's $C$ moves by
$5\cdot10^{-13}$. Second edge: a contract miss (§3.13).

Table 10.2. Two common edges at status 0 above tol, $k\,d$ 2.4.

| tilt | tol $10^{-12}$ | tol $10^{-13}$, $10^{-14}$ | error at fixed orders 16 / 24 / 32–64 |
|---|---|---|---|
| $-1.451\cdot10^{-5}$ (B29) | status 0, `est` 0.92 tol, $C$ 3.87 tol | status 5, `est` 1.24 and $1.61\cdot10^{-12}$, $C$ $3.87\cdot10^{-12}$ | $2.0\cdot10^{-11}$ / $2.6\cdot10^{-12}$ / $3.87\cdot10^{-12}$ |
| 0.04607 | status 0, `est` 0.94 tol, $D$ 1.03 tol | status 0, error $2.4\cdot10^{-15}$ | $2.1$ / $2.5$ / $2.4\cdot10^{-15}$ |

**10.2 Reduction.** At the touching point $\kappa(c) = 1$, $h_e = 0$ on edges through $c$. Edges kept ($T$, $T'$):
common vertex 1, 1; common edge 2, 2; vertex on an edge 2, 1; vertex inside 3, 1. $B$, $D$ (9.3) on all six; `est`
(2.8). Vertex off the plane within snap: reduce about

$$ c^* = v + N^{\mathsf T}(NN^{\mathsf T})^{-1}(b - Nv), \qquad N = \begin{pmatrix} n^{\mathsf T} \\ n'^{\mathsf T}
 \end{pmatrix},\quad b = \begin{pmatrix} n\cdot x_1 \\ n'\cdot y_1 \end{pmatrix}, \tag{10.2} $$

$x_1$, $y_1$ vertices of $T$, $T'$.

**10.3 Result.**

Table 10.3. Route on the corpus, tol $10^{-8}$ / $10^{-12}$; instructions median (largest). No error exceeds `est`;
every status 5 is the floor (3.12) above tol.

| contact | status 0 | error/tol | instructions (M) |
|---|---|---|---|
| common vertex | 81 of 81 / 62 of 66 | 0.03 / 0.10 | 10.9 (41.6) / 34.0 (70.1) |
| vertex on an edge | 79 of 79 / 61 of 74 | 0.10 / 0.12 | 10.0 (25.7) / 26.8 (65.6) |
| vertex on the face | 64 of 64 / 50 of 56 | 0.17 / 0.27 | 6.0 (20.5) / 26.0 (102.9) |
| common edge | 71 of 71 / 70 of 70 | 0.01 / 0.06 | 17.2 (27.7) / 41.8 (74.1) |

Table 10.4. Route over master by $\varphi$, $k\,d$ 2.4: 97 random vertex contacts, corpus common edges.

| contact | $\varphi$ (rad) | pairs | route/master |
|---|---|---|---|
| common vertex | $\le 0.5$ | 15 | 0.0005–0.35 |
| | 0.5–2.0 | 24 | 0.18–1.6 |
| vertex on an edge | 0–2.0 | 29 | 0.0003–0.29 |
| vertex on the face | 0–2.0 | 29 | 0.0002–0.11 |
| common edge | $\le 10^{-3}$ | 45 | 0.079–0.49 |
| | $10^{-3}$–0.064 | 26 | 0.26–1.4 |

11 folded contacts ($\varphi \le 0.06$, tol $10^{-8}$): master 0.40–6.8 G, route 2.7–14.3 M, 35–1849× fewer.
`instr.py` contact pair ($\varphi = 1.18$): 0.30–0.80 of master; vertex pair ($\varphi = 1.98$, outside scope):
1.1–2.1×. Vertex $h\,d$ off plane ($h = 10^{-12}$, $10^{-10}$): 1.03–1.75× about $c^*$; about the vertex itself, error
up to $1.8\cdot10^{-5}$.

**10.4 Hand-off.**

X3. Contact route, §10.2. Scope: $p = 1$, `fixed_order` = 0, $k\,d_{\max} \le 7.5$; shared vertex at $\varphi \le
0.5$, common edge at $\varphi \le 10^{-3}$, or one vertex on the other triangle's edge or face. Before X1 where they
pierce. Fixes B27, B29, lifted overlap sharing a vertex. Untried: $p = 2, 3$; two crossing edges.

## References

- Baran, M. (1988). Siciak's extremal function of convex sets in $\mathbb{C}^N$. *Ann. Polon. Math.* 48, 275–280.
- Lenoir, M. (2006). Influence coefficients for variational integral equations. *C. R. Math. Acad. Sci. Paris* 343,
  561–564.
- Lenoir, M. and Salles, N. (2012). Evaluation of 3-D singular and nearly singular integrals in Galerkin BEM for thin
  layers. *SIAM J. Sci. Comput.* 34, A3057–A3078.
- Xiao, H. and Gimbutas, Z. (2010). A numerical algorithm for the construction of efficient quadrature rules in two and
  higher dimensions. *Comput. Math. Appl.* 59, 663–676.
