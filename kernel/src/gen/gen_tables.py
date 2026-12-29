"""Compile-time tables of the kernel: python gen_tables.py [out] (default ../pm_tables.f90).

| table | source |
|---|---|
| Gauss-Legendre on [0, 1], n = 1..64 | Newton in 40 digits (mpmath), rounded to nearest |
| triangle rules (Dunavant, orbit 18-40) | dun_*, orbit_* tables of tri_rules.f90 |
| collapsed Gauss rules, degrees 18-40 | Gauss-Legendre above |
| far weighted shapes (pm_far) | triangle rules, edge Gauss rules |
| touching tables (pm_touch) | Gauss-Legendre, Dunavant; Taylor terms in 40 digits; Lagrange basis exact |

Derived values use IEEE double arithmetic in a fixed order; CI checks the output equals the
committed file byte for byte.
"""
import os
import re
import sys
from fractions import Fraction

import mpmath as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
QUAD = os.path.join(HERE, 'tri_rules.f90')
GL_MAX = 64
SHAPES = os.path.join(HERE, '..', 'pm_shapes.f90')
PROD = range(18, 41)
FAR_NG = 21
PERM6 = [(1, 2, 3), (1, 3, 2), (2, 1, 3), (2, 3, 1), (3, 1, 2), (3, 2, 1)]
# far_ne: lambda 1-3 at the point x of edge l (opposite vertex l), as indices into (x, 1 - x, 0).
EBASE = [(2, 1, 0), (0, 2, 1), (1, 0, 2)]
# Touching cases (ka, kb); shared simplex dimension sdim = kb.
CASES = [(2, 0), (1, 1), (0, 2), (1, 0), (0, 1)]
MAX_LEG, MAX_LAG = 8, 7
N_TAY = 27


def taylor(nd, ga, gc):
    """ta(j, m) = sum_d ga(d, m) j!/((j-d)! (j+d+1)!) (series of l_d in (i kap)^j); tu = tc(j) - ta(j-1)."""
    mp.mp.dps = 40
    c = [[mp.factorial(j)/(mp.factorial(j - d)*mp.factorial(j + d + 1)) if d <= j else mp.mpf(0)
          for d in range(nd + 1)] for j in range(N_TAY + 1)]
    ta = [[float(sum(c[j][d]*mp.mpf(ga[d][m]) for d in range(nd + 1))) for m in range(MAX_LAG)]
          for j in range(N_TAY + 1)]
    tc = [[sum(c[j][d]*mp.mpf(gc[d][m]) for d in range(nd + 1)) for m in range(MAX_LAG)]
          for j in range(N_TAY + 1)]
    tu = [[float(tc[j][m] - (sum(c[j - 1][d]*mp.mpf(ga[d][m]) for d in range(nd + 1)) if j else 0))
           for m in range(MAX_LAG)] for j in range(N_TAY + 1)]
    return ta, tu


def lagrange(p):
    """10 x 10, column n(a, f) = a (a + 1)/2 + f: coefficients of v^(a'-f') w^f' (row n(a', f')) of the
    degree-p Lagrange polynomial at (v, w) = (a, f)/p, 0 <= f <= a <= p."""
    rows = {(a - f, f): a*(a + 1)//2 + f for a in range(4) for f in range(a + 1)}
    out = [[0.0]*10 for _ in range(10)]
    for a in range(p + 1):
        for f in range(a + 1):
            q = {(0, 0): Fraction(1)}
            # R_i(x) = prod_(s < i) (p x - s)/(s + 1) at x = 1 - v, v - w, w; x = x0 + xv v + xw w
            for i, (x0, xv, xw) in ((p - a, (1, -1, 0)), (a - f, (0, 1, -1)), (f, (0, 0, 1))):
                for s in range(i):
                    r = {}
                    for (e, g), c in q.items():
                        for k, t in (((e, g), p*x0 - s), ((e + 1, g), p*xv), ((e, g + 1), p*xw)):
                            r[k] = r.get(k, 0) + c*Fraction(t, s + 1)
                    q = r
            for k, c in q.items():
                out[a*(a + 1)//2 + f][rows[k]] = float(c)
    return out


def gauss(n):
    """x ascending, w on [0, 1], rounded from 40 digits."""
    mp.mp.dps = 40
    x, w = [], []
    for i in range(1, n + 1):
        t = mp.cos(mp.pi*(4*i - 1)/(4*n + 2))
        for _ in range(100):
            p0, p1 = mp.mpf(1), t
            for j in range(2, n + 1):
                p0, p1 = p1, ((2*j - 1)*t*p1 - (j - 1)*p0)/j
            d = n*(t*p1 - p0)/(t*t - 1)
            dt = p1/d
            t -= dt
            if abs(dt) < mp.mpf(10)**-38:
                break
        p0, p1 = mp.mpf(1), t
        for j in range(2, n + 1):
            p0, p1 = p1, ((2*j - 1)*t*p1 - (j - 1)*p0)/j
        d = n*(t*p1 - p0)/(t*t - 1)
        x.append((1 - t)/2)
        w.append(1/((1 - t*t)*d*d))
    order = sorted(range(n), key=lambda i: x[i])
    return [float(x[i]) for i in order], [float(w[i]) for i in order]


def ints(src, name):
    m = re.search(r'%s\(\d+\) = \[(.*?)\]' % name, src, re.S)
    return [int(v) for v in re.findall(r'-?\d+', m.group(1).replace('&', ''))]


def reals(src, name):
    m = re.search(r'%s\(3, \d+\) = reshape\(\[(.*?)\], &' % name, src, re.S)
    return [float(v.strip().replace('_dp', '')) for v in m.group(1).replace('&', '').split(',')]


def tri_rules(src):
    """pm_tri_b (n, 3), pm_tri_w of all rules: Dunavant, then orbit rules 18-40."""
    names = {k: float(v) for k, v in re.findall(r'(d\d_\w\d) = ([-\d.e]+)_dp', src)}
    m = re.search(r'dun_tab\(4, \d+\) = reshape\(\[(.*?)\], &', src, re.S)
    vals = [eval(v.strip().replace('_dp', ''), {}, names) for v in m.group(1).replace('&', '').split(',')]
    tab = [vals[i:i + 4] for i in range(0, len(vals), 4)]
    ot = sum((reals(src, f'orbit_t{c}') for c in (1, 2, 3)), [])
    om = ints(src, 'orbit_mult')
    for j, mo in enumerate(om):
        w, a, b = ot[3*j:3*j + 3]
        tab.append([w, (1.0 - a) - b if mo == 6 else a, a, b])
    b, w = [], []
    for (wt, a, bb, c), mo in zip(tab, ints(src, 'dun_mult') + om):
        for q in range(1, mo + 1):
            if mo == 1:
                b.append([1.0/3.0]*3)
            elif mo == 3:
                b.append([a if q == i else 0.5*(1.0 - a) for i in (1, 2, 3)])
            else:
                b.append([(a, bb, c)[PERM6[q - 1][i] - 1] for i in range(3)])
            w.append(wt)
    return b, w


def shape_rows(b, p):
    """f[c][a] (a = 0-3) of pm_shapes at t = p lambda_c, per point."""
    rows = []
    for lam in b:
        f = []
        for v in lam:
            t = p*v
            s = t*(t - 1)/2
            f.append((1.0, t, s, s*(t - 2)/3))
        rows.append(f)
    return rows


def touch(gl, rules, ka, kb, p, stat):
    """nl, nd, ga, gc (MAX_LEG + 1, MAX_LAG) and tensor points (bq, tp, wq, mp); rules[r]: points,
    weights of triangle rule r."""
    nl = p + 2 if stat else 2*p + 1
    tl, wl = gl[nl]
    ga = [[0.0]*MAX_LAG for _ in range(MAX_LEG + 1)]
    gc = [[0.0]*MAX_LAG for _ in range(MAX_LEG + 1)]
    if stat:
        nd = 0
        for m in range(nl):
            ga[0][m] = wl[m]*tl[m]**ka*(1 - tl[m])**kb
            if ka > 0:
                gc[0][m] = wl[m]*tl[m]**(ka - 1)*(1 - tl[m])**kb
    else:
        nd = ka + kb + nl - 1
        xg, wg = gl[nd + 1]
        for x, wt in zip(xg, wg):
            leg = [1.0, 2*x - 1]
            for j in range(1, nd):
                leg.append(((2*j + 1)*leg[1]*leg[j] - j*leg[j - 1])/(j + 1))
            for m in range(nl):
                lag = wt*(1 - x)**kb
                for j in range(nl):
                    if j != m:
                        lag = lag*(x - tl[j])/(tl[m] - tl[j])
                for j in range(nd + 1):
                    ga[j][m] = ga[j][m] + (2*j + 1)*lag*x**ka*leg[j]
                    if ka > 0:
                        gc[j][m] = gc[j][m] + (2*j + 1)*lag*x**(ka - 1)*leg[j]
    if kb == 0:
        mu, wmu = [[1.0, 0.0, 0.0]], [1.0]
    elif kb == 1:
        xq, wxq = gl[p + 1]
        mu, wmu = [[1 - x, x, 0.0] for x in xq], list(wxq)
    else:
        # Dunavant rule of degree 2 p: 1-12 = degrees 1, 2, 4, 5, 6, 8, ...
        mu, wmu = rules[{1: 2, 2: 3, 3: 5}[p]]
        wmu = [0.5*v for v in wmu]
    pts = [((1 - tl[m])*mu[q][0], (1 - tl[m])*mu[q][1], (1 - tl[m])*mu[q][2], tl[m], wmu[q], m + 1)
           for q in range(len(mu)) for m in range(nl)]
    return nl, nd, ga, gc, pts


def num(v):
    """Shortest round-trip literal."""
    s = repr(float(v))
    if 'e' not in s and 0 < abs(v) < 1e-3:
        s = np.format_float_scientific(v, unique=True)
    return s + '_dp'


def lines(items, end):
    """Items packed into continuation lines <= 90 chars; last ends with end."""
    out, cur = [], ''
    for it in items:
        if cur and len('       ' + cur + it + ', &') > 90:
            out.append('       ' + cur + '&')
            cur = ''
        cur += it + ', '
    if len('       ' + cur[:-2] + end) > 90:
        head, last = cur[:-2].rsplit(', ', 1)
        out.append('       ' + head + ', &')
        cur = last + ', '
    out.append('       ' + cur[:-2] + end)
    return out


def emit(typ, name, items, shape=None, chunk=None):
    """Parameter of literal items; chunks of <= chunk items (255-continuation limit)."""
    out, parts = [], []
    chunk = chunk or (600 if typ.startswith('real') else 2500)
    one = len(items) <= chunk
    for c in range(0, len(items), chunk):
        part = items[c:c + chunk]
        pname = name if one else f'{name}_{c//chunk + 1}'
        dims = shape if one and shape else str(len(part))
        rs = one and shape and ',' in shape
        out.append(f'  {typ}, parameter :: {pname}({dims}) = ' + ('reshape([ &' if rs else '[ &'))
        out += lines(part, f'], [{shape}])' if rs else ']')
        parts.append(pname)
    if not one:
        rs = shape and ',' in shape
        out.append(f'  {typ}, parameter :: {name}({shape or len(items)}) = ' + ('reshape([ &' if rs else '[ &'))
        out += lines(parts, f'], [{shape}])' if rs else ']')
    return out


def emit_real(name, vals, shape=None):
    return emit('real(dp)', name, [num(v) for v in vals], shape)


def emit_int(name, vals, dims=None):
    return emit('integer', name, [str(v) for v in vals], str(dims) if dims else None)


def main(path):
    src = open(QUAD).read()
    gl = {n: gauss(n) for n in range(1, GL_MAX + 1)}
    gl_x = [v for n in range(1, GL_MAX + 1) for v in gl[n][0]]
    gl_w = [v for n in range(1, GL_MAX + 1) for v in gl[n][1]]
    mult = ints(src, 'dun_mult') + ints(src, 'orbit_mult')
    first = ints(src, 'dun_first')[:-1] + [v + len(ints(src, 'dun_mult')) for v in ints(src, 'orbit_first')]
    tri = [1 + sum(mult[:f - 1]) for f in first]
    m = re.search(r'node_abc\(.*?reshape\(\[(.*?)\]', open(SHAPES).read(), re.S)
    abc = [int(v) for v in re.findall(r'\d+', m.group(1))]
    abc = [[abc[3*(j + 10*(p - 1)):3*(j + 10*(p - 1)) + 3] for j in range(10)] for p in (1, 2, 3)]
    tb, tw = tri_rules(src)
    prod, iu, iv = [1], [], []
    for d in PROD:
        nu, nv = (d + 3)//2, (d + 2)//2
        iu += [nu*(nu - 1)//2 + i for i in range(1, nu + 1) for _ in range(nv)]
        iv += [nv*(nv - 1)//2 + j for _ in range(nu) for j in range(1, nv + 1)]
        prod.append(prod[-1] + nu*nv)
    pu = [gl_x[i - 1] for i in iu]
    py = [gl_x[j - 1]*(1.0 - u) for j, u in zip(iv, pu)]
    pb = [[(1.0 - u) - y, u, y] for u, y in zip(pu, py)]
    pw = [2.0*gl_w[i - 1]*gl_w[j - 1]*(1.0 - u) for i, j, u in zip(iu, iv, pu)]
    ne_n = FAR_NG*(FAR_NG + 1)//2
    ex = [[x, 1 - x, 0*x] for x in gl_x[:ne_n]]
    nw, ne = {}, {}
    for p in (1, 2, 3):
        ns = (p + 1)*(p + 2)//2
        fq = shape_rows(tb, p)
        nw[p] = [w*f[0][a[0]]*f[1][a[1]]*f[2][a[2]] for w, f in zip(tw, fq)
                 for a in abc[p - 1][:ns]]
        fe = shape_rows(ex, p)
        ne[p] = [gl_w[k]*fe[k][eb[0]][a[0]]*fe[k][eb[1]][a[1]]*fe[k][eb[2]][a[2]]
                 for k in range(ne_n) for eb in EBASE for a in abc[p - 1][:ns]]
    rules = {r: (tb[tri[r - 1] - 1:tri[r] - 1], tw[tri[r - 1] - 1:tri[r] - 1]) for r in (2, 3, 5)}
    tabs = [touch(gl, rules, ka, kb, p, stat) for stat in (0, 1) for p in (1, 2, 3) for ka, kb in CASES]
    tstart = [1]
    for t in tabs:
        tstart.append(tstart[-1] + len(t[4]))
    npt = tstart[-1] - 1
    nt = len(tabs)
    o = ['! Generated by kernel/src/gen/gen_tables.py; do not edit.',
         '!',
         '! Gauss-Legendre on [0, 1], rule n: gl_x, gl_w(n (n - 1)/2 + 1 : n (n + 1)/2),',
         '!   x ascending; n <= gl_max.',
         '! Triangle rule r (1-12 Dunavant, 13-24 orbit rules of degree 18-40):',
         '!   points tri_start(r) : tri_start(r + 1) - 1 of pm_tri_b (barycentric), pm_tri_w;',
         '!   tri_npt points in all.',
         '! Collapsed Gauss rule of degree d (18-40):',
         '!   points prod_start(d) : prod_start(d + 1) - 1 of prod_b, prod_w; prod_npt in all.',
         '! Far weighted shapes of order p (pm_far):',
         '!   far_nw<p>(j, i) = pm_tri_w(i) N_j(pm_tri_b(:, i));',
         '!   far_ne<p>(j + m (l - 1), k) = gl_w(k) N_j at gl_x(k) on edge l, m shapes, column',
         '!   k = n (n - 1)/2 + i for point i of Gauss rule n <= far_ng; far_ne_n columns.',
         '! Touching tables (pm_touch), t = c + 5 (p - 1) + 15 stat, case c of (ka, kb) =',
         '!   (2, 0), (1, 1), (0, 2), (1, 0), (0, 1):',
         '!   tch_nl, tch_nd(t)      Lagrange nodes in t, Legendre degree',
         '!   tch_ga, tch_gc         A, C weights (1 + Legendre degree, node, t)',
         '!   tch_start(t)           first tensor point (tch_bq, tch_tp, tch_wq, tch_mp);',
         '!                          tch_npt points in all',
         '!   tch_ta, tch_tu         Taylor coefficients (1 + j, node, t), real k, t <= 15,',
         '!                          j <= tch_ntay:',
         '!                          l_d(kap) = sum_j (i kap)^j int P_d(2x - 1) x^j dx/j!;',
         '!                          tch_tu has -i kap A folded into C.',
         '!   tch_lag(n(a1, f1), n(a, f), p), n(a, f) = a (a + 1)/2 + f + 1, 0 <= f <= a <= p:',
         '!                          coefficient of v^(a1 - f1) w^f1 in the Lagrange polynomial',
         '!                          of degree p at the node (v, w) = (a, f)/p',
         '',
         'module pm_tables',
         '! Constants',
         '  use pm_kinds, only: dp',
         '',
         '  implicit none',
         '',
         '! Constant definitions',
         f'  integer, parameter :: gl_max = {GL_MAX}']
    o += ['! Gauss-Legendre points, weights.']
    o += emit_real('gl_x', gl_x, None) + emit_real('gl_w', gl_w, None)
    o += ['! Triangle rules: first points, barycentric points, weights.']
    o += [f'  integer, parameter :: tri_npt = {tri[-1] - 1}']
    o += emit_int('tri_start', tri, len(tri))
    o += emit_real('pm_tri_b', [v for q in tb for v in q], '3, tri_npt')
    o += emit_real('pm_tri_w', tw, None)
    o += ['! Collapsed Gauss rules: first points, barycentric points, weights.']
    o += [f'  integer, parameter :: prod_npt = {prod[-1] - 1}']
    o += emit_int('prod_start', prod, '18:41')
    o += emit_real('prod_b', [v for q in pb for v in q], '3, prod_npt')
    o += emit_real('prod_w', pw, None)
    o += ['! Far weighted shapes: triangle (far_nw), edges (far_ne).']
    o += [f'  integer, parameter :: far_ng = {FAR_NG}', f'  integer, parameter :: far_ne_n = {ne_n}']
    for p in (1, 2, 3):
        ns = (p + 1)*(p + 2)//2
        o += emit_real(f'far_nw{p}', nw[p], f'{ns}, tri_npt')
        o += emit_real(f'far_ne{p}', ne[p], f'{3*ns}, far_ne_n')
    o += ['! Touching tables: sizes, first tensor points.']
    o += [f'  integer, parameter :: tch_npt = {npt}']
    o += emit_int('tch_nl', [t[0] for t in tabs], nt)
    o += emit_int('tch_nd', [t[1] for t in tabs], nt)
    o += emit_int('tch_start', tstart, nt + 1)
    o += ['! Touching weights of A (tch_ga) and C (tch_gc).']
    for k, nm in ((2, 'tch_ga'), (3, 'tch_gc')):
        vals = [t[k][j][m] for t in tabs for m in range(MAX_LAG) for j in range(MAX_LEG + 1)]
        o += emit_real(nm, vals, f'{MAX_LEG + 1}, {MAX_LAG}, {nt}')
    o += ['! Taylor coefficients of the touching weights.']
    o += [f'  integer, parameter :: tch_ntay = {N_TAY}']
    tay = [taylor(t[1], t[2], t[3]) for t in tabs[:nt//2]]
    for k, nm in ((0, 'tch_ta'), (1, 'tch_tu')):
        vals = [c[k][j][m] for c in tay for m in range(MAX_LAG) for j in range(N_TAY + 1)]
        o += emit_real(nm, vals, f'{N_TAY + 1}, {MAX_LAG}, {nt//2}')
    o += ['! Lagrange polynomials in monomials of (v, w).']
    o += emit_real('tch_lag', [v for p in (1, 2, 3) for col in lagrange(p) for v in col], '10, 10, 3')
    o += ['! Tensor points: barycentric, t, weight, node.']
    pts = [q for t in tabs for q in t[4]]
    o += emit_real('tch_bq', [v for q in pts for v in q[:3]], f'3, {npt}')
    o += emit_real('tch_tp', [q[3] for q in pts], None)
    o += emit_real('tch_wq', [q[4] for q in pts], None)
    o += emit_int('tch_mp', [q[5] for q in pts], npt)
    o += ['', 'end module pm_tables']
    long = [s for s in o if len(s) > 90]
    if long:
        raise SystemExit(f'line over 90 chars: {long[0]}')
    open(path, 'w').write('\n'.join(o) + '\n')
    print(f'{path}: {len(o)} lines')


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, '..', 'pm_tables.f90'))
