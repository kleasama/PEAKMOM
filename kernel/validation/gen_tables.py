"""Compile-time tables of the kernel: python gen_tables.py [out] (default ../src/pm_tables.f90).

Gauss-Legendre on [0, 1], n = 1..gl_max: Newton in 40 digits (mpmath), rounded to nearest.  Point
starts of the triangle rules and the product rules of pm_quadrature.f90.  Touching-pair tables of
pm_touch.f90 (setup): IEEE double arithmetic in the order of the former run-time loops.
"""
import os
import re
import sys

import mpmath as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
QUAD = os.path.join(HERE, '..', 'src', 'pm_quadrature.f90')
GL_MAX = 64
PROD = range(18, 41)
# Touching cases (ka, kb); shared simplex dimension sdim = kb.
CASES = [(2, 0), (1, 1), (0, 2), (1, 0), (0, 1)]
MAX_LEG, MAX_LAG = 8, 7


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


def dunavant(src, rule):
    """Points (3, n) and weights of Dunavant rule index rule (1-based) as pm_quadrature expands them."""
    names = {k: float(v) for k, v in re.findall(r'(d\d_\w\d) = ([-\d.e]+)_dp', src)}
    m = re.search(r'dun_tab\(4, \d+\) = reshape\(\[(.*?)\], &', src, re.S)
    vals = [eval(v.strip().replace('_dp', ''), {}, names) for v in m.group(1).replace('&', '').split(',')]
    tab = [vals[i:i + 4] for i in range(0, len(vals), 4)]
    first, mult = ints(src, 'dun_first'), ints(src, 'dun_mult')
    b, w = [], []
    for j in range(first[rule - 1] - 1, first[rule] - 1):
        wt, a, bb, c = tab[j]
        if mult[j] == 1:
            b.append([1.0/3.0]*3)
        elif mult[j] == 3:
            beta = 0.5*(1.0 - a)
            b += [[a if i == q else beta for i in range(3)] for q in range(3)]
        else:
            b += [[a, bb, c], [a, c, bb], [bb, a, c], [bb, c, a], [c, a, bb], [c, bb, a]]
        w += [wt]*mult[j]
    return b, w


def touch(gl, src, ka, kb, p, stat):
    """nl, nd, ga, gc (MAX_LEG + 1, MAX_LAG) and tensor points (bq, tp, wq, mp)."""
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
        mu, wmu = dunavant(src, {1: 2, 2: 3, 3: 5}[p])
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
        cat = ', '.join(parts)
        rhs = f'reshape([{cat}], [{shape}])' if shape and ',' in shape else f'[{cat}]'
        out.append(f'  {typ}, parameter :: {name}({shape or len(items)}) = &')
        out += lines([rhs], '')
    return out


def emit_real(name, vals, shape=None):
    return emit('real(dp)', name, [num(v) for v in vals], shape)


def emit_int(name, vals, dims=None, per=None):
    return emit('integer', name, [str(v) for v in vals], str(dims) if dims else None)


def main(path):
    src = open(QUAD).read()
    gl = {n: gauss(n) for n in range(1, GL_MAX + 1)}
    mult = ints(src, 'dun_mult') + ints(src, 'orbit_mult')
    first = ints(src, 'dun_first')[:-1] + [v + len(ints(src, 'dun_mult')) for v in ints(src, 'orbit_first')]
    tri = [1 + sum(mult[:f - 1]) for f in first]
    orb = [j + 1 for j, m in enumerate(mult) for _ in range(m)]
    perm = [q + 1 for m in mult for q in range(m)]
    prod, iu, iv = [1], [], []
    for d in PROD:
        nu, nv = (d + 3)//2, (d + 2)//2
        iu += [nu*(nu - 1)//2 + i for i in range(1, nu + 1) for _ in range(nv)]
        iv += [nv*(nv - 1)//2 + j for _ in range(nu) for j in range(1, nv + 1)]
        prod.append(prod[-1] + nu*nv)
    tabs = [touch(gl, src, ka, kb, p, stat) for stat in (0, 1) for p in (1, 2, 3) for ka, kb in CASES]
    tstart = [1]
    for t in tabs:
        tstart.append(tstart[-1] + len(t[4]))
    npt = tstart[-1] - 1
    nt = len(tabs)
    o = ['! Generated by kernel/validation/gen_tables.py; do not edit.',
         '! Gauss-Legendre on [0, 1]: rule n at gl_x(n (n - 1)/2 + 1:n (n + 1)/2), x ascending.',
         '! Triangle rule r of pm_quadrature (1-12 Dunavant, 13-24 orbit degrees 18-40): points',
         '! tri_start(r) on; point i: orbit tri_orb(i), permutation tri_q(i).  Collapsed Gauss rule',
         '! of degree d (18-40): points prod_start(d) on, Gauss nodes gl_x(prod_iu), gl_x(prod_iv).',
         '! Touching tables t = c + 5 (p - 1) + 15 stat, case c of (ka, kb) = (2, 0), (1, 1),',
         '! (0, 2), (1, 0), (0, 1): tch_nl, tch_nd (t); tch_ga, tch_gc (1 + Legendre degree,',
         '! node, t); points tch_start(t) to tch_start(t + 1) - 1.',
         '',
         'module pm_tables',
         '! Constants',
         '  use pm_kinds, only: dp',
         '',
         '  implicit none',
         '',
         '! Constant definitions',
         f'  integer, parameter :: gl_max = {GL_MAX}']
    o += emit_real('gl_x', [v for n in range(1, GL_MAX + 1) for v in gl[n][0]], None)
    o += emit_real('gl_w', [v for n in range(1, GL_MAX + 1) for v in gl[n][1]], None)
    o += [f'  integer, parameter :: tri_npt = {tri[-1] - 1}']
    o += emit_int('tri_start', tri, len(tri))
    o += emit_int('tri_orb', orb, len(orb), per=16) + emit_int('tri_q', perm, len(perm), per=26)
    o += emit_int('prod_iu', iu, len(iu), per=16) + emit_int('prod_iv', iv, len(iv), per=16)
    o += emit_int('prod_start', prod, '18:41', per=10)
    o += [f'  integer, parameter :: prod_npt = {prod[-1] - 1}', f'  integer, parameter :: tch_npt = {npt}']
    o += emit_int('tch_nl', [t[0] for t in tabs], nt, per=15)
    o += emit_int('tch_nd', [t[1] for t in tabs], nt, per=15)
    o += emit_int('tch_start', tstart, nt + 1, per=10)
    for k, nm in ((2, 'tch_ga'), (3, 'tch_gc')):
        vals = [t[k][j][m] for t in tabs for m in range(MAX_LAG) for j in range(MAX_LEG + 1)]
        o += emit_real(nm, vals, f'{MAX_LEG + 1}, {MAX_LAG}, {nt}')
    pts = [q for t in tabs for q in t[4]]
    o += emit_real('tch_bq', [v for q in pts for v in q[:3]], f'3, {npt}')
    o += emit_real('tch_tp', [q[3] for q in pts], None)
    o += emit_real('tch_wq', [q[4] for q in pts], None)
    o += emit_int('tch_mp', [q[5] for q in pts], npt, per=26)
    o += ['', 'end module pm_tables']
    long = [s for s in o if len(s) > 90]
    if long:
        raise SystemExit(f'line over 90 chars: {long[0]}')
    open(path, 'w').write('\n'.join(o) + '\n')
    print(f'{path}: {len(o)} lines')


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, '..', 'src', 'pm_tables.f90'))
