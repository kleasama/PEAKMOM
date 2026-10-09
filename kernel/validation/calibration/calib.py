"""Calibrated mode harness (docs/peakmom.tex, chapter 6): populations, references, error (6.3), tables (6.4)-(6.7)
and the mode emulated through peakmom.py. A table holds an order (0: certified route) and an est per cell (route,
row, family, kappa class, loss class, kappa_d bin, r_s or angle bin).
"""
import os
import platform
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, os.pardir), os.path.join(HERE, os.pardir, os.pardir)]
import peakmom as pm  # noqa: E402
import stress as st  # noqa: E402

ROWS = (3, 4, 6, 8)
FAMILIES = ('L', 'all')
ROUTES = ('far', 'vertex', 'edge', 'self')
STEPS = ((1, 2, 4, 5, 6, 8, 9, 10, 12, 13, 14, 17) + tuple(range(18, 41, 2)), tuple(range(1, 33)))
RS = (0.25, 0.5, 1, 2, 4, 8, 16)
ANGLES = (5, 15, 45, 90)
KD = (0.35, 0.7, 1.4, 2.8, 5.6, 11.2, 22.4, 44.8, 60)
LOSS = (0, 0.1, 0.3)
THIN_COND, KAPPA_MAX = 10, 1e3
THIN_H = (-2.99, -1.05)
COND_EPS = 4.4e-16
ALL = pm.L | pm.NL | pm.K | pm.NK
SHAPE = (len(ROUTES), len(ROWS), len(FAMILIES), 2, len(LOSS), len(KD), len(RS))


def side(V):
    """Centroid, radius about it, diameter and kappa = d^2/2A of triangles (n, 3, 3)."""
    c = V.mean(1)
    d = np.linalg.norm(V - np.roll(V, -1, 1), axis=2).max(1)
    a2 = np.linalg.norm(np.cross(V[:, 1] - V[:, 0], V[:, 2] - V[:, 0]), axis=1)
    return c, np.linalg.norm(V - c[:, None], axis=2).max(1), d, d*d/a2


def geom(vt, vs):
    """r_s (4.1), d_m, kappa = max(kappa_T, kappa_T') and the shared vertices of pairs (n, 3, 3)."""
    (ct, rt, dt, kt), (cs, rs, ds, ks) = side(vt), side(vs)
    dm = np.maximum(dt, ds)
    return dict(rs=(np.linalg.norm(ct - cs, axis=1) - rt - rs)/dm, dm=dm, kappa=np.maximum(kt, ks),
                nsh=(vt[:, :, None] == vs[:, None]).all(3).sum((1, 2)))


def _ang(u, v):
    return np.degrees(np.arccos(np.clip(u @ v/np.linalg.norm(u)/np.linalg.norm(v), -1, 1)))


def _inside(t, rays):
    return (np.linalg.lstsq(np.array(rays).T, t, rcond=None)[0] >= 0).all()


def angle(T, S):
    """Degrees between touching T and S: the opening at a common edge (180 flat), else the least angle at the common
    vertex between points of each (0 where they cross)."""
    sh = [(i, j) for i in range(3) for j in range(3) if (T[i] == S[j]).all()]
    if len(sh) == 2:
        a, e = T[sh[0][0]], T[sh[1][0]] - T[sh[0][0]]
        x, y = T[3 - sh[0][0] - sh[1][0]] - a, S[3 - sh[0][1] - sh[1][1]] - a
        return _ang(x - (x @ e)/(e @ e)*e, y - (y @ e)/(e @ e)*e)
    (i, j), = sh
    rt, rs = [T[(i + m) % 3] - T[i] for m in (1, 2)], [S[(j + m) % 3] - S[j] for m in (1, 2)]
    out = [_ang(u, w) for u in rt for w in rs]
    for rays, other in ((rt, rs), (rs, rt)):
        n = np.cross(*other)
        out += [_ang(u, u - (u @ n)/(n @ n)*n) for u in rays if _inside(u - (u @ n)/(n @ n)*n, other)]
    t = np.cross(np.cross(*rt), np.cross(*rs))
    if t @ t > 1e-24*(np.cross(*rt) @ np.cross(*rt))*(np.cross(*rs) @ np.cross(*rs)):
        out += [0.0 for s in (1, -1) if _inside(s*t, rt) and _inside(s*t, rs)]
    return min(out)


def shape(rng, thin=False):
    """A triangle of diameter about 1: stress.random_tri, or thin, a sliver, cap or needle of height 10^THIN_H of its
    base (kappa 11 to 977)."""
    P = st.random_tri(rng)
    if not thin:
        return P
    e = (P[1] - P[0])/np.linalg.norm(P[1] - P[0])
    x = (rng.uniform(0.2, 0.8), 0.5, 1.0)[rng.integers(3)]
    return np.array([P[0], P[0] + e, P[0] + x*e + 10**rng.uniform(*THIN_H)*np.cross(st.frame(P)[0], e)])


def _unit(vt, vs):
    dm = geom(vt, vs)['dm'][:, None, None]
    return vt/dm, vs/dm


def far_pop(seed, n, rs, thin=False):
    """n far pairs at gap ratio rs (4.1), d_m = 1: T of the class, its partner random (thin: half of them
    thin), turned at random and placed along a random direction."""
    rng = np.random.default_rng(seed)
    vt, vs = np.empty((n, 3, 3)), np.empty((n, 3, 3))
    for i in range(n):
        T = shape(rng, thin)
        Q = shape(rng, thin and rng.random() < 0.5) @ st.rot(rng.normal(size=3), rng.uniform(0, np.pi)).T
        (ct, rt, dt, _), (cq, rq, dq, _) = side(T[None]), side(Q[None])
        u = rng.normal(size=3)
        vt[i], vs[i] = T, Q - cq + ct + u/np.linalg.norm(u)*(rs*max(dt[0], dq[0]) + rt[0] + rq[0])
    return _unit(vt, vs)


def adversarial(rs):
    """stress.py check_far's families at gap ratio rs, the needle at kappa 999 inside the domain: a needle above and
    beside its copy, an equilateral triangle facing its mirror image and a small triangle facing its edge."""
    h, c = 1.001e-3, np.sqrt(0.75)
    N, E = np.array([[0, 0, 0], [1, 0, 0], [1, h, 0]]), np.array([[0, 0, 0], [1, 0, 0], [0.5, c, 0]])
    small = np.array([[0.49, -0.02*c, 0], [0.51, -0.02*c, 0], [0.5, 0, 0]])
    vt, vs = [], []
    for T, S, u in ((N, N, (0, 0, 1)), (N, N, (0, -1, 0)), (E, E*[1, -1, 1], (0, -1, 0)), (E, small, (0, -1, 0))):
        (ct, rt, dt, _), (cs, rq, dq, _) = side(T[None]), side(S[None])
        w, R = (cs - ct)[0] @ u, rs*max(dt[0], dq[0]) + rt[0] + rq[0]
        vt.append(T)
        vs.append(S + (np.sqrt(w*w - np.sum((cs - ct)**2) + R*R) - w)*np.array(u))
    return _unit(np.array(vt), np.array(vs))


def touch_pop(seed, n, route, lo=5.0, hi=180.0, thin=False):
    """n touching pairs of the route (self, edge, vertex), d_m = 1, at angles in [lo, hi) degrees: an edge partner
    similar to a random shape turned about the edge, a vertex partner turned at random about the vertex."""
    rng = np.random.default_rng(seed)
    vt, vs = [], []
    while len(vt) < n:
        T = np.roll(shape(rng, thin), rng.integers(3), 0)
        S = T
        if route != 'self':
            Q = np.roll(shape(rng, thin and rng.random() < 0.5), rng.integers(3), 0)
        if route == 'edge':
            a, e, q = T[1], T[2] - T[1], Q[1] - Q[0]
            t = (Q[2] - Q[0]) @ q/(q @ q)
            m = T[0] - a - (T[0] - a) @ e/(e @ e)*e
            phi = (np.pi - np.radians(rng.uniform(lo, hi)))*rng.choice((-1, 1))
            u = -np.cos(phi)*m/np.linalg.norm(m) + np.sin(phi)*st.frame(T)[0]
            S = np.array([T[2], a, a + t*e + np.linalg.norm(Q[2] - Q[0] - t*q)/np.linalg.norm(q)*np.linalg.norm(e)*u])
        elif route == 'vertex':
            S = (Q - Q[0]) @ st.rot(rng.normal(size=3), rng.uniform(0, np.pi)).T + T[0]
        if route == 'self' or lo <= angle(T, S) < hi:
            vt.append(T)
            vs.append(S)
    return _unit(np.array(vt), np.array(vs))


def err(b, ref):
    """(6.3) per pair: the L block, and the largest over the blocks of ref (L, nL, K, nK)."""
    sl = np.abs(ref['L']).max((1, 2))
    e = [np.abs(b[x] - ref[x]).max((1, 2))/(sl if x == 'L' else np.maximum(np.abs(ref[x]).max((1, 2)), 1e-3*sl))
         for x in ('L', 'nL', 'K', 'nK') if x in ref]
    return dict(L=e[0], all=np.max(e, 0))


def reference(vt, vs, k, ops=ALL):
    """The reference of pairs (n, 3, 3), far degree 40 or touching tol 1e-12, and whether they are far."""
    far = not geom(vt, vs)['nsh'].any()
    return pm.tested_pairs(vt, vs, k, ops=ops, **(dict(fixed_order=40) if far else dict(tol=1e-12))), far


def measure(vt, vs, k, ops=ALL):
    """Errors (6.3) by family (n, steps) at every far degree or touching order against the reference, and the
    reference's own error (degree 38 against 40, est)."""
    ops |= pm.L
    ref, far = reference(vt, vs, k, ops)
    e = [err(pm.tested_pairs(vt, vs, k, ops=ops, fixed_order=n), ref) for n in STEPS[not far]]
    out = {f: np.array([x[f] for x in e]).T for f in FAMILIES}
    out['ref'] = out['all'][:, STEPS[0].index(38)] if far else ref['est']
    return out


def least(cmax, L, zeta, start=0):
    """(6.5): the least step index from start at which zeta times the cell maximum (6.4) is within 10^-L, else None."""
    ok = (zeta*cmax <= 10.0**-L) & (np.arange(len(cmax)) >= start)
    return int(np.argmax(ok)) if ok.any() else None


def margin(curves, rng, floor=1e-10):
    """(6.7): max(3, Q99) of the ratios of the maxima of random halves of each cell's pairs where both exceed floor."""
    r = []
    for x in curves:
        h = rng.permutation(len(x)) < len(x)//2
        a, b = np.sort([x[h].max(0), x[~h].max(0)], 0)
        r.extend(b[a > floor]/a[a > floor])
    return max(3.0, np.percentile(r, 99) if r else 0)


def build(cells, zeta):
    """Table from cells {(route, family, kappa class, loss class, kappa_d bin, r_s or angle bin): (maximum (6.4) over
    the steps, largest reference error)}: (6.5) where the references lie two digits below the row, then raised until
    non-increasing in r_s and non-decreasing in kappa_d, row and family; est (6.6) without eps_kappa."""
    idx = {(c[0], i) + c[1:]: least(m, L, zeta) if ref <= 10.0**-(L + 2) else None
           for c, (m, ref) in cells.items() for i, L in enumerate(ROWS)}
    done = False
    while not done:
        done = True
        for key, n in idx.items():
            r, i, f, kp, ls, kd, ax = key
            easier = [(r, i - 1, f, kp, ls, kd, ax), (r, i, f - 1, kp, ls, kd, ax), (r, i, f, kp, ls, kd - 1, ax)]
            lo = [idx[e] for e in easier + [(r, i, f, kp, ls, kd, ax + 1)]*(r == 0) if e in idx]
            if n is not None and (None in lo or n < max(lo, default=0)):
                idx[key] = None if None in lo else least(cells[(r,) + key[2:]][0], ROWS[i], zeta, max(lo))
                done = False
    order, est = np.zeros(SHAPE, int), np.zeros(SHAPE)
    for key, n in idx.items():
        if n is not None:
            order[key], est[key] = STEPS[key[0] > 0][n], zeta*cells[(key[0],) + key[2:]][0][n]
    return dict(zeta=zeta, order=order, est=est)


def price(table, w):
    """The cost rule (Section 6.3): the table, with w, and the cells whose order costs more than certified at the row's
    tol on the certified route; w (2, table shape): instructions per pair on the blocks API (the pairs API prices fixed
    orders above certified) at the order and certified, NaN where not priced."""
    c = w[0] > w[1]
    return dict(table, order=np.where(c, 0, table['order']), est=np.where(c, 0.0, table['est']), w=w)


def maxima(ms):
    """The cells of build from the curves of calibrate: cell maxima (6.4) and reference errors."""
    return {(key[0], f) + key[1:]: (m[fam].max(0), m['ref'].max()) for key, m in ms.items()
            for f, fam in enumerate(FAMILIES)}


def calibrate(pops, rng, zeta=None):
    """Table from populations {(route, kappa class, loss class, kappa_d bin, r_s or angle bin): (vt, vs, k)} at their
    cells' corners, at margin zeta or (6.7), and its curves {population: measure}; ValueError for a population outside
    its cell."""
    for key, (vt, vs, k) in pops.items():
        cl, ok = cell(vt, vs, k, 1e-9)
        if not (ok.all() and all((np.asarray(x) == y).all() for x, y in zip(cl, key))):
            raise ValueError(f'population {key} outside its cell')
    ms = {key: measure(vt, vs, k) for key, (vt, vs, k) in pops.items()}
    zeta = zeta or margin([m[f] for m in ms.values() for f in FAMILIES], rng)
    return build(maxima(ms), zeta), ms


def cell(vt, vs, k, inset=0.0):
    """Cell (route, kappa class, loss class, kappa_d bin, r_s or angle bin) of pairs (n, 3, 3) and whether it lies in
    the domain, the row aside (Table 6.4); r_s raised and kappa_d, Im k/|k| lowered by the relative inset, so that
    pairs at their cells' corners fall inside."""
    g, k = geom(vt, vs), complex(k)
    q, kd = k.imag/abs(k)*(1 - inset), abs(k)*g['dm']*(1 - inset)
    ax = np.searchsorted(RS, g['rs']*(1 + inset), 'right') - 1
    t = (g['nsh'] == 1) | (g['nsh'] == 2)
    ax[t] = np.searchsorted(ANGLES, [angle(T, S) for T, S in zip(vt[t], vs[t])], 'right') - 1
    ax[g['nsh'] == 3] = 0
    ok = (0 <= q <= LOSS[-1]) & (g['kappa'] <= KAPPA_MAX) & (kd <= KD[-1]) & (ax >= 0)
    return (g['nsh'], (g['kappa'] >= THIN_COND).astype(int), min(np.searchsorted(LOSS, q), len(LOSS) - 1),
            np.searchsorted(KD[:-1], kd, 'right'), np.maximum(ax, 0)), ok


def lookup(table, vt, vs, k, tol, ops=pm.L):
    """Order (0: the certified route) and est of each pair's cell (Table 6.4, (6.6) without eps_kappa)."""
    (r, kp, ls, kd, ax), ok = cell(vt, vs, k)
    row = int(np.searchsorted(ROWS, -np.log10(tol) - 1e-9))
    key = (r, min(row, len(ROWS) - 1), int(ops & ~pm.L != 0), kp, ls, kd, ax)
    ok &= row < len(ROWS)
    return np.where(ok, table['order'][key], 0), np.where(ok, table['est'][key], 0.0)


def emulate(table, vt, vs, k, tol, ops=pm.L):
    """The calibrated mode on pairs (n, 3, 3): per-order groups through tested_pairs, est (6.6), status 5 where the
    kernel's is 0 and eps_kappa (3.19) exceeds tol; pairs on the certified route as tested_pairs at tol."""
    order, est = lookup(table, vt, vs, k, tol, ops)
    out = {}
    for n in np.unique(order):
        m = order == n
        r = pm.tested_pairs(vt[m], vs[m], k, ops=ops, **(dict(fixed_order=int(n)) if n else dict(tol=tol)))
        for x, v in r.items():
            out.setdefault(x, np.empty((len(vt),) + v.shape[1:], v.dtype))[m] = v
    c = order > 0
    eps, s = COND_EPS*geom(vt[c], vs[c])['kappa'], out['status'][c]
    out['est'][c], out['status'][c] = np.maximum(est[c], eps), np.where((s == 0) & (eps > tol), 5, s)
    return out


def accept(table, vt, vs, k):
    """Failures (row, family, pair) of a held-out population (n, 3, 3): pairs the reference or the mode rejects (status
    other than 0 and 5), and pairs in a calibrated cell whose error (6.3) is not within 10^-L and their est."""
    ref = reference(vt, vs, k)[0]
    out = np.zeros((len(ROWS), len(FAMILIES), len(vt)), bool)
    for i, L in enumerate(ROWS):
        for f, ops in enumerate((pm.L, ALL)):
            r = emulate(table, vt, vs, k, 10.0**-L, ops)
            with np.errstate(divide='ignore', invalid='ignore'):
                e = err(r, ref if f else {'L': ref['L']})[FAMILIES[f]]
            out[i, f] = ~(np.isin(ref['status'], (0, 5)) & np.isin(r['status'], (0, 5))) | (
                (lookup(table, vt, vs, k, 10.0**-L, ops)[0] > 0) & ~((e <= 10.0**-L) & (e <= r['est'])))
    return out


def save(path, table, ms, commit, **meta):
    """The table, its curves and meta (seeds, ...) to path by np.savez, with the library's commit, version and file,
    the host and NumPy's version."""
    meta = dict(meta, commit=commit, version=pm.version(), dll=os.path.basename(pm.dll_path),
                host=f'{os.cpu_count()} CPU, {platform.platform()}', numpy=np.__version__)
    np.savez(path, **table, **{'meta_' + x: v for x, v in meta.items()},
             **{'ms_' + '_'.join(map(str, key + (x,))): v for key, m in ms.items() for x, v in m.items()})


def load(path):
    """(table, curves, meta) as save wrote them."""
    table, ms, meta = {}, {}, {}
    with np.load(path) as z:
        for name in z.files:
            kind, _, rest = name.partition('_')
            if kind == 'ms':
                *key, x = rest.split('_')
                ms.setdefault(tuple(map(int, key)), {})[x] = z[name]
            else:
                (meta if kind == 'meta' else table)[rest or kind] = z[name]
    return table, ms, meta
