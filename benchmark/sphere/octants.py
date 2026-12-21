"""Sphere cut into 8 octant regions by the planes x = 0, y = 0, z = 0 (mom_core).  Multi-region junction test:
3 regions meet on the great circles, 4 on the axes inside.  Region 0 outside, region 1 + o in octant o (bit 0:
x < 0, bit 1: y < 0, bit 2: z < 0).  Equal media: the cut faces are fictitious, so the result must equal the
uncut sphere and Mie.

    python3 sphere/octants.py [--level 2] [--p 1] [--curved] [--ie PMCHWT|PS|CPS] [--eps 2.5 ... (8)]
"""
import argparse
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, os.pardir, 'mom_core')]
import engine as en                 # noqa: E402
import model as mo                  # noqa: E402
import series as se                 # noqa: E402

UNIT = (lambda m: m/np.linalg.norm(m, axis=1)[:, None])


def octasphere(level):
    """Unit sphere from the octahedron (great circles on the planes x, y, z = 0), level midpoint subdivisions."""
    P = [tuple(v) for v in np.vstack([np.eye(3), -np.eye(3)])]
    T = [(0, 1, 2), (1, 3, 2), (3, 4, 2), (4, 0, 2), (1, 0, 5), (3, 1, 5), (4, 3, 5), (0, 4, 5)]
    for _ in range(level):
        ids, new = {v: i for i, v in enumerate(P)}, []

        def mid(i, j):
            v = tuple(np.round(UNIT(np.add(P[i], P[j])[None])[0], 15))
            if v not in ids:
                ids[v] = len(P)
                P.append(v)
            return ids[v]
        for a, b, c in T:
            ab, bc, ca = mid(a, b), mid(b, c), mid(c, a)
            new += [(a, ab, ca), (ab, b, bc), (ca, bc, c), (ab, bc, ca)]
        T = new
    return np.array(P), np.array(T)


def octant(x):
    """Region of points x (n, 3) inside the sphere: 1 + octant bits."""
    x = np.atleast_2d(x)
    return 1 + (x[:, 0] < 0) + 2*(x[:, 1] < 0) + 4*(x[:, 2] < 0)


def quarter(n, w, su, sv):
    """Quarter disc in the plane x_w = 0, side signs su, sv on its axes u, v: n rings, the outer ring on the
    unit circle at uniform angles (the great-circle points of the octasphere).  Returns P, T with the normal
    along +x_w."""
    u, v = [i for i in range(3) if i != w]
    P, ids = [], {}
    for i in range(n + 1):
        for j in range(i + 1):
            a = np.pi/2*(j/i if i else 0)
            q = np.zeros(3)
            q[u], q[v] = su*i/n*np.cos(a), sv*i/n*np.sin(a)
            ids[i, j] = len(P)
            P.append(q)
    T = []
    for i in range(n):
        for j in range(i + 1):
            T.append((ids[i, j], ids[i + 1, j], ids[i + 1, j + 1]))
            if j < i:
                T.append((ids[i, j], ids[i + 1, j + 1], ids[i, j + 1]))
    P, T = np.array(P), np.array(T)
    nz = np.cross(P[T[:, 1]] - P[T[:, 0]], P[T[:, 2]] - P[T[:, 0]])[:, w]
    T[nz < 0] = T[nz < 0][:, ::-1]
    return P, T


def arc(n):
    """Mid-node map of a quarter disc: midpoints of outer-ring edges onto the unit circle."""
    def f(m):
        r = np.linalg.norm(m, axis=1)
        return np.where((r > 1 - 1/(4*n))[:, None], m/r[:, None], m)
    return f


def parts(level, cut=True):
    """(P, T, plus, minus) per part: 8 sphere octant patches (0 | octant); with cut, 12 quarter discs
    (octant on +w | octant on -w)."""
    P, T = octasphere(level)
    reg = octant(P[T].mean(1))
    out = [(P, T[reg == r], 0, r) for r in range(1, 9)] if cut else [(P, T, 0, 1)]
    if not cut:
        return out
    n = 2**level
    for w in range(3):
        u, v = [i for i in range(3) if i != w]
        for su in (1, -1):
            for sv in (1, -1):
                Q, S = quarter(n, w, su, sv)
                c = Q[S].mean(1)
                c[:, w] = 1e-3
                plus = octant(c)[0]
                c[:, w] = -1e-3
                out.append((Q, S, plus, octant(c)[0]))
    return out


def build(k0, eps, level=2, p=1, curved=False, ie='PMCHWT', cut=True, alpha=0.5):
    """Model of the cut sphere; eps (8,) per octant (one value: all; uncut: eps[0])."""
    eps = np.broadcast_to(np.asarray(eps, complex), (8,))
    media = [(1, 1)] + ([(e, 1) for e in eps] if cut else [(eps[0], 1)])
    m = mo.Model(k0, media)
    n = 2**level
    for Q, S, a, b in parts(level, cut):
        sphere = b > 0 and a == 0
        if curved:
            surf = en.curved(Q, S, p, UNIT if sphere else arc(n))
        else:
            surf = en.flat(Q, S, p)
        m.add(surf, mo.Face('PEN', a, b, ie, alpha) if ie == 'CPS' else mo.Face('PEN', a, b, ie))
    return m


def solve(m, src):
    """Currents x; LU in place of Z (peak memory: one Z)."""
    return en.solve(m.fill(), m.rhs(src))


def near(m, x, pts, src):
    """E (np, 3) at points: region by position (outside: incident added)."""
    r = np.linalg.norm(pts, axis=1)
    reg = np.where(r > 1, 0, octant(pts) if len(m.k) > 2 else 1)
    E = np.zeros((len(pts), 3), complex)
    for g in np.unique(reg):
        i = reg == g
        E[i] = m.fields(x, pts[i], g, src if g == 0 else ())[0]
    return E


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--level', type=int, default=2)
    ap.add_argument('--p', type=int, default=1)
    ap.add_argument('--curved', action='store_true')
    ap.add_argument('--ie', default='PMCHWT', choices=('PMCHWT', 'PS', 'CPS'))
    ap.add_argument('--k0', type=float, default=2.0)
    ap.add_argument('--eps', type=float, nargs='+', default=[2.5])
    a = ap.parse_args(argv)
    pw = mo.PlaneWave([0.3, 0.2, 0.93], [1, 0, -0.3/0.93])
    d, w = mo.directions()
    m = build(a.k0, a.eps, a.level, a.p, a.curved, a.ie)
    x = solve(m, [pw])
    F = m.far(x, d)
    out = dict(N=m.N, junction=m.N - m.nset)
    if len(set(a.eps)) == 1:
        ref = se.Layered(a.k0, [1.0], [(1, 1), (a.eps[0], 1)], None, [pw]).far(d)
        out['mie'] = float(np.sqrt(w @ np.sum(abs(F - ref)**2, 1)/(w @ np.sum(abs(ref)**2, 1))))
    print(' '.join('%s %s' % kv for kv in out.items()))
    return out


if __name__ == '__main__':
    main()
