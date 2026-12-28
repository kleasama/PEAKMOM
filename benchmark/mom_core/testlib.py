"""Shared by the model tests: spheres, solve, error norms.  Exit 77 (ctest skip) without SciPy or mpmath."""
import os
import sys

import numpy as np

try:
    import mpmath  # noqa: F401
    import scipy  # noqa: F401
except ImportError:
    sys.exit(77)

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, os.pardir, 'sphere')]
import model as mo
from geometry import icosphere

P, T = icosphere(1)
UNIT = (lambda m: m/np.linalg.norm(m, axis=1)[:, None])
RH = UNIT(np.random.default_rng(0).normal(size=(60, 3)))
PW = mo.PlaneWave([0, 0, 1], [1, 0, 0])


def octasphere(level):
    """Unit sphere from the octahedron (edges on z = 0), level midpoint subdivisions."""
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


def solve(m, src, dirs=RH, Z=None):
    """(x, far field) of a model; Z: its fill, when the caller has it."""
    x = np.linalg.solve(m.fill() if Z is None else Z, m.rhs(src))
    return x, m.far(x, dirs)


def theorems(m, k0):
    """(optical-theorem error, reciprocity error) of a model, one fill: x wave along z; oblique pair a, b."""
    d, w = mo.directions()
    Z = m.fill()
    far = lambda k, e, dirs: solve(m, [mo.PlaneWave(k, e)], dirs, Z)[1]
    F = far([0, 0, 1], [1, 0, 0], np.vstack([d, [[0, 0, 1]]]))
    sca = w @ np.sum(abs(F[:-1])**2, 1)
    ka, pa, kb, pb = np.array([.6, 0, .8]), np.array([0, 1., 0]), np.array([-.8, .6, 0]), np.array([0, 0, 1.])
    A, B = far(ka, pa, kb[None])[0] @ pb, far(-kb, pb, -ka[None])[0] @ pa
    return abs(4*np.pi/k0*F[-1, 0].imag - sca)/sca, abs(A - B)/abs(A)


def rel(a, b):
    return np.linalg.norm(a - b)/np.linalg.norm(b)


def graded(m, t, r0, n=14, near=0.7):
    """(u, w): Gauss-Legendre (n per axis) on parts of the reference triangle t, cut in 4 until each is smaller than
    near times its distance to r0; the rule of the near-source references."""
    s, w = np.polynomial.legendre.leggauss(n)
    s, w = (s + 1)/2, w/2
    a, b = np.meshgrid(s, s, indexing='ij')
    U, W = np.stack([a.ravel(), (b*(1 - a)).ravel()], 1), np.outer(w*(1 - s), w).ravel()
    out, todo = [], [np.array([[0., 0], [1, 0], [0, 1]])]
    while todo:
        V = todo.pop()
        x = m._at(np.array([t]), np.vstack([V, V.mean(0)]), np.ones(4))[0][0]
        if np.linalg.norm(x[:3] - x[[1, 2, 0]], axis=1).max() > near*np.linalg.norm(x - r0, axis=1).min():
            c = (V + V[[1, 2, 0]])/2
            todo += [np.array([V[0], c[0], c[2]]), np.array([c[0], V[1], c[1]]), np.array([c[2], c[1], V[2]]), c]
        else:
            out.append((V[0] + U @ (V[1:] - V[0]), W*abs(np.linalg.det(V[1:] - V[0]))))
    return np.vstack([u for u, _ in out]), np.concatenate([w for _, w in out])


def cap_gap(S, curved_cut=False):
    """(model, gap): PEC cap (z > 0.3) on an eps 2.5 sphere S at k0 2; gap on the first edge inside the cap,
    straight or as a curved cut (on: the edge ends)."""
    cap, E = P[T].mean(1)[:, 2] > 0.3, {}
    for t, tri in enumerate(T):
        for l in range(3):
            E.setdefault(tuple(sorted((tri[(l + 1) % 3], tri[(l + 2) % 3]))), []).append(t)
    a, b = P[list(next(e for e, ts in sorted(E.items()) if cap[ts].all()))]
    on = lambda Q: (np.linalg.norm(Q - a, axis=1) < 1e-9) | (np.linalg.norm(Q - b, axis=1) < 1e-9)
    m = mo.Model(2.0, [(1, 1), (2.5, 1)])
    m.add(S, [mo.Face('PEN', 0, 1), mo.Face('PEC', 0, 1)], cap.astype(int))
    return m, mo.Gap(a, b, np.cross(a + b, b - a)/np.linalg.norm(np.cross(a + b, b - a)), on=on if curved_cut else None)
