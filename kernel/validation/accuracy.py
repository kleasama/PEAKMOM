"""Accuracy of the default orders on a seeded corpus of tested RWG pairs (L, nL, K, nK).

    python accuracy.py [--n 12] [--kd 0.5,3,12] [--target 1e-6] [--order 0] [--seed 1]

Classes: self, edge (dihedral 20-180 deg), small-angle edge (1-20 deg), vertex, small-angle vertex (3-16 deg), near
(gap 0.01-0.25 diam), close (gap 1e-5-1e-2), far (gap 0.26-10), contact (vertex on an edge or a face).  Healthy
mesh: vertex, contact pairs meet only at one point (redrawn else).  Shapes:
good (angles > 15 deg), fair (aspect 3-20), thin (aspect 1e2-1e6, reported, not gated).  Error of a pair:
max|Z - Z*| / max(max|Z*|, 1e-3 max|L*|) over the four blocks; truth Z* at order 32, kept only when order 28
agrees within target/10.  Exit 1 when a good or fair pair exceeds --target.
"""
import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir))
import peakmom as pm  # noqa: E402

CLASSES = ('self', 'edge', 'edge-small', 'vertex', 'vertex-small', 'near', 'close', 'far', 'contact')
SHAPES = ('good', 'fair', 'thin')


def rot(axis, ang):
    x, y, z = np.asarray(axis, float)/np.linalg.norm(axis)
    c, s, C = np.cos(ang), np.sin(ang), 1 - np.cos(ang)
    return np.array([[c + x*x*C, x*y*C - z*s, x*z*C + y*s], [y*x*C + z*s, c + y*y*C, y*z*C - x*s],
                     [z*x*C - y*s, z*y*C + x*s, c + z*z*C]])


def normal(P):
    n = np.cross(P[1] - P[0], P[2] - P[0])
    return n/np.linalg.norm(n)


def tri(rng, shape):
    """Diameter-1 triangle: good (angles > 15 deg), fair (height 0.05-0.3), thin (height 1e-6-1e-2)."""
    while True:
        P = rng.normal(size=(3, 3))
        P /= max(np.linalg.norm(P[i] - P[j]) for i in range(3) for j in range(i))
        e = [P[(i + 1) % 3] - P[i] for i in range(3)]
        if min(np.degrees(np.arccos(-e[i] @ e[i - 1]/np.linalg.norm(e[i])/np.linalg.norm(e[i - 1])))
               for i in range(3)) > 15:
            break
    if shape == 'good':
        return P
    e1, n = (P[1] - P[0])/np.linalg.norm(P[1] - P[0]), normal(P)
    h = 10**rng.uniform(np.log10(0.05), np.log10(0.3)) if shape == 'fair' else 10**rng.uniform(-6, -2)
    apex = (rng.uniform(0.2, 0.8), 1.0, 0.5)[rng.integers(3)]
    return np.array([P[0], P[0] + e1, P[0] + apex*e1 + h*np.cross(n, e1)])


def fold(T, ang):
    """Partner on edge (T[1], T[2]) with dihedral opening angle ang (pi: coplanar)."""
    a, b, c = T[1], T[2], T[0]
    ax = b - a
    m = a + ((c - a) @ ax)/(ax @ ax)*ax
    return np.array([b, a, m + rot(ax, np.pi - ang) @ (m - c)])


def dist(A, B):
    g = np.array([(i/8, j/8, 1 - i/8 - j/8) for i in range(9) for j in range(9 - i)])
    return np.sqrt((((g @ A)[:, None] - (g @ B)[None])**2).sum(2)).min()


def offset(rng, T, Q, gap):
    """Q moved along a random direction until its sampled distance to T is gap."""
    for _ in range(200):
        u = rng.normal(size=3)
        u /= np.linalg.norm(u)
        Q2 = Q - Q.mean(0) + T.mean(0) + (gap + 1.5)*u
        d = dist(T, Q2)
        if d > 0:
            Q2 = Q2 - u*(d - gap)
            if abs(dist(T, Q2) - gap) < 0.05*gap:
                break
    return Q2


def inside(T, p, tol=1e-9):
    n = np.cross(T[1] - T[0], T[2] - T[0])
    return all(np.cross(T[(i + 1) % 3] - T[i], p - T[i]) @ n >= -tol*(n @ n) for i in range(3))


def crosses(T, Q, x, tol=1e-9):
    """True if an edge of Q meets T away from x: T and Q pierce or overlap."""
    n = normal(T)
    for i in range(3):
        a, b = Q[i], Q[(i + 1) % 3]
        ha, hb = (a - T[0]) @ n, (b - T[0]) @ n
        if abs(ha) <= tol and abs(hb) <= tol:
            pts = [a + t*(b - a) for t in np.linspace(0, 1, 33)]
        elif ha*hb < 0:
            pts = [a + ha/(ha - hb)*(b - a)]
        else:
            pts = []
        if any(np.linalg.norm(p - x) > 1e-6 and inside(T, p) for p in pts):
            return True
    return False


def partner(rng, cls, T, shape):
    while True:
        Q, x = draw(rng, cls, T, shape)
        if x is None or not (crosses(T, Q, x) or crosses(Q, T, x)):
            return Q


def draw(rng, cls, T, shape):
    """Partner and the one point it may share with T (None: no check)."""
    if cls == 'self':
        return T.copy(), None
        return T.copy()
    if cls in ('edge', 'edge-small'):
        return fold(T, np.radians(rng.uniform(20, 180) if cls == 'edge' else 10**rng.uniform(0, np.log10(20)))), None
    v = rng.integers(3)
    if cls == 'vertex':
        Q = tri(rng, shape)
        return Q - Q[0] + T[v], T[v]
    if cls == 'vertex-small':
        a, n = T[(v + 1) % 3] - T[v], normal(T)
        u, ang = a/np.linalg.norm(a), np.radians(10**rng.uniform(0.5, 1.2))
        r1 = np.cos(ang)*u + np.sin(ang)*(n if rng.random() < 0.5 else np.cross(n, u))
        w = rng.normal(size=3)
        w -= w @ r1*r1
        r2 = np.cos(0.8)*r1 + np.sin(0.8)*w/np.linalg.norm(w)
        return np.array([T[v], T[v] + r1*rng.uniform(0.5, 1), T[v] + r2*rng.uniform(0.5, 1)]), T[v]
    if cls == 'contact':
        Q = tri(rng, shape)
        x = T[v] + rng.uniform(0.2, 0.8)*(T[(v + 1) % 3] - T[v]) if rng.random() < 0.5 else rng.dirichlet([2] * 3) @ T
        return Q - Q[0] + x, x
    lo, hi = dict(near=(-2, np.log10(0.25)), close=(-5, -2), far=(np.log10(0.26), 1))[cls]
    Q = tri(rng, shape) @ rot(rng.normal(size=3), rng.uniform(0, 0.4 if cls != 'far' else np.pi)).T
    return offset(rng, T, Q, 10**rng.uniform(lo, hi)), None


def blocks(T, S, k, order):
    r = pm.tested_pair(T, S, k, ops=pm.L | pm.NL | pm.K | pm.NK, order=order)
    return np.array([r[x] for x in ('L', 'nL', 'K', 'nK')])


def error(Z, ref):
    return np.abs(Z - ref).max()/max(np.abs(ref).max(), 1e-3*np.abs(ref[0]).max())


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--n', type=int, default=12, help='pairs per class (shapes in turn)')
    ap.add_argument('--kd', default='0.5,3,12', help='k times diameter')
    ap.add_argument('--target', type=float, default=1e-6)
    ap.add_argument('--order', type=int, default=0, help='order under test (0: default)')
    ap.add_argument('--seed', type=int, default=1)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    kds = [float(x) for x in a.kd.split(',')]
    worst = {}                                        # (class, shape) -> (error, kd, untrusted truths)
    for cls in CLASSES:
        for i in range(a.n):
            shape = SHAPES[i % 3]
            T = tri(rng, shape)
            S = partner(rng, cls, T, shape)
            for kd in kds:
                ref = blocks(T, S, kd, 32)
                w = worst.setdefault((cls, shape), [0.0, 0.0, 0])
                if error(blocks(T, S, kd, 28), ref) > a.target/10:
                    w[2] += 1
                    continue
                e = error(blocks(T, S, kd, a.order), ref)
                if e > w[0]:
                    w[:2] = e, kd
    print(f"PEAKMOM {'.'.join(map(str, pm.version()))}, order {a.order}, target {a.target:g}, {a.n} pairs a class, "
          f"k diam {a.kd}\n")
    print('| class | ' + ' | '.join(f'{s}: max err (k diam)' for s in SHAPES) + ' |\n|---|---|---|---|')
    fail = []
    for cls in CLASSES:
        cells = []
        for s in SHAPES:
            e, kd, bad = worst[cls, s]
            cells.append(f'{e:.1e} ({kd:g})' + (f', {bad} no truth' if bad else ''))
            if s != 'thin' and e > a.target:
                fail.append(f'{cls} {s}')
        print(f'| {cls} | ' + ' | '.join(cells) + ' |')
    print('\n' + (f'above target: {", ".join(fail)}' if fail else 'every good and fair pair within target'))
    sys.exit(1 if fail else 0)
