"""Accuracy of the frozen curved orders on a seeded corpus of pairs of quadratic triangles (L, nL, K, nK).

    python3 accuracy.py [--n 6] [--kd 0.5,3,12] [--p 2] [--target 1e-6] [--seed 1]

Classes and shapes as benchmark/gates/accuracy.py.  Each triangle of diameter 1 lies on a quadric with
principal curvatures up to CURV (the 80-triangle icosphere has 0.6).  Error of a pair:
max|Z - Z*| / max(max|Z*|, 1e-3 max|L*|) over the four blocks; truth Z* at high orders, kept only when a
second high order agrees within target/10.
"""
import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, 'mom_core'))
import orders  # noqa: E402
from basis import Space  # noqa: E402
from geometry import Mesh  # noqa: E402
from solver import pair_blocks  # noqa: E402

CLASSES = ('self', 'edge', 'edge-small', 'vertex', 'near', 'far')
SHAPES = ('regular', 'skew')
OPS = ('L', 'nL', 'K', 'nK')
CURV, BEND = 0.6, 0.02


def rot(axis, ang):
    x, y, z = np.asarray(axis, float)/np.linalg.norm(axis)
    c, s, C = np.cos(ang), np.sin(ang), 1 - np.cos(ang)
    return np.array([[c + x*x*C, x*y*C - z*s, x*z*C + y*s], [y*x*C + z*s, c + y*y*C, y*z*C - x*s],
                     [z*x*C - y*s, z*y*C + x*s, c + z*z*C]])


def fold(T, ang):
    """Partner on edge (T[1], T[2]) with dihedral opening angle ang (pi: coplanar)."""
    a, b, c = T[1], T[2], T[0]
    ax = b - a
    m = a + ((c - a) @ ax)/(ax @ ax)*ax
    return np.array([b, a, m + rot(ax, np.pi - ang) @ (m - c)])


def tri(rng, shape, lo=None, hi=61):
    """Diameter-1 triangle with least angle in (lo, hi) deg; shape regular: (30, 61), skew: (15, 30)."""
    if lo is None:
        lo, hi = (30, 61) if shape == 'regular' else (15, 30)
    while True:
        P = rng.normal(size=(3, 3))
        P /= max(np.linalg.norm(P[i] - P[j]) for i in range(3) for j in range(i))
        e = [P[(i + 1) % 3] - P[i] for i in range(3)]
        if lo < min(np.degrees(np.arccos(-e[i] @ e[i - 1]/np.linalg.norm(e[i])/np.linalg.norm(e[i - 1])))
                    for i in range(3)) < hi:
            return P


def sample(mesh, t, n=8):
    g = np.array([(i/n, j/n) for i in range(n + 1) for j in range(n + 1 - i)])
    return mesh.y(np.array([t]), g)[0]


def gap(mesh):
    return np.sqrt(((sample(mesh, 0)[:, None] - sample(mesh, 1)[None])**2).sum(2)).min()


def curved(T, Q, scale, rnd):
    """Mesh of T and, if not None, Q (shared vertices equal).  Triangle t lies on a quadric of principal
    curvatures scale * CURV * rnd[t, :2] (diameter 1) about its plane, so the mid-edge node of edge e is
    off the chord by e^T K e / 8 along the normal; its edges also bend in the plane by up to BEND of
    the height.  A shared edge takes the node of T."""
    P, index = [], []
    for v in (T if Q is None else np.concatenate([T, Q])):
        hit = [i for i, p in enumerate(P) if np.linalg.norm(p - v) < 1e-12]
        index.append(hit[0] if hit else len(P))
        if not hit:
            P.append(v)
    tris = np.array(index).reshape(-1, 3)
    nodes, mid = {}, np.zeros((len(tris), 3, 3))
    for t, V in enumerate(np.array(P)[tris]):
        e1 = (V[1] - V[0])/np.linalg.norm(V[1] - V[0])
        n = np.cross(e1, V[2] - V[0])
        height = np.linalg.norm(n)/max(np.linalg.norm(V[i] - V[i - 1]) for i in range(3))
        n /= np.linalg.norm(n)
        e2 = np.cross(n, e1)
        c, s_ = np.cos(np.pi*rnd[t, 2]), np.sin(np.pi*rnd[t, 2])
        K = scale*CURV*(rnd[t, 0]*np.outer([c, s_], [c, s_]) + rnd[t, 1]*np.outer([-s_, c], [-s_, c]))
        for l in range(3):
            a, b = tris[t, (l + 1) % 3], tris[t, (l + 2) % 3]
            e = P[b] - P[a]
            ee = np.array([e @ e1, e @ e2])
            inplane = np.cross(n, e)/np.linalg.norm(e)
            mid[t, l] = nodes.setdefault((min(a, b), max(a, b)), (P[a] + P[b])/2 + (ee @ K @ ee)/8*n
                                         + BEND*scale*height*rnd[t, 3 + l]*inplane)
    return Mesh(np.array(P), tris, mid=mid)


def draw(rng, cls, shape):
    """Mesh of one pair (triangle 0 against the last triangle) and its distance r = gap / diameter."""
    T = tri(rng, shape)
    rnd = rng.uniform(-1, 1, (2, 6))
    if cls == 'self':
        return curved(T, None, 1.0, rnd), 0.0
    if cls in ('edge', 'edge-small'):
        ang = np.radians(rng.uniform(20, 180) if cls == 'edge' else rng.uniform(5, 20))
        return curved(T, fold(T, ang), min(1.0, ang), rnd), 0.0            # a narrow wedge leaves less room
    if cls == 'vertex':
        while True:
            Q = tri(rng, shape)
            mesh = curved(T, Q - Q[0] + T[rng.integers(3)], 1.0, rnd)
            d = np.sqrt(((sample(mesh, 0)[:, None] - sample(mesh, 1)[None])**2).sum(2))
            if (d < 0.05).sum() == 1:                           # healthy: only the shared vertex is close
                return mesh, 0.0
    lo, hi = dict(near=(np.log10(0.02), np.log10(0.25)), far=(np.log10(0.26), 1))[cls]
    r = 10**rng.uniform(lo, hi)
    Q = tri(rng, shape) @ rot(rng.normal(size=3), rng.uniform(0, 0.4 if cls == 'near' else np.pi)).T
    while True:
        u = rng.normal(size=3)
        u /= np.linalg.norm(u)
        Q2 = Q - Q.mean(0) + T.mean(0) + (r + 1.5)*u
        for _ in range(4):                                      # slide along u to the wanted gap
            Q2 = Q2 - u*(gap(curved(T, Q2, min(1.0, 4*r), rnd)) - r)
        mesh = curved(T, Q2, min(1.0, 4*r), rnd)
        if abs(gap(mesh) - r) < 0.1*r:
            return mesh, r


def blocks(mesh, cls, p, k, o):
    """Blocks of triangle 0 against the last triangle with the orders o: (4, nbf, nbf)."""
    B = pair_blocks(Space(mesh, p), k, np.array([[0, mesh.nt - 1]]), cls.split('-')[0], OPS, o)
    return np.array([B[op][0] for op in OPS])


def error(Z, ref):
    return np.abs(Z - ref).max()/max(np.abs(ref).max(), 1e-3*np.abs(ref[0]).max())


TRUTH = (dict(touch=(18, 18, 18), Q=(2, 3), outer=16, rem=(14, 14), far=20),
         dict(touch=(15, 15, 15), Q=(3, 4), outer=14, rem=(12, 12), far=16))


def run(n, kds, p, target, seed, table=orders.frozen, classes=CLASSES, truth=TRUTH):
    """Worst error per (class, shape): [error, kd, untrusted truths]."""
    rng = np.random.default_rng(seed)
    worst = {}
    for cls in classes:
        for i in range(n):
            shape = SHAPES[i % 2]
            mesh, r = draw(rng, cls, shape)
            for kd in kds:
                w = worst.setdefault((cls, shape), [0.0, 0.0, 0])
                ref = blocks(mesh, cls, p, kd, truth[0])
                if error(blocks(mesh, cls, p, kd, truth[1]), ref) > target/10:
                    w[2] += 1
                    continue
                e = error(blocks(mesh, cls, p, kd, table(cls.split('-')[0], kd, r, p)), ref)
                if e > w[0]:
                    w[:2] = e, kd
    return worst


def report(worst):
    rows = ['| class | ' + ' | '.join(f'{s}: max err (k diam)' for s in SHAPES) + ' |', '|---|---|---|']
    for cls in dict.fromkeys(c for c, _ in worst):
        cells = [f'{w[0]:.1e} ({w[1]:g})' + (f', {w[2]} untrusted' if w[2] else '')
                 for w in (worst[cls, s] for s in SHAPES if (cls, s) in worst)]
        rows.append(f'| {cls} | ' + ' | '.join(cells) + ' |')
    return '\n'.join(rows)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--n', type=int, default=6, help='pairs per class (shapes in turn)')
    ap.add_argument('--kd', default='0.5,3,12', help='k times diameter')
    ap.add_argument('--p', type=int, default=2)
    ap.add_argument('--target', type=float, default=1e-6)
    ap.add_argument('--seed', type=int, default=1)
    ap.add_argument('--classes', default=','.join(CLASSES))
    a = ap.parse_args(argv)
    print(report(run(a.n, [float(x) for x in a.kd.split(',')], a.p, a.target, a.seed, classes=a.classes.split(','))))


if __name__ == '__main__':
    main()
