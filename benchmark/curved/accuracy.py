"""Frozen orders of the Python prototype on a seeded corpus of pairs of quadratic triangles (L, nL, K, nK).
No library call; the library is tested against it.

    python3 accuracy.py [--n 6] [--kd 0.5,3,12] [--p 2] [--target 1e-6] [--seed 1]

Classes and shapes as benchmark/gates/accuracy.py.  Each triangle of diameter 1 lies on a quadric with
principal curvatures up to corpus.CURV (the 80-triangle icosphere has 0.6).  Error of a pair:
max|Z - Z*| / max(max|Z*|, 1e-3 max|L*|) over the four blocks; truth Z* at high orders, kept only when a
second high order agrees within target/10.
"""
import argparse
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, os.pardir, 'mom_core'))
sys.path.append(os.path.join(HERE, os.pardir, 'gates'))    # last: it has an accuracy.py too
import orders
from basis import Space
from corpus import curved, error, rot, tri
from solver import pair_blocks

CLASSES = ('self', 'edge', 'edge-small', 'vertex', 'near', 'far')
SHAPES = ('regular', 'skew')
OPS = ('L', 'nL', 'K', 'nK')


def fold(T, ang):
    """Partner on edge (T[1], T[2]) with dihedral opening angle ang (pi: coplanar)."""
    a, b, c = T[1], T[2], T[0]
    ax = b - a
    m = a + ((c - a) @ ax)/(ax @ ax)*ax
    return np.array([b, a, m + rot(ax, np.pi - ang) @ (m - c)])


def sample(mesh, t, n=8):
    g = np.array([(i/n, j/n) for i in range(n + 1) for j in range(n + 1 - i)])
    return mesh.y(np.array([t]), g)[0]


def gap(mesh):
    return np.sqrt(((sample(mesh, 0)[:, None] - sample(mesh, 1)[None])**2).sum(2)).min()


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
