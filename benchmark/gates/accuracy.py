"""Accuracy of the default orders on a seeded corpus of tested pairs (L, nL, K, nK) against truth.py.

    python accuracy.py [--n 12] [--kd 1,2,4,8,16,24] [--p 1] [--loss 0,45,90] [--target 1e-6] [--order 0] [--seed 1]

n pairs for each class and |k| diam (diam: the larger one; the defaults are the tops of the order bands).  p 1: RWG;
p 2, 3: RT(p) tables.  arg k by turns from --loss, less where |Im k| diam would pass 12.
Shapes, by turns: good (angles > 15 deg), fair (aspect 3-20).  The two triangles are independent: own shape, own
vertex order, and half of the pairs of unlike size (ratio to 0.01; vertex, 0.1).
Classes: self, edge (dihedral 20-180 deg), edge-small (1-20 deg), vertex, vertex-small (3-16 deg), near (gap 0.01-0.25
diam), close (1e-4-1e-2, not face to face), slit (coplanar, side by side, gap 1e-3-0.1), far-R (gap R to the next row
of the far table).
Vertex and edge pairs meet only at the shared vertices (redrawn else).
Error of a pair: max|Z - Z*| / max(max|Z*|, 1e-3 max|L*|) over the four blocks.  A pair above target is checked again
with a finer truth; a truth that then moves by more than target/10 fails too.  Exit 1: a pair above target.
"""
import argparse
import importlib.util
import os
import sys

os.environ.update(OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1')      # one process per core
import concurrent.futures

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, os.pardir, os.pardir, 'kernel'))
sys.path += [os.path.join(HERE, os.pardir, d) for d in ('curved', 'mom_core')]
import peakmom as pm
import rt
import truth

_spec = importlib.util.spec_from_file_location('curved_accuracy',
                                               os.path.join(HERE, os.pardir, 'curved', 'accuracy.py'))
ca = importlib.util.module_from_spec(_spec)       # curved/accuracy.py: same name as this script
_spec.loader.exec_module(ca)
error, rot = ca.error, ca.rot

FAR = (0.25, 0.35, 0.5, 0.75, 1, 1.5, 3, 10)      # frz_r of pm_moments
CLASSES = ('self', 'edge', 'edge-small', 'vertex', 'vertex-small', 'near', 'close', 'slit') + tuple(
    f'far-{r:g}' for r in FAR[:-1])
SHAPES = ('good', 'fair')


def normal(P):
    n = np.cross(P[1] - P[0], P[2] - P[0])
    return n/np.linalg.norm(n)


def tri(rng, shape):
    """Diameter-1 triangle, random vertex order: good (angles > 15 deg) or fair (height 0.05-0.3)."""
    P = ca.tri(rng, shape, 15)
    if shape == 'good':
        return P
    e1, n = (P[1] - P[0])/np.linalg.norm(P[1] - P[0]), normal(P)
    apex = (rng.uniform(0.2, 0.8), 1.0, 0.5)[rng.integers(3)]
    h = 10**rng.uniform(np.log10(0.05), np.log10(0.3))
    P = np.array([P[0], P[0] + e1, P[0] + apex*e1 + h*np.cross(n, e1)])[rng.permutation(3)]
    return P/truth.diam(P)


def on_edge(P, i):
    """P in its plane: edge i from 0 along x, third vertex at y > 0."""
    a, b, c = np.roll(P, -i, 0)
    e = (b - a)/np.linalg.norm(b - a)
    x = (c - a) @ e
    return np.array([[0, 0, 0], [np.linalg.norm(b - a), 0, 0], [x, np.linalg.norm(c - a - x*e), 0]])


def size(rng, low):
    """1 for half of the draws, else log-uniform in (low, 1)."""
    return 1.0 if rng.random() < 0.5 else 10**rng.uniform(np.log10(low), 0)


def inside(T, p, tol=1e-9):
    n = np.cross(T[1] - T[0], T[2] - T[0])
    return all(np.cross(T[(i + 1) % 3] - T[i], p - T[i]) @ n >= -tol*(n @ n) for i in range(3))


def dist(A, B):
    """Distance of two triangles that do not cross: vertex to face or edge, edge to edge."""
    d = min(truth.seg_dist(A, B).min(), truth.seg_dist(B, A).min())
    for P, Q in ((A, B), (B, A)):
        n = normal(P)
        for q in Q:
            h = (q - P[0]) @ n
            if abs(h) < d and inside(P, q - h*n):
                d = abs(h)
    for i in range(3):
        for j in range(3):
            u, v, w = A[i - 1] - A[i], B[j - 1] - B[j], A[i] - B[j]
            c = np.cross(u, v)
            cc = c @ c
            if cc > 1e-20*(u @ u)*(v @ v):
                s, t = np.cross(v, w) @ c/cc, np.cross(u, w) @ c/cc
                if 0 <= s <= 1 and 0 <= t <= 1:
                    d = min(d, abs(w @ c)/np.sqrt(cc))
    return d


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


def hinge(rng, cls, T, shape):
    """Partner on a random edge of T: own shape, scaled to the edge."""
    ang = np.radians(rng.uniform(20, 180) if cls == 'edge' else 10**rng.uniform(0, np.log10(20)))
    a, b, c = np.roll(T, -rng.integers(3), 0)
    Q = on_edge(tri(rng, shape), rng.integers(3))
    e = (b - a)/np.linalg.norm(b - a)
    m = c - a - (c - a) @ e*e
    m = np.cos(ang)*m/np.linalg.norm(m) + np.sin(ang)*normal(T)
    s = np.linalg.norm(b - a)/Q[1, 0]
    return np.array([a, b, a + s*(Q[2, 0]*e + Q[2, 1]*m)])


def fan(rng, cls, T, shape):
    """Partner on a random vertex of T; vertex-small: 3-16 deg from an edge of T."""
    v = rng.integers(3)
    while True:
        if cls == 'vertex':
            Q = tri(rng, shape)
            r1, r2 = Q[1] - Q[0], Q[2] - Q[0]
        else:
            a, n = T[(v + 1) % 3] - T[v], normal(T)
            u, ang = a/np.linalg.norm(a), np.radians(10**rng.uniform(0.5, 1.2))
            r1 = np.cos(ang)*u + np.sin(ang)*(n if rng.random() < 0.5 else np.cross(n, u))
            w = rng.normal(size=3)
            w -= w @ r1*r1
            r2 = (np.cos(0.8)*r1 + np.sin(0.8)*w/np.linalg.norm(w))*rng.uniform(0.5, 1)
            r1 = r1*rng.uniform(0.5, 1)
        s = size(rng, 0.1)
        Q = np.array([T[v], T[v] + s*r1, T[v] + s*r2])
        if not (crosses(T, Q, T[v]) or crosses(Q, T, T[v])):
            return Q


def apart(rng, cls, T, shape):
    """T and a partner at a given gap: any position, face to face or coplanar; slit: edges side by side."""
    T, Q = on_edge(T, rng.integers(3)), on_edge(tri(rng, shape), rng.integers(3))
    Q = Q*size(rng, 0.01)
    if cls == 'slit':
        Q = Q*[1, -1, 1] + [rng.uniform(-0.8*Q[1, 0], 0.8*T[1, 0]), -10**rng.uniform(-3, -1), 0]
    else:
        far = FAR.index(float(cls[4:])) if 'far' in cls else None
        r = 10**(rng.uniform(-2, np.log10(0.25)) if cls == 'near' else rng.uniform(-4, -2)) if far is None else (
            FAR[far]*1.0001 if rng.random() < 0.5 else rng.uniform(*FAR[far:far + 2]))
        mode = rng.integers(3) if cls != 'close' else 2*rng.integers(2)       # truth of close faces: too dear
        Q = Q @ (rot(rng.normal(size=3), rng.uniform(0, np.pi)) if mode == 0
                 else rot([0, 0, 1], rng.uniform(0, 2*np.pi))).T
        u = rng.normal(size=3)*[(1, 1, 1), (0.05, 0.05, 1), (1, 1, 0)][mode]
        u /= np.linalg.norm(u)
        Q += T.mean(0) - Q.mean(0) + (r + 2)*u
        for _ in range(500):                               # slide in; a step never passes the gap
            step = dist(T, Q) - r
            if step < 1e-5*r:
                break
            Q = Q - step*u
    R, x = rot(rng.normal(size=3), rng.uniform(0, np.pi)), rng.normal(size=3)
    T, Q = T @ R.T + x, Q @ R.T + x
    return (T, Q) if rng.random() < 0.5 else (Q, T)


def draw(rng, cls, shape):
    """Random pair of class cls; the larger diameter is about 1."""
    T = tri(rng, shape)
    if cls == 'self':
        return T, T.copy()
    if cls[:4] in ('edge', 'vert'):
        Q = (hinge if cls[:4] == 'edge' else fan)(rng, cls, T, shape)[rng.permutation(3)]
        return (T, Q) if rng.random() < 0.5 else (Q, T)
    return apart(rng, cls, T, shape)


def tables(T, p):
    """fk, df, dnxf of RWG (p 1) or RT(p) at the nodes."""
    if p == 1:
        s = np.array([np.linalg.norm(T[i - 2] - T[i - 1]) for i in range(3)])/truth.area2(T)
        return s[:, None, None]*(T[None] - T[:, None]), np.tile(2*s[:, None], 3), np.zeros((3, 3))
    val, jac = rt.RT(p).eval(rt.nodes(p))
    f, d, dn, _, _ = rt.physical(T[None], val, jac, len(val), p)
    return f[0], d[0], dn[0]


def blocks(T, S, k, order, p=1, tab=(None, None)):
    kw = {} if p == 1 else dict(fam=(pm.TABLES, pm.TABLES), p=p, nbf=(len(tab[0][0]), len(tab[1][0])), tables=tab)
    r = pm.tested_pair(T, S, k, ops=pm.L | pm.NL | pm.K | pm.NK, order=order, **kw)
    return np.array([r[x] for x in ('L', 'nL', 'K', 'nK')])


def pair(job):
    """Error of one pair; inf if the last two truths differ."""
    cls, p, kd, i, turn, a = job
    rng = np.random.default_rng([a.seed, CLASSES.index(cls), p, round(1000*kd), i])
    T, S = draw(rng, cls, SHAPES[i % 2])
    arg = min(np.radians(a.loss[turn % len(a.loss)]), np.arcsin(min(1, 12/kd)))
    k = 0.9999*kd/max(truth.diam(T), truth.diam(S))*np.exp(1j*arg)
    kind = 'far' if 'far' in cls else 'near' if cls in ('near', 'close', 'slit') else 'touch'
    tab = tables(T, p), tables(S, p)
    ref, z = truth.blocks(kind, T, S, k, p, *tab), blocks(T, S, k, a.order, p, tab)
    e = error(z, ref)
    for level in (1, 2):
        if not e <= a.target:
            ref, last = truth.blocks(kind, T, S, k, p, *tab, level=level), ref
            e = error(z, ref) if error(last, ref) <= a.target/10 else np.inf
    return e, f'{kd:g}, {np.degrees(arg):.0f}'


def floats(s):
    return [float(x) for x in s.split(',')]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--n', type=int, default=12, help='pairs per class and |k| diam (shapes by turns)')
    ap.add_argument('--kd', type=floats, default='1,2,4,8,16,24', help='|k| times the larger diameter')
    ap.add_argument('--p', type=floats, default='1', help='orders: 1 RWG, 2, 3 RT(p) tables')
    ap.add_argument('--loss', type=floats, default='0,45,90', help='arg k in degrees, by turns')
    ap.add_argument('--target', type=float, default=1e-6)
    ap.add_argument('--order', type=int, default=0, help='order under test (0: default)')
    ap.add_argument('--seed', type=int, default=1)
    ap.add_argument('--classes', default=','.join(CLASSES))
    a = ap.parse_args(argv)
    jobs = [(cls, int(p), kd, i, j + i//2 + c, a) for c, cls in enumerate(a.classes.split(',')) for p in a.p
            for j, kd in enumerate(a.kd) for i in range(a.n)]
    with concurrent.futures.ProcessPoolExecutor(os.cpu_count()) as ex:
        res = list(ex.map(pair, jobs, chunksize=4))
    worst = {}                                             # (class, shape, p) -> (error, kd and arg k)
    for (cls, p, _, i, _, _), r in zip(jobs, res):
        worst[cls, SHAPES[i % 2], p] = max(worst.get((cls, SHAPES[i % 2], p), (-1.0, '')), r)
    print(f"PEAKMOM {'.'.join(map(str, pm.version()))}, order {a.order}, target {a.target:g}, {len(jobs)} pairs\n")
    cols = [(s, int(p)) for p in a.p for s in SHAPES[:a.n]]
    print('| class | ' + ' | '.join(f'{s}, p {p}: max err (k diam, arg k)' for s, p in cols) + ' |')
    print('|---|' + '---|'*len(cols))
    for cls in a.classes.split(','):
        print(f'| {cls} | ' + ' | '.join('{:.1e} ({})'.format(*worst[cls, s, p]) for s, p in cols) + ' |')
    bad = sum(e > a.target for e, _ in res)
    print(f'\n{bad} pairs above target' + (', inf: no converged truth' if any(np.isinf(e) for e, _ in res) else ''))
    return int(bad > 0)


if __name__ == '__main__':
    sys.exit(main())
