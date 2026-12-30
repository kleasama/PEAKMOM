"""Accuracy of the curved kernel at its default orders on a seeded corpus against truth_curved.py.

    python accuracy_curved.py [--n 12] [--kd 0.5,2,4,8,12,16] [--loss 0,17] [--target 1e-6] [--order 0] [--seed 1]

n cases for each class and |k| diam (diam: larger chord diameter; the defaults are the tops of the order bands).
p 1 to 3, source plain or n x f, arg k from --loss: by turns.  RT(p) tables; quantities: pair L, nL, K, nK; point A,
phi, grad phi, C; wave: moments of f and n x f in 4 directions.
Shapes, by turns: good (angles > 15 deg), fair (height 0.12-0.3).  The two triangles are independent, as in accuracy.py;
each lies on its own quadric, a common edge has one mid node.  Free mid nodes of moved, slit, point and wave also move
along the surface, by up to 0.1 diam.
Classes: self, edge (wedge 20-180 deg), edge-small (10-20 deg), vertex, vertex-small (30-60 deg), near (gap 0.01-0.25
diam), moved (near, mid nodes moved), close (1e-3-1e-2, not face to face), slit (coplanar, side by side), stack
(two sheets, gap 3e-3-2e-2), far, point (0.01-3 diam off the source), wave, edge-open (the pairs of open_n in
pm_curved, mid nodes moved), skew (self, edge, vertex by turns, mid nodes moved by up to 0.1 chord, 0.2 height).
Range (handbook tab:cv-range; else redrawn): height >= 0.12 diam, Jacobian ratio >= 0.6, sagitta <= 0.2 chord, angle
between the surfaces at a common vertex >= 30 deg, at a common edge >= 10 deg (15 deg if a height < 0.3);
skew: >= 45, 30 deg.
Error and second check of the truth as in accuracy.py.  Exit 1: a case above target.
"""
import argparse
import functools
import os
import sys

import accuracy as flat                                    # first: one BLAS thread, paths
import corpus
import numpy as np
import truth
import truth_curved as tc
from accuracy import pm
from engine import curved_tables

import concurrent.futures

FAR = (0.25, 0.3, 0.35, 0.5, 1, 1.5, 3, 10)                # far_r of pm_corders
CLASSES = ('self', 'edge', 'edge-small', 'vertex', 'vertex-small', 'near', 'moved', 'close', 'slit', 'stack', 'far',
           'point', 'wave', 'edge-open', 'skew')
GRID = np.array([(i, j) for i in range(9) for j in range(9 - i)])/8
Q_MIN, J_MIN, SAG_MAX, MOVE = 0.12, 0.6, 0.2, 0.1
SKEW = 0.1, 0.2                                            # shift of a mid node in the plane / chord, / height
OPEN = 0.45, 0.05, 80, 0.02                               # open_q, open_s, open_a, open_t of pm_corders


def height(T):
    """Least height / diameter."""
    return truth.area2(T)/truth.diam(T)**2


@functools.lru_cache(None)
def tables(p):
    """RT(p) at the nodes: fh (nbf, M, 2), dh (nbf, M)."""
    m = (p + 1)*(p + 2)//2
    fh, dh = curved_tables(p)
    return fh.reshape(-1, m, 2), dh.reshape(-1, m)


def side(x, p=1, rot=False):
    return tc.Side(x, p, *tables(p), rot)


def sagitta(x):
    """Largest shift of a mid node / chord."""
    v = x[:3]
    return max(np.linalg.norm(x[3 + i] - (v[i - 1] + v[i - 2])/2)/np.linalg.norm(v[i - 1] - v[i - 2]) for i in range(3))


def in_plane(x):
    """x with its mid nodes projected on the chord plane."""
    n = flat.normal(x[:3])
    return x - np.outer((x - x[0]) @ n, n)


def healthy(x):
    J = np.linalg.norm(np.cross(*side(x).tangents(GRID)), axis=1)
    return height(x[:3]) >= Q_MIN and J.min() >= J_MIN*J.max() and sagitta(x) <= SAG_MAX


def move(rng, x, amp):
    """x with its mid nodes moved in the chord plane."""
    d = rng.uniform(-amp, amp, (3, 3))*truth.diam(x[:3])
    n = flat.normal(x[:3])
    return np.concatenate([x[:3], x[3:] + d - np.outer(d @ n, n)])


def angles(xt, xs):
    """Least angle (deg) of two surfaces with a common vertex or edge there: chords from the common vertex, or the
    conormals along the common edge."""
    share = [(i, j) for i in range(3) for j in range(3) if (xt[i] == xs[j]).all()]
    if len(share) == 1:
        u = tc.CORNER + np.linspace(0, 1, 17)[:, None, None]*(np.roll(tc.CORNER, -1, 0) - tc.CORNER)
        d = []
        for x, i in zip((xt, xs), share[0]):
            y = np.concatenate([side(x).y(r*u.reshape(-1, 2) + (1 - r)*tc.CORNER[i]) for r in (0.02, 0.3, 1)]) - x[i]
            r = np.linalg.norm(y, axis=1)
            d.append(y[r > 1e-9]/r[r > 1e-9, None])
        return np.degrees(np.arccos(min(1, (d[0] @ d[1].T).max())))
    t, m = np.linspace(0, 1, 9)[:, None], []
    for x, i, j in zip((xt, xs), *share):
        u = tc.CORNER[i] + t*(tc.CORNER[j] - tc.CORNER[i])
        a, b = side(x).tangents(u)
        o = tc.CORNER[3 - i - j] - u                       # into the triangle
        v, e = o[:, :1]*a + o[:, 1:]*b, np.diff(tc.CORNER[[i, j]], axis=0)
        e = e[:, :1]*a + e[:, 1:]*b
        v = v - (tc.dot(v, e)/tc.dot(e, e))[:, None]*e
        m.append(v/np.linalg.norm(v, axis=1)[:, None])
    return np.degrees(np.arccos(np.clip(tc.dot(*m), -1, 1))).min()


def gap(xt, xs):
    """Distance of the curved triangles / larger diameter: samples, then projections to and fro."""
    T, S = side(xt), side(xs)
    y = T.y(np.array([(i, j) for i in range(13) for j in range(13 - i)])/12)
    u, d = tc.closest(S, y)
    i = d.argsort()[:8]
    for _ in range(4):
        u, _ = tc.closest(T, S.y(u[i] if len(u) > 8 else u))
        u, d = tc.closest(S, T.y(u))
    return d.min()/max(truth.diam(xt[:3]), truth.diam(xs[:3]))


def flat_pair(rng, cls, shape):
    """Chord triangles, the larger diameter about 1, and the scale of their curvature."""
    if cls == 'vertex-small':
        while True:
            T, Q = flat.draw(rng, 'vertex', shape)
            if angles(*(corpus.curved(P, None, 0, np.zeros((1, 6))).nodes[0] for P in (T, Q))) < 60:
                return T, Q, 1
    if cls == 'edge-open':
        low = OPEN[0] if rng.random() < 0.5 else 0.65      # the two rows of open_n
        while True:
            T, Q = flat.draw(rng, 'edge', 'good')
            if min(height(T), height(Q)) >= low:
                return T, Q, rng.uniform(0, 0.7)
    if cls[:4] in ('edge', 'vert'):
        T, Q = flat.draw(rng, cls, shape)
        return T, Q, 1 if cls != 'edge-small' else 0.2
    if cls == 'stack':                                     # sheets over each other
        T, h = flat.on_edge(flat.tri(rng, shape), 0), 10**rng.uniform(-2.5, -1.7)
        Q = T if rng.random() < 0.3 else flat.on_edge(flat.tri(rng, shape), rng.integers(3))
        s = [rng.uniform(-0.3, 0.3), rng.uniform(-0.3, 0.3), h]
        return T, (Q if rng.random() < 0.5 else Q[::-1]) + s, 0
    if cls == 'far':
        cls = f'far-{(0.25, 0.35, 0.5, 1, 1.5, 3)[rng.integers(6)]:g}'
    T, Q = flat.draw(rng, 'near' if cls == 'moved' else cls, shape)
    d = min(flat.dist(T, Q), 1)
    return T, Q, min(1, 4*d) if cls != 'slit' else 0


def skewed(x):
    """Largest shift of a mid node in the plane of the chords / least height."""
    v, y = x[:3], in_plane(x)
    return max(np.linalg.norm(y[3 + i] - (v[i - 1] + v[i - 2])/2) for i in range(3))/(height(v)*truth.diam(v))


def skew(rng, shape):
    """Touching pair with mid nodes moved in the plane, within SKEW."""
    cls = ('self', 'edge', 'vertex')[rng.integers(3)]
    while True:
        T = flat.tri(rng, shape)
        T, Q, _ = (T, T, 1) if cls == 'self' else flat_pair(rng, cls, shape)
        xt, xs = corpus.curved(T, None if cls == 'self' else Q, 1, rng.uniform(-1, 1, (2, 6))).nodes[[0, -1]]
        amp = SKEW[1]*min(height(T), height(Q))*rng.random()
        yt, ys = move(rng, xt, amp), move(rng, xs, amp)
        if cls == 'self':
            ys = yt
        for i, j in np.argwhere((xt[3:, None] == xs[None, 3:]).all(2)):
            ys[3 + j] = yt[3 + i]
        if not (healthy(yt) and healthy(ys)) or max(map(skewed, (yt, ys))) > SKEW[1] or max(
                sagitta(in_plane(yt)), sagitta(in_plane(ys))) > SKEW[0]:
            continue
        if cls == 'self' or angles(yt, ys) >= (30 if cls == 'edge' else 45):
            return yt, ys


def draw(rng, cls, shape):
    """Nodes (6, 3) of a random pair of class cls in the range of the contract."""
    if cls == 'skew':
        return skew(rng, shape)
    while True:
        if cls in ('self', 'point', 'wave'):
            x = corpus.curved(flat.tri(rng, shape), None, 1, rng.uniform(-1, 1, (1, 6))).nodes[0]
            x = move(rng, x, 0 if cls == 'self' else MOVE*rng.random())
            if healthy(x):
                return x, x
            continue
        T, Q, scale = flat_pair(rng, cls, shape)
        if min(height(T), height(Q)) < Q_MIN:
            continue
        xt, xs = corpus.curved(T, Q, scale, rng.uniform(-1, 1, (2, 6))).nodes
        if cls in ('moved', 'slit'):
            amp = MOVE*rng.random()
            xt, xs = move(rng, xt, amp), move(rng, xs, amp)
        if cls == 'edge-open':
            i, j = next((i, j) for i in range(3, 6) for j in range(3, 6) if (xt[i] == xs[j]).all())
            amp = OPEN[3]*rng.random()
            xt, xs = move(rng, xt, amp), move(rng, xs, amp)
            xs[j] = xt[i]                                  # the common mid node
            if (max(sagitta(xt), sagitta(xs)) > OPEN[1] or
                    max(sagitta(in_plane(xt)), sagitta(in_plane(xs))) > OPEN[3]):
                continue
        if not (healthy(xt) and healthy(xs)):
            continue
        if cls[:4] in ('edge', 'vert'):
            low = {'edge-open': OPEN[2], 'vertex': 30, 'vertex-small': 30}.get(
                cls, 15 if min(height(T), height(Q)) < 0.3 else 10)
            if angles(xt, xs) >= low:
                return xt, xs
            continue
        lo, hi = {'far': (0.25, 11), 'close': (1e-3, 0.02), 'slit': (1e-3, 0.25), 'stack': (2e-3, 0.03)}.get(
            cls, (0.01, 0.25))
        if lo <= gap(xt, xs) <= hi:
            return xt, xs


def off(rng, x):
    """A point 0.01 to 3 diameters off the triangle x: above or beside."""
    S = side(x)
    l = rng.dirichlet((1, 1, 1))
    y, (a, b) = S.y(l[1:]), S.tangents(l[1:])
    n = np.cross(a, b)
    n = n/np.linalg.norm(n) if rng.random() < 0.5 else rng.normal(size=3)*(1, 1, 0.1) @ np.array(
        [a/np.linalg.norm(a), np.cross(n, a)/np.linalg.norm(np.cross(n, a)), n/np.linalg.norm(n)])
    r = 10**rng.uniform(-2, np.log10(3))
    t = np.linspace(0, 5, 400)[:, None]*n/np.linalg.norm(n)
    d = tc.closest(S, y + t)[1]
    i = np.nonzero(d < r)[0].max()                         # last sample nearer than r
    return (y + t[min(i + 1, 399)])[None]


def worst(z, ref):
    return max(np.abs(a - b).max()/np.abs(b).max() for a, b in zip(z, ref))


def kernel(cls, x, k, p, rot, order, q):
    nbf, tab, fam = p*(p + 2), tables(p), pm.NXTABLES if rot else pm.TABLES
    if cls == 'point':
        r = pm.point_curved(x[0], k, q, fam, p, nbf, tab, order)
        return [r[c] for c in ('A', 'Phi', 'gradPhi', 'C')]
    if cls == 'wave':
        return [pm.pw_curved(x[0], k, q, pm.TABLES, p, nbf, tab, r, order) for r in (False, True)]
    r = pm.tested_pair_curved(*x, k, 15, (pm.TABLES, fam), p, (nbf, nbf), (tab, tab), order)
    return np.array([r[c] for c in ('L', 'nL', 'K', 'nK')])


def true(cls, x, k, p, rot, q, level):
    if cls == 'point':
        v = tc.potentials(side(x[0], p, rot), q, k, (14, 20, 28, 36)[level])
        return [v[..., :3], v[..., 3], v[..., 4:7], v[..., 7:]]
    if cls == 'wave':
        b, w = truth.collapsed((16, 24, 30, 36)[level])
        r = []
        for turn in (False, True):
            y, f, _, _ = side(x[0], p, turn).fields(b[:, 1:])
            r.append(np.einsum('qd,qbc->dbc', np.exp(1j*k*(y @ q.T))*w[:, None]/2, f))
        return r
    kind = 'touch' if cls[:4] in ('self', 'edge', 'vert', 'skew') else 'far' if cls == 'far' else 'near'
    return tc.blocks(kind, side(x[0], p), side(x[1], p, rot), k, level)


def case(job):
    """Error of one case; inf: status not 0, or no converged truth."""
    cls, p, rot, kd, i, arg, a = job
    rng = np.random.default_rng([a.seed, CLASSES.index(cls), round(1000*kd), i])
    x = draw(rng, cls, flat.SHAPES[i % 2])
    k = 0.9999*kd/max(truth.diam(y[:3]) for y in x)*np.exp(1j*np.radians(arg))
    q = off(rng, x[0]) if cls == 'point' else rng.normal(size=(4, 3))
    if cls == 'wave':
        q /= np.linalg.norm(q, axis=1)[:, None]
    err = worst if cls in ('point', 'wave') else corpus.error
    try:
        z = kernel(cls, x, k, p, rot, a.order, q)
    except pm.PeakmomError as e:
        return np.inf, f'{kd:g}, status {e.status}'
    ref = true(cls, x, k, p, rot, q, 0)
    e = err(z, ref)
    for level in (1, 2, 3):
        if not e <= a.target:
            ref, last = true(cls, x, k, p, rot, q, level), ref
            e = err(z, ref) if err(last, ref) <= a.target/10 else np.inf
    return e, f'{kd:g}, p {p}{", n x f" if rot else ""}'


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--n', type=int, default=12, help='cases per class and |k| diam (shapes by turns)')
    ap.add_argument('--kd', type=flat.floats, default='0.5,2,4,8,12,16', help='|k| times the larger diameter')
    ap.add_argument('--loss', type=flat.floats, default='0,17', help='arg k in degrees, by turns (contract: 0 to 17)')
    ap.add_argument('--target', type=float, default=1e-6)
    ap.add_argument('--order', type=int, default=0, help='order under test (0: default)')
    ap.add_argument('--seed', type=int, default=1)
    ap.add_argument('--classes', default=','.join(CLASSES))
    a = ap.parse_args(argv)
    names = a.classes.split(',')
    jobs = [(cls, 1 + (i//2 + j + c) % 3, bool((i//2 + j//3 + c) % 2), kd, i, a.loss[(i + j//2) % len(a.loss)], a)
            for c, cls in enumerate(names) for j, kd in enumerate(a.kd) for i in range(a.n)]
    with concurrent.futures.ProcessPoolExecutor(os.cpu_count()) as ex:
        res = list(ex.map(case, jobs))
    version = '.'.join(map(str, pm.version()))
    print(f'PEAKMOM {version} curved, order {a.order}, target {a.target:g}, {len(jobs)} cases\n')
    print('| class | ' + ' | '.join(f'{s}: max err (k diam, p, source)' for s in flat.SHAPES[:a.n]) + ' |')
    print('|---|' + '---|'*len(flat.SHAPES[:a.n]))
    for cls in names:
        w = [max(r for j, r in zip(jobs, res) if j[0] == cls and j[4] % 2 == s) for s in range(min(a.n, 2))]
        print(f'| {cls} | ' + ' | '.join('{:.1e} ({})'.format(*r) for r in w) + ' |')
    bad = [(j[:6], r) for j, r in zip(jobs, res) if not r[0] <= a.target]
    print(f'\n{len(bad)} cases above target')
    for j, r in bad:
        print('  {} p {} rot {} kd {:g} case {} arg {:g}'.format(*j), '{:.1e} ({})'.format(*r))
    return int(bool(bad))


if __name__ == '__main__':
    sys.exit(main())
