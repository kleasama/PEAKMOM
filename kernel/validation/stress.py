"""PEAKMOM stress suite: invariances, symmetries, physics identities, honesty of the estimates and robustness of
every entry on torture geometries, over sizes, positions, wavenumbers and tolerances.

    python stress.py [--quick] [--seed N] [--ref] [--only name,...]     markdown report; exit 1 on silent failures

A silent failure is status 0 with an error above 10 tol (the contract of the library); "over" counts status 0 above
tol, and the findings list every such case and every error status with its reproducer.  Truth: the same pair in
another frame (scale, rotation, translation, vertex order), the swapped pair, the evaluation at fixed order 40,
closed forms, the jump relations of the potentials and, with --ref, the independent integrator of reference.py
(numba).
"""
import argparse
import itertools
import os
import sys
import threading
import time

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir))
import peakmom as pm  # noqa: E402

PI4 = 4*np.pi
ETA = 376.730313668
R = []          # findings
SKIPPED = []    # reference cases set aside
T0 = time.perf_counter()
QUICK = False
RNG = np.random.default_rng(0)


# ----------------------------------------------------------------------------------------------- geometry
def shapes():
    """Named reference triangles of diameter about 1."""
    return {'equilateral': np.array([[0, 0, 0], [1, 0, 0], [0.5, 3**0.5/2, 0.0]]),
            'right': np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0.0]]),
            'good': np.array([[0.1, -0.2, 0.3], [1.2, 0.1, 0.25], [0.35, 0.9, 0.6]]),
            'obtuse150': np.array([[0, 0, 0], [1, 0, 0], [0.9, 0.15, 0.0]]),
            'obtuse179': np.array([[0, 0, 0], [1, 0, 0], [0.5, 0.0044, 0.0]]),
            'cap1e-2': np.array([[0, 0, 0], [1, 0, 0], [0.5, 1e-2, 0.0]]),
            'cap1e-4': np.array([[0, 0, 0], [1, 0, 0], [0.5, 1e-4, 0.0]]),
            'needle1e-2': np.array([[0, 0, 0], [1, 0, 0], [1, 1e-2, 0.0]]),
            'needle1e-4': np.array([[0, 0, 0], [1, 0, 0], [1, 1e-4, 0.0]]),
            'sliver1e-6': np.array([[0, 0, 0], [1, 0, 0], [0.3, 1e-6, 0.0]])}


def rot(axis, ang):
    x, y, z = np.asarray(axis, float)/np.linalg.norm(axis)
    c, s, C = np.cos(ang), np.sin(ang), 1 - np.cos(ang)
    return np.array([[c + x*x*C, x*y*C - z*s, x*z*C + y*s], [y*x*C + z*s, c + y*y*C, y*z*C - x*s],
                     [z*x*C - y*s, z*y*C + x*s, c + z*z*C]])


def frame(P):
    n = np.cross(P[1] - P[0], P[2] - P[0])
    return n/np.linalg.norm(n), np.linalg.norm(n), max(np.linalg.norm(P[i] - P[j]) for i in range(3) for j in range(i))


def random_tri(rng, kind='random'):
    """A random triangle of diameter 1 of the given kind: random (angles above 15 deg), sliver, cap, needle."""
    while True:
        P = rng.normal(size=(3, 3))
        P /= frame(P)[2]
        ang = []
        for i in range(3):
            a, b = P[(i + 1) % 3] - P[i], P[(i + 2) % 3] - P[i]
            ang.append(np.degrees(np.arccos(np.clip(a @ b/np.linalg.norm(a)/np.linalg.norm(b), -1, 1))))
        if min(ang) > 15:
            break
    if kind == 'random':
        return P
    e1 = (P[1] - P[0])/np.linalg.norm(P[1] - P[0])
    n = frame(P)[0]
    h = 10.0**rng.uniform(-6, -2)
    if kind == 'sliver':
        return np.array([P[0], P[0] + e1, P[0] + rng.uniform(0.2, 0.8)*e1 + h*np.cross(n, e1)])
    if kind == 'needle':
        return np.array([P[0], P[0] + e1, P[0] + e1 + h*np.cross(n, e1)])
    return np.array([P[0], P[0] + e1, P[0] + 0.5*e1 + h*np.cross(n, e1)])


def fold(Pt, ang):
    """Partner sharing edge (Pt[1], Pt[2]) with dihedral opening angle ang (pi: coplanar)."""
    a, b, c = Pt[1], Pt[2], Pt[0]
    axis = b - a
    m = a + ((c - a) @ axis)/(axis @ axis)*axis
    return np.array([b, a, m + rot(axis, np.pi - ang) @ ((m - (c - m)) - m)])


def place(rng, T, cls, gap=None):
    """A partner of T of the class cls: self, edge, vertex, near (gap in diam), far (gap in diam), contact kinds."""
    n, a2, d = frame(T)
    if cls == 'self':
        return T.copy()
    if cls == 'edge':
        return fold(T, rng.uniform(0.05, 0.95)*np.pi if rng.random() < 0.8 else np.pi)
    if cls == 'vertex':
        v = T[rng.integers(3)]
        Q = random_tri(rng)
        Q = Q - Q[0] + v
        return Q
    if cls in ('near', 'far'):
        g = gap if gap is not None else (10**rng.uniform(-3, np.log10(0.24)) if cls == 'near' else 10**rng.uniform(np.log10(0.26), 2))
        Q = random_tri(rng) if rng.random() < 0.6 else T.copy()
        Q = Q @ rot(rng.normal(size=3), rng.uniform(0, 0.4 if cls == 'near' else np.pi)).T
        for _ in range(200):
            dirn = rng.normal(size=3)
            dirn /= np.linalg.norm(dirn)
            c = T.mean(0) + dirn*(g*d + 1.5*d)
            Q2 = Q - Q.mean(0) + c
            dist = tri_dist(T, Q2)
            if dist > 0:
                Q2 = Q2 - dirn*(dist - g*d)      # move along dirn until the gap is g d
                if abs(tri_dist(T, Q2) - g*d) < 0.05*g*d:
                    return Q2
        return Q2
    raise ValueError(cls)


def tri_dist(A, B):
    """Distance between two triangles (sampled: vertices, edge points, barycentric grid)."""
    g = np.array([(i/8, j/8, 1 - i/8 - j/8) for i in range(9) for j in range(9 - i)])
    PA, PB = g @ A, g @ B
    return np.sqrt(((PA[:, None] - PB[None]) ** 2).sum(2)).min()


# ------------------------------------------------------------------------------------------------- helpers
def rel(x, y, scale=None):
    """max |x - y| over max |y|, or over scale when that is larger (the natural scale of a cancelling family)."""
    s = max(np.abs(y).max(), scale or 0.0)
    return np.abs(x - y).max()/max(s, np.finfo(float).tiny)


def nodes(p, P):
    """Coordinates of the order-p nodes of P in PEAKMOM order."""
    m = (p + 1)*(p + 2)//2
    abc = np.zeros((m, 3), int)
    for j in range(3):
        abc[j, j] = p
    j = 3
    for l in range(3):
        a, b = (l + 1) % 3, (l + 2) % 3
        for q in range(1, p):
            abc[j, a], abc[j, b] = p - q, q
            j += 1
    for ia in range(1, p - 1):
        for ib in range(1, p - ia):
            abc[j] = (ia, ib, p - ia - ib)
            j += 1
    return abc @ P/p


def node_perm(p, P, Q):
    """perm with nodes(Q)[j] == nodes(P)[perm[j]] for Q a vertex permutation of P."""
    NP, NQ = nodes(p, P), nodes(p, Q)
    perm = np.array([np.argmin(np.linalg.norm(NP - q, axis=1)) for q in NQ])
    assert len(set(perm)) == len(perm)
    return perm


def sgn(perm):
    perm = list(perm)
    s = 1
    for i in range(len(perm)):
        for j in range(i + 1, len(perm)):
            if perm[i] > perm[j]:
                s = -s
    return s


def repro(vt, vs, k, p, tol, extra=''):
    f = lambda P: '[' + ', '.join(f'{x:.17g}' for x in np.ravel(P)) + ']'
    return f'vt={f(vt)} vs={f(vs)} k={k!r} p={p} tol={tol:g} {extra}'


def record(check, case, err, tol, est, status, rep=''):
    err = float(err) if np.isfinite(err) else float('inf')
    R.append(dict(check=check, case=case, err=err, tol=float(tol), est=float(est), status=int(status), rep=rep))


def blocks(vt, vs, k, ops=15, p=1, fam=(pm.RWG, pm.RWG), tables=(None, None), nbf=(3, 3), **kw):
    names = [x for x, bit, _ in pm._BLOCKS if ops & bit]
    try:
        r = pm.tested_pairs(np.asarray(vt)[None], np.asarray(vs)[None], k, ops=ops, p=p, fam=fam, nbf=nbf,
                            tables=tables, threads=1, **kw)
    except pm.PeakmomError as e:
        return {x: np.full(nbf, np.nan) for x in names}, -1.0, e.status
    return {x: r[x][0] for x in names}, r['est'][0], r['status'][0]


def moments(vt, vs, k, p=1, parts=15, **kw):
    m = (p + 1)*(p + 2)//2
    try:
        r = pm.moments_pair(vt, vs, k, p=p, parts=parts, **kw)
    except pm.PeakmomError as e:
        return {x: np.full((m, m) if x in 'AC' else (m, m, 3), np.nan) for x, bit in zip('ABCD', (1, 2, 4, 8))
                if parts & bit}, -1.0, e.status
    return {x: r[x] for x in 'ABCD' if r[x] is not None}, r['est'], r['status']


def mscale(name, s):
    return {'A': s**3, 'B': s**2, 'C': s**2, 'D': s**2}[name]


# ------------------------------------------------------------------------------------------------- checks
def check_similarity(rng):
    """Blocks and moments in another frame: scaled by s (k/s), rotated, translated, with |k| absolute up to 1e6."""
    ks = (0.0, 0.1, 2.4, 10.0, 2 - 0.4j, 24.0) if not QUICK else (0.1, 2.4, 2 - 0.4j)
    scales = (1e-9, 1e-6, 1e-3, 1.0, 1e3, 1e6) if not QUICK else (1e-6, 1.0, 1e3)
    for cls in ('self', 'edge', 'vertex', 'near', 'far'):
        for trial in range(4 if not QUICK else 2):
            T = random_tri(rng)
            S = place(rng, T, cls)
            for kd in ks:
                for p in (1, 2, 3):
                    tol = 1e-8
                    m0, e0, st0 = moments(T, S, kd, p=p, tol=tol)
                    if kd != 0:
                        b0, eb0, stb0 = blocks(T, S, kd, p=1, tol=tol)
                    for s in scales:
                        Rm = rot(rng.normal(size=3), rng.uniform(0, 2*np.pi))
                        c = rng.normal(size=3)*s*rng.choice([0.0, 1.0, 1e3])
                        f = lambda P: (P @ Rm.T)*s + c
                        m1, e1, st1 = moments(f(T), f(S), kd/s, p=p, tol=tol)
                        err = max(rel(m1[x]/mscale(x, s), m0[x], np.abs(m0['A']).max()/mscale('A', s)*mscale(x, s))
                                  for x in m0)
                        shift = np.abs(c).max()/s
                        record('similarity/moments', f'{cls} k·d={kd} p={p} s={s:g} shift={shift:g}', err,
                               tol + 1e-14*shift, max(e0, e1), max(st0, st1) if st0 != 5 and st1 != 5 else 5,
                               repro(f(T), f(S), kd/s, p, tol))
                        if p == 1 and kd != 0:
                            b1, eb1, stb1 = blocks(f(T), f(S), kd/s, p=1, tol=tol)
                            err = max(rel(b1[x]/s**2, b0[x], np.abs(b0['L']).max()) for x in b0)
                            record('similarity/blocks', f'{cls} k·d={kd} s={s:g} shift={shift:g}', err,
                                   tol + 1e-14*shift, max(eb0, eb1), max(stb0, stb1), repro(f(T), f(S), kd/s, 1, tol))


def check_permutation(rng):
    """Vertex permutations of T and T': rows/columns permuted, signs of the n x tested blocks and of i4."""
    perms = list(itertools.permutations(range(3)))
    for cls in ('self', 'edge', 'vertex', 'near', 'far'):
        for trial in range(3 if not QUICK else 1):
            T = random_tri(rng)
            S = place(rng, T, cls)
            for kd in ((2.4, 0.3, 2 - 0.4j) if not QUICK else (2.4,)):
                tol = 1e-9
                b0, e0, st0 = blocks(T, S, kd, tol=tol)
                for p in (1, 2, 3):
                    m0, em0, stm0 = moments(T, S, kd, p=p, tol=tol)
                    for ps, pt in itertools.product(perms, perms if p == 1 else [perms[0], perms[3]]):
                        T2, S2 = T[list(pt)], S[list(ps)]
                        st, ss = sgn(pt), sgn(ps)
                        m1, em1, stm1 = moments(T2, S2, kd, p=p, tol=tol)
                        it, js = node_perm(p, T, T2), node_perm(p, S, S2)
                        exp = {'A': m0['A'][np.ix_(it, js)], 'C': ss*m0['C'][np.ix_(it, js)],
                               'B': m0['B'][np.ix_(it, js, list(pt))], 'D': m0['D'][np.ix_(it, js, list(ps))]}
                        err = max(rel(m1[x], exp[x], np.abs(m0['A']).max()) for x in m0)
                        record('permutation/moments', f'{cls} k·d={kd} p={p} pt={pt} ps={ps}', err, tol,
                               max(em0, em1), max(stm0, stm1), repro(T2, S2, kd, p, tol))
                        if p == 1:
                            b1, e1, st1 = blocks(T2, S2, kd, tol=tol)
                            ix = np.ix_(list(pt), list(ps))
                            exp = {'L': b0['L'][ix], 'nL': st*b0['nL'][ix], 'K': b0['K'][ix], 'nK': st*b0['nK'][ix],
                                   'i4K': ss*b0['i4K'][ix], 'i4nK': st*ss*b0['i4nK'][ix]}
                            err = max(rel(b1[x], exp[x], np.abs(b0['L']).max()) for x in b0)
                            record('permutation/blocks', f'{cls} k·d={kd} pt={pt} ps={ps}', err, tol,
                                   max(e0, e1), max(st0, st1), repro(T2, S2, kd, 1, tol))


def check_swap(rng):
    """Galerkin symmetry: A(T,T') = A(T',T)^T, B(T,T') = D(T',T)^T per edge, Z^L and Z^K symmetric."""
    for cls in ('edge', 'vertex', 'near', 'far'):
        for trial in range(8 if not QUICK else 3):
            T = random_tri(rng, rng.choice(['random', 'random', 'sliver', 'cap', 'needle']))
            S = place(rng, T, cls)
            for kd in ((0.0, 1.0, 6.0, 30.0, 3 - 1j) if not QUICK else (1.0, 6.0)):
                for p in (1, 3):
                    tol = 1e-8
                    m0, e0, st0 = moments(T, S, kd, p=p, tol=tol)
                    m1, e1, st1 = moments(S, T, kd, p=p, tol=tol)
                    err = max(rel(m1['A'].T, m0['A']), rel(m1['D'].transpose(1, 0, 2), m0['B'], np.abs(m0['A']).max()),
                              rel(m1['B'].transpose(1, 0, 2), m0['D'], np.abs(m0['A']).max()))
                    record('swap/moments', f'{cls} k·d={kd} p={p}', err, tol, max(e0, e1),
                           5 if 5 in (st0, st1) else max(st0, st1), repro(T, S, kd, p, tol))
                    if p == 1:
                        b0, eb0, sb0 = blocks(T, S, kd if kd != 0 else 1e-3, ops=pm.L | pm.K, tol=tol)
                        b1, eb1, sb1 = blocks(S, T, kd if kd != 0 else 1e-3, ops=pm.L | pm.K, tol=tol)
                        err = max(rel(b1['L'].T, b0['L']), rel(b1['K'].T, b0['K'], np.abs(b0['L']).max()))
                        record('swap/blocks', f'{cls} k·d={kd}', err, tol, max(eb0, eb1),
                               5 if 5 in (sb0, sb1) else max(sb0, sb1), repro(T, S, kd, 1, tol))


def check_tables(rng):
    """Caller tables: RWG and n x RWG through family 0 equal the built-in ones; a cubic tangential basis
    composed in Python from the moments equals the tested blocks of the library."""
    for trial in range(6 if not QUICK else 2):
        T = random_tri(rng)
        S = place(rng, T, rng.choice(['self', 'edge', 'vertex', 'near', 'far']))
        kd = 2.0 - 0.3j*rng.random()
        for fam in (pm.RWG, pm.NXRWG):
            bt, bs = pm.basis_builtin(fam, T), pm.basis_builtin(fam, S)
            tab = lambda b: (b['fk'].transpose(2, 1, 0)[None], b['df'].T[None], b['dnxf'].T[None])
            b0, e0, s0 = blocks(T, S, kd, fam=(fam, fam), tol=1e-9)
            b1, e1, s1 = blocks(T, S, kd, fam=(pm.TABLES, pm.TABLES), tables=(tab(bt), tab(bs)), tol=1e-9)
            err = max(rel(b1[x], b0[x], np.abs(b0['L']).max()) for x in b0)
            record('tables/builtin', f'fam={fam}', err, 1e-15, max(e0, e1), max(s0, s1), repro(T, S, kd, 1, 1e-9))
        for p in (2, 3):
            m = (p + 1)*(p + 2)//2
            nbf = 2*m
            tabs, fams = [], []
            for P in (T, S):
                n, a2, d = frame(P)
                e1 = (P[1] - P[0])/np.linalg.norm(P[1] - P[0])
                e2 = np.cross(n, e1)
                lam = nodes(p, np.eye(3))                                     # barycentrics of the nodes (m, 3)
                fk = np.zeros((nbf, m, 3))
                df = np.zeros((nbf, m))
                dnxf = np.zeros((nbf, m))
                # f_a = N_j(x) e1 (a < m) or N_j e2: div f = grad N_j . e, div(n x f) = grad N_j . (n x e)
                G = np.array([np.cross(n, P[(c + 2) % 3] - P[(c + 1) % 3])/a2 for c in range(3)])  # grad lambda_c
                for a in range(nbf):
                    j, e = a % m, e1 if a < m else e2
                    fk[a] = np.outer(shape_vals(p, lam, j), e)
                    g = shape_grad(p, lam, j, G)
                    df[a] = g @ e
                    dnxf[a] = g @ np.cross(n, e)
                tabs.append((fk[None], df[None], dnxf[None]))
                fams.append((fk, df, dnxf, n))
            tol = 1e-9
            b, e, st = blocks(T, S, kd, fam=(pm.TABLES, pm.TABLES), tables=tuple(tabs), nbf=(nbf, nbf), p=p, tol=tol)
            mm, em, sm = moments(T, S, kd, p=p, tol=tol)
            fkt, dft, dnt, nt = fams[0]
            fks, dfs, dns, ns = fams[1]
            A, B, C, D = mm['A'], mm['B'], mm['C'], mm['D']
            gk = np.cross(nt, fkt)                                   # n x f at the nodes (nbf, m, 3)
            w = np.cross(ns, fks)
            mh = [np.cross(T[(l + 2) % 3] - T[(l + 1) % 3], nt) for l in range(3)]
            mh = [v/np.linalg.norm(v) for v in mh]
            mhs = [np.cross(S[(l + 2) % 3] - S[(l + 1) % 3], ns) for l in range(3)]
            mhs = [v/np.linalg.norm(v) for v in mhs]
            Lb = -1j*kd*(np.einsum('aic,ij,bjc->ab', fkt, A, fks) - np.einsum('ai,ij,bj->ab', dft, A, dfs)/kd**2)
            nLb = -1j*kd*(np.einsum('aic,ij,bjc->ab', gk, A, fks) - np.einsum('ai,ij,bj->ab', dnt, A, dfs)/kd**2
                          + sum(np.einsum('ai,ij,bj->ab', gk @ mh[l], B[:, :, l], dfs) for l in range(3))/kd**2)
            ngp = fkt @ ns
            Kb = (-np.einsum('aic,ij,bjc->ab', fkt, C, w)
                  + sum(np.einsum('ai,ij,bj->ab', ngp, D[:, :, l], w @ mhs[l]) for l in range(3))
                  - np.einsum('ai,ij,bj->ab', ngp, A, dns))
            ngr = gk @ ns
            nKb = (-np.einsum('aic,ij,bjc->ab', gk, C, w)
                   + sum(np.einsum('ai,ij,bj->ab', ngr, D[:, :, l], w @ mhs[l]) for l in range(3))
                   - np.einsum('ai,ij,bj->ab', ngr, A, dns))
            err = max(rel(b['L'], Lb), rel(b['nL'], nLb), rel(b['K'], Kb, np.abs(Lb).max()), rel(b['nK'], nKb, np.abs(Lb).max()))
            record('tables/compose', f'p={p} nbf={nbf}', err, 10*tol, max(e, em), max(st, sm), repro(T, S, kd, p, tol))


def shape_vals(p, lam, j):
    """N_j of order p at the barycentric rows lam."""
    abc = np.zeros((3,), int)
    N = nodes(p, np.eye(3))                      # barycentrics of the nodes
    abc = np.rint(N[j]*p).astype(int)
    out = np.ones(len(lam))
    for c in range(3):
        for q in range(abc[c]):
            out *= (p*lam[:, c] - q)/(q + 1)
    return out


def shape_grad(p, lam, j, G):
    """grad N_j at the nodes from the barycentric gradients G (3 x 3): rows lambda_c, columns x."""
    N = nodes(p, np.eye(3))
    abc = np.rint(N[j]*p).astype(int)
    out = np.zeros((len(lam), 3))
    for c in range(3):
        for q in range(abc[c]):
            term = np.ones(len(lam))*p/(q + 1)
            for c2 in range(3):
                for q2 in range(abc[c2]):
                    if (c2, q2) != (c, q):
                        term = term*(p*lam[:, c2] - q2)/(q2 + 1)
            out += np.outer(term, G[c])
    return out


def arcioni(P):
    """Closed-form static p = 1 self terms of Arcioni, Bressan and Perregrini in 40-digit arithmetic:
    I1 = int int 1/R and J_ij = int int (r - p_i).(r - p_j)/R, with the edge lengths and the area."""
    import mpmath as mp
    mp.mp.dps = 40
    Q = [[mp.mpf(float(x)) for x in row] for row in P]
    dist = lambda u, v: mp.sqrt(sum((a - b)**2 for a, b in zip(u, v)))
    ell = [dist(Q[2], Q[1]), dist(Q[0], Q[2]), dist(Q[1], Q[0])]
    s = sum(ell)/2
    A = mp.sqrt(s*(s - ell[0])*(s - ell[1])*(s - ell[2]))
    lg = [mp.log(1 - x/s) for x in ell]
    I1 = -mp.mpf(4)/3*A*A*sum(g/x for g, x in zip(lg, ell))
    J = np.zeros((3, 3))
    for i in range(3):
        for j in range(3):
            m = i if i == j else 3 - i - j
            ib, ic = [q for q in range(3) if q != m]
            a, b, c = ell[m], ell[ib], ell[ic]
            La, Lb, Lc = lg[m], lg[ib], lg[ic]
            if i == j:
                v = A*A/30*((10 + 3*(c*c - a*a)/(b*b) - 3*(a*a - b*b)/(c*c))*a
                            - (5 - 3*(a*a - b*b)/(c*c) - 2*(b*b - c*c)/(a*a))*b
                            - (5 + 3*(c*c - a*a)/(b*b) + 2*(b*b - c*c)/(a*a))*c
                            + (a*a - 3*b*b - 3*c*c - 8*A*A/(a*a))*2/a*La
                            + (a*a - 2*b*b - 4*c*c + 6*A*A/(b*b))*4/b*Lb
                            + (a*a - 4*b*b - 2*c*c + 6*A*A/(c*c))*4/c*Lc)
            else:
                v = A*A/60*((-10 + (c*c - a*a)/(b*b) - (a*a - b*b)/(c*c))*a
                            + (5 + (a*a - b*b)/(c*c) - 6*(b*b - c*c)/(a*a))*b
                            + (5 - (c*c - a*a)/(b*b) + 6*(b*b - c*c)/(a*a))*c
                            + (2*a*a - b*b - c*c + 4*A*A/(a*a))*12/a*La
                            + (9*a*a - 3*b*b - c*c + 4*A*A/(b*b))*2/b*Lb
                            + (9*a*a - b*b - 3*c*c + 4*A*A/(c*c))*2/c*Lc)
            J[i, j] = float(v)
    return float(I1), J, np.array([float(x) for x in ell]), float(A)


def check_static(rng):
    """k = 0: self pairs against the closed forms of Arcioni, Bressan and Perregrini (int int 1/R and
    int int f_i.f_j/R of the RWG functions) in 40-digit arithmetic, including slivers."""
    for name, P in list(shapes().items()) + [(f'random{i}', random_tri(rng, kind)) for i, kind in
                                             enumerate(['random', 'sliver', 'cap', 'needle'])]:
        for tol in ((1e-6, 1e-10, 1e-13) if not QUICK else (1e-10,)):
            m, e, st = moments(P, P, 0.0, p=1, parts=1, tol=tol)
            I1, J, ell, A = arcioni(P)
            F = (ell/(2*A))[:, None, None]*(P[None, :, :] - P[:, None, :])
            G = np.einsum('iax,jbx,ab->ij', F, F, PI4*m['A'])
            Jc = np.outer(ell, ell)/(4*A*A)*J
            err = max(abs(PI4*m['A'].sum() - I1)/abs(I1), np.abs(G - Jc).max()/np.abs(Jc).max())
            record('static/arcioni', f'{name} tol={tol:g}', err, tol, e, st, repro(P, P, 0.0, 1, tol))


def check_ladder(rng):
    """Tolerance sweep: errors against the tightest answer; est honesty."""
    tols = (1e-2, 1e-4, 1e-6, 1e-8, 1e-10, 1e-12, 1e-14)
    for cls in ('self', 'edge', 'vertex', 'near', 'far'):
        for trial in range(4 if not QUICK else 2):
            T = random_tri(rng, rng.choice(['random', 'random', 'cap', 'needle']))
            S = place(rng, T, cls)
            for kd in ((0.3, 2.4, 12.0, 1 - 0.5j) if not QUICK else (2.4,)):
                for p in ((1, 2, 3) if not QUICK else (1, 3)):
                    ref, er, sr = moments(T, S, kd, p=p, tol=1e-14)
                    hi, eh, sh = moments(T, S, kd, p=p, tol=1e-6, fixed_order=40)
                    if cls == 'far':
                        ref = hi
                    for tol in tols:
                        m, e, st = moments(T, S, kd, p=p, tol=tol)
                        err = max(rel(m[x], ref[x], np.abs(ref['A']).max()) for x in m)
                        record('ladder', f'{cls} k·d={kd} p={p} tol={tol:g}', err, tol, e, st, repro(T, S, kd, p, tol))


def check_electrical(rng):
    """k d from 1e-4 to 200, real and lossy, on every class (truth: swap and scaled frame)."""
    kds = (1e-4, 1e-2, 0.5, 3, 12, 30, 60, 120, 200) if not QUICK else (1e-3, 3, 30, 120)
    for cls in ('self', 'edge', 'vertex', 'near', 'far'):
        for trial in range(3 if not QUICK else 1):
            T = random_tri(rng)
            S = place(rng, T, cls)
            for kd in kds:
                for tol in (1e-6, 1e-10):
                    for kk in (kd, kd*(1 + 0.05j)):
                        t0 = time.perf_counter()
                        m0, e0, s0 = moments(T, S, kk, p=1, tol=tol)
                        dt = time.perf_counter() - t0
                        m1, e1, s1 = moments(S, T, kk, p=1, tol=tol)
                        Rm = rot(rng.normal(size=3), 1.0)
                        m2, e2, s2 = moments(T @ Rm.T*7, S @ Rm.T*7, kk/7, p=1, tol=tol)
                        err = max(rel(m1['A'].T, m0['A']), rel(m2['A']/343, m0['A']),
                                  rel(m1['D'].transpose(1, 0, 2), m0['B'], np.abs(m0['A']).max()),
                                  rel(m2['B']/49, m0['B'], np.abs(m0['A']).max()), rel(m2['C']/49, m0['C'], np.abs(m0['A']).max()))
                        record('electrical', f'{cls} k·d={kk} tol={tol:g} ({1e6*dt:.0f} us)', err, tol, max(e0, e1, e2),
                               5 if 5 in (s0, s1, s2) else max(s0, s1, s2), repro(T, S, kk, 1, tol))


def check_geometry(rng):
    """Slivers, caps, needles down to the degeneracy limit, obtuse angles, size ratios 1e3: swap and frame."""
    for kind in ('sliver', 'cap', 'needle'):
        for h in (1e-1, 1e-3, 1e-5, 1e-7, 1e-9, 1e-11):
            e1 = np.array([1.0, 0, 0])
            e2 = np.array([0, 1.0, 0])
            P = {'sliver': np.array([[0, 0, 0], e1, 0.3*e1 + h*e2]), 'cap': np.array([[0, 0, 0], e1, 0.5*e1 + h*e2]),
                 'needle': np.array([[0, 0, 0], e1, e1 + h*e2])}[kind]
            Rm = rot(rng.normal(size=3), rng.uniform(0, 3))
            P = P @ Rm.T + rng.normal(size=3)
            cond = 2e-16*np.abs(P).max()/h                       # the height is known to this
            for cls in ('self', 'edge', 'vertex', 'near', 'far'):
                S = place(rng, P, cls)
                for kd in (0.0, 2.4):
                    tol = 1e-8
                    m0, e0, s0 = moments(P, S, kd, p=1, tol=tol)
                    if s0 == 4:
                        record('geometry', f'{kind} h={h:g} {cls} k·d={kd}: degenerate (status 4)', 0, tol, -1, 0)
                        continue
                    m1, e1_, s1 = moments(S, P, kd, p=1, tol=tol)
                    m2, e2_, s2 = moments(P*1e3 + 5.0, S*1e3 + 5.0, kd/1e3, p=1, tol=tol)
                    err = max(rel(m1['A'].T, m0['A']), rel(m2['A']/1e9, m0['A']))
                    record('geometry', f'{kind} h={h:g} {cls} k·d={kd}', err, max(tol, 30*cond), max(e0, e1_, e2_),
                           5 if 5 in (s0, s1, s2) else max(s0, s1, s2), repro(P, S, kd, 1, tol))
    for ratio in (10.0, 100.0, 1000.0):
        for trial in range(3 if not QUICK else 1):
            T = random_tri(rng)
            S = random_tri(rng)/ratio
            v = T[0] + rng.uniform(0.2, 0.8)*(T[1] - T[0])
            for cls, Sp in (('vertex', S - S[0] + T[1]), ('near', S - S.mean(0) + T.mean(0) + 0.3/ratio*frame(T)[0]),
                            ('touch-edge', S - S[0] + v), ('far', S - S.mean(0) + T.mean(0) + 3*frame(T)[0])):
                for kd in (0.0, 2.4):
                    tol = 1e-8
                    m0, e0, s0 = moments(T, Sp, kd, p=1, tol=tol)
                    m1, e1_, s1 = moments(Sp, T, kd, p=1, tol=tol)
                    err = rel(m1['A'].T, m0['A'])
                    record('geometry/ratio', f'ratio={ratio:g} {cls} k·d={kd}', err, tol, max(e0, e1_),
                           5 if 5 in (s0, s1) else max(s0, s1), repro(T, Sp, kd, 1, tol))


def check_far(rng):
    """Far pairs at gap/d 0.2 to 1.0 whose first rung compares two rules of nearly equal error: a needle above and
    beside its copy, an equilateral triangle facing its mirror image and a small triangle facing its edge; the
    moments A, B, C, D and the RWG blocks L, nL, K, nK, the first family at its own scale and the others at least at
    1e-3 of it per diameter (truth: fixed order 40)."""
    h, c = 1e-3, np.sqrt(0.75)
    N, E = np.array([[0, 0, 0], [1, 0, 0], [1, h, 0]]), np.array([[0, 0, 0], [1, 0, 0], [0.5, c, 0]])
    for g in np.arange(0.2, 1.0 + 1e-9, 0.01 if not QUICK else 0.04):
        for fam, T, S in (('needle above', N, N + [0, 0, g]), ('needle beside', N, N - [0, g, 0]),
                          ('edge facing', E, E*[1, -1, 1] - [0, g, 0]),
                          ('small facing an edge', E, np.array([[0.49, -g - 0.02*c, 0], [0.51, -g - 0.02*c, 0],
                                                                [0.5, -g, 0]]))):
            d = max(np.linalg.norm(T[i] - T[j]) for i, j in ((0, 1), (1, 2), (2, 0)))
            for kd in (0.3, 2.4):
                for p in (1, 2):
                    ref, _, _ = moments(T, S, kd/d, p=p, fixed_order=40)
                    sc = 1e-3*np.abs(ref['A']).max()/d
                    for tol in (1e-8, 1e-10):
                        m, e, st = moments(T, S, kd/d, p=p, tol=tol)
                        err = max(rel(m[x], ref[x], 0 if x == 'A' else sc) for x in m)
                        record('far', f'{fam} gap/d={g:.2f} k·d={kd} p={p} tol={tol:g}', err, tol, e, st,
                               repro(T, S, kd/d, p, tol))
                ref, _, _ = blocks(T, S, kd/d, fixed_order=40)
                for tol in (1e-8, 1e-10):
                    b, e, st = blocks(T, S, kd/d, tol=tol)
                    for x in ('L', 'nL', 'K', 'nK'):
                        err = rel(b[x], ref[x], 0 if x == 'L' else 1e-3*np.abs(ref['L']).max())
                        record(f'far/{x}', f'{fam} gap/d={g:.2f} k·d={kd} tol={tol:g}', err, tol, e, st,
                               repro(T, S, kd/d, 1, tol, 'ops=15'))


def check_contact(rng):
    """T-junctions, vertices on faces, crossings, piercings, coplanar overlaps, nearly coincident copies:
    swap symmetry, the mapped pieces, and continuity against a lifted copy."""
    for trial in range(6 if not QUICK else 2):
        T = random_tri(rng)
        n, a2, d = frame(T)
        u = rng.uniform(0.2, 0.8)
        cases = {}
        Q = random_tri(rng)
        cases['vertex-on-edge'] = Q - Q[0] + T[0] + u*(T[1] - T[0])
        Q = random_tri(rng)
        lam = rng.dirichlet([2, 2, 2])
        cases['vertex-on-face'] = Q - Q[0] + lam @ T
        Q = random_tri(rng)
        Q = Q - Q.mean(0) + T.mean(0)
        cases['piercing'] = Q
        e = T[1] - T[0]
        m = T[0] + 0.5*e
        Q = np.array([m - 0.5*e + 0.4*np.cross(n, e), m + 0.3*d*n + 0.1*e, m - 0.3*d*n + 0.1*e])
        cases['crossing-edges'] = Q
        cases['coplanar-partial'] = T + 0.4*d*(T[1] - T[0])/np.linalg.norm(T[1] - T[0])
        cases['coplanar-nested'] = T.mean(0) + 0.5*(T - T.mean(0))
        cases['coplanar-rotated'] = T.mean(0) + (T - T.mean(0)) @ rot(n, 0.7).T
        cases['coplanar-identical-permuted'] = T[[1, 2, 0]]
        for name, S in cases.items():
            for kd in (0.0, 2.4, 2 - 0.4j):
                for p in ((1, 2, 3) if not QUICK else (1,)):
                    tol = 1e-8
                    m0, e0, s0 = moments(T, S, kd, p=p, tol=tol)
                    m1, e1, s1 = moments(S, T, kd, p=p, tol=tol)
                    if s0 in (0, 5) and s1 in (0, 5):
                        err = max(rel(m1['A'].T, m0['A']), rel(m1['D'].transpose(1, 0, 2), m0['B'], np.abs(m0['A']).max()))
                    else:
                        err = 0
                    record('contact/swap', f'{name} k·d={kd} p={p}', err, tol, max(e0, e1),
                           5 if 5 in (s0, s1) else max(s0, s1), repro(T, S, kd, p, tol))
        # pieces: T' = (T0, M, T2) + (M, T1, T2) with M on edge 0-1 reproduce A(T, T'') for a T'' sharing nothing
        for cls in ('near', 'edge', 'far'):
            S = place(rng, T, cls)
            M = T[0] + u*(T[1] - T[0])
            P1, P2 = np.array([T[0], M, T[2]]), np.array([M, T[1], T[2]])
            for kd in (0.0, 2.4):
                tol = 1e-9
                m0, e0, s0 = moments(T, S, kd, p=1, tol=tol)
                a1, e1, s1 = moments(P1, S, kd, p=1, parts=1, tol=tol)
                a2_, e2, s2 = moments(P2, S, kd, p=1, parts=1, tol=tol)
                M1 = np.array([[1, 0, 0], [1 - u, u, 0], [0, 0, 1.0]])    # N_i of T at the nodes of P1
                M2 = np.array([[1 - u, u, 0], [0, 1, 0], [0, 0, 1.0]])
                A = M1.T @ a1['A'] + M2.T @ a2_['A']
                record('contact/pieces', f'{cls} k·d={kd} split u={u:.3f}', rel(A, m0['A']), 3*tol, max(e0, e1, e2),
                       5 if 5 in (s0, s1, s2) else max(s0, s1, s2), repro(T, S, kd, 1, tol))
        # composed blocks of a pair in contact with a thin piece (B13): against order 32 at tol 1e-15
        for kind in ('vertex-on-edge', 'vertex-on-face', 'piercing'):
            Q = random_tri(rng, rng.choice(['cap', 'needle', 'sliver']))
            if kind == 'vertex-on-edge':
                S = Q - Q[0] + T[0] + u*(T[1] - T[0])
            elif kind == 'vertex-on-face':
                S = Q - Q[0] + rng.dirichlet([2, 2, 2]) @ T
            else:
                S = Q - Q.mean(0) + T.mean(0)
            for A, B in ((T, S), (S, T)):
                for tol in ((1e-6, 1e-8) if not QUICK else (1e-6,)):
                    b0, e0, s0 = blocks(A, B, 2.4, ops=pm.L | pm.NL | pm.K | pm.NK, tol=tol)
                    b1, e1, s1 = blocks(A, B, 2.4, ops=pm.L | pm.NL | pm.K | pm.NK, tol=1e-15, fixed_order=32)
                    if s0 in (0, 5) and s1 == 0:
                        sc = np.abs(b1['L']).max()
                        err = max(rel(b0[x], b1[x], sc) for x in ('nL', 'K', 'nK'))
                        record('contact/blocks', f'{kind} {"T,S" if A is T else "S,T"} tol={tol:g}', err, tol, e0, s0,
                               repro(A, B, 2.4, 1, tol))
        # nearly coincident copies and copies lifted off the plane: the limit of the overlap evaluation
        for eps in (1e-14, 1e-12, 1e-10, 1e-8, 1e-6, 1e-4, 1e-2):
            S = T + eps*d*(T[1] - T[0])/np.linalg.norm(T[1] - T[0])
            Sl = T + 1e-6*d*n
            for kd in (0.0, 2.4):
                tol = 1e-8
                m0, e0, s0 = moments(T, S, kd, p=1, tol=tol)
                m1, e1, s1 = moments(T, T, kd, p=1, tol=tol)
                if s0 in (0, 5):
                    err = rel(m0['A'], m1['A'])
                    record('contact/shifted-copy', f'eps={eps:g} k·d={kd} (vs self, expect O(eps log eps))', err,
                           max(tol, 30*eps*max(1, -np.log(eps))), e0, s0, repro(T, S, kd, 1, tol))
                else:
                    record('contact/shifted-copy', f'eps={eps:g} k·d={kd}: status {s0}', 0, tol, e0, s0,
                           repro(T, S, kd, 1, tol))
            m0, e0, s0 = moments(T, Sl, 2.4, p=1, tol=1e-8)
            m1, e1, s1 = moments(T, T, 2.4, p=1, tol=1e-8)
            record('contact/lifted-copy', 'lift 1e-6 d vs self (expect ~1e-5)', rel(m0['A'], m1['A']), 1e-4, e0, s0,
                   repro(T, Sl, 2.4, 1, 1e-8))


def check_snap(rng):
    """A shared vertex displaced by delta d across the snap threshold: continuity of the blocks."""
    for trial in range(4 if not QUICK else 2):
        T = random_tri(rng)
        for cls in ('edge', 'vertex'):
            S = place(rng, T, cls)
            kd = 2.4
            tol = 1e-8
            m0, e0, s0 = moments(T, S, kd, p=1, tol=tol)
            for delta in (1e-16, 1e-13, 3e-11, 3e-10, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4):
                S2 = S.copy()
                j = [j for j in range(3) if any(np.allclose(S[j], T[i]) for i in range(3))][0]
                S2[j] = S[j] + delta*frame(T)[2]*rng.normal(size=3)/3**0.5
                m1, e1, s1 = moments(T, S2, kd, p=1, tol=tol)
                err = rel(m1['A'], m0['A'])
                record('snap', f'{cls} delta={delta:g} (expect ~delta log delta)', err,
                       max(tol, 20*delta*max(1, -np.log(delta))), e1, s1, repro(T, S2, kd, 1, tol))
            for snap in (1e-15, 1e-6, 1e-3):
                m1, e1, s1 = moments(T, S, kd, p=1, tol=tol, snap=snap)
                record('snap/option', f'{cls} snap={snap:g}', rel(m1['A'], m0['A']), tol, e1, s1, repro(T, S, kd, 1, tol))


def check_points(rng):
    """Point potentials: jump relations across the surface, the limit onto the surface, scale, far field."""
    for trial in range(4 if not QUICK else 2):
        P = random_tri(rng, rng.choice(['random', 'random', 'cap']))
        n, a2, d = frame(P)
        for kd in (0.0, 2.4, 2 - 0.4j, 20.0):
            for p in (1, 2, 3):
                tol = 1e-9
                lam = rng.dirichlet([3, 3, 3])
                x0 = lam @ P
                N0 = np.array([shape_vals(p, lam[None], j)[0] for j in range((p + 1)*(p + 2)//2)])
                de = min(2*0.5*a2*lam[l]/np.linalg.norm(P[(l + 2) % 3] - P[(l + 1) % 3]) for l in range(3))/d
                on = pm.point_moments(P, kd, x0, p=p, tol=tol)
                for h in (1e-2, 1e-4, 1e-6, 1e-8):
                    up = pm.point_moments(P, kd, x0 + h*d*n, p=p, tol=tol)
                    dn = pm.point_moments(P, kd, x0 - h*d*n, p=p, tol=tol)
                    sc = np.abs(on['S']).max()
                    jump = np.abs(up['Sp'][:, 0] - dn['Sp'][:, 0] - N0).max()/max(np.abs(N0).max(), 1e-300)
                    pv = np.abs(0.5*(up['Sp'][:, 0] + dn['Sp'][:, 0]) - on['Sp'][:, 0]).max()/max(np.abs(N0).max(), 1e-300)
                    gj = np.abs(up['gradS'][:, :, 0] - dn['gradS'][:, :, 0] + np.outer(n, N0)).max()/max(np.abs(N0).max(), 1e-300)
                    gpv = np.abs(0.5*(up['gradS'][:, :, 0] + dn['gradS'][:, :, 0]) - on['gradS'][:, :, 0]).max()/np.abs(on['gradS']).max()
                    cont = np.abs(up['S'][:, 0] - on['S'][:, 0]).max()/sc
                    st = max(on['status'], up['status'], dn['status'])
                    hb = 20*h/de                                    # O(h/distance to the nearest edge)
                    record('points/jump', f'p={p} k·d={kd} h={h:g}: [Sp] = N (O(h))', jump, max(tol, hb), up['est'], st,
                           repro(P, P, kd, p, tol, f'x0={x0.tolist()} h={h}'))
                    record('points/jump', f'p={p} k·d={kd} h={h:g}: mean Sp = PV (O(h))', pv, max(tol, hb), up['est'], st)
                    record('points/jump', f'p={p} k·d={kd} h={h:g}: [grad S] = -n N (O(h))', gj, max(tol, hb), up['est'], st)
                    record('points/jump', f'p={p} k·d={kd} h={h:g}: mean grad S = PV (O(h log h))', gpv,
                           max(tol, 3*hb*max(1, -np.log(h))), up['est'], st)
                    record('points/jump', f'p={p} k·d={kd} h={h:g}: S continuous (O(h log h))', cont,
                           max(tol, hb*max(1, -np.log(h))), up['est'], st)
                # scale invariance of the potentials at an offset of 3: S ~ s, Sp ~ 1, gradS ~ 1 (the gradient only
                # off the boundary of T', where it is log-singular); the shifted coordinates carry eps|x| of noise,
                # which the smallest height of T' amplifies
                hmin = a2/max(np.linalg.norm(P[i] - P[(i + 1) % 3]) for i in range(3))
                for s in (1e-3, 1e3, 1e-6):
                    pts = np.array([x0 + 0.3*d*n, x0, P[0], 0.5*(P[0] + P[1]), x0 + 5*d*n])
                    r0 = pm.point_moments(P, kd, pts, p=p, tol=tol)
                    r1 = pm.point_moments(P*s + 3.0, kd/s, pts*s + 3.0, p=p, tol=tol)
                    sc = np.abs(r0['S']).max()/d
                    err = max(rel(r1['S']/s, r0['S']), rel(r1['Sp'], r0['Sp'], sc),
                              rel(r1['gradS'][:, :, [0, 1, 4]], r0['gradS'][:, :, [0, 1, 4]], sc))
                    cond = 2e-16*np.abs(P*s + 3.0).max()/(hmin*s)
                    record('points/scale', f'p={p} k·d={kd} s={s:g}', err, max(10*tol, 100*cond),
                           max(r0['est'], r1['est']), max(r0['status'], r1['status']), repro(P, P, kd, p, tol, f'x0={x0.tolist()} s={s}'))
                # far point against the plane-wave moment: S_j(x) -> e^{ik r}/(4 pi r) P_j(-r^) for |x| -> inf
                if kd != 0 and np.isreal(kd):
                    rh = rng.normal(size=3)
                    rh /= np.linalg.norm(rh)
                    for dist in (1e3, 1e5):
                        x = P.mean(0) + dist*d*rh
                        r = np.linalg.norm(x)
                        S = pm.point_moments(P, kd, x, p=p, tol=1e-10)['S'][:, 0]
                        Pw = pm.pw_moments(P, kd, -rh, p=p, tol=1e-12)['P'][:, 0]
                        approx = np.exp(1j*kd*r)/(PI4*r)*Pw
                        record('points/far-field', f'p={p} k·d={kd} dist={dist:g} d (expect ~d/dist)', rel(S, approx),
                               5*d/dist*(1 + abs(kd)), -1, 0)


def check_pw(rng):
    """Plane-wave moments against a dense Gauss product rule and the exact k = 0 integrals."""
    xg, wg = np.polynomial.legendre.leggauss(60)
    xg, wg = 0.5*(xg + 1), 0.5*wg
    U, V = np.meshgrid(xg, xg, indexing='ij')
    WU, WV = np.meshgrid(wg, wg, indexing='ij')
    lam = np.stack([(1 - U).ravel(), (U*(1 - V)).ravel(), (U*V).ravel()], 1)
    w = (2*WU*WV*U).ravel()
    for trial in range(4 if not QUICK else 2):
        P = random_tri(rng, rng.choice(['random', 'cap']))
        n, a2, d = frame(P)
        area = 0.5*a2
        y = lam @ P
        dirs = rng.normal(size=(50, 3))
        dirs /= np.linalg.norm(dirs, axis=1)[:, None]
        for kd in (0.0, 1.0, 10.0, 40.0, 3 - 2j):
            for p in (1, 2, 3):
                m = (p + 1)*(p + 2)//2
                N = np.stack([shape_vals(p, lam, j) for j in range(m)], 1)
                for tol in (1e-6, 1e-12):
                    r = pm.pw_moments(P, kd, dirs, p=p, tol=tol)
                    ref = (N*(w*area)[:, None]).T @ np.exp(1j*kd*(y @ dirs.T))
                    record('pw', f'p={p} k·d={kd} tol={tol:g}', rel(r['P'], ref), tol, r['est'], r['status'],
                           repro(P, P, kd, p, tol))
        r = pm.pw_moments(P, 0.0, dirs, p=1, tol=1e-12)
        record('pw/static', 'p=1 k=0: int N_j = |T|/3', rel(r['P'], np.full((3, 50), area/3)), 1e-14*d*d/area, r['est'],
               r['status'])


def check_identity(rng):
    """Identity terms of the self pair against the exact RWG Gram matrix; K self blocks vanish."""
    for trial in range(5 if not QUICK else 2):
        P = random_tri(rng, rng.choice(['random', 'sliver', 'needle']))
        n, a2, d = frame(P)
        area = 0.5*a2
        ell = np.array([np.linalg.norm(P[2] - P[1]), np.linalg.norm(P[0] - P[2]), np.linalg.norm(P[1] - P[0])])
        c = P.mean(0)
        # <f_a, f_b> = l_a l_b /(4 A^2) int (r - p_a).(r - p_b) = l_a l_b/(4A) [ (c-p_a).(c-p_b) + sum_i |p_i - c|^2/12 ]
        G = np.array([[ell[a]*ell[b]/(4*area)*((c - P[a]) @ (c - P[b]) + sum(((P[i] - c)**2).sum() for i in range(3))/12)
                       for b in range(3)] for a in range(3)])
        # int f_a.(n x f_b) = l_a l_b/(4A) n.((p_b - c) x (p_a - c))
        H = np.array([[ell[a]*ell[b]/(4*area)*(n @ np.cross(P[b] - c, P[a] - c)) for b in range(3)] for a in range(3)])
        for kd in (0.5, 2.4, 1 - 1j):
            for perm in ((0, 1, 2), (1, 2, 0), (0, 2, 1)):
                b, e, st = blocks(P, P[list(perm)], kd, ops=pm.K | pm.NK, tol=1e-9)
                ix = np.ix_(range(3), list(perm))
                err = max(rel(b['i4nK'], sgn(perm)*G[ix]), rel(b['i4K'], sgn(perm)*H[ix], np.abs(G).max()),
                          rel(b['K'], np.zeros((3, 3)), np.abs(G).max()), rel(b['nK'], np.zeros((3, 3)), np.abs(G).max()))
                record('identity', f'k·d={kd} perm={perm}', err, 1e-13, e, st, repro(P, P[list(perm)], kd, 1, 1e-9))


def check_api(rng):
    """Batched entries: bitwise identity between single, stacked, grid, sym and thread counts; status isolation;
    argument rejection; status 5 returned and the message of an error raised; concurrent callers; large batches."""
    n = 40
    T = np.array([random_tri(rng) + 4.0*np.array([i % 4, i//4 % 4, i//16]) for i in range(n)])
    T[1::4] = T[0::4] + np.array([1.5, 0.2, 0.1])                   # far copies
    T[2::4] = np.array([place(rng, t, 'edge') for t in T[0::4]])      # touching
    T[3::4] = np.array([place(rng, t, 'near') for t in T[0::4]])      # near
    k = 3.0 - 0.1j
    for ops in (pm.L, pm.L | pm.K, 15):
        g1 = pm.tested_blocks(T, T, k, ops=ops, tol=1e-7, threads=1)
        g2 = pm.tested_blocks(T, T, k, ops=ops, tol=1e-7, threads=2)
        same = all(np.array_equal(g1[x], g2[x]) for x in g1)
        record('api/threads-bitwise', f'ops={ops} grid 40x40', 0 if same else 1, 1e-300, 0, 0 if same else 3)
        vt = np.repeat(T, n, axis=0)
        vs = np.tile(T, (n, 1, 1))
        s1 = pm.tested_pairs(vt, vs, k, ops=ops, tol=1e-7, threads=2)
        same = all(np.array_equal(g1[x].reshape((n*n,) + g1[x].shape[2:]), s1[x]) for x in g1)
        record('api/grid-vs-stacked', f'ops={ops}', 0 if same else 1, 1e-300, 0, 0 if same else 3)
        for i in (0, 7, 13):
            one = pm.tested_pairs(T[i][None], T[(i + 1) % n][None], k, ops=ops, tol=1e-7)
            same = all(np.array_equal(g1[x][i, (i + 1) % n], one[x][0]) for x in one if x not in ('est', 'status'))
            record('api/single-vs-grid', f'ops={ops} pair {i}', 0 if same else 1, 1e-300, 0, 0 if same else 3)
    g1 = pm.tested_blocks(T, T, k, ops=pm.L | pm.K, tol=1e-7, sym=False)
    g2 = pm.tested_blocks(T, T, k, ops=pm.L | pm.K, tol=1e-7, sym=True)
    err = max(rel(g2['L'], g1['L']), rel(g2['K'], g1['K'], np.abs(g1['L']).max()), rel(g2['i4K'], g1['i4K'], np.abs(g1['L']).max()))
    record('api/sym-vs-full', 'L|K 40x40', err, 1e-6, g1['est'].max(), max(g1['status'].max(), g2['status'].max()))
    # a bad pair must not poison its neighbours
    bad = T.copy()
    bad[5, 2] = bad[5, 0]
    r = pm.tested_pairs(bad, T, k, ops=pm.L, tol=1e-7)
    ok = r['status'][5] == 4 and np.all(r['status'][np.arange(n) != 5] == 0) and np.array_equal(r['L'][6], g1['L'][6, 6])
    record('api/status-isolation', 'degenerate pair 5 of 40', 0 if ok else 1, 1e-300, 0, 0 if ok else 3)
    # concurrent callers: four threads at once through each batched entry on a pool of 4, each at a k of its own,
    # against one caller at a time; then each through an input error of its own against its message
    u = np.array([[0.0, 0, 0], [1, 0, 0], [0, 1, 0]])
    px = rng.normal(size=(20000, 3))*3
    dw = rng.normal(size=(20000, 3))
    dw /= np.linalg.norm(dw, axis=1)[:, None]
    run = (lambda q, th: pm.tested_blocks(T, T, q, ops=pm.L | pm.NK, tol=1e-7, threads=th),
           lambda q, th: pm.tested_pairs(T, np.roll(T, 1, axis=0), q, ops=15, tol=1e-7, threads=th),
           lambda q, th: pm.point_moments(T[0], q, px, p=2, tol=1e-8, threads=th),
           lambda q, th: pm.pw_moments(T[0], q, dw, p=3, tol=1e-8, threads=th))
    fail = ((lambda: pm.moments_pair(u, u + [0, 0, 1], 1.0, p=0), 'peakmom_eval_moments_pair: bad p or parts'),
            (lambda: pm.point_moments(u, 1.0, px[:1], p=0), 'peakmom_eval_point_moments: bad p or npts'),
            (lambda: pm.pw_moments(u, 1.0, dw[:1], p=0), 'peakmom_eval_pw_moments: bad p or ndir'),
            (lambda: pm.tested_pairs(u[None], u[None] + [0, 0, 1], 1.0, p=0),
             'peakmom_eval_tested_pairs: bad counts, p, ops or family'))
    ks = k + 0.25*np.arange(4)
    ref = [[f(q, 4) for q in ks] for f in run]
    same, right, go = [0]*4, [0]*4, threading.Barrier(4, timeout=120)

    def worker(i):
        for f, r0 in zip(run, ref):
            go.wait()
            try:
                r = f(ks[i], 4)
                same[i] += all(np.array_equal(r[x], r0[i][x]) for x in r)
            except pm.PeakmomError:
                pass
        go.wait()
        for _ in range(500):
            try:
                fail[i][0]()
            except pm.PeakmomError as e:
                right[i] += str(e) == fail[i][1]

    th = [threading.Thread(target=worker, args=(i,), daemon=True) for i in range(4)]
    [t.start() for t in th]
    [t.join(75) for t in th]
    ok = same == [4]*4
    record('api/concurrent-callers', '4 threads at 4 k through blocks, pairs, points, directions against one at a time',
           0 if ok else 1, 1e-300, 0, 0 if ok else 3)
    ok = right == [500]*4
    record('api/concurrent-last-error', '4 threads x 500 errors of their own', 0 if ok else 1, 1e-300, 0, 0 if ok else 3)
    if any(t.is_alive() for t in th):  # a caller stuck in the pool: the report so far, before the next pool call
        report(list(dict.fromkeys(r['check'].split('/')[0] for r in R)))
        sys.stdout.flush()
        os._exit(1)
    # large batches, points and directions
    big = np.array([random_tri(rng) + rng.normal(size=3)*60 for _ in range(2000 if QUICK else 20000)])
    r = pm.tested_pairs(big, np.roll(big, 1, axis=0), k, ops=pm.L, tol=1e-6)
    record('api/large-batch', f'{len(big)} random pairs', 0, 1e-300, r['est'].max(), int((r['status'] > 5).any()))
    pts = rng.normal(size=(20000 if QUICK else 100000, 3))*3
    r = pm.point_moments(T[0], k, pts, p=2, tol=1e-6)
    record('api/large-points', f'{len(pts)} points', 0, 1e-300, r['est'], r['status'] if r['status'] != 5 else 0)
    dirs = rng.normal(size=(20000 if QUICK else 100000, 3))
    dirs /= np.linalg.norm(dirs, axis=1)[:, None]
    r = pm.pw_moments(T[0], k, dirs, p=3, tol=1e-8)
    record('api/large-dirs', f'{len(dirs)} directions', 0, 1e-300, r['est'], r['status'])
    # rejections
    nan = float('nan')
    rej = []
    for name, call, want in (
            ('p=0', lambda: pm.moments_pair(T[0], T[1], 1.0, p=0), 2),
            ('p=4', lambda: pm.moments_pair(T[0], T[1], 1.0, p=4), 2),
            ('parts=0', lambda: pm.moments_pair(T[0], T[1], 1.0, parts=0), 2),
            ('tol=0', lambda: pm.moments_pair(T[0], T[1], 1.0, tol=0.0), 2),
            ('tol=1', lambda: pm.moments_pair(T[0], T[1], 1.0, tol=1.0), 2),
            ('tol=nan', lambda: pm.moments_pair(T[0], T[1], 1.0, tol=nan), 2),
            ('far_ratio=0', lambda: pm.moments_pair(T[0], T[1], 1.0, far_ratio=0.0), 2),
            ('far_ratio=inf', lambda: pm.moments_pair(T[0], T[1], 1.0, far_ratio=float('inf')), 2),
            ('snap=1', lambda: pm.moments_pair(T[0], T[1], 1.0, snap=1.0), 2),
            ('fixed_order=65', lambda: pm.moments_pair(T[0], T[1], 1.0, fixed_order=65), 2),
            ('fixed_order=-2', lambda: pm.moments_pair(T[0], T[1], 1.0, fixed_order=-2), 2),
            ('k=nan', lambda: pm.moments_pair(T[0], T[1], nan), 3),
            ('k=inf', lambda: pm.moments_pair(T[0], T[1], float('inf')), 3),
            ('k d>1e8', lambda: pm.moments_pair(T[0], T[1], 2e8), 2),
            ('vertex nan', lambda: pm.moments_pair(np.array([[nan, 0, 0], [1, 0, 0], [0, 1, 0]]), T[1], 1.0), 3),
            ('degenerate', lambda: pm.moments_pair(np.array([[0, 0, 0], [1, 0, 0], [2, 0, 0.0]]), T[1], 1.0), 4),
            ('zero triangle', lambda: pm.moments_pair(np.zeros((3, 3)), T[1], 1.0), 4),
            ('L with k=0', lambda: pm.tested_pairs(T[:1], T[1:2], 0.0, ops=pm.L), 2),
            ('K with k=0 ok', lambda: pm.tested_pairs(T[:1], T[1:2], 0.0, ops=pm.K), 0),
            ('RWG nbf=4', lambda: pm.tested_pairs(T[:1], T[1:2], 1.0, nbf=(4, 3)), 2),
            ('RWG p=2', lambda: pm.tested_pairs(T[:1], T[1:2], 1.0, p=2), 2),
            ('sym with nK', lambda: pm.tested_blocks(T[:2], T[:2], 1.0, ops=pm.NK, sym=True), 2),
            ('sym nt!=ns', lambda: pm.tested_blocks(T[:2], T[:3], 1.0, ops=pm.L, sym=True), 2),
            ('non-unit direction', lambda: pm.pw_moments(T[0], 1.0, np.array([[0.0, 0, 2]])), 2),
            ('nan point', lambda: pm.point_moments(T[0], 1.0, np.array([[nan, 0, 0]])), 3),
            ('non-tangential table', lambda: pm.tested_pairs(T[:1], T[1:2], 1.0, fam=(pm.TABLES, pm.RWG), nbf=(1, 3),
                                                             tables=((np.ones((1, 1, 3, 3)), np.zeros((1, 1, 3)), np.zeros((1, 1, 3))), None)), 2)):
        try:
            r = call()
            got = int(np.max(r['status'])) if isinstance(r, dict) else 0
        except pm.PeakmomError as e:
            got = e.status
        rej.append((name, got, want))
        record('api/reject', f'{name}: status {got} (want {want})', 0 if got == want else 1, 1e-300, 0, 0 if got == want else 3)
    # status 5 of a single call is returned with its est; an input error raises with the entry's message
    u = np.array([[0.0, 0, 0], [1, 0, 0], [0, 1, 0]])
    r = pm.moments_pair(u, u + [0, 0, 0.02], 70.0, tol=1e-4)
    ok = r['status'] == 5 and r['est'] > 1e-4
    record('api/not-met-returned', 'near pair at k d 99, tol 1e-4', 0 if ok else 1, 1e-300, 0, 0 if ok else 3)
    try:
        pm.moments_pair(np.array([[0, 0, 0], [1, 0, 0], [2, 0, 0.0]]), u, 1.0)
        msg = ''
    except pm.PeakmomError as e:
        msg = f'{e.status} {e}'
    ok = msg == '4 peakmom_eval_moments_pair: degenerate triangle'
    record('api/error-message', 'collinear T', 0 if ok else 1, 1e-300, 0, 0 if ok else 3)
    # determinism of repeated calls and of est
    a = pm.tested_blocks(T[:8], T[:8], k, ops=15, tol=1e-9)
    b = pm.tested_blocks(T[:8], T[:8], k, ops=15, tol=1e-9)
    same = all(np.array_equal(a[x], b[x]) for x in a)
    record('api/repeat-bitwise', '8x8 all ops', 0 if same else 1, 1e-300, 0, 0 if same else 3)


def check_fixed(rng):
    """fixed_order modes: -1 and the orders from 32 agree with the ladder to 1e-6, the lower orders run; est is
    tol (or a floor above it) on trust and -1 at a positive order; -1 outside the calibrated routes and angles is the ladder's
    call (B37)."""
    for cls in ('self', 'edge', 'vertex', 'near', 'far'):
        for trial in range(3 if not QUICK else 1):
            T = random_tri(rng)
            S = place(rng, T, cls)
            kd = 2.4
            ref, er, sr = moments(T, S, kd, p=1, tol=1e-12)
            m0, e0, s0 = moments(T, S, kd, p=1, tol=1e-8)
            for fo in (-1, 1, 2, 4, 8, 16, 32, 40, 64):
                m, e, st = moments(T, S, kd, p=1, tol=1e-8, fixed_order=fo)
                err = max(rel(m[x], ref[x], np.abs(ref['A']).max()) for x in m)
                want = 1e-6 if fo == -1 or fo >= 32 else 10.0
                ok = ((st == 0 and e == 1e-8) or (st, e) == (s0, e0) and all((m[x] == m0[x]).all() for x in m)
                      if fo == -1 else st == 0 and e == -1)
                record('fixed_order', f'{cls} fixed_order={fo} (est tol on trust, -1 at an order)', err, want, e,
                       0 if ok else 3, repro(T, S, kd, 1, 1e-8, f'fixed_order={fo}'))


def check_complex_k(rng):
    """Lossy and gaining media: Im k of both signs up to the overflow edge; swap and frame consistency; status 3
    instead of garbage beyond."""
    for cls in ('edge', 'near', 'far'):
        for trial in range(3 if not QUICK else 1):
            T = random_tri(rng)
            S = place(rng, T, cls, gap=3.0 if cls == 'far' else None)
            for kd in (1j, -1j, 5 + 5j, 5 - 5j, 50j, 100j, -100j, 400j, -400j, 1e3j, -1e3j):
                tol = 1e-8
                try:
                    m0, e0, s0 = moments(T, S, kd, p=1, tol=tol)
                    m1, e1, s1 = moments(S, T, kd, p=1, tol=tol)
                    m2, e2, s2 = moments(T*3 + 1, S*3 + 1, kd/3, p=1, tol=tol)
                    err = max(rel(m1['A'].T, m0['A']), rel(m2['A']/27, m0['A']),
                              rel(m1['D'].transpose(1, 0, 2), m0['B'], np.abs(m0['A']).max()))
                    finite = all(np.isfinite(v).all() for v in m0.values())
                    st = 5 if 5 in (s0, s1, s2) else max(s0, s1, s2)
                    if st == 3 and -kd.imag*6 > 700:                 # e^{-Im k R} beyond the range of a double
                        record('complex-k', f'{cls} k·d={kd}: overflow reported (status 3)', 0, tol, -1, 0)
                        continue
                    record('complex-k', f'{cls} k·d={kd}', err if finite else 1.0, tol, max(e0, e1, e2), st,
                           repro(T, S, kd, 1, tol))
                except pm.PeakmomError as e:
                    record('complex-k', f'{cls} k·d={kd}: status {e.status}', 0, tol, -1, 0 if e.status == 3 else e.status,
                           repro(T, S, kd, 1, tol))


def check_reference(rng):
    """Random pairs of every class against the independent integrator (numba), p = 1..3, thin shapes
    included (its tensor scheme for an inner triangle seen from outside and the cuts of its outer rule
    along the near edges of the other triangle took them in).  The integrator is run at two resolutions
    and a case whose two references differ by more than tol/10 is set aside: the report counts them."""
    import reference as ref
    for cls in ('self', 'edge', 'vertex', 'near', 'far'):
        for trial in range(4 if not QUICK else 1):
            T = random_tri(rng, rng.choice(['random', 'random', 'cap', 'needle', 'sliver']))
            S = place(rng, T, cls)
            for kd in ((0.0, 2 - 0.4j, 10.0) if not QUICK else (2 - 0.4j,)):
                near = cls == 'near'
                t0 = time.perf_counter()
                h, ng = (0.04, 24) if near else (0.06, 20)
                r3 = ref.ref_moments(T, S, kd, p=3, parts='ABCD', h_ts=h, ng=ng)
                r3c = ref.ref_moments(T, S, kd, p=3, parts='ABCD', h_ts=1.5*h, ng=ng - 4)
                dt = time.perf_counter() - t0
                conv = max(rel(r3c[x], r3[x], np.abs(r3['A']).max()) for x in r3)
                for p in (1, 2, 3):
                    rp = ref.lower(r3, p) if p < 3 else r3
                    for tol in (1e-6, 1e-10):
                        if conv > 0.1*tol:
                            SKIPPED.append(f'{cls} k·d={kd} p={p} tol={tol:g}: references differ by {conv:.1e}')
                            continue
                        m, e, st = moments(T, S, kd, p=p, tol=tol)
                        err = max(rel(m[x], rp[x], np.abs(rp['A']).max()) for x in m)
                        record('reference', f'{cls} k·d={kd} p={p} tol={tol:g} (ref {dt:.1f} s)', err, tol, e, st,
                               repro(T, S, kd, p, tol))


# -------------------------------------------------------------------------------------------------- report
def report(selected):
    print(f'# PEAKMOM stress report\n\n{pm.dll_path}, version {pm.version()}, {time.perf_counter() - T0:.0f} s, seed {SEED}, '
          f'{"quick" if QUICK else "full"}\n')
    print('| check | cases | silent (err > 10 tol, status 0) | over (err > tol, status 0) | not met (5) | '
          'errors (status ≥ 2) | worst err/tol | worst err/est |\n|---|---|---|---|---|---|---|---|')
    silent_all = 0
    for name in selected:
        rows = [r for r in R if r['check'].split('/')[0] == name]
        ok = [r for r in rows if r['status'] == 0]
        silent = [r for r in ok if r['err'] > 10*r['tol']]
        over = [r for r in ok if r['err'] > r['tol']]
        nm = [r for r in rows if r['status'] == 5]
        bad = [r for r in rows if r['status'] not in (0, 5)]
        we = max((r['err']/r['tol'] for r in ok), default=0)
        wr = max((r['err']/max(r['est'], 1e-16) for r in ok if r['est'] > 0), default=0)
        silent_all += len(silent) + len(bad)
        print(f'| {name} | {len(rows)} | {len(silent)} | {len(over)} | {len(nm)} | {len(bad)} | {we:.2g} | {wr:.2g} |')
    if SKIPPED:
        print(f'\nReference cases set aside, the two resolutions of the integrator apart by more than tol/10: '
              f'{len(SKIPPED)} (e.g. {SKIPPED[0]})')
    worst = [r for r in R if (r['status'] == 0 and r['err'] > r['tol']) or r['status'] not in (0, 5)]
    if worst:
        print(f'\n## Findings ({len(worst)}: status 0 above tol and error statuses)')
        for name in selected:
            rows = sorted([r for r in worst if r['check'].split('/')[0] == name], key=lambda r: -r['err']/r['tol'])
            if not rows:
                continue
            print(f'\n### {name} ({len(rows)})\n\n| check | case | err | tol | err/tol | est | status | reproducer |'
                  '\n|---|---|---|---|---|---|---|---|')
            for r in rows:
                silent = ' **silent**' if r['status'] == 0 and r['err'] > 10*r['tol'] else ''
                print(f"| {r['check']}{silent} | {r['case']} | {r['err']:.2e} | {r['tol']:.0e} | {r['err']/r['tol']:.1f} | "
                      f"{r['est']:.1e} | {r['status']} | `{r['rep']}` |")
    nm = sorted([r for r in R if r['status'] == 5 and r['err'] > 10*max(r['est'], r['tol'])], key=lambda r: -r['err'])
    if nm:
        print(f'\n## Status 5 with the error above 10 max(est, tol) ({len(nm)}; the 20 worst)\n\n| check | case | err | tol | est | reproducer |\n|---|---|---|---|---|---|')
        for r in nm[:20]:
            print(f"| {r['check']} | {r['case']} | {r['err']:.2e} | {r['tol']:.0e} | {r['est']:.1e} | `{r['rep']}` |")
    return silent_all


CHECKS = dict(similarity=check_similarity, permutation=check_permutation, swap=check_swap, tables=check_tables,
              static=check_static, ladder=check_ladder, electrical=check_electrical, geometry=check_geometry,
              contact=check_contact, snap=check_snap, points=check_points, pw=check_pw, identity=check_identity,
              api=check_api, fixed_order=check_fixed, far=check_far, **{'complex-k': check_complex_k}, reference=check_reference)

if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--quick', action='store_true')
    ap.add_argument('--seed', type=int, default=0)
    ap.add_argument('--ref', action='store_true', help='also the independent integrator (numba)')
    ap.add_argument('--only', default='', help='comma-separated check names')
    a = ap.parse_args()
    QUICK, SEED = a.quick, a.seed
    names = [n for n in (a.only.split(',') if a.only else CHECKS) if n != 'reference' or a.ref or a.only]
    for name in names:
        t = time.perf_counter()
        CHECKS[name](np.random.default_rng(a.seed + 1000*len(name)))
        print(f'<!-- {name}: {time.perf_counter() - t:.1f} s -->', file=sys.stderr)
    sys.exit(1 if report(names) else 0)
