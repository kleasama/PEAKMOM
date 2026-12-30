"""Tested blocks L, nL, K, nK of two flat triangles from their definitions: the truth of accuracy.py.

A_ij = <N_i, g N_j> and G_ij = <N_i, grad_x g N_j>, order-p Lagrange shapes N; no integration by parts.
far    tensor Gauss rule on T x T'
near   Gauss rule on cells of T graded to the edges of T'; S, grad S by the point entry (polar route), which has
       its own reference (kernel/test/reference_point.txt) and shares no order or rule with the near route
touch  relative coordinates x - y = t z: 1/R cancels; the faces of z are cut to cells no larger than their
       distance to 0.  Shares no code with the kernel
"""
import functools

import numpy as np

import peakmom as pm

NODE = {1: [(1, 0, 0), (0, 1, 0), (0, 0, 1)],
        2: [(2, 0, 0), (0, 2, 0), (0, 0, 2), (0, 1, 1), (1, 0, 1), (1, 1, 0)],
        3: [(3, 0, 0), (0, 3, 0), (0, 0, 3), (0, 2, 1), (0, 1, 2), (1, 0, 2), (2, 0, 1), (2, 1, 0),
            (1, 2, 0), (1, 1, 1)]}
MAX_CELLS, TINY = 200000, 1e-100


@functools.lru_cache(None)
def gauss(n):
    x, w = np.polynomial.legendre.leggauss(n)
    return (x + 1)/2, w/2


@functools.lru_cache(None)
def collapsed(n):
    """Barycentric points (n (n + 1), 3) and weights (sum 1) of the collapsed Gauss rule."""
    (u, wu), (v, wv) = gauss(n + 1), gauss(n)
    u, v = (a.ravel() for a in np.meshgrid(u, v, indexing='ij'))
    return np.stack([1 - u, u*(1 - v), u*v], 1), 2*u*np.outer(wu, wv).ravel()


def diam(T):
    return max(np.linalg.norm(T[i] - T[i - 1]) for i in range(3))


def area2(T):
    return np.linalg.norm(np.cross(T[1] - T[0], T[2] - T[0]))


def shapes(p, b):
    """Shapes (..., M) at barycentric points b (..., 3)."""
    f = [[np.ones_like(b)], [], [], []]
    for a in range(p):
        f[a + 1] = [f[a][0]*(p*b - a)/(a + 1)]
    return np.stack([f[i][0][..., 0]*f[j][0][..., 1]*f[l][0][..., 2] for i, j, l in NODE[p]], -1)


def tensor(T, S, k, p, n):
    b, w = collapsed(n)
    x, y, N = b @ T, b @ S, shapes(p, b)*w[:, None]
    d = x[:, None] - y[None]
    R = np.sqrt((d*d).sum(2))
    g = np.exp(1j*k*R)/(4*np.pi*R)
    F = g*(1j*k*R - 1)/R**2
    s = area2(T)*area2(S)/4
    return s*(N.T @ g @ N), s*np.stack([N.T @ (F*d[..., c]) @ N for c in range(3)], 2)


def seg_dist(x, S):
    """Distance of points x (..., 3) to each edge i, i + 1 of S (..., 3)."""
    r = []
    for i in range(3):
        a, e = S[i], S[(i + 1) % 3] - S[i]
        t = np.clip((x - a) @ e/(e @ e), 0, 1)
        r.append(np.linalg.norm(x - a - t[..., None]*e, axis=-1))
    return np.stack(r, -1)


def cut(ok, cells, lo, hi, need):
    """Keeps the cells lo, hi (nd, n) that are ok; halves the others on their side of greatest need (nd, n)."""
    cells.append((lo[:, ok], hi[:, ok]))
    lo, hi, d = lo[:, ~ok], hi[:, ~ok], need[:, ~ok].argmax(0)
    i, mid = np.arange(len(d)), (lo + hi)/2
    lo2, hi2 = lo.copy(), hi.copy()
    lo2[d, i] = hi2[d, i] = mid[d, i]
    lo, hi = np.concatenate([lo, lo2], 1), np.concatenate([hi2, hi], 1)
    if lo.shape[1] > MAX_CELLS:
        raise RuntimeError('truth: too many cells')
    return lo, hi


def points(cells, n):
    """Tensor Gauss points (nd, npts) and weights on the cells."""
    lo, hi = (np.concatenate(c, 1) for c in zip(*cells))
    nd = len(lo)
    x, w = gauss(n)
    x = np.array(np.meshgrid(*[x]*nd, indexing='ij')).reshape(nd, -1)
    w = np.prod(np.meshgrid(*[w]*nd, indexing='ij'), axis=0).ravel()
    return (lo[..., None] + (hi - lo)[..., None]*x[:, None]).reshape(nd, -1), (np.prod(hi - lo, 0)[:, None]*w).ravel()


def graded(T, S, k, p, n, ratio):
    """T from its vertex a farthest from S: x = a + u ((1 - v) b + v c - a).  S, grad S are singular on the edges
    of S only: a side of a cell across an edge, or near its ends, is no longer than ratio x its distance."""
    ia = seg_dist(T, S).min(1).argmax()
    a, b, c = np.roll(T, -ia, 0)
    e = np.roll(S, -1, 0) - S
    e /= np.linalg.norm(e, axis=1)[:, None]

    def across(d):
        """Length of d (..., 3) across each edge of S."""
        return np.linalg.norm(np.cross(d[..., None, :], e), axis=-1)
    grid = np.array(np.meshgrid(*[np.linspace(0, 1, 4)]*2, indexing='ij')).reshape(2, -1)
    lo, hi, cells = np.zeros((2, 1)), np.ones((2, 1)), []
    while lo.shape[1]:
        (u, v), du, dv = lo[..., None] + (hi - lo)[..., None]*grid[:, None], *(hi - lo)
        x = a + u[..., None]*(b - a + v[..., None]*(c - b))
        side = [du[:, None, None]*(b - a + np.stack([lo[1], hi[1]], 1)[..., None]*(c - b)),
                (dv*hi[0])[:, None, None]*(c - b)[None, None]]
        cross = np.array([across(d).max(1) for d in side])                      # (2, cells, edges)
        full = np.array([np.linalg.norm(d, axis=2).max(1) for d in side])       # (2, cells)
        edge = seg_dist(x, S).min(1) - cross.sum(0)/6                           # least distance: grid step 1/3
        ends = np.linalg.norm(x[:, :, None] - S, axis=3).min((1, 2)) - full.sum(0)/6
        need = np.maximum((cross/np.maximum(edge, TINY)).max(2), full/np.maximum(ends, TINY))
        need = np.maximum(need/ratio, abs(k)*full/3)
        lo, hi = cut(need.max(0) <= 1, cells, lo, hi, need)
    (u, v), w = points(cells, n)
    l = np.empty((len(u), 3))
    l[:, ia], l[:, (ia + 1) % 3], l[:, (ia + 2) % 3] = 1 - u, u*(1 - v), u*v
    N = shapes(p, l)*(w*u*area2(T))[:, None]
    r = pm.point_moments(S, k, l @ T, p=p, order=16)       # default order 10: 3e-7
    return N.T @ r['S'].T, np.stack([N.T @ r['gradS'][c].T for c in range(3)], 2)


# Regions: t, u, v (reference points 0 < u2 < u1 < 1) and z as functions of radial r = (xi, eta..) and face f.
def _self(m, r, f):
    x, e, h = r
    a = [(x, x*(1 - e + e*h)), (x, x*e*(1 - h + h*f[0])), (x*(1 - e*h*f[0]), x*e*(1 - h*f[0]))][m//2]
    b = [(x*(1 - e*h*f[0]), x*(1 - e)), (x*(1 - e*h), x*e*(1 - h)), (x, x*e*(1 - h))][m//2]
    z = [(f[0], 1), (1, f[0]), (-f[0], 1 - f[0])][m//2]
    return (a, b, z + (0, 0)) if m % 2 == 0 else (b, a, tuple(-c for c in z) + (0, 0))


def _edge(m, r, f):
    (x, e), (a, b) = r, f
    pq = [((0, b), (-a, 1 - a)), ((0, 1), (-a*b, a*(1 - b))), ((-a, 1 - a), (0, a*b)),
          ((-a*b, a*(1 - b)), (0, 1)), ((-a*b, 1 - a*b), (0, a))][m]
    (u, v) = ((x*(1 + e*c), x*e*d) for c, d in pq)
    return u, v, pq[0] + pq[1]


def _vertex(m, r, f):
    (x,), (a, b, c) = r, f
    pq = ((1, a), (b, b*c)) if m == 0 else ((b, b*c), (1, a))
    (u, v) = ((x*c0, x*c1) for c0, c1 in pq)
    return u, v, pq[0] + pq[1]


# shared vertices: map, regions, face dimension, Jacobian beyond t^2 (radial, face)
TOUCH = {3: (_self, 6, 1, lambda r: r[0]/r[2], lambda m, f: 1),
         2: (_edge, 5, 2, lambda r: r[0], lambda m, f: f[0] if m else 1),
         1: (_vertex, 2, 3, lambda r: r[0], lambda m, f: f[1])}


def touching(T, S, k, p, n, ratio, nr):
    share = [(i, j) for i in range(3) for j in range(3) if (T[i] == S[j]).all()]
    ord_t, ord_s = ([s[c] for s in share] + [i for i in range(3) if i not in [s[c] for s in share]] for c in (0, 1))
    et, es = (np.array([P[o[1]] - P[o[0]], P[o[2]] - P[o[1]]]) for P, o in ((T, ord_t), (S, ord_s)))
    fun, regions, nd, jr, jf = TOUCH[len(share)]
    E = np.concatenate([et, -es]) if len(share) < 3 else np.concatenate([et, 0*es])
    dummy = [0.5]*(4 - nd)
    corner = np.array(np.meshgrid(*[[0, 1]]*nd, indexing='ij')).reshape(nd, -1)
    M = len(NODE[p])
    A, G = np.zeros((M, M), complex), np.zeros((M, M, 3), complex)

    def image(m, f):
        c = fun(m, dummy, f)[2]
        return sum(np.broadcast_to(c[i], f[0].shape)[..., None]*E[i] for i in range(4))
    for m in range(regions):
        lo, hi, cells = np.zeros((nd, 1)), np.ones((nd, 1)), []
        while lo.shape[1]:                                  # cut the longest side of a cell too near 0
            z = image(m, lo[..., None] + (hi - lo)[..., None]*corner[:, None])
            c = z.mean(1)
            side = np.array([np.linalg.norm(z[:, corner[d] == 1] - z[:, corner[d] == 0], axis=2).max(1)
                             for d in range(nd)])
            ext = side.max(0)
            ok = np.linalg.norm(c, axis=1) - np.linalg.norm(z - c[:, None], axis=2).max(1) >= ext/ratio
            ok &= abs(k)*ext <= 4
            lo, hi = cut(ok, cells, lo, hi, side)
        f, wf = points(cells, n)
        wf = wf*jf(m, f)
        z = image(m, f)
        rz = np.sqrt((z*z).sum(1))
        q = nr + int(0.5*abs(k)*rz.max())
        rx, rw = gauss(q)
        nrad = 4 - nd
        r = np.array(np.meshgrid(*[rx]*nrad, indexing='ij')).reshape(nrad, -1)
        t = np.prod(r, 0)
        wr = np.prod(np.meshgrid(*[rw]*nrad, indexing='ij'), axis=0).ravel()*jr(r)
        for s in range(0, len(wf), 1 + 400000//len(t)):
            i = slice(s, s + 1 + 400000//len(t))
            ff = f[:, i, None]
            u, v, _ = fun(m, r[:, None], ff)
            Ns = []
            for (a, b), o in ((u, ord_t), (v, ord_s)):
                a, b = (np.broadcast_to(c, (ff.shape[1], len(t))) for c in (a, b))
                bary = np.empty(a.shape + (3,))
                bary[..., o[0]], bary[..., o[1]], bary[..., o[2]] = 1 - a, a - b, b
                Ns.append(shapes(p, bary))
            kr = 1j*k*rz[i, None]*t
            g = np.exp(kr)/(4*np.pi*rz[i, None])*wf[i, None]*wr
            Nt = np.swapaxes(Ns[0], 1, 2)
            A += (Nt @ ((g*t)[..., None]*Ns[1])).sum(0)
            D = Nt @ ((g*(kr - 1)/rz[i, None]**2)[..., None]*Ns[1])
            G += np.einsum('fab,fc->abc', D, z[i])
    s = area2(T)*area2(S)
    return A*s, G*s


LEVEL = dict(far=((26,), (34,), (38,)), near=((5, 1.4), (8, 1.4), (11, 1.4)),
             touch=((6, 1.4, 8), (8, 1.4, 10), (10, 1.4, 12)))


def blocks(kind, T, S, k, p, ft, fs, level=0):
    """[L, nL, K, nK] for tables ft, fs (f, div f at the nodes); kind far, near, touch; level 0 to 2 (finest)."""
    k = complex(k)
    n, *o = LEVEL[kind][level]
    A, G = dict(far=tensor, near=graded, touch=touching)[kind](T, S, k, p, n + p - 1, *o)
    (a, da), (b, db) = ft[:2], fs[:2]
    na = np.cross(np.cross(T[1] - T[0], T[2] - T[0])/area2(T), a)
    curl = np.cross(G[:, :, None], b.transpose(1, 0, 2)[None])                      # (i, j, b, 3)

    def dot(u, v):
        return np.einsum('aic,ij,bjc->ab', u, A, v, optimize=True)
    return np.array([-1j*k*(dot(a, b) - da @ A @ db.T/k**2),
                     -1j*k*(dot(na, b) + np.einsum('aic,ijc,bj->ab', na, G, db, optimize=True)/k**2),
                     np.einsum('aic,ijbc->ab', a, curl), np.einsum('aic,ijbc->ab', na, curl)])
