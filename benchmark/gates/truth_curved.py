"""Tested blocks and potentials of 6-node triangles from their definitions: the truth of accuracy_curved.py.

No integration by parts, no extraction, no kernel code.  Side: fields f (rot: n x f) of tables fh, dh on nodes x.
far    tensor Gauss rule on T x T'
near   Gauss rule on cells of T graded to the edges of T'; potentials: T' split at its closest point, sinh maps
touch  relative coordinates of truth.py on the curved maps: the integrand is formed at each pair of points, and
       the pairs (x, y) and (y, x) of one triangle give the principal value
"""
import numpy as np
from truth import MAX_CELLS, NODE, TINY, TOUCH, collapsed, cut, diam, gauss, points, shapes

CORNER = np.array([[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]])
SEG = 8                                                    # chords per edge of T' for the grading
CHUNK = 100000                                             # point pairs at once


def bary(u):
    return np.stack([1 - u[..., 0] - u[..., 1], u[..., 0], u[..., 1]], -1)


def dot(a, b):
    return (a*b).sum(-1)


def slopes(p, h=1e-30):
    """d/du, d/dv of the shapes (M nodes, M shapes)."""
    b = np.array(NODE[p])/p + 0j
    return [shapes(p, b + 1j*h*np.array(d)).imag/h for d in ((-1, 1, 0), (-1, 0, 1))]


class Side:
    def __init__(self, x, p, fh, dh, rot=False):
        self.x, self.p, self.rot = x, p, rot
        a, b, c = x[:3]
        m1, m2, m3 = x[3:]
        self.c = np.array([a, 4*m3 - 3*a - b, 4*m2 - 3*a - c, 2*(a + b) - 4*m3, 4*(a + m1 - m2 - m3), 2*(a + c) - 4*m2])
        F1, F2 = fh[..., 0].T, fh[..., 1].T                # (M, nbf)
        self.F, self.D = (F1, F2), [dh.T]
        if rot:
            du, dv = slopes(p)
            self.D = [F1, F2, du @ F1, du @ F2, dv @ F1, dv @ F2]

    def y(self, u):
        a, b = u[..., :1], u[..., 1:]
        c = self.c
        return c[0] + a*(c[1] + a*c[3] + b*c[4]) + b*(c[2] + b*c[5])

    def tangents(self, u):
        a, b = u[..., :1], u[..., 1:]
        c = self.c
        return c[1] + 2*a*c[3] + b*c[4], c[2] + a*c[4] + 2*b*c[5]

    def rows(self, u):
        """n J, e1, e2: f dS = (e1 F1 + e2 F2) du; s (..., r): div f dS = sum_r s_r D_r du."""
        a, b = self.tangents(u)
        n = np.cross(a, b)
        if not self.rot:
            return n, a, b, np.ones(u.shape[:-1] + (1,))
        # J div (n x f) = d_v (f.a) - d_u (f.b), f = (a F1 + b F2)/J
        J = np.sqrt(dot(n, n))
        huu, huv, hvv = 2*self.c[3], self.c[4], 2*self.c[5]
        Ju, Jv = dot(n, np.cross(huu, b) + np.cross(a, huv))/J, dot(n, np.cross(huv, b) + np.cross(a, hvv))/J
        E, F, G = dot(a, a), dot(a, b), dot(b, b)
        s = [(2*dot(a, huv) - dot(huu, b) - dot(a, huv))/J + (F*Ju - E*Jv)/J**2,
             (dot(huv, b) + dot(a, hvv) - 2*dot(b, huv))/J + (G*Ju - F*Jv)/J**2, -F/J, -G/J, E/J, F/J]
        n1 = n/J[..., None]
        return n, np.cross(n1, a), np.cross(n1, b), np.stack(s, -1)

    def fields(self, u):
        """y, f dS (..., nbf, 3), div f dS (..., nbf), unit normal at u (..., 2), per du."""
        n, e1, e2, s = self.rows(u)
        N = shapes(self.p, bary(u))
        w = sum((N @ F)[..., None]*e[..., None, :] for F, e in zip(self.F, (e1, e2)))
        d = sum((N @ D)*s[..., r, None] for r, D in enumerate(self.D))
        return self.y(u), w, d, n/np.sqrt(dot(n, n))[..., None]

    def moments(self, x, u, w, k):
        """Potentials (npts, nbf, 10): A, phi, grad phi, curl A at x by the points u (npts or 1, nq, 2), weights w."""
        _, e1, e2, s = self.rows(u)
        d = x[:, None] - self.y(u)
        R = np.sqrt(dot(d, d))
        g = w*np.exp(1j*k*R)/(4*np.pi*R)
        q = g*(1j*k*R - 1)/R**2
        N = shapes(self.p, bary(u))

        def sums(z, f):                                  # sum over the points of z f_i N_a: (npts, i, M)
            f = np.swapaxes(f, -1, -2)
            return (z.real[:, None]*f) @ N + 1j*((z.imag[:, None]*f) @ N)

        def field(a, tab):                                 # rows of tab, each 3 components: (npts, nbf, 3)
            return sum(np.swapaxes(a[:, 3*r:3*r + 3] @ t, 1, 2) for r, t in enumerate(tab))
        A = np.concatenate([sums(g, e1), sums(g, e2)], 1)
        C = np.concatenate([sums(q, np.cross(d, e1)), sums(q, np.cross(d, e2))], 1)
        P, G = sums(g, s), np.concatenate([sums(q, s[..., r, None]*d) for r in range(len(self.D))], 1)
        phi = sum(P[:, r] @ t for r, t in enumerate(self.D))
        return np.concatenate([field(A, self.F), phi[..., None], field(G, self.D), field(C, self.F)], 2)


def closest(S, x):
    """Closest points u (npts, 2) of the closed triangle to x, and the distances."""
    g = np.array([(i, j) for i in range(13) for j in range(13 - i)])/12
    d = x[:, None] - S.y(g)
    u = g[dot(d, d).argmin(1)]
    step = np.array([(i, j) for i in range(-3, 4) for j in range(-3, 4)])/3
    J = np.array(S.tangents(np.full((1, 2), 1/3)))[:, 0]
    L = np.linalg.cholesky(J @ J.T)                        # equal steps in space: thin triangles
    step = step @ np.linalg.inv(L)*np.linalg.norm(J, axis=1).max()
    size = 0.1
    for _ in range(36):
        v = np.clip(u[:, None] + size*step, 0, 1)
        v /= np.maximum(v.sum(2), 1)[..., None]
        d = x[:, None] - S.y(v)
        d = dot(d, d)
        i = d.argmin(1)
        u = v[np.arange(len(x)), i]
        size *= 0.6
    return u, np.sqrt(d.min(1))


def potentials(S, x, k, n):
    """A, phi, grad phi, curl A (npts, nbf, 10) of S at x: the 3 parts of T' about the closest point, each cut at
    the foot of that point on the edge; sinh maps along the edge and along the ray."""
    n += int(0.65*abs(k)*diam(S.x))
    g, w = gauss(n)
    out = []
    for i in range(0, len(x), 1 + CHUNK//(6*n*n)):
        X = x[i:i + 1 + CHUNK//(6*n*n)]
        c, h = closest(S, X)
        ja, jb = S.tangents(c)
        us, ws = [], []
        for l in range(3):
            a, e = CORNER[l] - c, CORNER[(l + 1) % 3] - CORNER[l]
            det = a[:, 0]*e[1] - a[:, 1]*e[0]
            ta, te = a[:, :1]*ja + a[:, 1:]*jb, e[0]*ja + e[1]*jb
            t0 = -dot(ta, te)/dot(te, te)
            b = np.sqrt(np.maximum(dot(ta, ta)/dot(te, te) - t0**2, 1e-24))
            foot = np.clip(t0, 0, 1)
            for lo, hi in ((0*foot, foot), (foot, 0*foot + 1)):
                s0, s1 = np.arcsinh((lo - t0)/b), np.arcsinh((hi - t0)/b)
                s = s0[:, None] + (s1 - s0)[:, None]*g
                t, wt = t0[:, None] + b[:, None]*np.sinh(s), ((s1 - s0)*b)[:, None]*np.cosh(s)*w
                ray = a[:, None] + t[..., None]*e
                d = np.linalg.norm(ta[:, None] + t[..., None]*te[:, None], axis=2)
                r = h[:, None]/np.maximum(d, 1e-12)        # 0: the closest point is on this edge, det = 0
                s = np.arcsinh(1/r)
                q = r[..., None]*np.sinh(s[..., None]*g)
                wq = (r*s)[..., None]*np.cosh(s[..., None]*g)*w*q*(wt*det[:, None])[..., None]
                us.append((c[:, None, None] + q[..., None]*ray[:, :, None]).reshape(len(X), -1, 2))
                ws.append(wq.reshape(len(X), -1))
        out.append(S.moments(X, np.concatenate(us, 1), np.concatenate(ws, 1), k))
    return np.concatenate(out)


def contract(T, u, w, V, k):
    """[L, nL, K, nK] from the potentials V at the points u of T with weights w."""
    _, f, d, n = T.fields(u)
    f, d = f*w[:, None, None], d*w[:, None]
    nf = np.cross(n[:, None], f)
    A, phi, G, C = V[..., :3], V[..., 3], V[..., 4:7], V[..., 7:]

    def ip(a, b):
        return np.tensordot(a, b, ([0, 2], [0, 2]))
    return np.array([-1j*k*(ip(f, A) - d.T @ phi/k**2), -1j*k*ip(nf, A + G/k**2), ip(f, C), ip(nf, C)])


def tensor(T, S, k, n):
    b, w = collapsed(n)
    u, w = b[:, 1:], w/2
    x = T.y(u)
    m = 1 + CHUNK//len(w)
    V = [S.moments(x[i:i + m], u[None], w[None], k) for i in range(0, len(x), m)]
    return contract(T, u, w, np.concatenate(V), k)


def near(T, S, k, n, ratio, ns):
    """T from its vertex a farthest from T': u = a + s ((1 - t) b + t c - a).  A side of a cell across a chord of
    an edge of T', or near its corners, is no longer than ratio x its distance."""
    t = np.linspace(0, 1, SEG + 1)[:, None]
    P = np.array([S.y(CORNER[i] + t*(CORNER[(i + 1) % 3] - CORNER[i])) for i in range(3)])
    p0, e = P[:, :-1].reshape(-1, 3), (P[:, 1:] - P[:, :-1]).reshape(-1, 3)
    ee = dot(e, e)
    e1 = e/np.sqrt(ee)[:, None]

    def seg(x):
        t = np.clip((x @ e.T - dot(p0, e))/ee, 0, 1)
        return np.sqrt(np.maximum(dot(x, x)[..., None] - 2*(x @ p0.T + t*(x @ e.T)) + dot(p0, p0)
                                  + 2*t*dot(p0, e) + t*t*ee, 0))
    ia = seg(T.x[:3]).min(1).argmax()
    a, b, c = np.roll(CORNER, -ia, 0)

    def at(s, t):
        return a + s[..., None]*(b - a + t[..., None]*(c - b))
    grid = np.array(np.meshgrid(*[np.linspace(0, 1, 4)]*2, indexing='ij')).reshape(2, -1)
    lo, hi, cells = np.zeros((2, 1)), np.ones((2, 1)), []
    while lo.shape[1]:
        x = T.y(at(*(lo[..., None] + (hi - lo)[..., None]*grid[:, None]))).reshape(-1, 4, 4, 3)
        side = [x[:, 3] - x[:, 0], x[:, :, 3] - x[:, :, 0]]                    # (cells, 4, 3) along s, t
        across = np.array([np.sqrt(np.maximum(dot(d, d)[..., None] - (d @ e1.T)**2, 0)).max(1) for d in side])
        full = np.array([np.sqrt(dot(d, d)).max(1) for d in side])
        x = x.reshape(-1, 16, 3)
        edge = seg(x).min(1) - across.sum(0)/6                                 # least distance: grid step 1/3
        ends = np.linalg.norm(x[:, :, None] - S.x[:3], axis=3).min((1, 2)) - full.sum(0)/6
        need = np.maximum((across/np.maximum(edge, TINY)).max(2), full/np.maximum(ends, TINY))
        need = np.maximum(need/ratio, abs(k)*full/3)
        lo, hi = cut(need.max(0) <= 1, cells, lo, hi, need)
    (s, t), w = points(cells, n)
    if len(s) > MAX_CELLS:
        raise RuntimeError('truth: too many points')
    u = at(s, t)
    return contract(T, u, w*s, potentials(S, T.y(u), k, ns), k)


def touching(T, S, k, n, ratio, nr):
    share = [(i, j) for i in range(3) for j in range(3) if (T.x[i] == S.x[j]).all()]
    ot, os = ([s[c] for s in share] + [i for i in range(3) if i not in [s[c] for s in share]] for c in (0, 1))
    et, es = (np.array([P.x[o[1]] - P.x[o[0]], P.x[o[2]] - P.x[o[1]]]) for P, o in ((T, ot), (S, os)))
    fun, regions, nd, jr, jf = TOUCH[len(share)]
    E = np.concatenate([et, -es if len(share) < 3 else 0*es])
    corner = np.array(np.meshgrid(*[[0, 1]]*nd, indexing='ij')).reshape(nd, -1)
    Z = 0
    for m in range(regions):
        def image(f):                                      # chord triangles: x - y = t image
            z = fun(m, [0.5]*(4 - nd), f)[2]
            return sum(np.broadcast_to(z[i], f[0].shape)[..., None]*E[i] for i in range(4))
        lo, hi, cells = np.zeros((nd, 1)), np.ones((nd, 1)), []
        while lo.shape[1]:
            z = image(lo[..., None] + (hi - lo)[..., None]*corner[:, None])
            c = z.mean(1)
            side = np.array([np.linalg.norm(z[:, corner[d] == 1] - z[:, corner[d] == 0], axis=2).max(1)
                             for d in range(nd)])
            ext = side.max(0)
            ok = np.linalg.norm(c, axis=1) - np.linalg.norm(z - c[:, None], axis=2).max(1) >= ext/ratio
            lo, hi = cut(ok & (abs(k)*ext <= 4), cells, lo, hi, side)
        f, wf = points(cells, n)
        wf = wf*jf(m, f)
        rx, rw = gauss(nr + int(0.5*abs(k)*np.linalg.norm(image(f), axis=1).max()))
        r = np.array(np.meshgrid(*[rx]*(4 - nd), indexing='ij')).reshape(4 - nd, -1)
        wr = np.prod(np.meshgrid(*[rw]*(4 - nd), indexing='ij'), axis=0).ravel()*jr(r)*np.prod(r, 0)**2
        step = 1 + CHUNK//(5*len(wr))
        for i in range(0, len(wf), step):
            ff = f[:, i:i + step, None]
            ab = fun(m, r[:, None], ff)[:2]
            us = []
            for (a, b), o in zip(ab, (ot, os)):
                a, b = (np.broadcast_to(c, (ff.shape[1], len(wr))) for c in (a, b))
                l = np.empty(a.shape + (3,))
                l[..., o[0]], l[..., o[1]], l[..., o[2]] = 1 - a, a - b, b
                us.append(l[..., 1:].reshape(-1, 2))
            x, ft, dt, nt = T.fields(us[0])
            y, fs, ds, _ = S.fields(us[1])
            d = x - y
            R = np.sqrt(dot(d, d))
            g = np.outer(wf[i:i + step], wr).ravel()*np.exp(1j*k*R)/(4*np.pi*R)
            q = g*(1j*k*R - 1)/R**2
            nf = np.cross(nt[:, None], ft)

            def ip(a, b):
                return np.tensordot(a, b, ([0, 2], [0, 2])) if a.ndim == 3 else a.T @ b

            def both(z, a, b):
                v = (slice(None),) + (None,)*(b.ndim - 1)
                return ip(a, z.real[v]*b) + 1j*ip(a, z.imag[v]*b)
            c = np.cross(d[:, None], fs)
            Z = Z + np.array([-1j*k*(both(g, ft, fs) - both(g, dt, ds)/k**2),
                              -1j*k*(both(g, nf, fs) + both(q, dot(nf, d[:, None]), ds)/k**2),
                              both(q, ft, c), both(q, nf, c)])
    return Z


LEVEL = dict(far=((18,), (24,), (30,), (36,)),
             near=((5, 1.4, 14), (8, 1.4, 20), (11, 1.4, 26), (14, 1.4, 32)),
             touch=((6, 1.4, 8), (8, 1.4, 11), (10, 1.4, 14), (12, 1.4, 17)))


def blocks(kind, T, S, k, level=0):
    """[L, nL, K, nK] of the sides T, S; kind far, near, touch; level 0 to 3 (finest)."""
    return dict(far=tensor, near=near, touch=touching)[kind](T, S, complex(k), *LEVEL[kind][level])
