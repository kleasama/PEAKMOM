"""Near pairs: singularity extraction with analytic add-back on quadratic triangles (alg:cv-near)."""
from collections import namedtuple

import numpy as np

import poly
from geometry import CORNERS, monomial_list, monomials
from outer import outer_rule
from quad import tri_rule
from static import StaticMoments

Frame = namedtuple('Frame', 'u0 G rho0 w2 c3 c4')


def _dot(p, q):
    return np.einsum('bc,bc->b', p, q)


def frame(mesh, s, x, steps=1, centred=False):
    """Expansion of R^2 = |y(u) - x|^2 about u0, eq:cv-d to eq:cv-newton.  s (B,), x (B, 3).

    u0: flat projection, then `steps` Newton steps.  With rho = u - u0, exactly
    R^2 = w2 + (rho - rho0)^T G (rho - rho0) + c3(rho) + c4(rho);  G is stored as G11, G12, G22.
    centred: rho0 = 0 and w2 = R^2(u0); the linear term (zero at the nearest point) is not in the expansion.
    """
    H = mesh.hessian(s)
    u = mesh.flat_projection(s, x)
    for it in range(steps + 1):
        J1, J2 = mesh.tangents(s, u)
        d0 = mesh.y(s, u[:, None])[:, 0] - x
        G = np.stack([_dot(J1, J1) + _dot(d0, H[:, 0]), _dot(J1, J2) + _dot(d0, H[:, 1]),
                      _dot(J2, J2) + _dot(d0, H[:, 2])], 1)
        b = np.stack([_dot(J1, d0), _dot(J2, d0)], 1)
        det = G[:, 0]*G[:, 2] - G[:, 1]**2
        step = np.stack([G[:, 2]*b[:, 0] - G[:, 1]*b[:, 1], G[:, 0]*b[:, 1] - G[:, 1]*b[:, 0]], 1)/det[:, None]
        if it < steps:
            u = u - step                                        # Newton step, eq:cv-newton
    w2 = np.maximum(_dot(d0, d0) - _dot(b, step), 1e-300)       # completed square, eq:cv-sq
    if centred:
        w2, step = _dot(d0, d0), 0*step
    B = len(s)
    c3 = np.zeros((4, 4, B))
    c3[3, 0], c3[2, 1] = _dot(J1, H[:, 0]), 2*_dot(J1, H[:, 1]) + _dot(J2, H[:, 0])
    c3[1, 2], c3[0, 3] = _dot(J1, H[:, 2]) + 2*_dot(J2, H[:, 1]), _dot(J2, H[:, 2])
    c4 = np.zeros((5, 5, B))
    c4[4, 0], c4[3, 1] = _dot(H[:, 0], H[:, 0])/4, _dot(H[:, 0], H[:, 1])
    c4[2, 2] = _dot(H[:, 1], H[:, 1]) + _dot(H[:, 0], H[:, 2])/2
    c4[1, 3], c4[0, 4] = _dot(H[:, 1], H[:, 2]), _dot(H[:, 2], H[:, 2])/4
    return Frame(u, G, -step, w2, c3, c4)


def binomial(alpha, j):
    out = 1.0
    for m in range(j):
        out *= (alpha - m)/(m + 1)
    return out


def series(k, kernel):
    """Odd powers of R: 4 pi g = e^{ikR}/R ('g');  4 pi g'(R)/R = (ikR - 1) e^{ikR}/R^3 ('dg')."""
    if kernel == 'g':
        return {-1: 1.0, 1: -k**2/2, 3: k**4/24, 5: -k**6/720}
    return {-3: -1.0, -1: -k**2/2, 1: k**4/8, 3: -k**6/144, 5: k**8/5760}


def kernel_value(k, R, kernel):
    e = np.exp(1j*k*R)
    return e/R if kernel == 'g' else (1j*k*R - 1)*e/R**3


def taylor_terms(c3, c4, k, Q, kernel='g'):
    """Numerators N_d of T_Q = sum_d N_d(rho) R0^d, eq:cv-series to eq:cv-tq."""
    a = series(k, kernel)
    top = Q - min(a)
    P3, P4 = poly.powers(c3, top), poly.powers(c4, top//2)
    N = {}
    for n, an in a.items():
        for i in range(Q - n + 1):
            for l in range((Q - n - i)//2 + 1):                 # joint degree n + i + 2l <= Q
                j, d = i + l, n - 2*(i + l)
                term = an*binomial(n/2, j)*binomial(j, i)*poly.mul(P3[i], P4[l])
                N[d] = poly.add(N[d], term) if d in N else term
    return N


class Expansion:
    """Frame, Cholesky map and static moments of the points x (B, 3) against the triangles s (B,).
    One object serves both kernels."""

    def __init__(self, mesh, s, x, steps=3):
        self.mesh, self.s, self.x = mesh, s, x
        self.f = f = frame(mesh, s, x, steps, centred=True)
        # Cholesky map s = L^T rho (centred frame: rho0 = 0), eq:cv-chol: R0^2 = w2 + |s|^2
        l11 = np.sqrt(f.G[:, 0])
        l21 = f.G[:, 1]/l11
        l22 = np.sqrt(f.G[:, 2] - l21**2)
        self.det = l11*l22
        self.rho1 = (f.rho0[:, 0], 1/l11, -l21/(l11*l22))        # rho = c0 + c1 s1 + c2 s2
        self.rho2 = (f.rho0[:, 1], 0*l11, 1/l22)
        r = CORNERS[None] - (f.u0 + f.rho0)[:, None]
        image = np.stack([l11[:, None]*r[..., 0] + l21[:, None]*r[..., 1], l22[:, None]*r[..., 1]], 2)
        self.static = StaticMoments(image, np.sqrt(f.w2))

    def moments(self, k, degree, Q, rule, kernel='g'):
        """int over the triangle of u^m kappa(R) du / (4 pi), monomials m of degree <= `degree`, eq:cv-pot."""
        f, B = self.f, len(self.s)
        ps, ws = rule
        N = taylor_terms(f.c3, f.c4, k, Q, kernel)
        # add-back, eq:cv-add: A[a, b] = int s1^a s2^b T_Q ds / det L
        A = np.zeros((degree + 1, degree + 1, B), complex)
        for d, P in N.items():
            Ps = poly.compose(P, self.rho1, self.rho2)
            n = Ps.shape[0]
            low = min((a + b for a in range(n) for b in range(n - a) if Ps[a, b].any()), default=None)   # 3 i + 4 l
            if low is None:                                     # flat triangles: no curvature term
                continue
            M = np.zeros((n + degree, n + degree, B))
            for a in range(n + degree):
                for b in range(max(low - a, 0), n + degree - a):
                    M[a, b] = self.static.M(d, a, b)
            for a in range(degree + 1):
                for b in range(degree + 1 - a):
                    A[a, b] += np.einsum('xyB,xyB->B', Ps, M[a:a + n, b:b + n])
        A /= self.det
        # weights u^m = (u0 + rho(s))^m as polynomials in s
        u1 = poly.linear(self.rho1[0] + f.u0[:, 0], *self.rho1[1:])
        u2 = poly.linear(self.rho2[0] + f.u0[:, 1], *self.rho2[1:])
        U1, U2 = poly.powers(u1, degree), poly.powers(u2, degree)
        out = np.zeros((B, len(monomial_list(degree))), complex)
        for m, (i, j) in enumerate(monomial_list(degree)):
            C = poly.mul(U1[i], U2[j])
            out[:, m] = np.einsum('abB,abB->B', C, A[:C.shape[0], :C.shape[1]])
        # remainder (kernel - T_Q) on the fixed rule
        rho = ps[None] - f.u0[:, None]
        R = np.linalg.norm(self.mesh.y(self.s, ps) - self.x[:, None], axis=2)
        q = rho - f.rho0[:, None]
        R0 = np.sqrt(f.w2[:, None] + f.G[:, :1]*q[..., 0]**2 + 2*f.G[:, 1:2]*q[..., 0]*q[..., 1]
                     + f.G[:, 2:]*q[..., 1]**2)
        T = sum(poly.evaluate(P, rho)*R0**d for d, P in N.items())
        out += ((kernel_value(k, R, kernel) - T)*ws) @ monomials(ps, degree)
        return out/(4*np.pi)


def potential_moments(mesh, s, x, k, degree, Q=1, rule=None, steps=3, kernel='g'):
    """Moments of one kernel.  s (B,), x (B, 3): (B, number of monomials)."""
    return Expansion(mesh, s, x, steps).moments(k, degree, Q, rule if rule is not None else tri_rule(8), kernel)


def potentials(space, s, x, k, Q=(1, 2), n_rem=(8, 8), grad=True):
    """Point potentials of the functions of triangles s (B,) at x (B, 3), eq:cv-potl:
    A = int g f dS (B, nbf, 3), Phi = int g div f dS (B, nbf), and with grad
    grad Phi (B, nbf, 3), C = curl A = int grad g x f dS (B, nbf, 3)."""
    p, K = space.p, space.K[s]
    ex = Expansion(space.mesh, s, x)
    P = ex.moments(k, p + 1, Q[0], tri_rule(n_rem[0]), 'g')
    A, Phi = np.einsum('bm,bmac->bac', P, K[..., :3]), np.einsum('bm,bma->ba', P, K[..., 3])
    if not grad:
        return A, Phi
    # grad g = -kappa D, D = y - x: polynomial weights y f and f, eq:cv-grad
    Qm = ex.moments(k, p + 3, Q[1], tri_rule(n_rem[1]), 'dg')
    Q1 = Qm[:, :K.shape[1]]
    F = np.einsum('bm,bmac->bac', Q1, K[..., :3])
    YxF = np.einsum('bm,bmac->bac', Qm, space.YxF[s])
    dPhi = -(np.einsum('bm,bmac->bac', Qm, space.Ydiv[s])
             - x[:, None]*np.einsum('bm,bma->ba', Q1, K[..., 3])[..., None])
    C = -(YxF - np.cross(x[:, None], F))
    return A, Phi, dPhi, C


def _tested(ops, k, W, Wn, pot):
    """Blocks from test weights W (b, o, nbf, 4), Wn (b, o, nbf, 3) and potentials at the points (b, o, ...)."""
    A, Phi = pot[0], pot[1]
    out = {}
    if 'L' in ops:
        out['L'] = np.einsum('boac,bodc->bad', W[..., :3], A) - np.einsum('boa,bod->bad', W[..., 3], Phi)/k**2
    if 'nL' in ops:
        out['nL'] = np.einsum('boac,bodc->bad', Wn, A + pot[2]/k**2)
    if 'K' in ops:
        out['K'] = np.einsum('boac,bodc->bad', W[..., :3], pot[3])
    if 'nK' in ops:
        out['nK'] = np.einsum('boac,bodc->bad', Wn, pot[3])
    return out


def near_blocks(space, k, pairs, ops=('L',), Q=(1, 2), n_outer=8, n_rem=(8, 8), sinh=False, rot=False):
    """Kernel blocks of the pairs (np, 2), tab:cv-ops: dict op -> (np, nbf, nbf).
    L: <f, A> - <div f, Phi>/k^2.  nL: <n x f, A + grad Phi/k^2>.  K: <f, C>.  nK: <n x f, C>.
    Outer rule: product rule n_outer x n_outer, or with sinh the rule of outer.py with base order n_outer.
    rot: test n x f (exact weights, eq:cv-rot); its n x is -f."""
    mesh = space.mesh
    grad = bool({'nL', 'K', 'nK'} & set(ops))
    rotated = bool({'nL', 'nK'} & set(ops))
    if rot:
        from rotated import Rotated                             # rotated imports near
        rt = Rotated(space)
    out = {op: np.zeros((len(pairs), space.nbf, space.nbf), complex) for op in ops}
    if sinh:
        for i, (t, s) in enumerate(pairs):
            xo, wo = outer_rule(mesh.V[t], mesh.V[s], n_outer, k)
            tt = np.full(len(wo), t)
            W = np.einsum('n,nm,mac->nac', wo, monomials(xo, space.p + 1), space.K[t])[None]
            Wn = np.cross(mesh.normal(tt, xo)[:, None], W[0, ..., :3])[None] if rotated else None
            if rot:
                b, div = rt.exact(tt[:1], xo[None])
                W, Wn = np.concatenate([b, div[..., None]], -1)*wo[None, :, None, None], -W[..., :3]
            pot = potentials(space, np.full(len(wo), s), mesh.y(tt[:1], xo)[0], k, Q, n_rem, grad)
            for op, z in _tested(ops, k, W, Wn, [v[None] for v in pot]).items():
                out[op][i] = z[0]
        return out
    xo, wo = tri_rule(n_outer)
    W = space.weights(xo, wo)
    Wn = space.weights(xo, wo, rotated=True) if rotated else None
    if rot:
        nt = mesh.nt
        b, div = rt.exact(np.arange(nt), np.broadcast_to(xo, (nt,) + xo.shape))
        W, Wn = np.concatenate([b, div[..., None]], -1)*wo[None, :, None, None], -W[..., :3]
        rotated = True
    X = mesh.y(np.arange(mesh.nt), xo)
    nq = len(wo)
    chunk = max(1, 20000//nq)
    for b0 in range(0, len(pairs), chunk):
        t, s = pairs[b0:b0 + chunk].T
        pot = potentials(space, np.repeat(s, nq), X[t].reshape(-1, 3), k, Q, n_rem, grad)
        pot = [v.reshape((len(t), nq) + v.shape[1:]) for v in pot]
        for op, z in _tested(ops, k, W[t], Wn[t] if rotated else None, pot).items():
            out[op][b0:b0 + chunk] = z
    return out
