"""Rotated source family n x f on quadratic triangles (prototype).

b dS = n x (J fh) du and div_s(b) dS are not polynomials in u (factor 1/|J1 x J2|).  Far and touching points:
exact weights on a rule.  Near points: extraction with a Taylor polynomial of the weights about the nearest
point u0 (degree t in the factor 1/|J1 x J2|); the rule takes kernel x exact weight - series x polynomial.
Blocks as the planar NXRWG source: no line charge on the source edges.
"""
import numpy as np

import poly
from basis import RT
from geometry import monomial_list, monomials
from near import Expansion, binomial, kernel_value, taylor_terms
from quad import tri_rule


# --- truncated series in rho = u - u0: arrays [i, j, nbf or 1, 3 or 1, B], zero for i + j > N -------------------

def _mul(a, b, N):
    out = np.zeros((N + 1, N + 1) + np.broadcast_shapes(a.shape[2:], b.shape[2:]))
    for i in range(min(a.shape[0], N + 1)):
        for j in range(min(a.shape[1], N + 1 - i)):
            for m in range(min(b.shape[0], N + 1 - i - j)):
                for n in range(min(b.shape[1], N + 1 - i - j - m)):
                    out[i + m, j + n] += a[i, j]*b[m, n]
    return out


def _dot(a, b, N):
    return _mul(a, b, N).sum(3, keepdims=True)


def _cross(a, b, N):
    c = [_mul(a[:, :, :, (i + 1) % 3:(i + 1) % 3 + 1], b[:, :, :, (i + 2) % 3:(i + 2) % 3 + 1], N)
         - _mul(a[:, :, :, (i + 2) % 3:(i + 2) % 3 + 1], b[:, :, :, (i + 1) % 3:(i + 1) % 3 + 1], N) for i in range(3)]
    return np.concatenate(c, 3)


def _der(a, axis):
    out = np.zeros_like(a)
    n = a.shape[0]
    for i in range(1, n):
        if axis == 0:
            out[i - 1] = i*a[i]
        else:
            out[:, i - 1] = i*a[:, i]
    return out


def _at(a, rho):
    """Series a at rho (B, n, 2): (B, n, nbf or 1, 3 or 1)."""
    out = 0.0
    for i in range(a.shape[0]):
        for j in range(a.shape[1] - i):
            out = out + np.moveaxis(a[i, j], -1, 0)[:, None]*(rho[..., 0]**i*rho[..., 1]**j)[..., None, None]
    return out


class Rotated:
    """Weights of the rotated functions of a space."""

    def __init__(self, space):
        self.space, self.mesh, self.p = space, space.mesh, space.p
        x = tri_rule(space.p + 2)[0]
        val = RT(space.p).eval(x)[0]                             # (nbf, n, 2)
        self.fh = np.einsum('mn,anc->mac', np.linalg.pinv(monomials(x, space.p)), val)      # monomial coefficients

    def _fh(self, u, dx=0, dy=0):
        """d^dx_u d^dy_v fh at u (..., 2): (..., nbf, 2)."""
        m = []
        for i, j in monomial_list(self.p):
            ci = np.prod(np.arange(i, i - dx, -1)) if dx <= i else 0.0
            cj = np.prod(np.arange(j, j - dy, -1)) if dy <= j else 0.0
            m.append(ci*cj*u[..., 0]**max(i - dx, 0)*u[..., 1]**max(j - dy, 0))
        return np.einsum('...m,mac->...ac', np.stack(m, -1), self.fh)

    def exact(self, s, u):
        """b du (B, n, nbf, 3) and div_s(b) du (B, n, nbf) at points u (B, n, 2) of triangles s (B,)."""
        c = self.mesh.c[s][:, None]
        h11, h12, h22 = 2*c[:, :, 3], c[:, :, 4], 2*c[:, :, 5]
        u1, u2 = u[..., :1], u[..., 1:]
        j1 = c[:, :, 1] + h11*u1 + h12*u2
        j2 = c[:, :, 2] + h12*u1 + h22*u2
        d = lambda a, b: np.einsum('...c,...c->...', a, b)[..., None]
        g11, g12, g22 = d(j1, j1), d(j1, j2), d(j2, j2)
        det = g11*g22 - g12**2
        jd = np.sqrt(det)
        f, f_1, f_2 = self._fh(u), self._fh(u, 1, 0), self._fh(u, 0, 1)
        b = (f[..., :1]*(g11*j2 - g12*j1)[:, :, None] + f[..., 1:]*(g12*j2 - g22*j1)[:, :, None])/jd[:, :, None]
        # covariant components F_c = (g_c1 f1 + g_c2 f2)/jd; div_s(n x f) dS = -(d_1 F_2 - d_2 F_1) du
        g11d = (2*d(j1, h11), 2*d(j1, h12))
        g12d = (d(h11, j2) + d(j1, h12), d(h12, j2) + d(j1, h22))
        g22d = (2*d(j2, h12), 2*d(j2, h22))
        detd = [g11d[i]*g22 + g11*g22d[i] - 2*g12*g12d[i] for i in (0, 1)]
        n1 = g11*f[..., 0] + g12*f[..., 1]
        n2 = g12*f[..., 0] + g22*f[..., 1]
        n2_1 = g12d[0]*f[..., 0] + g22d[0]*f[..., 1] + g12*f_1[..., 0] + g22*f_1[..., 1]
        n1_2 = g11d[1]*f[..., 0] + g12d[1]*f[..., 1] + g11*f_2[..., 0] + g12*f_2[..., 1]
        div = -((n2_1 - n1_2)/jd - (n2*detd[0] - n1*detd[1])/(2*jd**3))
        return b, div

    def series(self, s, u0, t):
        """Taylor polynomials in rho of b du [i, j, nbf, 3, B] and div_s(b) du [i, j, nbf, 1, B]: the factor
        1/|J1 x J2| to degree t (b) and t + 1 (div, one derivative)."""
        mesh, p = self.mesh, self.p
        J1, J2 = mesh.tangents(s, u0)
        H = mesh.hessian(s)
        vec = lambda a: a.T[None]                                # (B, 3) -> (1, 3, B)
        j1 = np.zeros((2, 2, 1, 3, len(s)))
        j2 = np.zeros_like(j1)
        j1[0, 0], j1[1, 0], j1[0, 1] = vec(J1), vec(H[:, 0]), vec(H[:, 1])
        j2[0, 0], j2[1, 0], j2[0, 1] = vec(J2), vec(H[:, 1]), vec(H[:, 2])
        g11, g12, g22 = _dot(j1, j1, 2), _dot(j1, j2, 2), _dot(j2, j2, 2)
        det = _mul(g11, g22, 4) - _mul(g12, g12, 4)
        det0 = det[0, 0].copy()
        delta = det/det0
        delta[0, 0] = 0
        N = t + 1
        inv = np.zeros((N + 1, N + 1) + det0.shape)              # (1 + delta)^(-1/2)/sqrt(det0)
        power = np.zeros_like(inv)
        power[0, 0] = 1
        for j in range(N + 1):
            inv += binomial(-0.5, j)*power
            power = _mul(power, delta, N)
        inv /= np.sqrt(det0)
        inv_t = inv.copy()
        for i in range(N + 1):
            inv_t[i, N - i] = 0                                  # degree t for b
        # fh about u0
        f = np.zeros((p + 1, p + 1, self.fh.shape[1], 2, len(s)))
        for i in range(p + 1):
            for j in range(p + 1 - i):
                f[i, j] = np.moveaxis(self._fh(u0, i, j), 0, -1)/(np.prod(np.arange(1, i + 1))*np.prod(np.arange(1, j + 1)))
        f1, f2 = f[:, :, :, :1], f[:, :, :, 1:]
        D = p + 3 + t
        num = _mul(f1, _mul(g11, j2, 3) - _mul(g12, j1, 3), D) + _mul(f2, _mul(g12, j2, 3) - _mul(g22, j1, 3), D)
        b = _mul(num, inv_t, D)
        n1 = _mul(g11, f1, D) + _mul(g12, f2, D)
        n2 = _mul(g12, f1, D) + _mul(g22, f2, D)
        div = -(_der(_mul(n2, inv, D), 0) - _der(_mul(n1, inv, D), 1))
        return b, div

    def rule_potentials(self, s, x, k, n):
        """Potentials of the rotated functions by the rule n x n: A (B, nbf, 3), Phi (B, nbf), grad Phi, C."""
        xq, wq = tri_rule(n)
        u = np.broadcast_to(xq, (len(s),) + xq.shape)
        b, div = self.exact(s, u)
        b, div = b*wq[None, :, None, None], div*wq[None, :, None]
        D = self.mesh.y(s, xq) - x[:, None]
        R = np.linalg.norm(D, axis=2)
        e = np.exp(1j*k*R)/(4*np.pi)
        kD = ((1j*k*R - 1)*e/R**3)[..., None]*D
        return (np.einsum('bq,bqac->bac', e/R, b), np.einsum('bq,bqa->ba', e/R, div),
                -np.einsum('bqc,bqa->bac', kD, div), -np.cross(kD[:, :, None], b).sum(1))

    def near_potentials(self, s, x, k, t=2, Q=(2, 1), n_rem=(12, 12), grad=True):
        """Near points: extraction with the Taylor weights of degree t, rule for the rest."""
        ex = Expansion(self.mesh, s, x)
        f = ex.f
        b, div = self.series(s, f.u0, t)
        A = self._integral(ex, k, Q[0], n_rem[0], 'g', b, lambda u: self.exact(s, u)[0])
        Phi = self._integral(ex, k, Q[0], n_rem[0], 'g', div, lambda u: self.exact(s, u)[1][..., None])[..., 0]
        if not grad:
            return A, Phi
        # grad g = -kappa D, D = y - x = d0 + J rho + H rho rho / 2: exact polynomial in rho
        J1, J2 = self.mesh.tangents(s, f.u0)
        H = self.mesh.hessian(s)
        d0 = self.mesh.y(s, f.u0[:, None])[:, 0] - x
        vec = lambda a: a.T[None]
        Ds = np.zeros((3, 3, 1, 3, len(s)))
        Ds[0, 0], Ds[1, 0], Ds[0, 1] = vec(d0), vec(J1), vec(J2)
        Ds[2, 0], Ds[1, 1], Ds[0, 2] = vec(H[:, 0])/2, vec(H[:, 1]), vec(H[:, 2])/2
        N = b.shape[0] + 1
        Dq = lambda u: (self.mesh.y(s, u) - x[:, None])[:, :, None]
        dPhi = -self._integral(ex, k, Q[1], n_rem[1], 'dg', _mul(Ds, div, N),
                               lambda u: Dq(u)*self.exact(s, u)[1][..., None])
        C = -self._integral(ex, k, Q[1], n_rem[1], 'dg', _cross(Ds, b, N),
                            lambda u: np.cross(Dq(u), self.exact(s, u)[0]))
        return A, Phi, dPhi, C

    @staticmethod
    def _integral(ex, k, Q, n_rem, kernel, W, exact):
        """int kernel w du / (4 pi) for weight series W [i, j, nbf, c, B] with exact values exact(u) (B, n, nbf, c)."""
        f, B = ex.f, len(ex.s)
        N = taylor_terms(f.c3, f.c4, k, Q, kernel)
        deg = W.shape[0] - 1
        zero = 0*ex.rho1[1]
        Ws = poly.compose(W, (zero, ex.rho1[1], ex.rho1[2]), (zero, zero, ex.rho2[2]))        # weights in s
        out = np.zeros(W.shape[2:], complex)
        for d, P in N.items():                                   # add-back, eq. (12.13)
            Ps = poly.compose(P, ex.rho1, ex.rho2)
            n = Ps.shape[0]
            low = min((a + c for a in range(n) for c in range(n - a) if Ps[a, c].any()), default=None)
            if low is None:
                continue
            M = np.zeros((n + deg, n + deg, B))
            for a in range(n + deg):
                for c in range(max(low - a, 0), n + deg - a):
                    M[a, c] = ex.static.M(d, a, c)
            for a in range(deg + 1):
                for c in range(deg + 1 - a):
                    out = out + Ws[a, c]*np.einsum('xyB,xyB->B', Ps, M[a:a + n, c:c + n])
        out = np.moveaxis(out/ex.det, -1, 0)
        ps, ws = tri_rule(n_rem)                                 # rest on the fixed rule
        u = np.broadcast_to(ps, (B,) + ps.shape)
        rho = u - f.u0[:, None]
        R = np.linalg.norm(ex.mesh.y(ex.s, ps) - ex.x[:, None], axis=2)
        R0 = np.sqrt(f.w2[:, None] + f.G[:, :1]*rho[..., 0]**2 + 2*f.G[:, 1:2]*rho[..., 0]*rho[..., 1]
                     + f.G[:, 2:]*rho[..., 1]**2)
        T = sum(poly.evaluate(P, rho)*R0**d for d, P in N.items())
        rest = kernel_value(k, R, kernel)[..., None, None]*exact(u) - (T*np.ones(R.shape))[..., None, None]*_at(W, rho)
        return (out + np.einsum('n,bnac->bac', ws, rest))/(4*np.pi)
