"""Raviart-Thomas bases of degree p on quadratic triangles, by the Piola map, eq:cv-piola."""
import numpy as np

from geometry import monomial_list, monomials
from quad import tri_rule


def _poly(c, x, y, dx=0, dy=0):
    """sum c[(i, j)] x^i y^j, or its dx, dy derivative."""
    out = np.zeros_like(x)
    for (i, j), a in c.items():
        if i >= dx and j >= dy:
            out = out + a*np.prod(range(i - dx + 1, i + 1))*np.prod(range(j - dy + 1, j + 1))*x**(i - dx)*y**(j - dy)
    return out


class RT:
    """Reference basis of degree p: 3p edge functions (edge l opposite vertex l, Gauss point q: index l p + q;
    unit outward flux density at its point, zero at the other points), then p (p - 1) interior functions."""

    def __init__(self, p):
        k = p - 1
        self.p, self.nbf = p, p*(p + 2)
        span = [({m: 1.0}, {}) for m in monomial_list(k)] + [({}, {m: 1.0}) for m in monomial_list(k)]
        span += [({(i + 1, k - i): 1.0}, {(i, k - i + 1): 1.0}) for i in range(k + 1)]
        gauss = (np.polynomial.legendre.leggauss(p)[0] + 1)/2
        v = np.array([[0, 0], [1, 0], [0, 1.0]])
        dof = []
        for l in range(3):
            a, b = v[(l + 1) % 3], v[(l + 2) % 3]
            nl = np.array([(b - a)[1], -(b - a)[0]])
            dof += [lambda f, x=a + t*(b - a), nl=nl: f(x[None])[0] @ nl for t in gauss]
        x, w = tri_rule(p + 2)
        for c in (0, 1):
            dof += [lambda f, m=m, c=c: w @ (f(x)[:, c]*x[:, 0]**m[0]*x[:, 1]**m[1]) for m in monomial_list(k - 1)]
        self.span = span
        self.coef = np.linalg.inv(np.array([[d(lambda z, s=s: self._value(s, z)) for s in span] for d in dof]))

    @staticmethod
    def _value(s, x):
        return np.stack([_poly(s[0], x[:, 0], x[:, 1]), _poly(s[1], x[:, 0], x[:, 1])], 1)

    def eval(self, x):
        """Values (nbf, n, 2) and reference divergence (nbf, n) at points x (n, 2)."""
        val = np.stack([self._value(s, x) for s in self.span])
        div = np.stack([_poly(s[0], x[:, 0], x[:, 1], 1, 0) + _poly(s[1], x[:, 0], x[:, 1], 0, 1) for s in self.span])
        return np.einsum('sa,snc->anc', self.coef, val), np.einsum('sa,sn->an', self.coef, div)


class Space:
    """Unknowns on a mesh.  The Piola map gives f dS = J fh du and div f dS = divh fh du: polynomials of
    degree p + 1 in u.  K[t, m, a, 0:3] and K[t, m, a, 3] are their monomial coefficients."""

    def __init__(self, mesh, p):
        self.mesh, self.p = mesh, p
        rt = RT(p)
        self.nbf = nbf = rt.nbf
        nt = mesh.nt
        x = tri_rule(p + 4)[0]
        val, div = rt.eval(x)
        t = np.repeat(np.arange(nt), len(x))
        J1, J2 = mesh.tangents(t, np.tile(x, (nt, 1)))
        J = np.stack([J1, J2], -1).reshape(nt, len(x), 3, 2)
        fit = np.linalg.pinv(monomials(x, p + 1))
        self.K = np.zeros((nt, fit.shape[0], nbf, 4))
        self.K[..., :3] = np.einsum('mn,tnce,ane->tmac', fit, J, val)
        self.K[..., 3] = np.einsum('mn,an->ma', fit, div)
        # y x (J fh) and y divh fh: polynomials of degree p + 3, for the gradient kernel, eq:cv-grad
        x = tri_rule(p + 6)[0]
        y = mesh.y(np.arange(nt), x)
        F = np.einsum('nm,tmac->tnac', monomials(x, p + 1), self.K)
        fit = np.linalg.pinv(monomials(x, p + 3))
        self.YxF = np.einsum('mn,tnac->tmac', fit, np.cross(y[:, :, None], F[..., :3]))
        self.Ydiv = np.einsum('mn,tnc,tna->tmac', fit, y, F[..., 3])
        # p unknowns per pair of triangles at an edge: first triangle +, the other -.  A boundary edge has
        # none; an edge of m > 2 triangles (junction) has (m - 1) p.  Then the interior functions.
        edges = {}
        for t, tri in enumerate(mesh.T):
            for l in range(3):
                u, v = tri[(l + 1) % 3], tri[(l + 2) % 3]
                edges.setdefault((min(u, v), max(u, v)), []).append((t, l, u < v))
        cols, self.pairs, self.flux = [], [], []                # pairs[n] = (edge, triangle +, triangle -)
        weight = np.polynomial.legendre.leggauss(p)[1]/2        # flux of edge function q through its edge
        for key, sides in edges.items():
            for other in sides[1:]:
                for q in range(p):
                    cols.append([(t*nbf + l*p + (q if fwd else p - 1 - q), sign)
                                 for (t, l, fwd), sign in ((sides[0], 1.0), (other, -1.0))])
                    self.pairs.append((key, sides[0][0], other[0]))
                    self.flux.append(weight[q])
        ni = p*(p - 1)
        cols += [[(t*nbf + 3*p + i, 1.0)] for t in range(nt) for i in range(ni)]
        self.N = len(cols)
        row, n, sign = np.array([(row, n, sign) for n, col in enumerate(cols) for row, sign in col]).reshape(-1, 3).T
        row, n = row.astype(int), n.astype(int)
        m = np.bincount(row, minlength=nt*nbf)                  # unknowns per local function (junction: > 1)
        o = np.argsort(row, kind='stable')
        j = np.arange(len(row)) - np.repeat(np.cumsum(m) - m, m)
        self.fn = np.zeros((nt*nbf, max(1, m.max())), int)     # local function -> unknowns; pad: 0, sign 0
        self.fs = np.zeros(self.fn.shape)
        self.fn[row[o], j], self.fs[row[o], j] = n[o], sign[o]

    def gather(self, v):
        """P^T v: values v (nt nbf, ...) of the local functions summed per unknown with their signs, (N, ...)."""
        out = np.zeros((self.N,) + v.shape[1:], np.result_type(v, float))
        if self.N:
            w = self.fs.reshape(self.fs.shape + (1,)*(v.ndim - 1))*v[:, None]
            np.add.at(out, self.fn.ravel(), w.reshape((-1,) + v.shape[1:]))
        return out

    def weights(self, u, w, rotated=False):
        """f dS and div f dS at rule points (u, w): (nt, n, nbf, 4).  rotated: n x f dS, (nt, n, nbf, 3)."""
        W = np.einsum('n,nm,tmac->tnac', w, monomials(u, self.p + 1), self.K)
        if not rotated:
            return W
        return self.mesh.rotate(np.arange(self.mesh.nt), u, W[..., :3])
