"""Raviart-Thomas basis of degree p on flat triangles: reference functions, Piola map, unknown map."""
import numpy as np


def _monomials(k):
    return [(i, d - i) for d in range(k + 1) for i in range(d, -1, -1)]


def _poly(c, x, y, dx=0, dy=0):
    """sum c[(i, j)] x^i y^j, or its dx, dy derivative."""
    out = np.zeros_like(x)
    for (i, j), a in c.items():
        if i >= dx and j >= dy:
            f = a*np.prod(range(i - dx + 1, i + 1))*np.prod(range(j - dy + 1, j + 1))
            out = out + f*x**(i - dx)*y**(j - dy)
    return out


def tri_rule(n):
    """Collapsed Gauss rule on the reference triangle: points (q, 2), weights (q,), sum 1/2."""
    g, w = np.polynomial.legendre.leggauss(n)
    g, w = (g + 1)/2, w/2
    u, v = np.meshgrid(g, g, indexing='ij')
    wu, wv = np.meshgrid(w, w, indexing='ij')
    return np.stack([u.ravel(), (v*(1 - u)).ravel()], 1), (wu*wv*(1 - u)).ravel()


def nodes(p):
    """Lagrange nodes of order p in the handbook order: vertices, edge interiors, interior."""
    v = np.array([[0, 0], [1, 0], [0, 1.0]])
    pts = list(v)
    for l in range(3):
        a, b = v[(l + 1) % 3], v[(l + 2) % 3]
        pts += [a + i/p*(b - a) for i in range(1, p)]
    if p == 3:
        pts.append(np.array([1/3, 1/3]))
    return np.array(pts)


class RT:
    """Degree p (RT_{p-1}).  Functions: 3p edge functions (edge l, Gauss point q: index l p + q; unit
    outward flux density at point q, zero at the others and on the other edges), then p (p - 1) interior
    functions (zero normal on every edge)."""

    def __init__(self, p):
        k = p - 1
        self.p, self.nbf = p, p*(p + 2)
        span = [({m: 1.0}, {}) for m in _monomials(k)] + [({}, {m: 1.0}) for m in _monomials(k)]
        span += [({(i + 1, k - i): 1.0}, {(i, k - i + 1): 1.0}) for i in range(k + 1)]
        self.gauss = (np.polynomial.legendre.leggauss(p)[0] + 1)/2
        v = np.array([[0, 0], [1, 0], [0, 1.0]])
        dof = []
        for l in range(3):
            a, b = v[(l + 1) % 3], v[(l + 2) % 3]
            nl = np.array([(b - a)[1], -(b - a)[0]])            # outward normal times edge length
            dof += [lambda f, x=a + t*(b - a), nl=nl: f(x[None])[0] @ nl for t in self.gauss]
        x, w = tri_rule(p + 2)
        for c in (0, 1):
            dof += [lambda f, m=m, c=c: w @ (f(x)[:, c]*x[:, 0]**m[0]*x[:, 1]**m[1]) for m in _monomials(k - 1)]
        self.span = span
        V = np.array([[d(lambda z, s=s: self._span_val(s, z)) for s in span] for d in dof])
        self.coef = np.linalg.inv(V)                             # basis a = sum_s coef[s, a] span_s

    @staticmethod
    def _span_val(s, x):
        return np.stack([_poly(s[0], x[:, 0], x[:, 1]), _poly(s[1], x[:, 0], x[:, 1])], 1)

    def eval(self, x):
        """Values (nbf, npts, 2) and Jacobians d f_c / d x_e (nbf, npts, 2, 2) at reference points x."""
        val = np.stack([self._span_val(s, x) for s in self.span])
        jac = np.stack([[[_poly(c, x[:, 0], x[:, 1], e == 0, e == 1) for e in (0, 1)] for c in s] for s in self.span])
        return np.einsum('sa,snc->anc', self.coef, val), np.einsum('sa,scen->ance', self.coef, jac)


def physical(V, val, jac, nbf, p):
    """Piola map of reference values to triangles V (nt, 3, 3): f (nt, nbf, npts, 3), div f, div(n x f);
    edge functions times their edge length (unit normal component at their point)."""
    J = np.stack([V[:, 1] - V[:, 0], V[:, 2] - V[:, 0]], 2)            # (nt, 3, 2)
    cr = np.cross(J[:, :, 0], J[:, :, 1])
    D = np.linalg.norm(cr, axis=1)
    n = cr/D[:, None]
    G = np.linalg.solve(np.einsum('tci,tcj->tij', J, J), np.transpose(J, (0, 2, 1)))   # (nt, 2, 3)
    N = np.zeros((len(V), 3, 3))
    N[:, 0, 1], N[:, 0, 2], N[:, 1, 2] = -n[:, 2], n[:, 1], -n[:, 0]
    N -= np.transpose(N, (0, 2, 1))
    ell = np.linalg.norm(V[:, [2, 0, 1]] - V[:, [1, 2, 0]], axis=2)    # edge l opposite vertex l
    s = np.repeat(np.sqrt(D)[:, None], nbf, axis=1)                    # interior: O(1) values
    s[:, :3*p] = np.repeat(ell, p, axis=1)
    s /= D[:, None]
    f = np.einsum('tce,ane->tanc', J, val)*s[:, :, None, None]
    div = np.einsum('ancc->an', jac)[None]*s[:, :, None]
    dnx = np.einsum('tcd,tde,anef,tfc->tan', N, J, jac, G)*s[:, :, None]
    return f, div, dnx, n, D


def edge_dof(T, p):
    """Signed unknowns of RT(p) on triangles T (nt, 3).  Edge functions: p per pair of triangles at an
    edge (an edge u -> v, u < v, in one triangle only: that triangle +; else the first +, the other -).
    A boundary edge has none; an edge of m > 2 triangles (junction) has (m - 1) p.  Interior: p (p - 1)
    per triangle.  Returns dof (nt, nbf); N; extra (tri (ne,), dof (ne, nbf)): further unknowns of
    junction functions; edge (ned, 4): u, v, triangle +, triangle - of edge unknown n; w (ned,): its
    flux per unit edge length."""
    nt, nbf = len(T), p*(p + 2)
    edges = {}
    for t, tri in enumerate(T):
        for l in range(3):
            u, v = int(tri[(l + 1) % 3]), int(tri[(l + 2) % 3])
            edges.setdefault((min(u, v), max(u, v)), []).append((t, l, u < v))
    weight = np.polynomial.legendre.leggauss(p)[1]/2
    dof, more, edge, w = np.zeros((nt, nbf), np.int32), {}, [], []

    def put(t, a, d):
        if dof[t, a] == 0:
            dof[t, a] = d
            return
        layer = 0
        while more.setdefault((t, layer), np.zeros(nbf, np.int32))[a]:
            layer += 1
        more[(t, layer)][a] = d

    for key, sides in edges.items():
        if len(sides) == 2 and not sides[0][2] and sides[1][2]:
            sides = sides[::-1]
        for other in sides[1:]:
            for q in range(p):
                n = len(edge) + 1
                for (t, l, fwd), sign in ((sides[0], 1), (other, -1)):
                    put(t, l*p + (q if fwd else p - 1 - q), sign*n)
                edge.append((*key, sides[0][0], other[0]))
                w.append(weight[q])
    ne, ni = len(edge), p*(p - 1)
    dof[:, 3*p:] = 1 + ne + ni*np.arange(nt)[:, None] + np.arange(ni)
    keys = sorted(more)
    extra = (np.array([t for t, _ in keys], np.int32), np.array([more[k] for k in keys], np.int32).reshape(-1, nbf))
    return dof, ne + ni*nt, extra, np.array(edge, int).reshape(-1, 4), np.array(w)
