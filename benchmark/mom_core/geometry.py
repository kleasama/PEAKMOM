"""Quadratic (6-node) triangles: y(u) = sum_m c_m u^m, eq:cv-map, and the sphere meshes."""
import numpy as np

CORNERS = np.array([[0, 0], [1, 0], [0, 1.0]])
NODES6 = np.array([[0, 0], [1, 0], [0, 1], [.5, .5], [0, .5], [.5, 0]])     # vertices, then edge l opposite vertex l


def monomial_list(k):
    """Exponents (i, j) of u^i v^j, degree 0 to k."""
    return [(i, d - i) for d in range(k + 1) for i in range(d, -1, -1)]


def monomials(u, k):
    """Values u^i v^j at points u (..., 2): (..., number of monomials)."""
    return np.stack([u[..., 0]**i*u[..., 1]**j for i, j in monomial_list(k)], -1)


def icosphere(level):
    """Unit icosphere: points (np, 3), triangles (nt, 3)."""
    t = (1 + 5**0.5)/2
    P = [np.array(p, float)/np.linalg.norm(p) for p in
         ((-1, t, 0), (1, t, 0), (-1, -t, 0), (1, -t, 0), (0, -1, t), (0, 1, t),
          (0, -1, -t), (0, 1, -t), (t, 0, -1), (t, 0, 1), (-t, 0, -1), (-t, 0, 1))]
    T = [(0, 11, 5), (0, 5, 1), (0, 1, 7), (0, 7, 10), (0, 10, 11), (1, 5, 9), (5, 11, 4), (11, 10, 2), (10, 7, 6),
         (7, 1, 8), (3, 9, 4), (3, 4, 2), (3, 2, 6), (3, 6, 8), (3, 8, 9), (4, 9, 5), (2, 4, 11), (6, 2, 10),
         (8, 6, 7), (9, 8, 1)]
    return split(P, T, level)


def octasphere(level):
    """Unit sphere from the octahedron: great circles on the planes x, y, z = 0.  Points (np, 3), triangles (nt, 3)."""
    T = [(0, 1, 2), (1, 3, 2), (3, 4, 2), (4, 0, 2), (1, 0, 5), (3, 1, 5), (4, 3, 5), (0, 4, 5)]
    return split(np.vstack([np.eye(3), -np.eye(3)]), T, level)


def unit(x):
    """Points x (n, 3) onto the unit sphere."""
    return x/np.linalg.norm(x, axis=1)[:, None]


def split(P, T, times, unit=True):
    """Each triangle into four, times over; new points on the unit sphere (unit) or at edge midpoints."""
    P, T = list(P), list(T)
    for _ in range(times):
        mid = {}

        def m(i, j):
            key = min(i, j), max(i, j)
            if key not in mid:
                s = P[i] + P[j]
                P.append(s/np.linalg.norm(s) if unit else s/2)
                mid[key] = len(P) - 1
            return mid[key]
        T = [f for i, j, k in T for f in ((i, m(i, j), m(k, i)), (j, m(j, k), m(i, j)), (k, m(k, i), m(j, k)),
                                          (m(i, j), m(j, k), m(k, i)))]
    return np.array(P), np.array(T)


class Mesh:
    """Triangles T (nt, 3) on points P.  surface(x) moves the edge midpoints to the true surface;
    None keeps flat triangles (then the second derivative H is zero).  mid (nt, 3, 3) sets the mid-edge
    nodes directly (edge l opposite vertex l)."""

    def __init__(self, P, T, surface=None, mid=None):
        self.T, self.V, self.nt = T, P[T], len(T)
        V = self.V
        if mid is not None:
            mid = [mid[:, l] for l in range(3)]
        else:
            mid = [(V[:, (l + 1) % 3] + V[:, (l + 2) % 3])/2 for l in range(3)]
        if surface is not None:
            mid = [surface(m) for m in mid]
        self.nodes = nodes = np.stack([V[:, 0], V[:, 1], V[:, 2]] + mid, 1)            # (nt, 6, 3)
        self.c = np.einsum('mi,tic->tmc', np.linalg.inv(monomials(NODES6, 2)), nodes)      # (nt, 6, 3)

    def y(self, t, u):
        """Points.  t (B,); u (n, 2) for all triangles or (B, n, 2): (B, n, 3)."""
        m = monomials(u, 2)
        return np.einsum('nm,bmc->bnc' if m.ndim == 2 else 'bnm,bmc->bnc', m, self.c[t])

    def tangents(self, t, u):
        """Columns of J at one point per triangle.  u (B, 2): J1, J2 (B, 3)."""
        c = self.c[t]
        return (c[:, 1] + 2*c[:, 3]*u[:, :1] + c[:, 4]*u[:, 1:], c[:, 2] + c[:, 4]*u[:, :1] + 2*c[:, 5]*u[:, 1:])

    def normal(self, t, u):
        """Unit normal J1 x J2 / |J1 x J2| at one point per triangle.  u (B, 2): (B, 3)."""
        n = np.cross(*self.tangents(t, u))
        return n/np.linalg.norm(n, axis=1)[:, None]

    def rotate(self, t, u, F):
        """n x F at points u (n, 2) of triangles t (B,).  F (B, n, nbf, 3)."""
        n = self.normal(np.repeat(t, len(u)), np.tile(u, (len(t), 1))).reshape(len(t), len(u), 1, 3)
        return np.cross(n, F)

    def hessian(self, t):
        """Constant second derivatives H11, H12, H22: (B, 3, 3)."""
        c = self.c[t]
        return np.stack([2*c[:, 3], c[:, 4], 2*c[:, 5]], 1)

    def flat_projection(self, t, x):
        """Reference coordinates of the projection of x (B, 3) on the flat triangle of the vertices."""
        V0 = self.V[t, 0]
        A = self.V[t, 1:] - V0[:, None]
        rhs = np.einsum('bic,bc->bi', A, x - V0)
        return np.linalg.solve(np.einsum('bic,bjc->bij', A, A), rhs[..., None])[..., 0]

    def shared(self, t, s):
        """Shared vertices of triangles t and s, as local vertex orders of t and of s (shared first)."""
        sh = [v for v in self.T[t] if v in self.T[s]]
        pt = [list(self.T[t]).index(v) for v in sh]
        ps = [list(self.T[s]).index(v) for v in sh]
        full = lambda p: tuple(p + [j for j in range(3) if j not in p])
        return len(sh), full(pt), full(ps)


def from_local(order, ul):
    """Points ul of the local frame with vertices order[0], order[1], order[2] in the triangle's own frame."""
    lam = np.stack([1 - ul.sum(1), ul[:, 0], ul[:, 1]], 1)
    return lam @ CORNERS[list(order)]


def sphere_mesh(level, curved=True):
    P, T = icosphere(level)
    return Mesh(P, T, unit if curved else None)


def _curved_frame(x, u):
    """Curved triangles x (nt, 18): monomial coefficients c (nt, 6, 3) and tangents y_u, y_v (nt, nq, 3)
    at reference points u (nq, 2)."""
    c = np.einsum('mi,tic->tmc', np.linalg.inv(monomials(NODES6, 2)), x.reshape(-1, 6, 3))
    uu, vv = u[None, :, :1], u[None, :, 1:]
    return (c, c[:, None, 1] + 2*uu*c[:, None, 3] + vv*c[:, None, 4],
            c[:, None, 2] + uu*c[:, None, 4] + 2*vv*c[:, None, 5])
