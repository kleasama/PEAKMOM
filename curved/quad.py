"""Quadrature on the unit reference triangle (0,0), (1,0), (0,1) and on touching pairs."""
import numpy as np


def gauss01(n):
    """Gauss-Legendre rule on [0, 1]."""
    g, w = np.polynomial.legendre.leggauss(n)
    return (g + 1)/2, w/2


def tri_rule(n):
    """Collapsed Gauss rule, n x n points, weights sum to 1/2."""
    g, w = gauss01(n)
    u, v = np.meshgrid(g, g, indexing='ij')
    wu, wv = np.meshgrid(w, w, indexing='ij')
    return np.stack([u.ravel(), (v*(1 - u)).ravel()], 1), (wu*wv*(1 - u)).ravel()


def _box(n):
    """Gauss rule on [0, 1]^4: four coordinate arrays and the weights."""
    g, w = gauss01(n)
    G = np.meshgrid(g, g, g, g, indexing='ij')
    W = np.meshgrid(w, w, w, w, indexing='ij')
    return [a.ravel() for a in G], np.prod(W, 0).ravel()


def _simplex(x1, x2):
    """Triangle 0 <= x2 <= x1 <= 1 to the unit reference triangle."""
    return np.stack([x1 - x2, x2], 1)


def _collect(regions, w):
    return (np.concatenate([_simplex(*r[0]) for r in regions]), np.concatenate([_simplex(*r[1]) for r in regions]),
            np.concatenate([w*r[2] for r in regions]))


# Touching rules, eq. (12.16).  Each returns points xh, yh (N, 2) of the two triangles in their local
# frames and weights (N,), sum 1/4.  xh - yh = xi z with z != 0, and the weight has the factor xi^3:
# the product weight / R is smooth.  Regions: Sauter and Schwab, relative coordinates.

def rule_self(n):
    """Same triangle, same frame."""
    (xi, e1, e2, e3), w = _box(n)
    j = xi**3*e1**2*e2
    R = [((xi, xi*(1 - e1 + e1*e2)), (xi*(1 - e1*e2*e3), xi*(1 - e1)), j),
         ((xi, xi*e1*(1 - e2 + e2*e3)), (xi*(1 - e1*e2), xi*e1*(1 - e2)), j),
         ((xi*(1 - e1*e2*e3), xi*e1*(1 - e2*e3)), (xi, xi*e1*(1 - e2)), j)]
    R += [(b, a, j) for a, b, j in R]
    return _collect(R, w)


def rule_edge(n):
    """Shared edge: v = 0 in both local frames, same direction."""
    (xi, e1, e2, e3), w = _box(n)
    j1, j2 = xi**3*e1**2, xi**3*e1**2*e2
    R = [((xi, xi*e1*e3), (xi*(1 - e1*e2), xi*e1*(1 - e2)), j1),
         ((xi, xi*e1), (xi*(1 - e1*e2*e3), xi*e1*e2*(1 - e3)), j2),
         ((xi*(1 - e1*e2), xi*e1*(1 - e2)), (xi, xi*e1*e2*e3), j2),
         ((xi*(1 - e1*e2*e3), xi*e1*e2*(1 - e3)), (xi, xi*e1), j2),
         ((xi*(1 - e1*e2*e3), xi*e1*(1 - e2*e3)), (xi, xi*e1*e2), j2)]
    return _collect(R, w)


def rule_vertex(n):
    """Shared vertex: (0, 0) in both local frames."""
    (xi, e1, e2, e3), w = _box(n)
    a, b, j = (xi, xi*e1), (xi*e2, xi*e2*e3), xi**3*e2
    return _collect([(a, b, j), (b, a, j)], w)
