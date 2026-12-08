"""Touching pairs (self, edge, vertex): relative-coordinate rules, eq. (12.16).  No extraction."""
import numpy as np

import quad
from geometry import from_local, monomials


def touch_blocks(space, k, pairs, n=(8, 8, 10)):
    """EFIE blocks as near.near_blocks, for pairs with 3, 2 or 1 shared vertices.  n: points per dimension."""
    mesh = space.mesh
    rules = {3: quad.rule_self(n[0]), 2: quad.rule_edge(n[1]), 1: quad.rule_vertex(n[2])}
    sign = np.array([1, 1, 1, -1/k**2])
    out = np.zeros((len(pairs), space.nbf, space.nbf), complex)
    groups = {}                                                 # same class and local frames: same points
    for i, (t, s) in enumerate(pairs):
        groups.setdefault(mesh.shared(t, s), []).append(i)
    for (shared, order_t, order_s), index in groups.items():
        xl, yl, w = rules[shared]
        xh, yh = from_local(order_t, xl), from_local(order_s, yl)
        Mx, My = monomials(xh, space.p + 1)*w[:, None], monomials(yh, space.p + 1)
        index = np.array(index)
        chunk = max(1, int(4e6/(len(w)*space.nbf*4)))
        for b0 in range(0, len(index), chunk):
            ii = index[b0:b0 + chunk]
            t, s = pairs[ii].T
            R = np.linalg.norm(mesh.y(t, xh) - mesh.y(s, yh), axis=2)
            g = np.exp(1j*k*R)/(4*np.pi*R)
            Ft = np.einsum('qm,bmac->bqac', Mx, space.K[t])
            Fs = np.einsum('qm,bmac->bqac', My, space.K[s])*sign
            out[ii] = np.einsum('bqac,bq,bqdc->bad', Ft, g, Fs, optimize=True)
    return out
