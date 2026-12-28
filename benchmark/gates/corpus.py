"""Shapes and error of the accuracy corpora, flat and curved, of gates/ and of the prototype curved/accuracy.py."""
import os
import sys

import numpy as np

sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, 'mom_core'))
from geometry import Mesh

CURV, BEND = 0.6, 0.02                                     # curvature, bend of an edge in the plane (diameter 1)


def rot(axis, ang):
    x, y, z = np.asarray(axis, float)/np.linalg.norm(axis)
    c, s, C = np.cos(ang), np.sin(ang), 1 - np.cos(ang)
    return np.array([[c + x*x*C, x*y*C - z*s, x*z*C + y*s], [y*x*C + z*s, c + y*y*C, y*z*C - x*s],
                     [z*x*C - y*s, z*y*C + x*s, c + z*z*C]])


def tri(rng, shape, lo=None, hi=61):
    """Diameter-1 triangle with least angle in (lo, hi) deg; shape regular: (30, 61), skew: (15, 30)."""
    if lo is None:
        lo, hi = (30, 61) if shape == 'regular' else (15, 30)
    while True:
        P = rng.normal(size=(3, 3))
        P /= max(np.linalg.norm(P[i] - P[j]) for i in range(3) for j in range(i))
        e = [P[(i + 1) % 3] - P[i] for i in range(3)]
        if lo < min(np.degrees(np.arccos(-e[i] @ e[i - 1]/np.linalg.norm(e[i])/np.linalg.norm(e[i - 1])))
                    for i in range(3)) < hi:
            return P


def curved(T, Q, scale, rnd):
    """Mesh of T and, if not None, Q (shared vertices equal).  Triangle t lies on a quadric of principal
    curvatures scale * CURV * rnd[t, :2] (diameter 1) about its plane, so the mid-edge node of edge e is
    off the chord by e^T K e / 8 along the normal; its edges also bend in the plane by up to BEND of
    the height.  A shared edge takes the node of T."""
    P, index = [], []
    for v in (T if Q is None else np.concatenate([T, Q])):
        hit = [i for i, p in enumerate(P) if np.linalg.norm(p - v) < 1e-12]
        index.append(hit[0] if hit else len(P))
        if not hit:
            P.append(v)
    tris = np.array(index).reshape(-1, 3)
    nodes, mid = {}, np.zeros((len(tris), 3, 3))
    for t, V in enumerate(np.array(P)[tris]):
        e1 = (V[1] - V[0])/np.linalg.norm(V[1] - V[0])
        n = np.cross(e1, V[2] - V[0])
        height = np.linalg.norm(n)/max(np.linalg.norm(V[i] - V[i - 1]) for i in range(3))
        n /= np.linalg.norm(n)
        e2 = np.cross(n, e1)
        c, s_ = np.cos(np.pi*rnd[t, 2]), np.sin(np.pi*rnd[t, 2])
        K = scale*CURV*(rnd[t, 0]*np.outer([c, s_], [c, s_]) + rnd[t, 1]*np.outer([-s_, c], [-s_, c]))
        for l in range(3):
            a, b = tris[t, (l + 1) % 3], tris[t, (l + 2) % 3]
            e = P[b] - P[a]
            ee = np.array([e @ e1, e @ e2])
            inplane = np.cross(n, e)/np.linalg.norm(e)
            mid[t, l] = nodes.setdefault((min(a, b), max(a, b)), (P[a] + P[b])/2 + (ee @ K @ ee)/8*n
                                         + BEND*scale*height*rnd[t, 3 + l]*inplane)
    return Mesh(np.array(P), tris, mid=mid)


def error(Z, ref):
    return np.abs(Z - ref).max()/max(np.abs(ref).max(), 1e-3*np.abs(ref[0]).max())
