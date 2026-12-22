"""Conformal PIFA on a cylinder: ground patch, short wall, plate, feed strip.  Delta-gap feed, EFIE.

Lengths in wavelengths (k = 2 pi).  Sheet coordinates (a, b, h): a along the arc, b along the axis,
h above the ground; x = (RC + h) sin(a / RC), y = b, z = (RC + h) cos(a / RC) - RC.
python3 curved/pifa.py [size] [p] [flat]
"""
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, 'mom_core'))
import solver  # noqa: E402
from basis import Space  # noqa: E402
from geometry import Mesh  # noqa: E402

RC = 0.4                                     # radius of the platform
GROUND = (0.50, 0.36)                        # arc length, width
PLATE = (0.23, 0.16)                         # arc length, width
HEIGHT = 0.02                                # plate above ground
WALL = 0.10                                  # arc position of the short wall, from the ground edge
FEED = (0.04, 0.04)                          # feed strip: arc distance from the wall, width
K = 2*np.pi


def to_space(q):
    """Sheet coordinates (..., 3) to points."""
    r, ang = RC + q[..., 2], q[..., 0]/RC
    return np.stack([r*np.sin(ang), q[..., 1], r*np.cos(ang) - RC], -1)


def lines(marks, size):
    """Grid lines through the marks with spacing at most size."""
    marks = sorted(set(np.round(marks, 12)))
    out = [marks[0]]
    for lo, hi in zip(marks, marks[1:]):
        n = max(1, int(np.ceil((hi - lo)/size - 1e-9)))
        out += list(lo + (hi - lo)*np.arange(1, n + 1)/n)
    return np.array(out)


def sheets(size):
    """Triangles in sheet coordinates (nt, 3, 3) and the feed edge (2, 3) at the ground."""
    a0 = -GROUND[0]/2 + WALL
    b0 = -PLATE[1]/2
    af, bf = a0 + FEED[0], -FEED[1]/2
    a = lines([-GROUND[0]/2, GROUND[0]/2, a0, af, a0 + PLATE[0]], size)
    b = lines([-GROUND[1]/2, GROUND[1]/2, b0, -b0, bf, -bf], size)
    h = lines([0, HEIGHT], size)
    tri = []

    def patch(u, v, point):
        for i in range(len(u) - 1):
            for j in range(len(v) - 1):
                c = [point(u[i + di], v[j + dj]) for di, dj in ((0, 0), (1, 0), (1, 1), (0, 1))]
                tri.extend(([c[0], c[1], c[2]], [c[0], c[2], c[3]]))

    inside = lambda x, lo, hi: x[(x > lo - 1e-9) & (x < hi + 1e-9)]
    patch(a, b, lambda u, v: (u, v, 0.0))                                           # ground
    patch(inside(a, a0, a0 + PLATE[0]), inside(b, b0, -b0), lambda u, v: (u, v, HEIGHT))     # plate
    patch(inside(b, b0, -b0), h, lambda u, v: (a0, u, v))                           # short wall
    patch(inside(b, bf, -bf), h, lambda u, v: (af, u, v))                           # feed strip
    return np.array(tri), np.array([[af, bf, 0.0], [af, -bf, 0.0]])


def weld(tri, feed):
    """Shared vertices of the sheets tri: points P and edge mid-points (nt, 3, 3) in space, triangles T, sorted
    vertices on the feed line."""
    key = lambda q: tuple(np.round(q, 9))
    index = {}
    for q in tri.reshape(-1, 3):
        index.setdefault(key(q), len(index))
    T = np.array([[index[key(q)] for q in t] for t in tri])
    mid = np.stack([(tri[:, (l + 1) % 3] + tri[:, (l + 2) % 3])/2 for l in range(3)], 1)
    on = [i for q, i in index.items() if abs(q[0] - feed[0, 0]) < 1e-9 and q[2] == 0
          and feed[0, 1] - 1e-9 < q[1] < feed[1, 1] + 1e-9]
    return to_space(np.array(list(index))), T, to_space(mid), sorted(on)


def build(size, curved=True):
    """Mesh and the mesh vertices of the feed edges (list of vertex pairs)."""
    tri, feed = sheets(size)
    P, T, mid, on = weld(tri, feed)
    mesh = Mesh(P, T, mid=mid if curved else (P[T][:, [1, 2, 0]] + P[T][:, [2, 0, 1]])/2)
    return mesh, on, tri


def feed_vector(space, on, tri):
    """Gap vector v: the gap field gives <f_n, E> = V v_n; the current into the strip is v . I.
    Unknowns that pair the feed-strip triangle with a ground triangle at a feed edge."""
    strip = np.array([np.ptp(t[:, 2]) > 0 for t in tri])                   # triangles not on a level sheet
    v = np.zeros(space.N)
    for n, ((i, j), plus, minus) in enumerate(space.pairs):
        if i in on and j in on and strip[plus] != strip[minus]:
            v[n] = (-1.0 if strip[plus] else 1.0)*space.flux[n]             # flow from the ground side
    return v


def solve(size, p=1, curved=True, table=None):
    """Input impedance (ohm, for the unit wavelength scale) and the surface current."""
    mesh, on, tri = build(size, curved)
    space = Space(mesh, p)
    v = feed_vector(space, on, tri)
    Z = solver.matrix(space, K, {'L': 1j*K*solver.ETA}, *([table] if table else []))
    I = solver.lu_solve(Z, -v)                                              # 1 V gap; E^s = -E^inc at the gap
    return space, I, 1/(v @ I)


def pattern(space, I, theta, phi=0.0):
    """Far field (theta and phi components) in the cut phi: (2, n), and the directions."""
    st, ct, cp, sp = np.sin(theta), np.cos(theta), np.cos(phi), np.sin(phi)
    rhat = np.stack([st*cp, st*sp, ct], 1)
    that = np.stack([ct*cp, ct*sp, -st], 1)
    phat = np.tile([-sp, cp, 0.0], (len(theta), 1))
    return np.stack([solver.far_field(space, K, I, rhat, u) for u in (that, phat)])


def radiated_power(space, I, n=16):
    """Integral of |F|^2 / (2 eta) over the sphere (Gauss in cos theta, uniform in phi)."""
    x, w = np.polynomial.legendre.leggauss(n)
    total = 0.0
    for ph in 2*np.pi*np.arange(2*n)/(2*n):
        F = pattern(space, I, np.arccos(x), ph)
        total += (w*(np.abs(F)**2).sum(0)).sum()*np.pi/n
    return total/(2*solver.ETA)


def classes(mesh):
    """Number of ordered pairs per class."""
    code, _ = solver.classify(mesh)
    return {c: int((code == i).sum()) for i, c in enumerate(solver.CLASSES)}


def run(size=0.06, p=1, curved=True, table=None):
    t0 = time.time()
    space, I, zin = solve(size, p, curved, table)
    pin = 0.5*np.real(1/zin)                                                # 1 V gap
    return dict(size=size, p=p, curved=curved, triangles=space.mesh.nt, N=space.N, classes=classes(space.mesh),
                zin=[float(zin.real), float(zin.imag)], power_ratio=float(radiated_power(space, I)/pin),
                seconds=round(time.time() - t0, 1))


if __name__ == '__main__':
    args = [a for a in sys.argv[1:] if a != 'flat']
    print(json.dumps(run(float(args[0]) if args else 0.06, int(args[1]) if len(args) > 1 else 1,
                         'flat' not in sys.argv)))
