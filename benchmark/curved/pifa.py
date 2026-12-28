"""Conformal PIFA of pifa/layout.py on the Python prototype: delta-gap feed, EFIE.  Lengths in wavelengths (k = 2 pi).
No library call; the library is tested against it.

python3 curved/pifa.py [size] [p] [flat]
"""
import argparse
import json
import os
import sys
import time

import numpy as np

sys.path[:0] = [os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, d) for d in ('mom_core', 'pifa')]
import solver
from basis import Space
from geometry import Mesh
from layout import GROUND, HEIGHT, RC, lines, sheets, weld  # noqa: F401

K = 2*np.pi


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
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0], usage='pifa.py [size] [p] [flat]')
    ap.add_argument('size', nargs='?', type=float, default=0.06, help='mesh size in wavelengths (default 0.06)')
    ap.add_argument('p', nargs='?', type=int, default=1, help='basis degree (default 1)')
    a = ap.parse_args([w for w in sys.argv[1:] if w != 'flat'])
    print(json.dumps(run(a.size, a.p, 'flat' not in sys.argv)))
