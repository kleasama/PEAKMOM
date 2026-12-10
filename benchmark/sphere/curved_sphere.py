"""Curved unit sphere against Mie with the library entries peakmom_eval_tested_pair_curved (L, nK),
peakmom_eval_pw_curved (excitation, far field) and peakmom_eval_point_curved (field inside the sphere).

The prototype benchmark/curved/ gives mesh, unknowns and the solver.  Extinction: |E_s + E_i|/|E_i| and the same for
H at points inside the PEC sphere; zero for the exact current.
python3 curved_sphere.py [--level 1] [--p 1] [--ka 4.5] [--form EFIE|MFIE|CFIE]"""
import argparse
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, os.pardir, os.pardir, 'kernel'), os.path.join(HERE, os.pardir, 'curved'), HERE]
import mie                       # noqa: E402
import peakmom as pm             # noqa: E402
import solver                    # noqa: E402
from basis import RT, Space      # noqa: E402
from geometry import NODES6, sphere_mesh   # noqa: E402
from run import RHAT, TH, UHAT   # noqa: E402

# Lagrange nodes of pm_shapes as multi-indices (a, b, c): point (b, c)/p
ABC = {1: [(1, 0, 0), (0, 1, 0), (0, 0, 1)],
       2: [(2, 0, 0), (0, 2, 0), (0, 0, 2), (0, 1, 1), (1, 0, 1), (1, 1, 0)],
       3: [(3, 0, 0), (0, 3, 0), (0, 0, 3), (0, 2, 1), (0, 1, 2), (1, 0, 2), (2, 0, 1), (2, 1, 0), (1, 2, 0),
           (1, 1, 1)]}


def tables(p):
    """Reference tables of the prototype basis RT(p): fh (nbf, M, 2), dh (nbf, M)."""
    val, div = RT(p).eval(np.array([(b, c) for _, b, c in ABC[p]])/p)
    return np.ascontiguousarray(val), np.ascontiguousarray(div)


def operators(space, k, ops=('L',), table=None):
    """As solver.operators (prototype scale), blocks from the library at the frozen orders."""
    mesh, nbf, nt, tab = space.mesh, space.nbf, space.mesh.nt, tables(space.p)
    x = nodes6(mesh)
    bits = sum({'L': pm.L, 'nL': pm.NL, 'K': pm.K, 'nK': pm.NK}[op] for op in ops)
    scale = {'L': 1j/k, 'nL': 1j/k, 'K': 1, 'nK': 1}                 # zl = -ik L
    Z = {op: np.zeros((nt, nbf, nt, nbf), complex) for op in ops}
    for t in range(nt):
        for s in range(nt):
            b = pm.tested_pair_curved(x[t], x[s], k, bits, (pm.TABLES, pm.TABLES), space.p, (nbf, nbf),
                                      (tab, tab))
            for op in ops:
                Z[op][t, :, s, :] = scale[op]*b[op]
    return {op: space.P.T @ z.reshape(nt*nbf, nt*nbf) @ space.P for op, z in Z.items()}


def nodes6(mesh):
    return np.concatenate([mesh.V, mesh.y(np.arange(mesh.nt), NODES6[3:])], 1)


def pw_moments(space, k, dirs, rotated=False):
    """As callbacks.pw_moments from the library: (nt, nbf, nd, 3)."""
    tab, x = tables(space.p), nodes6(space.mesh)
    return np.array([pm.pw_curved(v, k, dirs, pm.TABLES, space.p, space.nbf, tab, rotated)
                     for v in x]).transpose(0, 2, 1, 3)


def extinction(space, k, I, x=((0, 0, 0), (0.3, -0.2, 0.4), (-0.5, 0.5, 0.45))):
    """Largest |E_s + E_i|/|E_i| and |H_s + H_i|/|H_i| at the points x inside the sphere."""
    x, tab = np.array(x, float), tables(space.p)
    c = (space.P @ I).reshape(space.mesh.nt, space.nbf)
    E, H = np.zeros((len(x), 3), complex), np.zeros((len(x), 3), complex)
    for v, ct in zip(nodes6(space.mesh), c):
        g = pm.point_curved(v, k, x, pm.TABLES, space.p, space.nbf, tab)
        E += 1j*k*solver.ETA*np.einsum('a,nac->nc', ct, g['A'] + g['gradPhi']/k**2)
        H += np.einsum('a,nac->nc', ct, g['C'])
    ph = np.exp(1j*k*x[:, 2])[:, None]
    return (float(np.linalg.norm(E + ph*[1, 0, 0], axis=1).max()),
            float(np.linalg.norm(solver.ETA*H + ph*[0, 1, 0], axis=1).max()))


def sphere_error(level, p, ka=4.5, equation='EFIE'):
    """RMS dB error of the RCS in the two principal cuts against Mie."""
    space = Space(sphere_mesh(level), p)
    t0 = time.time()
    keep, solver.operators, solver.pw_moments = (solver.operators, solver.pw_moments), operators, pw_moments
    try:
        I = solver.solve(space, ka, equation)
        F = solver.far_field(space, ka, I, RHAT, UHAT)
    finally:
        solver.operators, solver.pw_moments = keep
    db = 20*np.log10(np.abs(F)/np.abs(np.concatenate(mie.far_field(ka, TH))))
    return dict(level=level, p=p, equation=equation, N=space.N, rms_db=float(np.sqrt(np.mean(db**2))),
                extinction=extinction(space, ka, I), seconds=round(time.time() - t0, 1))


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--level', type=int, default=1, help='icosphere level')
    ap.add_argument('--p', type=int, default=1, help='basis degree')
    ap.add_argument('--ka', type=float, default=4.5)
    ap.add_argument('--form', default='EFIE', choices=('EFIE', 'MFIE', 'CFIE'))
    a = ap.parse_args()
    print(json.dumps(sphere_error(a.level, a.p, a.ka, a.form)))
