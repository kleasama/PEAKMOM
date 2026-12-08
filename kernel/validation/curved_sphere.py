"""Curved unit sphere against Mie with the blocks of the library entry peakmom_eval_tested_pair_curved.

The prototype curved/ gives mesh, unknowns, excitation and far field; the library gives L, nK.
python3 curved_sphere.py <level> <p> [EFIE|MFIE|CFIE]"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, os.pardir), os.path.join(HERE, os.pardir, os.pardir, 'curved'), HERE]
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
    x = np.concatenate([mesh.V, mesh.y(np.arange(nt), NODES6[3:])], 1)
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


def sphere_error(level, p, ka=4.5, equation='EFIE'):
    """RMS dB error of the RCS in the two principal cuts against Mie."""
    space = Space(sphere_mesh(level), p)
    t0 = time.time()
    keep, solver.operators = solver.operators, operators
    try:
        I = solver.solve(space, ka, equation)
    finally:
        solver.operators = keep
    F = solver.far_field(space, ka, I, RHAT, UHAT)
    db = 20*np.log10(np.abs(F)/np.abs(np.concatenate(mie.far_field(ka, TH))))
    return dict(level=level, p=p, equation=equation, N=space.N, rms_db=float(np.sqrt(np.mean(db**2))),
                seconds=round(time.time() - t0, 1))


if __name__ == '__main__':
    print(json.dumps(sphere_error(int(sys.argv[1]), int(sys.argv[2]), 4.5, (sys.argv[3:] + ['EFIE'])[0])))
