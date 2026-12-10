"""Conformal PIFA of benchmark/curved/pifa.py with the blocks of the library entry peakmom_eval_tested_pair_curved.

The prototype gives mesh, unknowns, feed and far field; the library gives L (far, touching, near pairs).
python3 curved_pifa.py [--size 0.1] [--p 1]"""
import argparse
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, os.pardir, os.pardir, 'kernel'), os.path.join(HERE, os.pardir, 'curved'), os.path.join(HERE, os.pardir, 'sphere')]
import curved_sphere             # noqa: E402
import pifa                      # noqa: E402
import solver                    # noqa: E402


def run(size=0.1, p=1):
    """Input impedance, power check and fill time with the library blocks."""
    t0 = time.time()
    keep, solver.operators = solver.operators, curved_sphere.operators
    try:
        space, I, zin = pifa.solve(size, p)
    finally:
        solver.operators = keep
    pin = 0.5*np.real(1/zin)
    return dict(size=size, p=p, triangles=space.mesh.nt, N=space.N, near=pifa.classes(space.mesh)['near'],
                zin=[float(zin.real), float(zin.imag)], power_ratio=float(pifa.radiated_power(space, I)/pin),
                seconds=round(time.time() - t0, 1))


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--size', type=float, default=0.1, help='mesh size')
    ap.add_argument('--p', type=int, default=1, help='basis degree')
    a = ap.parse_args()
    print(json.dumps(run(a.size, a.p)))
