"""L blocks of the frozen orders against the independent reference (kernel/test/gen/reference.py, numba).

    python independent.py [--n 2] [--kd 3] [--seed 1] [--target 1e-6]

Random RWG pairs, good and fair shapes, classes edge, vertex, near, close and far of accuracy.py.  Reference L
from the A moments by coordinate maps only (no singularity subtraction): it shares no code with the kernel.  Kept
only if two reference resolutions agree within target/10.  Exit 1: a kept pair above target.
"""
import argparse
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, os.pardir, os.pardir, 'kernel', 'test', 'gen'))
import accuracy as acc                                                            # noqa: E402
import reference as ref                                                           # noqa: E402

pm = acc.pm
CLASSES = ('edge', 'vertex', 'near', 'close', 'far')


def tables(P):
    """RWG of triangle P as TABLES: f_a(p_j) = p_j - p_a, div 2 (unit, both sides)."""
    fk = np.array([[P[j] - P[a] for j in range(3)] for a in range(3)])
    return fk, np.full((3, 3), 2.0), np.zeros((3, 3))


def kernel_l(T, S, k):
    r = pm.tested_pair(T, S, k, ops=pm.L, fam=(pm.TABLES, pm.TABLES), tables=(tables(T), tables(S)))
    return r['L']


def reference_l(T, S, k, h_ts, ng):
    """L = -ik [f.f' A - div f div f' A/k^2] from the reference A moments."""
    A = ref.ref_moments(T, S, k, p=1, parts='A', h_ts=h_ts, ng=ng)['A']
    fT, dT, _ = tables(T)
    fS, dS, _ = tables(S)
    return -1j*k*(np.einsum('aix,bjx,ij->ab', fT, fS, A) - np.einsum('ai,bj,ij->ab', dT, dS, A)/k**2)


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--n', type=int, default=2, help='pairs per class (good, fair in turn)')
    ap.add_argument('--kd', default='3', help='k times larger diameter')
    ap.add_argument('--seed', type=int, default=1)
    ap.add_argument('--target', type=float, default=1e-6)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    print('| class | shape | k diam | error | reference spread |\n|---|---|---|---|---|')
    fail = 0
    for cls in CLASSES:
        for i in range(a.n):
            shape = ('good', 'fair')[i % 2]
            T = acc.tri(rng, shape)
            S = acc.partner(rng, cls, T, shape)
            dm = max(np.linalg.norm(P[j] - P[l]) for P in (T, S) for j in range(3) for l in range(3))
            for kd in (float(x) for x in a.kd.split(',')):
                k = kd/dm
                z1, z2 = reference_l(T, S, k, 0.06, 20), reference_l(T, S, k, 0.04, 24)
                s = np.abs(z2).max()
                spread = np.abs(z1 - z2).max()/s
                e = np.abs(kernel_l(T, S, k) - z2).max()/s
                bad = spread <= a.target/10 and e > a.target
                fail += bad
                print(f'| {cls} | {shape} | {kd:g} | {e:.1e}{" FAIL" if bad else ""} | {spread:.1e} |', flush=True)
    sys.exit(1 if fail else 0)
