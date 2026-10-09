"""SCUFF-EM on the test pairs of pairs.py: error and µs per pair of block L through the driver that build.sh makes in
$PEAKMOM_EXTERNAL, with a fresh and with a filled cache of its frequency-independent integrals (docs/BENCHMARKS.md,
chapter 5).  Cost: best of --repeat calls in each of three processes.
"""
import argparse
import os
import subprocess

import pairs  # first: it holds the BLAS and Numba pools to one thread before NumPy loads
import numpy as np
from stress import rel

EXE = os.path.join(os.environ.get('PEAKMOM_EXTERNAL', os.path.expanduser('~/.cache/peakmom-external')), 'scuff')


def scuff(P, Q, k, reps):
    """L in PEAKMOM's convention (-ik l_i l_j H0) and µs per pair with a fresh and a filled cache of SCUFF-EM's
    frequency-independent integrals, best of reps calls in each of three processes."""
    args = [EXE, '%.17g' % k, str(reps), *('%.17g' % x for x in np.concatenate([P, Q]).ravel())]
    out = [subprocess.run(args, capture_output=True, text=True, check=True).stdout.split() for _ in range(3)]
    v = np.array(out[0][2:], float)
    ell = [np.linalg.norm(T[[1, 2, 0]] - T[[2, 0, 1]], axis=1) for T in (P, Q)]
    return -1j*k*np.outer(*ell)*(v[0::2] + 1j*v[1::2]).reshape(3, 3), [min(float(o[j]) for o in out) for j in (0, 1)]


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--repeat', type=int, default=20)
    a = ap.parse_args()
    print('| pair | µs, fresh cache | µs, cache filled | error |\n|---|---|---|---|')
    for name, kind, P, Q in pairs.pairs():
        L, us = scuff(P, Q, pairs.K, a.repeat)
        print(f'| {name} | {pairs.fmt(us[0])} | {pairs.fmt(us[1])} | {rel(L, pairs.reference(P, Q, pairs.K)[0]):.1e} |',
              flush=True)
