"""Two PEAKMOM libraries (e.g. SSE2, AVX2 + FMA) on the slot blocks of an icosphere (level 1),
L|nK, real and complex k.

    python bits.py LIB_A LIB_B [--tol 1e-7]     exit 1 when a block differs by more than tol
                                                times its largest entry (tol 0: every bit)
"""
import argparse
import os
import subprocess
import sys
import tempfile

import numpy as np

PHYS = os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, 'sphere')
CHILD = ('import sys, numpy as np; sys.path.insert(0, sys.argv[1]); import sphere as s; '
         'm = s.Mesh(*s.icosphere(1)); '
         'np.save(sys.argv[2], np.stack([b for k in (4.5, 4.5 + 0.5j) '
         'for b in s.slots(m, k, s.pm.L | s.pm.NK).values()]))')


def blocks(lib, out):
    env = dict(os.environ, PEAKMOM_DLL=os.path.abspath(lib))
    subprocess.run([sys.executable, '-c', CHILD, PHYS, out], env=env, check=True)
    return np.load(out)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('lib', nargs=2)
    ap.add_argument('--tol', type=float, default=1e-7)
    o = ap.parse_args()
    with tempfile.TemporaryDirectory() as d:
        a, b = (blocks(lib, os.path.join(d, f'{i}.npy')) for i, lib in enumerate(o.lib))
    n = len(a)
    a, b = a.reshape(n, a.shape[1]//3, 3, -1, 3), b.reshape(n, b.shape[1]//3, 3, -1, 3)
    s = np.maximum(np.abs(a).max((2, 4), keepdims=True), np.finfo(float).tiny)
    e = (np.abs(a - b)/s).max()
    print('bitwise equal' if a.tobytes() == b.tobytes() else f'max error {e:.1e} of block')
    sys.exit(0 if e <= o.tol else 1)
