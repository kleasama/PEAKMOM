"""Bitwise check of two PEAKMOM libraries: slot blocks of an icosphere (level 1), L|nK,
real and complex k.

    python bits.py LIB_A LIB_B     exit 1 when any bit differs
"""
import os
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
CHILD = ('import sys, numpy as np; sys.path.insert(0, sys.argv[1]); import sphere as s; '
         'm = s.Mesh(*s.icosphere(1)); '
         'np.save(sys.argv[2], np.stack([b for k in (4.5, 4.5 + 0.5j) '
         'for b in s.slots(m, k, s.pm.L | s.pm.NK).values()]))')


def blocks(lib, out):
    env = dict(os.environ, PEAKMOM_DLL=os.path.abspath(lib))
    subprocess.run([sys.executable, '-c', CHILD, HERE, out], env=env, check=True)
    return np.load(out)


if __name__ == '__main__':
    with tempfile.TemporaryDirectory() as d:
        a, b = (blocks(lib, os.path.join(d, f'{i}.npy')) for i, lib in enumerate(sys.argv[1:3]))
    same = a.shape == b.shape and a.tobytes() == b.tobytes()
    print('bitwise equal' if same else f'differ: max abs {np.abs(a - b).max():.1e}')
    sys.exit(0 if same else 1)
