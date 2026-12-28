"""PEC unit sphere (ka 4.5) on the Python prototype, solver.py, against the Mie series.
No library call; the library is tested against it.

python3 curved/run.py [level] [p] [flat] [EFIE|MFIE|CFIE]
"""
import argparse
import json
import os
import sys
import time

import numpy as np

sys.path[:0] = [os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, d) for d in ('sphere', 'mom_core')]
import mie
import orders
import solver
from basis import Space
from geometry import sphere_mesh

RHAT, UHAT = mie.cuts()


def sphere_error(level, p, curved=True, ka=4.5, equation='EFIE', table=orders.frozen):
    """RMS dB error of the RCS in the two principal cuts, and the relative L2 error of the far field."""
    space = Space(sphere_mesh(level, curved), p)
    t0 = time.time()
    I = solver.solve(space, ka, equation, table=table)
    F = solver.far_field(space, ka, I, RHAT, UHAT)
    Fm = np.concatenate(mie.far_field(ka, mie.TH))
    db = 20*np.log10(np.abs(F)/np.abs(Fm))
    return dict(level=level, p=p, curved=curved, equation=equation, N=space.N, rms_db=float(np.sqrt(np.mean(db**2))),
                far_l2=float(np.linalg.norm(F - Fm)/np.linalg.norm(Fm)), seconds=round(time.time() - t0, 1))


if __name__ == '__main__':
    FORMS = ('EFIE', 'MFIE', 'CFIE')
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0],
                                 usage='run.py [level] [p] [flat] [EFIE|MFIE|CFIE]')
    ap.add_argument('level', nargs='?', type=int, default=1, help='icosphere level (default 1)')
    ap.add_argument('p', nargs='?', type=int, default=1, help='basis degree (default 1)')
    words = {w for w in sys.argv[1:] if w in ('flat', *FORMS)}              # at any place; default: curved, EFIE
    a = ap.parse_args([w for w in sys.argv[1:] if w not in words])
    form = next((f for f in FORMS if f in words), 'EFIE')
    print(json.dumps(sphere_error(a.level, a.p, 'flat' not in words, 4.5, form)))
