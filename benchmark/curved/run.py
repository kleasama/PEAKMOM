"""PEC unit sphere against the Mie series: python3 curved/run.py [level 1] [p 1] [flat] [EFIE|MFIE|CFIE]."""
import json
import os
import sys
import time

import numpy as np

sys.path[:0] = [os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, d) for d in ('sphere', 'mom_core')]
import mie  # noqa: E402
import orders  # noqa: E402
import solver  # noqa: E402
from basis import Space  # noqa: E402
from geometry import sphere_mesh  # noqa: E402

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
    flags = ('flat', 'EFIE', 'MFIE', 'CFIE')
    args = [int(a) for a in sys.argv[1:] if a not in flags]
    level, p = (args + [1, 1][len(args):])[:2]
    equation = ([a for a in sys.argv[1:] if a in flags[1:]] + ['EFIE'])[0]
    print(json.dumps(sphere_error(level, p, 'flat' not in sys.argv, 4.5, equation)))
