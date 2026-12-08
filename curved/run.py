"""PEC unit sphere against the Mie series: python3 curved/run.py <level> <p> [flat] [EFIE|MFIE|CFIE] ['{"Q": 1, ...}']."""
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, 'kernel', 'validation'))
import mie  # noqa: E402
import solver  # noqa: E402
from basis import Space  # noqa: E402
from geometry import sphere_mesh  # noqa: E402

TH = np.radians(np.arange(181.0))
RHAT = np.vstack([np.stack([np.sin(TH), 0*TH, np.cos(TH)], 1), np.stack([0*TH, np.sin(TH), np.cos(TH)], 1)])
UHAT = np.vstack([np.stack([np.cos(TH), 0*TH, -np.sin(TH)], 1), np.tile([-1.0, 0, 0], (TH.size, 1))])


def sphere_error(level, p, curved=True, ka=4.5, equation='EFIE', **orders):
    """RMS dB error of the RCS in the two principal cuts, and the relative L2 error of the far field."""
    space = Space(sphere_mesh(level, curved), p)
    t0 = time.time()
    I = solver.solve(space, ka, equation, **orders)
    F = solver.far_field(space, ka, I, RHAT, UHAT)
    Fm = np.concatenate(mie.far_field(ka, TH))
    db = 20*np.log10(np.abs(F)/np.abs(Fm))
    return dict(level=level, p=p, curved=curved, equation=equation, N=space.N, rms_db=float(np.sqrt(np.mean(db**2))),
                far_l2=float(np.linalg.norm(F - Fm)/np.linalg.norm(Fm)), seconds=round(time.time() - t0, 1))


if __name__ == '__main__':
    flags = ('flat', 'EFIE', 'MFIE', 'CFIE')
    args = [a for a in sys.argv[1:] if a not in flags]
    equation = ([a for a in sys.argv[1:] if a in flags[1:]] + ['EFIE'])[0]
    orders = json.loads(args[2]) if len(args) > 2 else {}
    print(json.dumps(sphere_error(int(args[0]), int(args[1]), 'flat' not in sys.argv, 4.5, equation, **orders)))
