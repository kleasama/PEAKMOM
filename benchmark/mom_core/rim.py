"""Table rim: thin hemispherical cap (flat p = 2, octasphere level L, k0 = 1) against the PMCHWT shell, near E at
r = 1.6.  Forms: open sheet (GIBC, one region), interface (D + GIBC cap on a sphere of equal media); TL only (Eq.
npol needs a closed surface).  Usage: python3 rim.py [L ...]."""
import sys

import numpy as np

import engine as en
import model as mo
from test_model import PW, hemisphere, near_pts, rel, shell


def cap(level, eps, t):
    """(open sheet error, interface error) of film (eps, t)."""
    Pa, Ta, up, Po, To = hemisphere(level)
    pts = near_pts()
    PP, TT = shell(Po, To, t)
    E = []
    st = mo.Stack([(eps, 1, 0, t)], deembed=True)
    for media, S, face, label in (([(1, 1), (eps, 1)], en.flat(PP, TT, 2), mo.Face('D', 0, 1), None),
                                  ([(1, 1)], en.flat(Po, To, 2), mo.Face('GIBC', 0, 0, z=st), None),
                                  ([(1, 1)]*2, en.flat(Pa, Ta, 2), [mo.Face('D', 0, 1), mo.Face('GIBC', 0, 1, z=st)],
                                   up.astype(int))):
        m = mo.Model(1.0, media)
        m.add(S, face, label)
        E.append(m.fields(np.linalg.solve(m.fill(), m.rhs([PW])), pts, 0)[0])
    return rel(E[1], E[0]), rel(E[2], E[0])


if __name__ == '__main__':
    for L in map(int, sys.argv[1:] or ['1', '2']):
        for eps, t in ((2 + 0.2j, 0.02), (1 + 2000j, 0.01)):
            print(L, eps, t, 'open %.2e  interface %.2e' % cap(L, eps, t), flush=True)
