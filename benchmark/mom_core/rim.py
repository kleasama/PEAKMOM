"""Table rim: thin hemispherical cap (flat p = 2, octasphere level L, k0 = 1) against the PMCHWT shell, near E at
r = 1.6.  Forms: open sheet (GIBC, one region), interface (D + GIBC cap on a sphere of equal media); TL only (Eq.
npol needs a closed surface).  Usage: python3 rim.py [L ...]."""
import sys

import numpy as np

import engine as en
import model as mo
from test_model import PW, UNIT, octasphere, rel


def cap(level, eps, t):
    """(open sheet error, interface error) of film (eps, t)."""
    Pa, Ta = octasphere(level)
    up = Pa[Ta].mean(1)[:, 2] > 0
    used = np.unique(Ta[up])
    mp = np.full(len(Pa), -1)
    mp[used] = np.arange(len(used))
    Po, To, n = Pa[used], mp[Ta[up]], len(used)
    pts = 1.6*UNIT(np.random.default_rng(1).normal(size=(24, 3)))
    eq = np.flatnonzero(abs(Po[:, 2]) < 1e-12)
    eq = eq[np.argsort(np.arctan2(Po[eq, 1], Po[eq, 0]))]
    rim = [tri for a, b in zip(eq, np.roll(eq, -1)) for tri in ((a, b + n, b), (a, a + n, b + n))]
    TT, PP = np.vstack([To, To[:, ::-1] + n, rim]), np.vstack([Po, (1 - t)*Po])
    nr = np.cross(PP[TT[:, 1]] - PP[TT[:, 0]], PP[TT[:, 2]] - PP[TT[:, 0]])
    if np.einsum('ij,ij->', PP[TT].mean(1), nr) < 0:
        TT = TT[:, ::-1]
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
