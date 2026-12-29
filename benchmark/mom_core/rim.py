"""Table rim: GIBC cap film (z > 0, thickness t inward) on a core sphere (eps_c) against the full 3D PMCHWT model
(film as a penetrable region; outer cap, inner cap at 1 - t, flat ring at z = 0; three-region rim junction).  Flat
p = 2, octasphere level L, k0 = 1; near E at r = 1.6 and far field.  Forms: shielding (side M), mean + sheet, and the
selected one (sheets._sheetform).  Makes handbook Table tab:rim: a study, not a part of the
engine; about 3 minutes.  Usage: python3 rim.py [L ...]."""
import sys

import numpy as np

import engine as en
import model as mo
import sheets
from geometry import octasphere, unit
from testlib import PW, rel

PTS = 1.6*unit(np.random.default_rng(1).normal(size=(24, 3)))
CASES = [(2 + 0.2j, 0.02)] + [(1 + 1j*s, 0.01) for s in (20, 50, 100, 200, 500, 2000, 2e4)]


def _orient(P, T, d):
    """T with normals along d(centroid)."""
    nr = np.cross(P[T[:, 1]] - P[T[:, 0]], P[T[:, 2]] - P[T[:, 0]])
    return np.where((np.einsum('ij,ij->i', nr, d(P[T].mean(1))) < 0)[:, None], T[:, ::-1], T)


def _out(m):
    x = en.solve(m.fill(), m.rhs([PW]))
    return m.fields(x, PTS, 0)[0], m.far(x, mo.directions()[0])


def shell(level, p, eps, t, core):
    """(near E, far) of the 3D model: regions 0 outside, 1 core, 2 film."""
    Pa, Ta = octasphere(level)
    up, n = Pa[Ta].mean(1)[:, 2] > 0, len(Pa)
    eq = np.flatnonzero(abs(Pa[:, 2]) < 1e-12)
    eq = eq[np.argsort(np.arctan2(Pa[eq, 1], Pa[eq, 0]))]
    cap = np.unique(Ta[up])
    inner = np.full(n, -1)
    inner[cap] = n + np.arange(len(cap))
    P = np.vstack([Pa, (1 - t)*Pa[cap]])
    ring = np.array([tri for a, b in zip(eq, np.roll(eq, -1)) for tri in ((a, inner[b], b), (a, inner[a], inner[b]))])
    out, upz = (lambda X: X), (lambda X: np.tile([0, 0, 1.0], (len(X), 1)))
    m = mo.Model(1.0, [(1, 1), (core, 1), (eps, 1)])
    for T, d, F in ((Ta[~up], out, mo.Face('PEN', 0, 1)), (Ta[up], out, mo.Face('PEN', 0, 2)),
                    (inner[Ta[up]], out, mo.Face('PEN', 2, 1)), (ring, upz, mo.Face('PEN', 2, 1))):
        m.add(en.flat(P, _orient(P, T, d), p), F)
    return _out(m)


def film(level, p, eps, t, core, csheet=None):
    """(near E, far) of the GIBC cap (de-embedded Stack); csheet: forced selection threshold (0: mean + sheet,
    inf: shielding), None: sheets._sheetform."""
    Pa, Ta = octasphere(level)
    up, keep = Pa[Ta].mean(1)[:, 2] > 0, sheets.CSHEET
    sheets.CSHEET = keep if csheet is None else csheet
    try:
        m = mo.Model(1.0, [(1, 1), (core, 1)])
        st = mo.Stack([(eps, 1, 0, t)], deembed=True)
        m.add(en.flat(Pa, Ta, p), [mo.Face('PEN', 0, 1), mo.Face('GIBC', 0, 1, law=st)], up.astype(int))
        return _out(m)
    finally:
        sheets.CSHEET = keep


if __name__ == '__main__':
    for L in map(int, sys.argv[1:] or ['2']):
        for eps, t in CASES:
            Z = mo.Stack([(eps, 1, 0, t)], deembed=True).z(1.0, (2.2, 1))/mo.ETA0
            c = max(abs(Z.sum()/4), abs(Z[0, 0] + Z[1, 1] - Z[0, 1] - Z[1, 0]))
            E3 = shell(L, 2, eps, t, 2.2)[0]
            e = [rel(film(L, 2, eps, t, 2.2, cs)[0], E3) for cs in (np.inf, 0.0)]
            print(L, eps, t, 'c %.3g  shielding %.2e  sheet %.2e' % (c, *e), flush=True)
