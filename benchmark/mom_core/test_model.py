"""Region model: fill against per-surface engine blocks, face orientation, thread bits, cavity shielding,
cores against the series, interfaces with PEC or PMC faces; mesh view.  ctest model; exit 77 (skip) without
SciPy or mpmath."""
import os
import sys
import unittest

import numpy as np

try:
    import mpmath  # noqa: F401
    import scipy  # noqa: F401
except ImportError:
    sys.exit(77)

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, os.pardir, 'sphere')]
import engine as en                 # noqa: E402
import model as mo                  # noqa: E402
import series as se                 # noqa: E402
import view                         # noqa: E402
from sphere import icosphere        # noqa: E402

P, T = icosphere(1)
UNIT = (lambda m: m/np.linalg.norm(m, axis=1)[:, None])
RH = UNIT(np.random.default_rng(0).normal(size=(60, 3)))
PW = mo.PlaneWave([0, 0, 1], [1, 0, 0])


def solve(m, src):
    x = np.linalg.solve(m.fill(), m.rhs(src))
    return x, m.far(x, RH)


def rel(a, b):
    return np.linalg.norm(a - b)/np.linalg.norm(b)


class Fill(unittest.TestCase):
    def test_pmchwt_equals_blocks(self):
        """Two interfaces: the region fill equals the PMCHWT assembled from engine.block calls."""
        k0, med = 1.1, [(1, 1), (2.0 + 0.1j, 1.2), (3.0, 1)]
        Sa, Sb = en.flat(P, T, 1), en.flat(0.6*P, T, 1)
        m = mo.Model(k0, med)
        m.add(Sa, mo.Face('D', 0, 1))
        m.add(Sb, mo.Face('D', 1, 2))
        Z = m.fill()
        e = [x/mo.ETA0 for x in m.eta]
        na, nb = Sa.N, Sb.N
        W = np.zeros_like(Z)
        o = [0, na, 2*na, 2*na + nb, 2*na + 2*nb]

        def T_(r, A, B, ra, ca, sg):
            """sg [ eta L, K; -K, L/eta ] of region r between surfaces A (rows ra) and B (cols ca)."""
            for (i, j), c in {(0, 0): dict(L=e[r]), (0, 1): dict(K=1), (1, 0): dict(K=-1), (1, 1): dict(L=1/e[r])}.items():
                c = {key: sg*v for key, v in c.items()}
                blk = np.zeros((A.N, B.N), complex, order='F')
                en.block(blk, A, B, m.k[r], **c)
                W[o[ra + i]:o[ra + i + 1], o[ca + j]:o[ca + j + 1]] += blk
        T_(0, Sa, Sa, 0, 0, 1)
        T_(1, Sa, Sa, 0, 0, 1)
        T_(1, Sa, Sb, 0, 2, -1)
        T_(1, Sb, Sa, 2, 0, -1)
        T_(1, Sb, Sb, 2, 2, 1)
        T_(2, Sb, Sb, 2, 2, 1)
        self.assertLess(np.abs(Z - W).max(), 1e-13*np.abs(W).max())

    def test_threads_bitwise(self):
        m = mo.Model(1.3, [(1, 1), (2.0, 1)])
        m.add(en.curved(P, T, 2, UNIT), mo.Face('D', 0, 1))
        m.build()
        Z = [np.zeros((m.N, m.N), complex, order='F') for _ in range(2)]
        for z, n in zip(Z, (1, 3)):
            en.fill(z, m.S, m.k, m.slots, m.coef, 0, n)
        self.assertTrue(np.array_equal(*Z))

    def test_errors(self):
        m = mo.Model(1.0, [(1, 1)])
        m.add(en.flat(P, T, 1), mo.Face('PEC'))
        with self.assertRaises(AssertionError):
            m.add(en.flat(P, T, 2), mo.Face('PEC'))
        with self.assertRaises(AssertionError):
            mo.Face('D', 0, -1)
        m.build()
        with self.assertRaises(ValueError):
            en.fill(np.zeros((2, 2), complex), m.S, m.k, m.slots, m.coef)


class Faces(unittest.TestCase):
    def test_flipped_normals(self):
        """Inward normals with the regions swapped give the same far field (tau = -1 rows)."""
        k0, Tf = 1.5, T[:, ::-1]
        for kind, form, med, back in (('PEC', 'EFIE', [(1, 1)], -1), ('PEC', 'MFIE', [(1, 1)], -1),
                                      ('PMC', 'CFIE', [(1, 1)], -1), ('D', 'EFIE', [(1, 1), (2.2, 1.3)], 1)):
            F = []
            for TT, face in ((T, mo.Face(kind, 0, back, form)), (Tf, mo.Face(kind, back, 0, form))):
                m = mo.Model(k0, med)
                m.add(en.flat(P, TT, 1), face)
                F.append(solve(m, [PW])[1])
            self.assertLess(rel(F[1], F[0]), 1e-10, (kind, form))

    def test_cavity_shields(self):
        """2-face PEC shell: dipole inside, plane wave outside.  Outside sees only the plane-wave scattering
        of the PEC sphere; the inner face carries the cavity current."""
        k0 = 1.2
        dip = mo.Dipole([0.2, 0.1, 0], [0, 0, 1], 'e', 1/mo.ETA0, region=1)
        m = mo.Model(k0, [(1, 1), (1.5, 1)])
        m.add(en.flat(P, T, 1), mo.Face('PEC', 0, 1, 'EFIE'))
        x, F = solve(m, [PW, dip])
        n = m.sets[0].N
        ref = mo.Model(k0, [(1, 1)])
        ref.add(en.flat(P, T, 1), mo.Face('PEC', 0, -1, 'EFIE'))
        xr, Fr = solve(ref, [PW])
        self.assertLess(rel(F, Fr), 1e-12)
        self.assertLess(rel(x[:n], xr), 1e-12)
        self.assertGreater(np.abs(x[n:]).max(), 1e-3*np.abs(xr).max())
        E, _ = m.fields(x, [[1.6, 0, 0.3]], 0, [PW, dip])
        Er, _ = ref.fields(xr, [[1.6, 0, 0.3]], 0, [PW])
        self.assertLess(np.abs(E - Er).max(), 1e-12*np.abs(Er).max())


class Cores(unittest.TestCase):
    """Sphere on curved p = 2 against the series: every core form, a dipole of each kind."""

    def test_cores(self):
        k0 = 1.3
        S = en.curved(P, T, 2, UNIT)
        src = [PW, mo.Dipole([0, 1.6, 0], [1, 0, 1], 'e', 1/mo.ETA0, region=0),
               mo.Dipole([1.5, 0, 0.5], [0, 1, 0], 'm', 1.0, region=0)]
        for kind, form in (('PEC', 'EFIE'), ('PEC', 'MFIE'), ('PEC', 'CFIE'), ('PMC', 'EFIE'), ('PMC', 'MFIE'),
                           ('PMC', 'CFIE')):
            m = mo.Model(k0, [(1, 1)])
            m.add(S, mo.Face(kind, 0, -1, form, 0.3))
            F = solve(m, src)[1]
            Fr = se.Layered(k0, [1.0], [(1, 1)], kind.lower(), src).far(RH)
            self.assertLess(rel(F, Fr), 3e-3, (kind, form))


class View(unittest.TestCase):
    def test_polygons(self):
        F, C = en.flat(P, T, 1), en.curved(P, T, 1, UNIT)
        np.testing.assert_array_equal(view.polygons(F), P[T])
        Q = view.polygons(C, 4)                                       # (nt, 12, 3): 4 points per edge
        np.testing.assert_allclose(Q[:, ::4], P[T], atol=1e-15)       # edge starts: the vertices
        X = C.x.reshape(C.nt, 6, 3)
        np.testing.assert_allclose(Q[:, 2::4], X[:, [5, 3, 4]], atol=1e-15)   # t = 1/2: the mid nodes
        r = np.linalg.norm(Q, axis=2)
        self.assertLess(np.abs(r - 1).max(), 2e-3)                    # quadratic edges near the sphere
        self.assertGreater(np.abs(np.linalg.norm(view.polygons(en.flat(P, T, 1)).mean(1), axis=1) - 1).max(), 0.05)

    @unittest.skipUnless(__import__('importlib').util.find_spec('matplotlib'), 'no matplotlib')
    def test_draw(self):
        from matplotlib.figure import Figure
        m = mo.Model(1.0, [(1, 1), (2, 1)])
        m.add(en.flat(P, T, 1), mo.Face('D', 0, 1))
        m.add(en.flat(0.5*P, T, 1), mo.Face('PEC', 1, -1))
        ax = Figure().add_subplot(projection='3d')
        self.assertEqual(view.draw(ax, m), [len(T)]*2)
        half = view.draw(ax, m, cut=(0, -1, 0), legend=False)
        self.assertTrue(all(0 < h < len(T) for h in half))
        S = en.flat(P, T, 1)
        up = P[T].mean(1)[:, 2] > 0
        self.assertEqual(view.draw(ax, [(S, 'top', up), (S, 'rest', ~up)]), [up.sum(), (~up).sum()])
        m = mo.Model(1.0, [(1, 1), (2, 1)])
        m.add(S, [mo.Face('D', 0, 1), mo.Face('PEC', 0, 1)], up.astype(int))
        self.assertEqual(view.draw(ax, m), [(~up).sum(), up.sum()])


class Interface(unittest.TestCase):
    """One surface, several faces between the same two regions (Model.add with labels)."""

    def test_plain(self):
        """All triangles dielectric: the same system as a plain D face."""
        Z = []
        for lab in (None, np.zeros(len(T), int)):
            m = mo.Model(1.1, [(1, 1), (2.0 + 0.1j, 1.2)])
            m.add(en.flat(P, T, 1), [mo.Face('D', 0, 1)] if lab is not None else mo.Face('D', 0, 1), lab)
            Z.append(m.fill())
        self.assertTrue(np.array_equal(*Z))

    def test_all_metal(self):
        """All triangles PEC or PMC: the side sets equal the 2-face sets of a plain face (bitwise); no mean set."""
        for kind in ('PEC', 'PMC'):
            Z = []
            for lab in (None, np.zeros(len(T), int)):
                m = mo.Model(1.1, [(1, 1), (2.0 + 0.1j, 1.2)])
                m.add(en.flat(P, T, 1), [mo.Face(kind, 0, 1)] if lab is not None else mo.Face(kind, 0, 1), lab)
                Z.append(m.fill())
            self.assertEqual(len(m.sets), 2)
            self.assertTrue(np.array_equal(*Z), kind)

    def test_sheet(self):
        """Equal media: the box is transparent; the sum of the side currents of a PEC (PMC) cap equals the
        current of the same cap as a sheet in free space.  Side unknowns lie on the inner edges of the cap; the
        mean set keeps the edges with a D triangle (rim: 12 edges); the two sides do not couple."""
        cap = P[T].mean(1)[:, 2] > 0.3
        for kind in ('PEC', 'PMC'):
            m = mo.Model(1.2, [(1, 1), (1, 1)])
            m.add(en.flat(P, T, 1), [mo.Face('D', 0, 1), mo.Face(kind, 0, 1)], cap.astype(int))
            Z = m.fill()
            x = np.linalg.solve(Z, m.rhs([PW]))
            ref = mo.Model(1.2, [(1, 1)])
            ref.add(en.flat(P, T[cap], 1), mo.Face(kind, 0, 0))
            xr = np.linalg.solve(ref.fill(), ref.rhs([PW]))
            s1, s2 = m.sets[2:]
            k = 'JM'[kind == 'PMC']
            self.assertEqual(([s.kind for s in m.sets], [s.N for s in m.sets], len(xr)),
                             (['J', 'M', k, k], [90, 78, 30, 30] if kind == 'PEC' else [78, 90, 30, 30], 30))
            self.assertFalse(Z[s1.off:s1.off + 30, s2.off:s2.off + 30].any())
            x1, x2 = x[s1.off:s1.off + 30], x[s2.off:s2.off + 30]
            self.assertLess(rel(x1 + x2, xr), 1e-10, kind)
        for S in (lambda t: en.flat(P, t, 2), lambda t: en.curved(P, t, 2, UNIT)):     # interior unknowns
            m = mo.Model(1.2, [(1, 1), (1, 1)])
            m.add(S(T), [mo.Face('D', 0, 1), mo.Face('PEC', 0, 1)], cap.astype(int))
            x = np.linalg.solve(m.fill(), m.rhs([PW]))
            ref = mo.Model(1.2, [(1, 1)])
            ref.add(S(T[cap]), mo.Face('PEC', 0, 0))
            xr = np.linalg.solve(ref.fill(), ref.rhs([PW]))
            s1, s2 = m.sets[2:]
            self.assertEqual([s.N for s in m.sets], [292, 268, 108, 108])
            self.assertLess(rel(x[s1.off:s1.off + 108] + x[s2.off:s2.off + 108], xr), 1e-10)
        with self.assertRaises(AssertionError):
            m.add(en.flat(P, T, 1), [mo.Face('PEC', 0, 0)], np.zeros(len(T), int))
            m.build()


if __name__ == '__main__':
    unittest.main()
