"""Sources and ports: dipoles, impressed fields, gaps, network.  ctest model_sources."""
import itertools
import unittest

import numpy as np

from testlib import P, PW, RH, T, UNIT, cap_gap, rel, solve     # first: skip, paths
import engine as en
import model as mo
import series as se
from geometry import _curved_frame, icosphere
from sources import _self_pot


def quad_rhs(m, src, nq=40):
    """Right-hand side of a one-region model by Gauss-Legendre quadrature (nq per axis) of the source field."""
    s, w = np.polynomial.legendre.leggauss(nq)
    s, w = (s + 1)/2, w/2
    a, b = np.meshgrid(s, s, indexing='ij')
    u, wq = np.stack([a.ravel(), (b*(1 - a)).ravel()], 1), np.outer(w*(1 - s), w).ravel()
    if m.curved:
        from basis import RT
        from geometry import monomials
        c, yu, yv = _curved_frame(m.S.x, u)
        x, n = np.einsum('qm,tmc->tqc', monomials(u, 2), c), np.cross(yu, yv)
        val = RT(m.p).eval(u)[0]
        f, W = val[None, ..., :1]*yu[:, None] + val[None, ..., 1:]*yv[:, None], wq[None]
        n = n/np.linalg.norm(n, axis=2)[..., None]
    else:
        from rt import RT, physical
        V = m.S.x.reshape(-1, 3, 3)
        f, _, _, n, D = physical(V, *RT(m.p).eval(u), m.nbf, m.p)
        x = V[:, None, 0] + np.einsum('qi,tic->tqc', u, V[:, 1:] - V[:, None, 0])
        n, W = np.broadcast_to(n[:, None], x.shape), wq[None]*D[:, None]
    E, H = (F.reshape(x.shape) for F in src.field(m.k[0], m.eta[0], x.reshape(-1, 3)))
    V4 = np.array([np.einsum('tq,taqc,tqc->ta', W, g, F) for g in (f, np.cross(n[:, None], f)) for F in (E/mo.ETA0, H)])
    tri, cls, dof = m.slots[0]
    rows, out = np.einsum('sq,qsa->sa', m.wrhs[0][cls], V4[:, tri]), np.zeros(m.N, complex)
    on = dof.ravel() != 0
    np.add.at(out, np.abs(dof.ravel()[on]) - 1, (np.sign(dof)*rows).ravel()[on])
    return out


class DipoleNx(unittest.TestCase):
    def test_dipole_nx(self):
        """Dipole on n x rows (MFIE, CFIE): the edge charge of n x f (Eq. edgeq).  Right-hand side against
        quadrature of the dipole field, dipoles 0.6 and 0.07 from the surface (measured 3e-10; without the
        edge term 1.1 to 2.9); far field against the series (1.7e-3; without 3.3e-2)."""
        for S, tol in ((en.flat(P, T, 1), 1e-7), (en.flat(P, T, 2), 1e-7), (en.curved(P, T, 2, UNIT), 1e-7)):
            for kind, face in (('m', 'PEC'), ('e', 'PMC')):
                for r0 in ([0.9, 1.1, 0.8], [0.7, 0.6, 0.55]):
                    m = mo.Model(1.3, [(1.5, 1.2)])
                    m.add(S, mo.Face(face, 0, -1, 'CFIE', 0.3))
                    src = mo.Dipole(r0, [1, 0, 1], kind, 1.0, region=0)
                    self.assertLess(rel(m.rhs([src]), quad_rhs(m, src, 80)), tol, (S.curved, S.p, kind, r0))
        src = [mo.Dipole([0.9, 1.1, 0.8], [1, 0, 1], 'm', 1.0, region=0)]
        m = mo.Model(1.3, [(1, 1)])
        m.add(en.curved(P, T, 2, UNIT), mo.Face('PEC', 0, -1, 'MFIE'))
        self.assertLess(rel(solve(m, src)[1], se.Layered(1.3, [1.0], [(1, 1)], 'pec', src).far(RH)), 3e-3)


class CurvedGap(unittest.TestCase):
    """Gap on a curved interface: icosphere level 1, cut on one inner cap edge (a curved cut on the sphere)."""

    def yin(self, p, c=None):
        """Y_in: flat (c None) or curved with mid nodes at fraction c from the chord to the sphere."""
        if c is None:
            S = en.flat(P, T, p)
        else:
            fm = np.stack([(P[T[:, (l + 1) % 3]] + P[T[:, (l + 2) % 3]])/2 for l in range(3)], 1)
            S = en.curved(P, T, p, mid=fm + c*(UNIT(fm.reshape(-1, 3)).reshape(fm.shape) - fm))
        m, g = cap_gap(S, True)
        x = np.linalg.solve(m.fill(), m.rhs([g]))
        return m.current(x, g)/g.V

    def test_flat_limit(self):
        """Mid nodes on the chords: the curved route equals the flat one (p = 1..3); curvature c -> 0: Y_in
        tends to the flat value linearly (p = 1); the sphere (c = 1) differs."""
        for p in (1, 2, 3):
            self.assertLess(abs(self.yin(p, 0.0)/self.yin(p) - 1), 1e-7, p)
        y0, y1, y2, ys = self.yin(1), self.yin(1, 0.2), self.yin(1, 0.1), self.yin(1, 1.0)
        self.assertLess(abs(abs(y1 - y0)/abs(y2 - y0) - 2), 0.2)
        self.assertGreater(abs(ys/y0 - 1), 0.1)

    def test_self_pot(self):
        """Own-point potentials (curved, p = 2): A and Phi converged in the rule (1e-8) near a corner, on an
        edge, at a vertex and inside.  Only the tangential curl along the cut is used (finite)."""
        S = en.curved(P, T, 2, UNIT)
        u0 = np.array([[0.01, 0.0], [0.5, 0.0], [0.0, 0.0], [0.3, 0.6]])
        r16, r30 = _self_pot(S.x[0], 2, 2.0, u0, 16), _self_pot(S.x[0], 2, 2.0, u0, 30)
        for a, b in ((r16[0], r30[0]), (r16[1], r30[1])):
            self.assertLess(np.abs(a - b).max(), 1e-8*np.abs(b).max())

    def test_flat_side(self):
        """Flat cut off a coordinate plane (round-off off the plane): the curl on the cut triangles is the
        principal value, so flat and curved routes agree (above, 1e-7); here the line current alone."""
        m, g = cap_gap(en.flat(P, T, 1))
        m._bind(g)
        self.assertEqual((len(g.w), len(g.own)), (12, 2))
        np.testing.assert_allclose(np.linalg.norm(g.Mt, axis=1), 1)


class Port(unittest.TestCase):
    """Frames, scattering matrix, ports and loads, gap line fields."""

    def test_frame(self):
        """Unit d and e, d . e = 0; theta-hat at 90/0/0 is -z, phi-hat at pol 90 is +y."""
        d, e = mo.frame(90, 0, 0)
        np.testing.assert_allclose((d, e), ([1, 0, 0], [0, 0, -1]), atol=1e-15)
        np.testing.assert_allclose(mo.frame(90, 0, 90)[1], [0, 1, 0], atol=1e-15)
        d, e = mo.frame(37, 123, 41)
        self.assertAlmostEqual(np.linalg.norm(e), 1)
        self.assertAlmostEqual(d @ e, 0)

    def test_sparams(self):
        """Matched Y = 1/z0 gives S = 0, open Y = 0 gives S = 1; a reciprocal Y gives a symmetric S."""
        np.testing.assert_allclose(mo.sparams(np.eye(2)/50), 0, atol=1e-15)
        np.testing.assert_allclose(mo.sparams(np.zeros((2, 2))), np.eye(2))
        Y = np.array([[0.02 + 0.01j, -0.005j], [-0.005j, 0.03]])
        S = mo.sparams(Y)
        np.testing.assert_allclose(S, S.T, atol=1e-15)

    def test_network(self):
        """One gap port: Y equals V/I of the direct solve (Z_in = V/I); series loads Y_L = (E + Y Z_L)^-1 Y equal
        the solve of Z + Z_L b c^T; network adds no matrix of the size of Z (Z factored in place).  Gap line
        fields enter through the sources."""
        import tracemalloc
        m, g = cap_gap(en.flat(P, T, 1))
        Z = m.fill()
        x = np.linalg.solve(Z, m.rhs([g]))
        y = m.current(x, g)/g.V
        self.assertGreater(y.real, 0)                                        # radiating port: G > 0
        b, c = m.port(g)
        zl = 20.0 - 5j
        ref = c @ np.linalg.solve(Z + zl*np.outer(b, c), b)
        Y = m.network([g], Z.copy(order='F'))[0, 0]
        self.assertLess(abs(Y/y - 1), 1e-10)
        self.assertLess(abs(m.network([g], Z.copy(order='F'), [zl])[0, 0]/ref - 1), 1e-12)
        self.assertLess(abs(m.network([g], Z.copy(order='F'), [None])[0, 0] - Y), 1e-15*abs(Y))
        W = Z.copy(order='F')
        m.port = lambda *a: (b, c)                                           # port memory out of the peak
        try:
            tracemalloc.start()
            m.network([g], W, [zl])
            peak = tracemalloc.get_traced_memory()[1]
            tracemalloc.stop()
        finally:
            del m.port
        self.assertLess(peak, 0.2*Z.nbytes)
        self.assertFalse(np.array_equal(W, Z))                               # LU in place
        with self.assertRaisesRegex(TypeError, 'Gap or Feed'):
            m.port(PW)
        E, H = m.fields(x, 2.0*UNIT(RH[:5]), 1)
        Eg, Hg = m.fields(x, 2.0*UNIT(RH[:5]), 1, [g])
        self.assertGreater(np.abs(Eg - E).max(), 1e-6*np.abs(E).max())
        self.assertGreater(np.abs(Hg - H).max(), 1e-6*np.abs(H).max())
        E0, H0 = m.fields(x, 2.0*UNIT(RH[:5]), 0, [g])
        self.assertGreater(np.abs(E0 - m.fields(x, 2.0*UNIT(RH[:5]), 0)[0]).max(), 1e-6)
        self.assertGreater(np.abs(m.far(x, RH[:5], 0, sources=[g]) - m.far(x, RH[:5], 0)).max(), 1e-6)


class Sources(unittest.TestCase):
    """Impressed sources: element sets (Dipole) and fields (Field); regions of points."""

    def model(self, curved, p, level=1):
        Pl, Tl = icosphere(level)
        S = en.curved(Pl, Tl, p, UNIT) if curved else en.flat(Pl, Tl, p)
        m = mo.Model(2.0, [(1, 1), (2.5, 1)])
        m.add(S, mo.Face('PEN', 0, 1))
        return m

    def test_field(self):
        """Field (quadrature of a smooth field) equals the point and plane-wave entries: plane wave to 3e-14
        (round-off; ifx 1.2e-14), field of an element set inside to 2e-9 (n = p + 14); flat and curved, p = 1..3."""
        for curved, p in itertools.product((False, True), (1, 2, 3)):
            m = self.model(curved, p)
            pw = mo.PlaneWave([0, 0.6, 0.8], [1, 0, 0])
            b0 = m.rhs([pw])
            b1 = m.rhs([mo.Field(lambda x: pw.field(m.k[0], m.eta[0], x))])
            self.assertLess(np.abs(b1 - b0).max(), 3e-14*np.abs(b0).max(), (curved, p))
            dp = mo.Dipole([[0.1, 0.2, 0.3], [-0.2, 0.1, 0.0]], [[0, 1, 1j], [1, 0, 0]], 'm', 0.7)
            c0 = m.rhs([dp])
            c1 = m.rhs([mo.Field(lambda x: dp.field(m.k[1], m.eta[1], x), 1, p + 14)])
            self.assertLess(np.abs(c1 - c0).max(), 2e-9*np.abs(c0).max(), (curved, p))
        E, H = mo.Field(lambda x: pw.field(2.0, 1.0, x)).field(2.0, 1.0, RH[:3])
        np.testing.assert_array_equal(E, pw.field(2.0, 1.0, RH[:3])[0])

    def test_set(self):
        """An element set equals the sum of its single dipoles (rhs and field); its region comes from the
        points; points in two regions, a region off the model or a wrong kind or shape are refused."""
        m = self.model(False, 1)
        r0, p = [[0.1, 0.2, 0.3], [-0.2, 0.1, 0.0]], [[0, 1, 1j], [1, 0, 0]]
        one = [mo.Dipole(r, q, 'e', 0.7) for r, q in zip(r0, p)]
        dp = mo.Dipole(r0, p, 'e', 0.7)
        b = m.rhs([dp])
        self.assertLess(np.abs(b - m.rhs(one)).max(), 1e-15*np.abs(b).max())
        self.assertEqual(m._where(dp), 1)
        pts = 2.0*UNIT(RH[:4])
        E, H = m.fields(np.zeros(m.N), pts, 0, [dp])
        np.testing.assert_array_equal(E, 0)                                  # region 1 source: not in region 0
        E, H = m.fields(np.zeros(m.N), 0.3*UNIT(RH[:4]), 1, [dp])
        E1 = sum(d.field(m.k[1], m.eta[1], 0.3*UNIT(RH[:4]))[0] for d in one)
        self.assertLess(np.abs(E - E1).max(), 1e-14*np.abs(E1).max())
        for bad in (mo.Dipole([[0, 0, 0], [0, 0, 3.0]], [[1, 0, 0], [1, 0, 0]]), mo.Dipole([0, 0, 0], [1, 0, 0], region=2)):
            with self.assertRaisesRegex(ValueError, 'region'):
                m.rhs([bad])
        with self.assertRaisesRegex(ValueError, 'regions'):                   # no region, no points
            m.rhs([mo.PlaneWave([0, 0, 1], [1, 0, 0], None)])
        with self.assertRaises(NotImplementedError):                         # the protocol has no default rows
            m.rhs([mo.Source()])
        with self.assertRaises(NotImplementedError):
            mo.Port()._c(m)
        x = np.ones(m.N)
        np.testing.assert_array_equal(m.far(x, RH[:3], 0, sources=[PW]), m.far(x, RH[:3], 0))   # incident: not in far
        with self.assertRaisesRegex(ValueError, 'kind'):
            mo.Dipole([0, 0, 0], [1, 0, 0], 'x')
        with self.assertRaisesRegex(ValueError, 'shape|r0, p'):
            mo.Dipole([[0, 0, 0]], [1, 0, 0])

    def test_region(self):
        """Regions of points: winding numbers of the region boundaries.  Two-region sphere (flat, curved);
        PEC sphere: inside -1; a sheet cancels (region 0 everywhere); on a surface: refused."""
        pts = np.array([[0, 0, 0], [0, 0, 2.0], [0.5, 0.5, 0.5], [3, -2, 1], [0, 0.9, 0]])
        for curved in (False, True):
            m = self.model(curved, 2 if curved else 1, 2)
            np.testing.assert_array_equal(m.region(pts), [1, 0, 1, 0, 1])
            mid = m.S.x[0, 15:18] if curved else (m.S.x[0, :3] + m.S.x[0, 3:6])/2
            for x in (m.S.x[0, :3], mid):                                    # vertex, edge mid point
                with self.assertRaisesRegex(ValueError, 'on a surface'):
                    m.region([[0, 0, 0], x])
        m = mo.Model(2.0, [(1, 1)])
        m.add(en.flat(P, T, 1), mo.Face('PEC', 0, -1))
        np.testing.assert_array_equal(m.region(pts), [-1, 0, -1, 0, -1])
        m = mo.Model(2.0, [(1, 1)])
        m.add(en.flat(P, T[P[T].mean(1)[:, 2] > 0], 1), mo.Face('PEC', 0, 0))
        np.testing.assert_array_equal(m.region(pts), 0)


if __name__ == '__main__':
    unittest.main()
