"""Sources: plane-wave frame, dipoles, impressed fields, regions.  ctest model_sources."""
import itertools
import unittest

import numpy as np

from testlib import P, PW, RH, T, UNIT, rel, solve     # first: skip, paths
import engine as en
import model as mo
import series as se
from geometry import _curved_frame, icosphere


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


class Sources(unittest.TestCase):
    """Plane-wave frame; impressed sources: element sets (Dipole) and fields (Field); regions of points."""

    def model(self, curved, p, level=1):
        Pl, Tl = icosphere(level)
        S = en.curved(Pl, Tl, p, UNIT) if curved else en.flat(Pl, Tl, p)
        m = mo.Model(2.0, [(1, 1), (2.5, 1)])
        m.add(S, mo.Face('PEN', 0, 1))
        return m

    def test_frame(self):
        """Unit d and e, d . e = 0; theta-hat at 90/0/0 is -z, phi-hat at pol 90 is +y."""
        d, e = mo.frame(90, 0, 0)
        np.testing.assert_allclose((d, e), ([1, 0, 0], [0, 0, -1]), atol=1e-15)
        np.testing.assert_allclose(mo.frame(90, 0, 90)[1], [0, 1, 0], atol=1e-15)
        d, e = mo.frame(37, 123, 41)
        self.assertAlmostEqual(np.linalg.norm(e), 1)
        self.assertAlmostEqual(d @ e, 0)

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

    def test_nx_rows(self):
        """Field equals PlaneWave on n x rows too (PEC, PMC CFIE), exterior (2, 1.5): the tested E and H take the
        impedance of the medium (1e-12; ETA0 in its place: 0.11)."""
        for kind in ('PEC', 'PMC'):
            m = mo.Model(1.3, [(2, 1.5)])
            m.add(en.flat(P, T, 1), mo.Face(kind, 0, -1, 'CFIE', 0.3))
            b0 = m.rhs([PW])
            b1 = m.rhs([mo.Field(lambda x: PW.field(m.k[0], m.eta[0], x))])
            self.assertLess(np.abs(b1 - b0).max(), 1e-12*np.abs(b0).max(), kind)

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
        for bad in (mo.Dipole([[0, 0, 0], [0, 0, 3.0]], [[1, 0, 0], [1, 0, 0]]),
                    mo.Dipole([0, 0, 0], [1, 0, 0], region=2)):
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
