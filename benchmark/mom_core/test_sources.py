"""Sources: plane-wave frame, dipoles, impressed fields, regions.  ctest model_sources."""
import itertools
import unittest
import unittest.mock

import numpy as np

from testlib import P, PW, RH, T, UNIT, graded, model_of, rel, solve     # first: skip, paths
import core
import engine as en
import model as mo
import series as se
from geometry import _curved_frame, icosphere, octasphere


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
                    m = model_of(1.3, [(1.5, 1.2)], (S, mo.Face(face, 0, -1, 'CFIE', 0.3)))
                    src = mo.Dipole(r0, [1, 0, 1], kind, 1.0, region=0)
                    self.assertLess(rel(m.rhs([src]), quad_rhs(m, src, 80)), tol, (S.curved, S.p, kind, r0))
        src = [mo.Dipole([0.9, 1.1, 0.8], [1, 0, 1], 'm', 1.0, region=0)]
        m = model_of(1.3, [(1, 1)], (en.curved(P, T, 2, UNIT), mo.Face('PEC', 0, -1, 'MFIE')))
        self.assertLess(rel(solve(m, src)[1], se.Layered(1.3, [1.0], [(1, 1)], 'pec', src).far(RH)), 3e-3)

    def test_near(self):
        """Dipole 0.1 to 0.01 of an edge above a point of this edge, <n x f, H> (PEC MFIE) and its dual (PMC) against
        a graded direct quadrature: < 2e-8 (measured 4e-9; a fixed 16-point rule at the chord: flat 7e-4, curved 0.6
        at 0.01)."""
        ax = np.array([1.2, 0.9, 1.0])
        Pe, Te = octasphere(1)
        for curved, p in ((False, 1), (True, 2)):
            mid = lambda q: UNIT(q/ax)*ax
            S = en.curved(Pe*ax, Te, p, mid) if curved else en.flat(Pe*ax, Te, p)
            a, b = S.x[7].reshape(-1, 3)[1:3]
            x0 = mid((0.6*a + 0.4*b)[None])[0] if curved else 0.6*a + 0.4*b
            up = UNIT((x0/ax**2)[None])[0]*np.linalg.norm(b - a)
            for kind, face in (('m', 'PEC'), ('e', 'PMC')):
                m = model_of(1.7, [(1, 1)], (S, mo.Face(face, 0, -1, 'MFIE')))
                m.build()
                for d in (0.1, 0.01):
                    dp = mo.Dipole(x0 + d*up, [1, 0.5, -0.3], kind, region=0)
                    V, tri = dp._tested(m, 0, 0, 0)
                    ref = np.zeros((len(tri), m.nbf), complex)
                    for i, t in enumerate(tri):
                        x, f, _, n, W, _ = m._at(tri[i:i + 1], *graded(m, t, dp.r0, near=0.5))
                        F = dp.field(m.k[0], m.eta[0], x[0])[kind == 'm']/(1 if kind == 'm' else mo.ETA0)
                        ref[i] = np.einsum('q,aqc,qc->a', W[0], np.cross(n[0], f[0]), F)
                    self.assertLess(rel(V[3 if kind == 'm' else 2], ref), 2e-8, (curved, kind, d))


class Sources(unittest.TestCase):
    """Plane-wave frame; impressed sources: element sets (Dipole) and fields (Field); regions of points."""

    def model(self, curved, p, level=1):
        Pl, Tl = icosphere(level)
        S = en.curved(Pl, Tl, p, UNIT) if curved else en.flat(Pl, Tl, p)
        m = model_of(2.0, [(1, 1), (2.5, 1)], (S, mo.Face('PEN', 0, 1)))
        return m

    def test_frame(self):
        """Unit d and e, d . e = 0; theta-hat at 90/0/0 is -z, phi-hat at pol 90 is +y."""
        d, e = mo.frame(90, 0, 0)
        np.testing.assert_allclose((d, e), ([1, 0, 0], [0, 0, -1]), rtol=0, atol=1e-15)
        np.testing.assert_allclose(mo.frame(90, 0, 90)[1], [0, 1, 0], rtol=0, atol=1e-15)
        d, e = mo.frame(37, 123, 41)
        self.assertAlmostEqual(np.linalg.norm(e), 1, 14)
        self.assertAlmostEqual(d @ e, 0, 14)

    def test_field(self):
        """Field (quadrature of a smooth field) equals the point and plane-wave entries at order 16: plane wave to
        3e-14 (round-off; ifx 1.2e-14), field of an element set inside to 2e-9 (n = p + 14).  The frozen orders
        agree with order 16 to 1e-6.  Flat and curved, p = 1..3."""
        for curved, p in itertools.product((False, True), (1, 2, 3)):
            m = self.model(curved, p)
            pw = mo.PlaneWave([0, 0.6, 0.8], [1, 0, 0])
            b0 = m.rhs([pw], 16)
            b1 = m.rhs([mo.Field(lambda x: pw.field(m.k[0], m.eta[0], x))])
            self.assertLess(np.abs(b1 - b0).max(), 3e-14*np.abs(b0).max(), (curved, p))
            dp = mo.Dipole([[0.1, 0.2, 0.3], [-0.2, 0.1, 0.0]], [[0, 1, 1j], [1, 0, 0]], 'm', 0.7)
            c0 = m.rhs([dp], 16)
            c1 = m.rhs([mo.Field(lambda x: dp.field(m.k[1], m.eta[1], x), 1, p + 14)])
            self.assertLess(np.abs(c1 - c0).max(), 2e-9*np.abs(c0).max(), (curved, p))
            for src, ref in ((pw, b0), (dp, c0)):
                self.assertLess(np.abs(m.rhs([src]) - ref).max(), 1e-6*np.abs(ref).max(), (curved, p))
        E, H = mo.Field(lambda x: pw.field(2.0, 1.0, x)).field(2.0, 1.0, RH[:3])
        np.testing.assert_array_equal(E, pw.field(2.0, 1.0, RH[:3])[0])

    def test_nx_rows(self):
        """Field equals PlaneWave on n x rows too (PEC, PMC CFIE), exterior (2, 1.5): the tested E and H take the
        impedance of the medium (1e-12; ETA0 in its place: 0.11)."""
        for kind in ('PEC', 'PMC'):
            m = model_of(1.3, [(2, 1.5)], (en.flat(P, T, 1), mo.Face(kind, 0, -1, 'CFIE', 0.3)))
            b0 = m.rhs([PW])
            b1 = m.rhs([mo.Field(lambda x: PW.field(m.k[0], m.eta[0], x))])
            self.assertLess(np.abs(b1 - b0).max(), 1e-12*np.abs(b0).max(), kind)

    def test_passes(self):
        """Only the test functions with a row weight are integrated (EFIE: f, MFIE: n x f, CFIE: both); b bitwise
        that of both passes, plane wave, dipole and field."""
        dp = mo.Dipole([[0, 0, 2.0], [1.5, 0, 0]], [[1, 0, 0], [0, 1j, 0]], region=0)
        for ie, want in (('EFIE', [False]), ('MFIE', [True]), ('CFIE', [False, True])):
            m = model_of(1.3, [(2, 1.5)], (en.flat(P, T, 1), mo.Face('PEC', 0, -1, ie)))
            m.build()
            self.assertEqual(m._passes(0), want)
            for src in (PW, dp, mo.Field(lambda x, m=m: PW.field(m.k[0], m.eta[0], x))):
                with unittest.mock.patch.object(en, 'pw', wraps=en.pw) as pw, \
                        unittest.mock.patch.object(en, 'point', wraps=en.point) as pt:
                    b = m.rhs([src])
                self.assertEqual(pw.call_count + pt.call_count, 0 if isinstance(src, mo.Field) else len(want))
                with unittest.mock.patch.object(m, '_passes', lambda r: (False, True)):
                    self.assertTrue(b.any() and np.array_equal(b, m.rhs([src])), (ie, src))

    def test_set(self):
        """An element set equals the sum of its single dipoles (rhs and field); its region comes from the points, and
        its field is 0 in another region."""
        m = self.model(False, 1)
        r0, p = [[0.1, 0.2, 0.3], [-0.2, 0.1, 0.0]], [[0, 1, 1j], [1, 0, 0]]
        one, dp = [mo.Dipole(r, q, 'e', 0.7) for r, q in zip(r0, p)], mo.Dipole(r0, p, 'e', 0.7)
        b = m.rhs([dp])
        self.assertLess(np.abs(b - m.rhs(one)).max(), 1e-15*np.abs(b).max())
        self.assertEqual(m._where(dp), 1)
        np.testing.assert_array_equal(m.fields(np.zeros(m.N), 2.0*UNIT(RH[:4]), 0, [dp])[0], 0)
        pts = 0.3*UNIT(RH[:4])
        E, E1 = m.fields(np.zeros(m.N), pts, 1, [dp])[0], sum(d.field(m.k[1], m.eta[1], pts)[0] for d in one)
        self.assertLess(np.abs(E - E1).max(), 1e-14*np.abs(E1).max())

    def test_far_scattered(self):
        """The far field holds no incident wave."""
        m = self.model(False, 1)
        m.build()
        x = np.ones(m.N)
        np.testing.assert_array_equal(m.far(x, RH[:3], 0, sources=[PW]), m.far(x, RH[:3], 0))

    def test_refused(self):
        """Points in two regions; a region off the model; no region and no points; wrong kind or shape.  Source and
        Port have no default rows."""
        m = self.model(False, 1)
        for bad in (mo.Dipole([[0, 0, 0], [0, 0, 3.0]], [[1, 0, 0], [1, 0, 0]]),
                    mo.Dipole([0, 0, 0], [1, 0, 0], region=2)):
            with self.assertRaisesRegex(ValueError, 'region'):
                m.rhs([bad])
        with self.assertRaisesRegex(ValueError, 'regions'):
            m.rhs([mo.PlaneWave([0, 0, 1], [1, 0, 0], None)])
        with self.assertRaises(NotImplementedError):
            m.rhs([mo.Source()])
        with self.assertRaises(NotImplementedError):
            mo.Port()._c(m)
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
        m = model_of(2.0, [(1, 1)], (en.flat(P, T, 1), mo.Face('PEC', 0, -1)))
        np.testing.assert_array_equal(m.region(pts), [-1, 0, -1, 0, -1])
        m = model_of(2.0, [(1, 1)], (en.flat(P, T[P[T].mean(1)[:, 2] > 0], 1), mo.Face('PEC', 0, 0)))
        np.testing.assert_array_equal(m.region(pts), 0)
        m = mo.Model(2.0, [(1, 1), (2, 1), (3, 1)])                          # region 2 has no face: no point is in it
        m.add(en.flat(P, T, 1), mo.Face('PEN', 0, 1))
        np.testing.assert_array_equal(m.region(pts), [1, 0, 1, 0, 1])

    def test_region_layer(self):
        """Curved faces: a point between the face and its flat pieces is refused (it got the other region), a known
        region is right; a face with a rim is no region boundary: refused by name."""
        for flip in (False, True):
            S = en.curved(P, T[:, ::-1] if flip else T, 2, UNIT)
            m = model_of(2.0, [(1, 1), (2.5, 1)], (S, mo.Face('PEN', *((1, 0) if flip else (0, 1)))))
            m.build()
            x, _, _, n, _, _ = m._at(np.arange(0, S.nt, 7), np.array([[1/3, 1/3], [0.45, 0.1]]), np.ones(2))
            for d in (0.05, 0.01, 0.003, 1e-4, 1e-8, -1e-8, -1e-4, -0.003, -0.01, -0.05):
                known = 0
                for y in (x + (-d if flip else d)*n).reshape(-1, 3):
                    try:
                        self.assertEqual(m.region([y])[0], d < 0)
                        known += 1
                    except ValueError as e:
                        self.assertIn('give the region', str(e))
                        self.assertLess(abs(d), 0.006)
                if abs(d) >= 0.01:
                    self.assertEqual(known, 2*len(x))
        m = model_of(2.0, [(1, 1)], (en.flat(P, T[P[T].mean(1)[:, 2] > 0], 1), mo.Face('PEC', 0, -1)))
        with self.assertRaisesRegex(ValueError, 'not closed'):
            m.region([[0, 0, 3.0]])

    def test_region_balls(self):
        """Regions of a point set (one winding number per ball without a surface) equal those of the single points, on
        both sides of two nested ellipsoids and in the layer; 300 points in one ball: one winding number."""
        rng, ax = np.random.default_rng(5), np.array([1.2, 0.7, 1.0])
        on = lambda q: UNIT(q/ax)*ax
        for curved in (False, True):
            m = mo.Model(2.0, [(1, 1), (2, 1), (3, 1)])
            for s, face in ((1.0, (0, 1)), (0.5, (1, 2))):
                S = en.curved(P*ax*s, T, 1, lambda q, s=s: s*on(q)) if curved else en.flat(P*ax*s, T, 1)
                m.add(S, mo.Face('PEN', *face))
            u = UNIT(rng.normal(size=(120, 3)))*ax
            s = np.concatenate([1 + 0.02*rng.normal(size=40), 0.5 + 0.02*rng.normal(size=40), 2*rng.random(40)])
            x = u*s[:, None]
            q, layer, rim = m._regions(x)
            one = [np.concatenate(v) for v in zip(*(m._regions(p) for p in x))]
            self.assertEqual(set(q), {0, 1, 2})
            self.assertEqual(layer.any(), curved)
            for a, b in zip((q, layer, rim), one):
                np.testing.assert_array_equal(a, b)
            with unittest.mock.patch.object(core, '_winding', wraps=core._winding) as w:
                np.testing.assert_array_equal(m.region([0, 0, 2.5] + 0.2*UNIT(rng.normal(size=(300, 3)))), 0)
            self.assertEqual([len(c.args[0]) for c in w.call_args_list], [1])

    def test_dipole_region(self):
        """A Dipole with a region that is not the region of its points is refused in rhs and fields: other side of a
        face, PEC body, on a face.  No check: in the layer of a curved face, beside a face with a rim."""
        def model(S, *face):
            m = model_of(2.0, [(1, 1), (2.5, 1)], (S, mo.Face(*face)))
            return m
        flat, curved = en.flat(P, T, 1), en.curved(P, T, 2, UNIT)
        x, p, top = np.array([0.1, 0.2, 0.3]), [1, 0, 0], UNIT(P[T[:1]].mean(1))[0]
        for m, r0, r, msg in ((model(flat, 'PEN', 0, 1), x, 0, r'regions \[1\], not 0'),
                              (model(flat, 'PEN', 0, 1), [x, 9*x], 1, r'regions \[0, 1\], not 1'),
                              (model(curved, 'PEN', 0, 1), 1.05*top, 1, r'regions \[0\], not 1'),
                              (model(flat, 'PEC', 0, -1), x, 0, r'regions \[-1\], not 0'),
                              (model(flat, 'PEC', 0, -1), P[T[0]].mean(0), 0, 'on a surface'),
                              (model(curved, 'PEC', 0, -1), curved.x[0, 9:12], 0, 'on a surface')):
            dp = mo.Dipole(r0, np.broadcast_to(p, np.shape(r0)), region=r)
            with self.assertRaisesRegex(ValueError, msg):
                m.rhs([dp])
            with self.assertRaisesRegex(ValueError, msg):
                m.fields(np.zeros(m.N), [[5, 0, 0]], 0, [dp])
        for m, r0, r in ((model(curved, 'PEN', 0, 1), 0.998*top, 1),
                         (model(en.flat(P, T[P[T].mean(1)[:, 2] > 0], 1), 'PEC', 0, -1), x, 0)):
            self.assertTrue(np.isfinite(m.rhs([mo.Dipole(r0, p, region=r)])).all())

    def test_input(self):
        """No direction, e along d, a dipole set without points: refused."""
        for d, e in (([0, 0, 0], [1, 0, 0]), ([0, 0, 1], [1, 0, 0.1])):
            with self.assertRaisesRegex(ValueError, 'PlaneWave'):
                mo.PlaneWave(d, e)
        with self.assertRaisesRegex(ValueError, 'r0, p'):
            mo.Dipole(np.zeros((0, 3)), np.zeros((0, 3)))


if __name__ == '__main__':
    unittest.main()
