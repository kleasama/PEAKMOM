"""Layered-sphere series and benchmark: Mie and coated-series limits, interface conditions, free space,
MoM against the series.  ctest layered; exit 77 (skip) without SciPy or mpmath."""
import contextlib
import importlib.util
import io
import itertools
import json
import os
import re
import sys
import tempfile
import unittest
import warnings
from unittest import mock

import numpy as np

try:
    import mpmath  # noqa: F401
    import scipy  # noqa: F401
except ImportError:
    sys.exit(77)

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import layered as la
import mie
import icosphere as ico
import junction as ju
import octants as oc
import once
import report as rp
import series as se
from model import ETA0, Dipole, PlaneWave, Stack

TH = np.radians(np.arange(1.0, 180, 7))
RH = np.stack([np.sin(TH), 0*TH, np.cos(TH)], 1)
THE = np.stack([np.cos(TH), 0*TH, -np.sin(TH)], 1)
U = la.mo.directions(4, 4)[0][::3]
U3 = np.array([[0.8, 0, 0.6], [0, -0.6, 0.8], [0.48, 0.6, 0.64]])
COATED = np.array([[-1.480487478676627e+01-1.260485883365372e+01j, 0, 1.973983304902169e+01+1.680647844487163e+01j],
                   [-1.146647112491202e+01-1.710219321912704e+01j, 1.436649814681753e+00+7.443399735233767e+00j,
                    1.077487361011316e+00+5.582549801425324e+00j],
                   [-1.242924217976541e+01-1.445817491166558e+01j, -3.525400480363110e+00-4.987275647023749e+00j,
                    1.262699458516447e+01+1.551920210283395e+01j]])

FOIL = np.array([[-0.1200726412650377+0.3135149948849725j, 0, 0.1600968550200502-0.4180199931799634j],  # far
                 [0.3309681268041165+0.7364399591780182j, 0, 0],
                 [0.2040304856380933+0.5557060825578648j, -0.2475774010821084-0.1632472606707337j,
                  0.0790809492859066-0.2637352550395858j]])
FOILE = np.array([[-0.018033793903521-0.0288820048056116j, 0, 0.024427176031664+0.0384197364179801j],    # E in the foil
                  [0.0466652091842813-0.0337712824158209j, 0, 0],
                  [0.0210289097134994-0.0232212666805493j, -0.0281158695257858-0.0073711241293143j,
                   0.0108089965536285+0.0242831812038699j]])


def rel(a, b):
    return np.linalg.norm(a - b)/np.linalg.norm(b)


def tang(E):
    return E - U*np.einsum('pc,pc->p', E, U)[:, None]


class Series(unittest.TestCase):
    def test_mie(self):
        for ka, core, med, kw in ((2.0, 'pec', [(1, 1)], {}), (1.5, None, [(1, 1), (2.5 + 0.1j, 1.3)],
                                                                   dict(eps_r=2.5 + 0.1j, mu_r=1.3))):
            s = se.Layered(ka, [1.0], med, core, [PlaneWave([0, 0, 1], [1, 0, 0])])
            ref = mie.far_field(ka, TH, nmax=40, **kw)[0]
            F = np.einsum('pc,pc->p', s.far(RH), THE)
            self.assertLess(np.abs(F - ref).max(), 1e-13*np.abs(ref).max(), core)

    def test_coated_series(self):
        """Lossy coated sphere, z dipole in the film: far field of the independent two-interface series
        (retired coated_series.py, 4 x 4 system per n), directions U3."""
        m = [(1, 1), (3 + 0.2j, 1), (4 + 0.8j, 2 + 0.4j)]
        s = se.Layered(1.0, [1.0, 0.9], m, None, [Dipole([0.95, 0, 0], [0, 0, 1.0])])
        self.assertLess(np.abs(s.far(U3) - COATED).max(), 1e-12*np.abs(COATED).max())

    def test_lossy_layer(self):
        """Foil 20 S/m, t 0.002 (Im kr 71): far field and E inside against literals of an independent solver (exact
        finite sum of h_n, 36 digits).  Shell of Im kt 31 on a PEC core: far field of the solid lossy sphere
        (mie.py) and E = 0 on the core, seen from the outer 10 % of the shell as the solid sphere."""
        pw = PlaneWave([0, 0, 1], [1, 0, 0])
        s = se.Layered(1.3, [1.0, 0.998], [(1, 1), (1 + 20j*ETA0/1.3, 1), (1, 1)], None, [pw])
        self.assertLess(rel(s.far(U3), FOIL), 1e-13)
        self.assertLess(rel(s.fields(0.999*U3)[0], FOILE), 1e-12)
        med = [(1, 1), (2 + 3000j, 1)]
        s, solid = se.Layered(2.0, [1.0, 0.6], med, 'pec', [pw]), se.Layered(2.0, [1.0], med, None, [pw])
        self.assertLess(rel(np.sum(s.far(RH)*THE, 1), mie.far_field(2.0, TH, eps_r=med[1][0])[0]), 1e-12)
        self.assertLess(rel(s.fields(0.95*U)[0], solid.fields(0.95*U)[0]), 1e-12)
        E, Ein = s.fields(0.6*(1 + 1e-9)*U)[0], s.fields(0.61*U)[0]
        self.assertLess(np.abs(tang(E)).max(), 1e-6*np.abs(tang(Ein)).max())

    def test_metal_core(self):
        """Dielectric core of Im kr 660 to 1e4 (|j_n| past the double range): far field against mie.py; E just inside
        against the surface impedance (O(1/|kr|))."""
        for eps in (3 + 5.4e5j, 3 + 1e8j):
            s = se.Layered(1.3, [1.0], [(1, 1), (eps, 1.5)], None, [PlaneWave([0, 0, 1], [1, 0, 0])])
            self.assertLess(rel(np.sum(s.far(RH)*THE, 1), mie.far_field(1.3, TH, eps_r=eps, mu_r=1.5)[0]), 1e-13)
            E, H = s.fields(U*(1 - 1e-12))
            self.assertLess(rel(tang(E), s.eta[1]*np.cross(U, H)), 3/abs(s.k[1]))

    def test_large(self):
        """More than 400 orders (ka 450) against mie.py."""
        s = se.Layered(450.0, [1.0], [(1, 1)], 'pec', [PlaneWave([0, 0, 1], [1, 0, 0])])
        self.assertGreater(s.nmax, 450)
        self.assertLess(rel(np.sum(s.far(RH)*THE, 1), mie.far_field(450.0, TH)[0]), 1e-11)

    def test_lossy_exterior(self):
        """Lossy background: series against mie.py (far field, surface current), E = 0 on the PEC."""
        for eb in (2 + 20j, 2 + 50j, 1 + 400j):
            s = se.Layered(4.5, [1.0], [(eb, 1)], 'pec', [PlaneWave([0, 0, 1], [1, 0, 0])])
            self.assertLess(rel(np.sum(s.far(RH)*THE, 1), mie.far_field(s.k[0], TH)[0]), 1e-11, eb)
            E, H = s.fields(U*(1 + 1e-12))
            self.assertLess(np.abs(tang(E)).max(), 1e-9*np.abs(E).max(), eb)
            self.assertLess(rel(np.cross(U, H), mie.surface_current(s.k[0], U, s.eta[0])), 1e-8, eb)

    def test_reciprocity(self):
        """Far field of a dipole = field of a plane wave at the dipole: in a lossy film, in a metal core (known
        waves past the double range), behind a shield, outside."""
        d = np.array([0.48, 0.6, 0.64])
        e, p = np.array([0.8, 0, -0.6]), np.array([0.3, 1.0, -0.4])
        k0, src = 1.3, PlaneWave(-d, e)
        for med, r in (([(1, 1), (1 + 3000j, 1), (2, 1)], 0.98), ([(1, 1), (1 + 1e6j, 1)], 0.999),
                       ([(1, 1), (1 + 1e4j, 1), (2, 1)], 0.5), ([(1, 1), (3 + 5000j, 2), (4, 1)], 1.4)):
            rad, r0 = [1.0, 0.9][:len(med) - 1], r*np.array([0, 0.6, 0.8])
            w = se.Layered(k0, rad, med, None, [src])
            E, H = (v[0] for v in w.fields(r0))
            if r > 1:                                            # scattered part
                ph = np.exp(-1j*k0*(r0 @ d))
                E, H = E - e*ph, H + np.cross(d, e)/w.eta[0]*ph
            for kind, v in (('e', p @ E), ('m', -p @ H)):
                F = se.Layered(k0, rad, med, None, [Dipole(r0, p, kind)]).far(d)[0] @ e
                ref = 1j*k0*w.eta[0]/(4*np.pi)*v
                self.assertLess(abs(F - ref), 1e-12*abs(ref), (med, kind))

    def test_axis_and_centre(self):
        """Rotated problem = rotated field, 1e-13: points on the axis, 1e-6 off it, at the centre.  A dipole at
        the centre = mean of two at +-1e-4 (O(1e-8))."""
        Q = np.linalg.qr(np.random.default_rng(2).normal(size=(3, 3)))[0]
        Q *= np.sign(np.linalg.det(Q))
        x = np.array([[0, 0, 0.3], [0, 0, -0.9], [1e-6, 0, 0.9], [0, 1e-6, -1.5], [0, 0, 0], [0.3, 0.2, 0.1]])
        med = [(1, 1), (2.5 + 0.1j, 1), (4, 1)]
        a, b = (se.Layered(2.0, [1.0, 0.6], med, None, [
            PlaneWave(R @ [0.6, 0, 0.8], R @ [0.8, 0, -0.6]), Dipole(R @ [0.5, 0.3, 0.6], R @ [1, 2, 0.5], 'e', 0.01)])
            for R in (np.eye(3), Q))
        for f, g in zip(a.fields(x), b.fields(x @ Q.T)):
            self.assertLess((np.linalg.norm(f @ Q.T - g, axis=1)/np.linalg.norm(g, axis=1)).max(), 1e-13)
        self.assertLess(rel(a.far(x[:4]) @ Q.T, b.far(x[:4] @ Q.T)), 1e-13)
        for kind in 'em':
            c, *q = (se.Layered(2.0, [1.0, 0.6], med, None, [Dipole([z, 0, 0], [1, 0, 0.5], kind)])
                     for z in (0, 1e-4, -1e-4))
            self.assertLess(rel(c.far(U), 0.5*(q[0].far(U) + q[1].far(U))), 1e-7)
            self.assertLess(rel(c.fields(0.8*U)[0], 0.5*sum(s.fields(0.8*U)[0] for s in q)), 1e-6)

    def test_not_converged(self):
        """No silent zero or cut series: ValueError when the far field is past the double range (background
        Im kr 707); tail is an upper bound of the error of a cut series.  The
        series share the source object: each one has its own angular tables."""
        pw = PlaneWave([0, 0, 1], [1, 0, 0])
        with self.assertRaisesRegex(ValueError, 'series not converged'):
            se.Layered(1.0, [1.0], [(1 + 1e6j, 1)], 'pec', [pw])
        src = Dipole([0.45, 0, 0.6], [0.2, 1.0, -0.4])
        for core, med, r in ((None, [(1, 1), (2, 1.5), (5, 1)], 0.72), ('pec', [(1, 1), (4 + 0.3j, 1)], 0.9)):
            a = se.Layered(1.3, [1.0, 0.7], med, core, [src])
            for n in (30, 50, 80):
                b = se.Layered(1.3, [1.0, 0.7], med, core, [src], nmax=n)
                b.cap = n
                with warnings.catch_warnings():
                    warnings.simplefilter('ignore')
                    err = rel(b.fields(r*U3)[0], a.fields(r*U3)[0])
                self.assertLess(err, b.tail(r*U3).max(), (core, n))
                self.assertGreater(err, 1e-4*b.tail(r*U3).max(), (core, n))

    def test_interfaces(self):
        """Tangential E, H continuous at each interface; tangential E (PEC) or H (PMC) zero on the core."""
        radii = [1.0, 0.7, 0.4]
        med = [(1, 1), (2.2 + 0.05j, 1), (1.5, 2.0 + 0.1j), (4, 1)]
        src = [PlaneWave([0.3, 0, 0.95], [0.95, 0.2, -0.3]), Dipole([0.85, 0, 0], [0, 0.6, 0.8]),
               Dipole([0, 0.55, 0], [1, 0, 0], 'm', 2.0), Dipole([0, 0, 1.4], [1, 1, 0])]
        for core, m in ((None, med), ('pec', med[:3]), ('pmc', med[:3])):
            s = se.Layered(1.2, radii, m, core, src)
            for i, r in enumerate(radii):
                Eo, Ho = (tang(v) for v in s.fields(U*r*(1 + 1e-7)))
                Ei, Hi = (tang(v) for v in s.fields(U*r*(1 - 1e-7)))
                sc = np.abs(Eo).max() + ETA0*np.abs(Ho).max()
                if core and i == 2:
                    self.assertLess(np.abs(Eo if core == 'pec' else ETA0*Ho).max(), 1e-5*sc, core)
                    self.assertGreater(np.abs(ETA0*Ho if core == 'pec' else Eo).max(), 1e-2*sc, core)
                else:
                    err = np.abs(Eo - Ei).max() + ETA0*np.abs(Ho - Hi).max()
                    self.assertLess(err, 1e-4*sc, (core, i))

    def test_impedance(self):
        """IBC core = good-conductor core to O(1/|k_c a|); a sheet with Z = 0 = PEC core outside; with Z = R
        between equal media: the resistive shell, its far field changes with R."""
        k0, pw, eps = 2.0, PlaneWave([0, 0, 1], [1, 0, 0]), 1 + 1e4j
        zs = se.medium(k0, eps, 1)[1]
        Fc = se.Layered(k0, [1.0], [(1, 1), (eps, 1)], None, [pw]).far(RH)
        Fi = se.Layered(k0, [1.0], [(1, 1)], 'ibc', [pw], zs=zs).far(RH)
        Fp = se.Layered(k0, [1.0], [(1, 1)], 'pec', [pw]).far(RH)
        self.assertLess(np.linalg.norm(Fi - Fc)/np.linalg.norm(Fc), 3e-6)
        self.assertGreater(np.linalg.norm(Fp - Fc)/np.linalg.norm(Fc), 1e-2)
        F0 = se.Layered(k0, [1.0], [(1, 1), (1, 1)], None, [pw], sheets={1: np.zeros((2, 2))}).far(RH)
        np.testing.assert_allclose(F0, Fp, rtol=0, atol=1e-12*np.abs(Fp).max())
        F1, F2 = (se.Layered(k0, [1.0], [(1, 1), (1, 1)], None, [pw], sheets={1: R*np.ones((2, 2))}).far(RH)
                  for R in (1e9, 100))
        self.assertLess(np.abs(F1).max(), 1e-6*np.abs(F2).max())     # transparent sheet

    def test_deembed(self):
        """Stack sheet against the exact shell (R 1, k0 1.3).  sigma 100, t 0.05: sheet on the outer surface
        2.8e-7, at mid radius 4.4e-2.  eps 4, t 0.05 (outer surface): de-embedded by the inner medium
        (Stack.abcd side_b) 0.098, plain 0.70.  LayeredSphere de-embeds its Stack sheets."""
        k0, pw = 1.3, PlaneWave([0, 0, 1], [1, 0, 0])
        e = {}
        for eps in (1 + 100j*ETA0/k0, 4.0):
            st, t = Stack([(eps, 1, 0, 0.05)]), 0.05
            ex = se.Layered(k0, [1.0, 1 - t], [(1, 1), (eps, 1), (1, 1)], None, [pw]).far(RH)
            for key, r, z in (('out', 1.0, st.z(k0, (1, 1))), ('mid', 1 - t/2, st.z(k0)), ('plain', 1.0, st.z(k0))):
                F = se.Layered(k0, [r], [(1, 1)]*2, None, [pw], sheets={1: z}).far(RH)
                e[eps.real > 2, key] = np.linalg.norm(F - ex)/np.linalg.norm(ex)
        self.assertLess(e[False, 'out'], 1e-6)
        self.assertGreater(e[False, 'mid'], 0.03)
        self.assertLess(e[True, 'out'], 0.15)
        self.assertGreater(e[True, 'plain'], 4*e[True, 'out'])
        with self.assertRaises(ValueError):                       # sheet on a PEC core
            la.LayeredSphere(dict(k0=k0, layers=[dict(r=1.0, material='pec', sheet=100)]))
        a = la.LayeredSphere(dict(k0=k0, layers=[
            dict(r=1.0, eps=2.0, sheet=dict(layers=[[4, 1, 0, 0.05]], back=None))]))
        np.testing.assert_allclose(a.sheets[1], Stack([(4, 1, 0, 0.05)]).z(k0, a.media[1]), rtol=1e-12)

    def test_mie_selftest(self):
        """mie.py checks itself: Rayleigh and optics limits, optical theorem, re-radiated surface current."""
        with contextlib.redirect_stdout(io.StringIO()) as out:
            self.assertTrue(mie._selftest())
        self.assertEqual((out.getvalue().count('PASS'), out.getvalue().count('FAIL')), (29, 0))

    def test_tail(self):
        """Orders stop at the double range (order 126 for coated.json: dipole in a film of 0.02).  There the
        images fall as 0.98^n: tail 5e2 in the film, fields() warns; outside and in the core the series is
        converged (tail < 1e-12, no warning).  Default case: converged at every probe."""
        a = la.LayeredSphere(json.load(open(os.path.join(HERE, 'coated.json'))))
        ref, pts = a.reference(), a.probes()
        reg = np.array([a.region(x) for x in pts])
        t = ref.tail(pts)
        self.assertEqual(len(ref.coef), ref.cap)
        self.assertTrue(np.all(t[reg == 1] > 1) and np.all(t[reg != 1] < 1e-12), t)
        with self.assertWarnsRegex(UserWarning, 'not converged at 6 points'):
            ref.fields(pts)
        with warnings.catch_warnings():
            warnings.simplefilter('error')
            ref.fields(pts[reg != 1])
            b = la.LayeredSphere({})
            b.reference().fields(b.probes())

    def test_free_space(self):
        """Equal media: the field of the dipoles alone; no plane-wave scattering."""
        m = [(2.0 + 0.1j, 1.5)]*4
        src = [Dipole([0.85, 0, 0], [0, 0.6, 0.8]), Dipole([0, 0.55, 0], [1, 0, 0], 'm', 2.0)]
        s = se.Layered(1.2, [1.0, 0.7, 0.4], m, None, src)
        x = np.array([[0.2, 0.3, 0.1], [0.0, 0.1, 0.9], [1.5, 0.2, 0.3]])
        E = s.fields(x)[0]
        E0 = sum(d.field(s.k[0], s.eta[0], x)[0] for d in src)
        self.assertLess(np.abs(E - E0).max(), 1e-12*np.abs(E0).max())
        s = se.Layered(1.2, [1.0, 0.7], m[:3], None, [PlaneWave([0, 0, 1], [0, 1, 0])])
        self.assertLess(np.abs(s.far(U)).max(), 1e-13)


class Benchmark(unittest.TestCase):
    def test_default_and_options(self):
        """Default case (flat, level 1: far 9.6e-2, near 0.16; bounds 1.5 times) and a curved p = 2 coated sphere
        with a PMC core.  coated.json, level 1: the film probes have no converged series and are left out; near
        0.11 on the other 12 (with them: 1.0)."""
        lv1 = [dict(x, level=1) for x in la.DEFAULT['layers']]
        r = la.LayeredSphere(dict(layers=lv1)).run()
        self.assertLess(r['far'], 0.15)
        self.assertLess(r['near'], 0.25)
        r = la.LayeredSphere(json.load(open(os.path.join(HERE, 'coated.json')))).run()
        self.assertLess(r['far'], 0.16)
        self.assertLess(r['near'], 0.17)
        spec = dict(geo='curved', p=2, form='MFIE', layers=[dict(r=1.0, eps=2.0, mu=1.2, level=1),
                                                            dict(r=0.5, material='pmc', level=1)],
                    sources=[dict(type='dipole', kind='m', rho=0.75, phi=30, p=[1, 0, 1j])])
        r = la.LayeredSphere(spec).run()
        self.assertLess(r['far'], 5e-3)
        self.assertEqual(la.main(['--levels', '1', '--max', 'far=0.15']), 0)
        self.assertEqual(la.main(['--levels', '1', '--core', 'pmc', '--max', 'far=1e-9']), 1)

    def test_impedance(self):
        """ibc.json (IBC core, Zs) and gibc.json (GIBC sheet, Stack) against the series; level 2 far error
        2.5e-2, 1.6e-2; a Stack core equals its Zs number."""
        for f, tol in (('ibc', 3e-2), ('gibc', 2e-2)):
            spec = json.load(open(os.path.join(HERE, f + '.json')))
            self.assertLess(la.LayeredSphere(spec).run()['far'], tol)
        st = dict(layers=[[2.0, 1.0, 0.5, 0.05]], back='PEC')
        spec = dict(k0=1.3, layers=[dict(r=1.0, material='ibc', z=st, level=1)], sources=[dict(type='plane', theta=0,
                                                                                             phi=0, pol=0)])
        a = la.LayeredSphere(spec)
        b = la.LayeredSphere(dict(spec, layers=[dict(spec['layers'][0], z=str(complex(a.zs)))]))
        self.assertTrue(np.array_equal(a.model().fill(), b.model().fill()))
        self.assertEqual(la.main(['--spec', os.path.join(HERE, 'ibc.json'), '--levels', '1', '--max', 'far=1']), 0)

    @unittest.skipUnless(importlib.util.find_spec('matplotlib'), 'no matplotlib')
    def test_mesh(self):
        with tempfile.TemporaryDirectory() as d:
            png = os.path.join(d, 'm.png')
            self.assertEqual(la.main(['--mesh', png, '--geo', 'curved,flat', '--levels', '1,2', '--p', '2']), 0)
            self.assertGreater(os.path.getsize(png), 10000)

    def test_spec(self):
        """Dipole at (rho, phi, z) and CFIE weight alpha of the spec reach the model."""
        a = la.LayeredSphere(dict(alpha=0.3, sources=[dict(type='dipole', kind='e', rho=0.8, phi=30, z=0.1,
                                                          p=[0, 0, 1])]))
        np.testing.assert_allclose(a.sources[0].r0.ravel(), [0.4*np.sqrt(3), 0.4, 0.1], rtol=0, atol=1e-15)
        self.assertEqual((a.face(1).ie, a.face(1).alpha), ('CFIE', 0.3))

    def test_spec_errors(self):
        with self.assertRaises(ValueError):
            la.LayeredSphere(dict(layers=[dict(r=0.5, eps=2, level=1), dict(r=1.0, eps=3, level=1)]))
        with self.assertRaises(ValueError):
            la.LayeredSphere(dict(sources=[dict(type='dipole', kind='e', rho=0.3, phi=0, p=[0, 0, 1])]))


class Forms(unittest.TestCase):
    """Forms with no other exact gate: unit sphere, k0 1.3, curved p = 2, level 1, against the series."""
    k0 = 1.3
    PW = PlaneWave([0, 0, 1], [1, 0, 0])
    RH = la.mo.directions(4, 4)[0]

    @classmethod
    def setUpClass(cls):
        P, T = la.icosphere(1)
        cls.P, cls.T = P, T
        cls.S = la.en.curved(P, T, 2, lambda m: m/np.linalg.norm(m, axis=1)[:, None])

    def far(self, media, S, face, pw=None):
        m = la.mo.Model(self.k0, media)
        m.add(S, face)
        x = la.en.solve(m.fill(), m.rhs([pw or self.PW]))
        return m, x, m.far(x, self.RH)

    def test_walls(self):
        """PEC and PMC wall (eps 3 behind it), EFIE, MFIE, CFIE: the far field of the PEC or PMC sphere (measured
        1.0e-3 to 1.3e-3); no current on the inner side."""
        for kind, ie in itertools.product(('PEC', 'PMC'), ('EFIE', 'MFIE', 'CFIE')):
            ref = se.Layered(self.k0, [1.0], [(1, 1)], kind.lower(), [self.PW]).far(self.RH)
            m, x, F = self.far([(1, 1), (3, 1)], self.S, la.mo.Face(kind, 0, 1, ie, 0.3))
            self.assertLess(np.linalg.norm(F - ref)/np.linalg.norm(ref), 2e-3, (kind, ie))
            n = m.sets[0].N
            self.assertEqual((m.N, np.abs(x[n:]).max()), (2*n, 0), (kind, ie))

    def test_twoport_wall(self):
        """GIBC two-port wall (lossy shell), MFIE beside EFIE and CFIE, against the sheet series (1.2e-3 to
        1.3e-3)."""
        st = Stack([(1, 1, 100.0, 0.01)])
        ref = se.Layered(self.k0, [1.0], [(1, 1), (1, 1)], None, [self.PW],
                         sheets={1: st.z(self.k0, (1, 1))}).far(self.RH)
        for ie in ('EFIE', 'MFIE', 'CFIE'):
            F = self.far([(1, 1), (1, 1)], self.S, la.mo.Face('GIBC', 0, 1, ie, 0.3, law=st))[2]
            self.assertLess(np.linalg.norm(F - ref)/np.linalg.norm(ref), 2e-3, ie)

    def test_pmc_sheet(self):
        """Open PMC sheet = the dual of the PEC sheet: wave (d, e) on PMC, (d, d x e) on PEC; r x F_PMC = F_PEC
        (rounding), flat p = 1 and curved p = 2.  The sheet scatters (not zero)."""
        cap = self.P[self.T].mean(1)[:, 2] > 0
        d = np.array([0.3, 0.2, 0.93])/np.linalg.norm([0.3, 0.2, 0.93])
        e = np.cross(d, [0, 1, 0])/np.linalg.norm(np.cross(d, [0, 1, 0]))
        for S in (la.en.flat(self.P, self.T[cap], 1),
                  la.en.curved(self.P, self.T[cap], 2, lambda m: m/np.linalg.norm(m, axis=1)[:, None])):
            F = {kind: self.far([(1, 1)], S, la.mo.Face(kind, 0, 0), PlaneWave(d, pol))[2]
                 for kind, pol in (('PMC', e), ('PEC', np.cross(d, e)))}
            dual = np.cross(self.RH, F['PMC'])
            self.assertLess(np.linalg.norm(dual - F['PEC']), 1e-12*np.linalg.norm(F['PEC']))
            self.assertGreater(np.linalg.norm(F['PEC']), 0.1)


@unittest.skipUnless(importlib.util.find_spec('matplotlib'), 'no matplotlib')
class Report(unittest.TestCase):
    """--report of the sphere scripts: figures, and the numbers of --json in the LaTeX source."""

    def source(self, main, args, figures):
        """(LaTeX source, runs of the JSON result)."""
        with tempfile.TemporaryDirectory() as d, contextlib.redirect_stdout(io.StringIO()):
            js = os.path.join(d, 'r.json')
            main([*args, '--report', os.path.join(d, 'r'), '--json', js])
            with open(os.path.join(d, 'r_tex', 'report.tex')) as f, open(js) as g:
                s, runs = f.read(), json.load(g)['runs']
        self.assertEqual(s.count('includegraphics'), figures)
        return s, runs

    def test_layered(self):
        s, runs = self.source(la.main, ['--levels', '0', '--geo', 'flat,curved'], 5)
        self.assertEqual([r['geo'] for r in runs], ['flat', 'curved'])
        for r in runs:
            far = rp.tex(f"{r['far']:.2e}")
            self.assertIn(f"{r['geo']} & 1 & pec & CFIE & {r['N']} & {far} &", s)

    def test_one_series(self):
        """The runs of one command share one series; each error equals that of a run with its own series."""
        args, own = ['--levels', '0,1', '--form', 'EFIE,CFIE'], []
        for lv in (0, 1):
            for form in ('EFIE', 'CFIE'):
                layers = [dict(a, level=lv) for a in la.DEFAULT['layers']]
                r = la.LayeredSphere(dict(la.DEFAULT, layers=layers, form=form)).run()
                own.append([f"{r['far']:.2e}", f"{r['near']:.2e}"])
        shared = mock.patch.object(se, 'Layered', wraps=se.Layered)
        with contextlib.redirect_stdout(io.StringIO()) as out, shared as series:
            la.main(args)
        self.assertEqual(series.call_count, 1)
        self.assertEqual([s.split(' | ')[5:7] for s in out.getvalue().splitlines() if 'pec' in s], own)

    def test_unconverged(self):
        """Dipole in a thin layer: grid points without a converged series are nan, not plotted as exact."""
        import layered_plots as lp
        ls = la.LayeredSphere(dict(la.DEFAULT, geo='curved', layers=[dict(r=1.0, eps=2.5, level=1),
                                                                  dict(r=0.94, material='pec', level=1)],
                                   sources=[dict(type='dipole', kind='e', rho=0.97, phi=0, p=[0, 0, 1])]))
        m, x, _ = ls.solve()
        self.assertEqual(m.region([[0.97, 0, 0]])[0], 1)
        v = lp.views(ls, m, x, 21)
        r = np.hypot(*np.meshgrid(v['u'], v['v']))
        lost = np.isnan(v['Er'])
        self.assertTrue(lost.any() and not lost.all())
        self.assertLess(np.abs(r[lost] - 0.97).max(), 0.4)
        self.assertTrue(np.isfinite(v['near_err']))

    def test_icosphere_report(self):
        """Mesh and current, RCS, run times; phase in the caption."""
        s, (r,) = self.source(ico.main, ['--level', '1', '--p', '2', '--phase', '90'], 3)
        self.assertIn(r'(L1 p2 L\textbar{}nK); $\omega t = 90^\circ$', s)
        self.assertIn(rp.tex(f"{r['far']:.2e}"), s)

    def test_octants(self):
        """Equal media: Mie error; two media: no reference."""
        s, (r,) = self.source(oc.main, ['--level', '1'], 3)
        self.assertIn(r'\key{%s}{far error against Mie}' % rp.tex(f"{r['far']:.1e}"), s)
        s = self.source(oc.main, ['--level', '1', '--eps', *'22222223'], 3)[0]
        self.assertIn(r'\key{{-}}{far error against Mie}', s)

    def test_junction(self):
        s, (r,) = self.source(ju.main, ['--level', '1', '--uncut'], 3)
        self.assertIn(r'\key{%s}{far error}' % rp.tex(f"{r['far']:.1e}"), s)

    def test_icosphere(self):
        s, runs = self.source(ico.main, ['--level', '1', '--form', 'L,L|nK'], 3)
        self.assertIn('solve [Gflop/s]', s)
        gm = self.source(ico.main, ['--level', '0', '--solver', 'gmres'], 3)[0]
        self.assertRegex(gm, r'L0 p1 L.*nK, \d+ iterations & 30 .* & \{-\}\\\\')           # no LU rate
        self.assertEqual([r['form'] for r in runs], ['L', 'L|nK'])
        for r in runs:
            self.assertIn(f"L1 p1 {rp.tex(r['form'])} & {r['N']} &", s)


class Junction(unittest.TestCase):
    """Coated sphere (core rc 0.6, shell eps 2.5, k0 2) with the shell cut at z = 0 (junction.py): core halves
    PEC or IBC (Zs 30 - 30i) at the inner circle, 3-region edge at the outer circle; the series is exact.
    Gates: far error against the series; cut against uncut (same sphere meshes, so the junction term alone);
    reciprocity (EFIE rows); PS and CPS at the non-plain edges give the PMCHWT far field."""
    _w = la.mo.directions()[1]

    @classmethod
    def setUpClass(cls):
        once.share(cls, ju)

    def rel(self, a, b):
        return se.far_error(a, b, self._w)

    def check(self, kw, nj, far, cut, rec):
        r, r0 = ju.run(**kw), ju.run(cut=False, **kw)
        self.assertEqual(r['junction'], nj, kw)
        self.assertLess(r['far'], far, kw)
        self.assertLess(self.rel(r['F'], r0['F']), cut, kw)
        if rec:
            self.assertLess(r['rec'], rec, kw)
        return r

    def test_flat(self):
        """Flat p = 1, level 2 (16 edges per circle).  Measured far / cut-uncut: PEC EFIE 9.8e-2 / 2.4e-3 (level 3:
        2.6e-2 / 2.7e-4), MFIE 0.11 / 1.6e-2, CFIE 0.10 / 9.7e-3, IBC EFIE 0.12 / 4.2e-3 (level 3: 3.1e-2 /
        7.6e-4); uncut 0.10 to 0.12.  Junction unknowns: 1 J + 1 M outer, 1 J (PEC) or 1 J + 1 M (IBC) inner."""
        for ie, far, cut in (('EFIE', 0.12, 3.5e-3), ('MFIE', 0.13, 2.4e-2), ('CFIE', 0.13, 1.5e-2)):
            r = self.check(dict(core_ie=ie), 48, far, cut, 1e-9 if ie == 'EFIE' else 0)
            if ie == 'EFIE':
                for ps in ('PS', 'CPS'):
                    self.assertLess(self.rel(ju.run(ie=ps)['F'], r['F']), 1e-12, ps)
        r = self.check(dict(core='ibc'), 64, 0.14, 6.5e-3, 3.6e-3)
        self.assertLess(self.rel(ju.run(core='ibc', ie='PS')['F'], r['F']), 1e-12)

    def test_curved(self):
        """Curved p = 2, level 1.  Measured far / cut-uncut / reciprocity: PEC EFIE 2.0e-2 / 6.4e-4 / 8e-13, IBC
        EFIE 2.2e-2 / 1.2e-3 / 1.0e-3 (level 2: 1.4e-3 / 3.4e-5 and 1.5e-3 / 1.7e-4)."""
        self.check(dict(p=2, curved=True, level=1), 48, 2.5e-2, 1e-3, 1e-10)
        self.check(dict(p=2, curved=True, level=1, core='ibc'), 64, 3e-2, 1.6e-3, 1.5e-3)

    def test_annulus(self):
        """Each level halves the cut mesh in radius and in angle (one radial cell at levels 1 and 2 gave a
        junction term 5 times too large at curved p = 2, level 2)."""
        for level in (1, 2, 3):
            P, T = ju.annulus(level, 0.6)
            r = np.unique(np.round(np.linalg.norm(P, axis=1), 12))
            self.assertEqual((len(r) - 1, len(P)), (2**(level - 1), 4*2**level*len(r)))
            a = np.cross(P[T[:, 1]] - P[T[:, 0]], P[T[:, 2]] - P[T[:, 0]])[:, 2]/2
            n = 4*2**level
            self.assertGreater(a.min(), 0)
            self.assertAlmostEqual(a.sum(), n/2*np.sin(2*np.pi/n)*(1 - 0.36), 12)

    def test_one_region(self):
        """Flat p = 1, level 2: one-region rows at the non-plain edges (junction_plots.OneRegion) differ from the
        PMCHWT rows of the code and leave a larger junction term (PS 8.9e-3, CPS 1.1e-2; PMCHWT 2.4e-3)."""
        import junction_plots as jp
        for ie in ('PS', 'CPS'):
            r, u = jp.solve(jp.CASES[2], ie, level=2), jp.solve('uncut', ie, level=2)
            self.assertLess(5e-3, self.rel(r['F'], u['F']), ie)
            self.assertLess(self.rel(r['F'], u['F']), 1.5e-2, ie)

    @unittest.skipUnless(importlib.util.find_spec('matplotlib'), 'needs matplotlib')
    def test_plots(self):
        import junction_plots as jp
        with tempfile.TemporaryDirectory() as d, contextlib.redirect_stdout(io.StringIO()):
            pdf = os.path.join(d, 'report', 'r')                     # --report: every figure and the 24 runs
            with mock.patch.object(ju, 'run', wraps=ju.run) as run:
                self.assertEqual(jp.main([d, '--fast', '--report', pdf]), 0)
            self.assertEqual(run.call_count, 18)                     # 3 meshes; the cut system once, not 3 times
            with open(os.path.join(pdf + '_tex', 'report.tex')) as f:
                s = f.read()
            self.assertEqual(s.count('includegraphics'), 7)
            self.assertEqual(len(re.findall(r'^(?:un)?cut.* & (?:flat|curved) & ', s, re.M)), 24)
            self.assertEqual(sorted(os.listdir(d)), ['convergence.png', 'mesh.png', 'near.png', 'rcs.png',
                                                     'report', 'sweep.png', 'table.json'])
            with open(os.path.join(d, 'table.json')) as f:
                rows = json.load(f)
        # sweep: uncut PS and CPS are other systems than PMCHWT (on the cut: one system, test_flat)
        far = {(q['case'], q['ie']): q['far'] for q in rows if q.get('k0') == 2.7}
        self.assertEqual(len(far), 8)
        for ie in ('PS', 'CPS'):
            self.assertGreater(abs(far['uncut', ie]/far['uncut', 'PMCHWT'] - 1), 1e-5)

    def test_cli(self):
        with contextlib.redirect_stdout(io.StringIO()) as out:
            self.assertEqual(ju.main(['--level', '1', '--max', 'far=0.4']), 0)
            self.assertEqual(ju.main(['--level', '1', '--max', 'far=0.1']), 1)
        self.assertIn('| 176 | 24 | 0.306 |', out.getvalue())


if __name__ == '__main__':
    unittest.main()
