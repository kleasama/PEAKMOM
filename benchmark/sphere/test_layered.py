"""Layered-sphere series and benchmark: Mie and coated-series limits, interface conditions, free space,
MoM against the series.  ctest layered; exit 77 (skip) without SciPy or mpmath."""
import json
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
sys.path.insert(0, HERE)
import layered as la                  # noqa: E402
import mie                            # noqa: E402
import series as se                   # noqa: E402
from model import Dipole, PlaneWave, Stack   # noqa: E402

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


def tang(E):
    return E - U*np.einsum('pc,pc->p', E, U)[:, None]


class Series(unittest.TestCase):
    def test_mie(self):
        for ka, core, med, kw in ((2.0, 'pec', [(1, 1)], {}), (1.5, None, [(1, 1), (2.5 + 0.1j, 1.3)],
                                                                   dict(eps_r=2.5 + 0.1j, mu_r=1.3))):
            s = se.Layered(ka, [1.0], med, core, [PlaneWave([0, 0, 1], [1, 0, 0])])
            ref = mie.far_field(ka, TH, nmax=40, **kw)[0]
            F = np.einsum('pc,pc->p', s.far(RH), THE)
            self.assertLess(np.abs(F - ref).max(), 1e-11*np.abs(ref).max(), core)

    def test_coated_series(self):
        """Lossy coated sphere, z dipole in the film: far field of the independent two-interface series
        (retired coated_series.py, 4 x 4 system per n), directions U3."""
        m = [(1, 1), (3 + 0.2j, 1), (4 + 0.8j, 2 + 0.4j)]
        s = se.Layered(1.0, [1.0, 0.9], m, None, [Dipole([0.95, 0, 0], [0, 0, 1.0])])
        self.assertLess(np.abs(s.far(U3) - COATED).max(), 1e-12*np.abs(COATED).max())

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
                sc = np.abs(Eo).max() + mo_eta()*np.abs(Ho).max()
                if core and i == 2:
                    self.assertLess(np.abs(Eo if core == 'pec' else mo_eta()*Ho).max(), 1e-5*sc, core)
                    self.assertGreater(np.abs(mo_eta()*Ho if core == 'pec' else Eo).max(), 1e-2*sc, core)
                else:
                    err = np.abs(Eo - Ei).max() + mo_eta()*np.abs(Ho - Hi).max()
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
        np.testing.assert_allclose(F0, Fp, atol=1e-12*np.abs(Fp).max())
        F1, F2 = (se.Layered(k0, [1.0], [(1, 1), (1, 1)], None, [pw], sheets={1: R*np.ones((2, 2))}).far(RH)
                  for R in (1e9, 100))
        self.assertLess(np.abs(F1).max(), 1e-6*np.abs(F2).max())     # transparent sheet

    def test_deembed(self):
        """Stack sheet against the exact shell (R 1, k0 1.3).  sigma 100, t 0.05: sheet on the outer surface
        2.0e-4, at mid radius 4.4e-2.  eps 4, t 0.05 (outer surface): de-embedded by the inner medium
        (Stack.abcd side_b) 0.098, plain 0.70.  LayeredSphere de-embeds its Stack sheets."""
        k0, pw = 1.3, PlaneWave([0, 0, 1], [1, 0, 0])
        e = {}
        for eps in (1 + 100j*se.ETA0/k0, 4.0):
            st, t = Stack([(eps, 1, 0, 0.05)]), 0.05
            ex = se.Layered(k0, [1.0, 1 - t], [(1, 1), (eps, 1), (1, 1)], None, [pw]).far(RH)
            for key, r, z in (('out', 1.0, st.z(k0, (1, 1))), ('mid', 1 - t/2, st.z(k0)), ('plain', 1.0, st.z(k0))):
                F = se.Layered(k0, [r], [(1, 1)]*2, None, [pw], sheets={1: z}).far(RH)
                e[eps.real > 2, key] = np.linalg.norm(F - ex)/np.linalg.norm(ex)
        self.assertLess(e[False, 'out'], 3e-4)
        self.assertGreater(e[False, 'mid'], 100*e[False, 'out'])
        self.assertLess(e[True, 'out'], 0.15)
        self.assertGreater(e[True, 'plain'], 4*e[True, 'out'])
        with self.assertRaises(AssertionError):                       # sheet on a PEC core
            la.LayeredSphere(dict(k0=k0, layers=[dict(r=1.0, material='pec', sheet=100)]))
        a = la.LayeredSphere(dict(k0=k0, layers=[dict(r=1.0, eps=2.0, sheet=dict(layers=[[4, 1, 0, 0.05]], back=None))]))
        np.testing.assert_allclose(a.sheets[1], Stack([(4, 1, 0, 0.05)]).z(k0, a.media[1]), rtol=1e-12)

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


def mo_eta():
    return 376.730313668


class Benchmark(unittest.TestCase):
    def test_default_and_options(self):
        """Default case (flat, level 1) and a curved p = 2 coated sphere with a PMC core."""
        lv1 = [dict(x, level=1) for x in la.DEFAULT['layers']]
        r = la.LayeredSphere(dict(layers=lv1)).run()
        self.assertLess(r['far'], 0.1)
        self.assertLess(r['near'], 0.3)
        spec = dict(geo='curved', p=2, form='MFIE', layers=[dict(r=1.0, eps=2.0, mu=1.2, level=1),
                                                            dict(r=0.5, material='pmc', level=1)],
                    sources=[dict(type='dipole', kind='m', rho=0.75, phi=30, p=[1, 0, 1j])])
        r = la.LayeredSphere(spec).run()
        self.assertLess(r['far'], 5e-3)
        self.assertEqual(la.main(['--levels', '1', '--json', '--max-far', '1']), 0)
        self.assertEqual(la.main(['--levels', '1', '--json', '--core', 'pmc', '--max-far', '1e-9']), 1)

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
        self.assertEqual(la.main(['--spec', os.path.join(HERE, 'ibc.json'), '--levels', '1', '--max-far', '1']), 0)

    @unittest.skipUnless(__import__('importlib').util.find_spec('matplotlib'), 'no matplotlib')
    def test_mesh(self):
        import tempfile
        with tempfile.TemporaryDirectory() as d:
            png = os.path.join(d, 'm.png')
            self.assertEqual(la.main(['--mesh', png, '--geo', 'curved,flat', '--levels', '1,2', '--p', '2']), 0)
            self.assertGreater(os.path.getsize(png), 10000)

    def test_spec_errors(self):
        with self.assertRaises(AssertionError):
            la.LayeredSphere(dict(layers=[dict(r=0.5, eps=2, level=1), dict(r=1.0, eps=3, level=1)]))
        with self.assertRaises(AssertionError):
            la.LayeredSphere(dict(sources=[dict(type='dipole', kind='e', rho=0.3, phi=0, p=[0, 0, 1])]))


if __name__ == '__main__':
    unittest.main()
