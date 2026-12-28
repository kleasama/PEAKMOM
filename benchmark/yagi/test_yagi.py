"""Yagi-Uda from STL: thin-wire reference, loads against Model.network, radome power balance, CLI.  ctest yagi."""
import importlib.util
import json
import os
import sys
import tempfile
import unittest
from unittest import mock

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
try:
    import gmsh  # noqa: F401
    import scipy  # noqa: F401
except (ImportError, OSError):               # pragma: no cover
    print('yagi: needs gmsh and SciPy, skipped')
    sys.exit(77)
import wire as wi
import yagi as ya
import once  # after yagi: it adds mom_core to the path


class Wire(unittest.TestCase):
    def test_matrix(self):
        """Z symmetric (1e-13); static part on the same wire equals brute-force quadrature (2e-4)."""
        W = wi.Wires([0.5, 0.47], [0.0, 0.2], 0.0025, 10)
        Z = W.z()
        self.assertLess(np.abs(Z - Z.T).max(), 1e-13*np.abs(Z).max())
        with mock.patch.object(wi, 'CHUNK', 7):
            self.assertLess(np.abs(W.z() - Z).max(), 1e-14*np.abs(Z).max())
        z = np.linspace(-0.25, 0.25, 8001)
        zm, dz = (z[1:] + z[:-1])/2, z[1] - z[0]

        def tri(n):
            z0, z1 = W.z0[2*n], W.z1[2*n]
            z2 = W.z1[2*n + 1]
            f = np.interp(zm, [z0, z1, z2], [0, 1, 0], 0, 0)
            d = np.where((zm > z0) & (zm < z1), 1/(z1 - z0), np.where((zm > z1) & (zm < z2), -1/(z2 - z1), 0))
            return f, d
        for m, n in ((4, 4), (4, 5), (4, 7)):
            (fm, dm), (fn, dn) = tri(m), tri(n)
            i, j = np.flatnonzero(fm), np.flatnonzero(fn)                  # the supports: zero outside
            R = np.sqrt((zm[i, None] - zm[None, j])**2 + W.a**2)
            G = np.exp(2j*np.pi*R)/(4*np.pi*R)
            ff = np.outer(fm[i], fn[j]) - np.outer(dm[i], dn[j])/(2*np.pi)**2
            ref = -2j*np.pi*wi.ETA0*(ff*G).sum()*dz*dz
            self.assertLess(abs(Z[m, n]/ref - 1), 2e-4, (m, n))

    def test_dipole(self):
        """Half-wave dipole, a = 1e-3: Z_in 86 - 46j (induced EMF, thin limit: 73 - 42.5j)."""
        Y = wi.Wires([0.5], [0.0], 1e-3, 100).solve([0])[0]
        self.assertLess(abs(1/Y[0, 0] - (86.6 - 46.8j)), 0.5)

    def test_gain(self):
        """Lossless wires: mean gain over the sphere 1 (1e-3); end gain equals reference(); currents 0 at ends,
        I(0) on the driven wire = 1/Z_in."""
        w = ya.reference()
        W, I = w['wires'], w['I']
        (c, wt), ph = np.polynomial.legendre.leggauss(24), np.arange(48)*np.pi/24
        C, P = np.meshgrid(c, ph, indexing='ij')
        q = np.sqrt(1 - C**2)
        g = W.gain(I, np.stack([q*np.cos(P), q*np.sin(P), C], -1).reshape(-1, 3), w['pin']).reshape(C.shape)
        self.assertLess(abs(wt @ g.mean(1)/2 - 1), 1e-3)
        self.assertAlmostEqual(10*np.log10(W.gain(I, [1, 0, 0], w['pin'])[0]), w['g_end'], 12)
        c = W.current(I)
        self.assertEqual(max(abs(v[[0, -1]]).max() for _, v in c), 0)
        z, v = c[1]
        self.assertLess(abs(v[np.argmin(abs(z))]*w['zin'] - 1), 1e-12)


class Yagi(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        once.share(cls, ya)
        cls.r = ya.run(160)

    def test_checks(self):
        """Six gates of yagi.checks (thin-wire reference); lossless power balance (1e-10);
        S11 in dB: 1 - |S11|^2 = 4 z0 R/|Z_in + z0|^2."""
        r, rows = self.r, ya.checks(self.r)
        self.assertEqual(len(rows), 6)
        for name, v, lim in rows:
            self.assertLess(v, lim, name)
        self.assertLess(abs(r['power'] - 1), 1e-10)
        self.assertAlmostEqual(1 - 10**(r['s11']/10), 200*r['zin'].real/abs(r['zin'] + 50)**2, 12)
        self.assertGreater(r['fb'], 10)                                    # a working reflector

    def test_load(self):
        """Reflector load: Z_in equals Model.network with the load (1e-12); P_in = P_rad + P_load (1e-10)."""
        zl = 10 - 20j
        q = ya.run(160, load=zl, ref=False)
        m = q['model']
        Yl = m.network(q['case'].model()[1], loads=[None, zl])
        self.assertLess(abs(1/Yl[0, 0]/q['zin'] - 1), 1e-12)
        self.assertLess(abs(q['power'] - 1), 1e-10)
        self.assertGreater(abs(q['zin'] - self.r['zin']), 1)

    def test_radome(self):
        """Radome eps 3, 5 per wall wavelength: power balance 1e-4 (3e-5), reciprocity 1e-10, strips in region 2;
        strip current at the gap = 1/Z_in (1e-6)."""
        import plots
        q = ya.run(80, radome=3, nr=5, ref=False)
        self.assertLess(abs(q['power'] - 1), 1e-4)
        self.assertLess(q['recip'], 1e-10)
        self.assertEqual({F['plus'] for F in q['case'].faces if F['type'] == 'PEC'}, {2})
        z, v = plots.strip_current(q, nz=21)[1]
        self.assertLess(abs(v[np.argmin(abs(z))]*q['zin'] - 1), 1e-6)

    def test_strip_current(self):
        """Current through the cut at the gap = port current 1/Z_in (1e-6); end cuts small."""
        import plots
        c = plots.strip_current(self.r, nz=21)
        z, v = c[1]
        self.assertLess(abs(v[np.argmin(abs(z))]*self.r['zin'] - 1), 1e-6)
        self.assertLess(max(abs(v[[0, -1]]).max()/abs(v).max() for _, v in c), 0.3)

    def test_port_data(self):
        """gain False: the same port data, no far field.  case leaves no folder behind."""
        with tempfile.TemporaryDirectory() as d, mock.patch.object(tempfile, 'tempdir', d):
            run = ya.run.__wrapped__                                       # not the shared run
            a, b = run(40), run(40, ref=False, gain=False)
            self.assertEqual(os.listdir(d), [])
        self.assertEqual((a['zin'], a['recip']), (b['zin'], b['recip']))
        self.assertEqual(set(a) - set(b), {'phi', 'gain', 'g_end', 'fb', 'power', 'wire'})

    @unittest.skipUnless(importlib.util.find_spec('matplotlib'), 'needs matplotlib')
    def test_zin_sweep(self):
        """fig_zin: no second run of a mesh and frequency that it has, no far field."""
        import plots
        with mock.patch.object(ya, 'run', return_value=dict(self.r, n=40)) as run:
            plots.fig_zin((40, 160), (0.95, 1.0), self.r)
        self.assertEqual([(c.args[0], round(c.kwargs['k']/ya.K, 12), c.kwargs['gain']) for c in run.call_args_list],
                         [(40, 1.0, False), (160, 0.95, False)])

    @unittest.skipUnless(importlib.util.find_spec('matplotlib'), 'needs matplotlib')
    def test_plots(self):
        import plots
        names = {'mesh', 'gain', 'current', 'zin', 'near'}
        with tempfile.TemporaryDirectory() as d:
            self.assertEqual(plots.main([d, '--fast']), 0)
            self.assertEqual({f[:-4] for f in os.listdir(d)}, names)

    @unittest.skipUnless(importlib.util.find_spec('matplotlib'), 'needs matplotlib')
    def test_report(self):
        """--report: values, checks and all figures in the LaTeX source, also with a radome (3D view)."""
        with tempfile.TemporaryDirectory() as d, mock.patch.object(ya, 'NEAR', 21):
            for name, args in (('a', ['--n', '80,160']), ('b', ['--n', '40', '--radome', '1.5'])):
                self.assertEqual(ya.main([*args, '--report', os.path.join(d, name)]), 0)
                with open(os.path.join(d, name + '_tex', 'report.tex')) as f:
                    s = f.read()
                self.assertEqual(s.count('includegraphics'), 6)
                self.assertEqual(s.count('& pass'), 6 if name == 'a' else 2)
            self.assertIn('radome eps 1.5', s)

    def test_cli(self):
        """--check: exit 0 at n 160, 1 when one of the runs is above its limit; --json holds Z_in of
        each --n; --png writes the figure."""
        with tempfile.TemporaryDirectory() as d:
            f, png = os.path.join(d, 'y.json'), os.path.join(d, 'y.png')
            args = ['--n', '160', '--check', '--json', f]
            if importlib.util.find_spec('matplotlib'):
                args += ['--png', png]
            self.assertEqual(ya.main(args), 0)
            with open(f) as h:
                q, = json.load(h)['runs']
            self.assertLess(abs(complex(*q['zin']) - self.r['zin']), 1e-9)
            if '--png' in args:
                self.assertGreater(os.path.getsize(png), 10000)
            keep = ya.checks
            try:
                ya.checks = lambda r: [('P_rad/P_in - 1', float(r['n'] == 40), 0.5)]
                self.assertEqual(ya.main(['--n', '40,60', '--check']), 1)
            finally:
                ya.checks = keep


if __name__ == '__main__':
    unittest.main()
