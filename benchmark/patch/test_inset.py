"""Inset-fed patch: reference mesh counts, equal media against the PEC sheet with a delta gap, gap line current
near against far field, frozen Y_in and power split, CLI.  ctest patch."""
import contextlib
import io
import json
import os
import sys
import tempfile
import unittest
from unittest import mock

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import inset as ip
import once

en, mo = ip.en, ip.mo
FROZEN = (9.631010377370536 - 15.269910260339019j, 0.5903165713543014, 0.23480208142998785)  # cells 2 mm, k 0.195


class Patch(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        once.share(cls, ip)

    def test_mesh(self):
        """Reference meshes: 2136 and 7728 edges, closed, outward normals; the cut has 2 and 4 edges."""
        for cell, ned, ncut in ((1.0, 2136, 2), (0.5, 7728, 4)):
            P, T, cu = ip.mesh(*ip.grid(cell))
            S = en.flat(P, T, 1)
            self.assertEqual((S.N, 2*S.N), (ned, 3*len(T)))
            self.assertTrue(np.all(np.einsum('ij,ij->i', S.n, P[T].mean(1) - np.array([9, 8, 0.6])) > 0))
        m, g, S, cu = ip.build(1.0)
        m.build()
        m._bind(g)
        self.assertEqual([len(i) for i, _, _ in g.cut.values()], [2, 2])   # J1, J2
        self.assertEqual(([s.N for s in m.sets], m.N), ([821, 821, 1181, 1181], 4138))   # rim: 134 junctions
        np.testing.assert_allclose(g.Mt, np.tile([0, -1, 0], (24, 1)))   # -V n x nu, n = -x, nu = z
        with self.assertRaises(ValueError):
            m._bind(mo.Gap((0, 7, 0.3), (0, 9, 0.3), (0, 0, 1)))

    def test_equal_media(self):
        """eps_r 1: J1 + J2 equals the PEC sheet (metal triangles alone) with a Feed (a on the nu side of the Gap):
        same port current; the two sides do not couple; the mean currents feel the gap only through the line
        current."""
        m, g, S, cu = ip.build(1.5, eps=1.0)                          # 2 cut edges
        Z = m.fill()
        x = np.linalg.solve(Z, m.rhs([g]))
        Jb, Mb, J1, J2 = m.sets
        self.assertFalse(Z[J1.off:J1.off + J1.N, J2.off:J2.off + J2.N].any())
        sh = mo.Model(m.k0, [(1, 1)])
        Ss = en.flat(S.P, S.T[cu], 1)
        sh.add(Ss, mo.Face('PEC', 0, 0))
        on = np.isclose(Ss.P[:, 0], 0) & np.isclose(Ss.P[:, 2], 0.6)
        cen = Ss.V.mean(1)
        fd = mo.Feed(on, cen[:, 2] > 0.6, cen[:, 2] < 0.6)                # a on the nu side: the same port
        xs = np.linalg.solve(sh.fill(), sh.rhs([fd]))
        x1, x2 = x[J1.off:J1.off + J1.N], x[J2.off:J2.off + J2.N]
        self.assertEqual(np.count_nonzero(sh.port(fd)[1]), 2)
        self.assertLess(abs(m.current(x, g)/sh.current(xs, fd) - 1), 1e-10)
        self.assertLess(np.linalg.norm(x1 + x2 - xs)/np.linalg.norm(xs), 1e-10)
        self.assertGreater(np.abs(x[:J1.off]).max(), 0.1*np.abs(xs).max())

    def test_gap_field(self):
        """Gap line current alone: its near field at a large distance tends to its far field (H too: the end
        charges keep it transverse)."""
        m, g, S, cu = ip.build(2.0, eps=2.2)
        m.build()
        x = np.zeros(m.N)
        rh = np.array([[0.6, 0.0, 0.8], [-0.48, 0.6, 0.64], [0, -1, 0]])
        for r in (0, 1):
            F = m.far(x, rh, r, sources=[g])
            R = 1e6
            E, H = m.fields(x, R*rh, r, [g])
            ph = np.exp(1j*m.k[r]*R)/R
            self.assertLess(np.abs(E/ph - F).max(), 1e-4*np.abs(F).max(), r)
            Hf = np.cross(rh, F)/m.eta[r]
            self.assertLess(np.abs(H/ph - Hf).max(), 1e-4*np.abs(Hf).max(), r)
        self.assertLess(np.abs(m.far(x, rh, 0)).max(), 1e-300)

    def test_frozen(self):
        """Cells of 2 mm at 9.30 GHz through the CLI: Y_in, radiated and substrate power."""
        with tempfile.TemporaryDirectory() as d:
            f = os.path.join(d, 'r.json')
            try:
                import matplotlib  # noqa: F401
                png = ['--png', os.path.join(d, 'r.png')]
            except ImportError:
                png = []
            ip.main(['--cell', '2', '--json', f] + png)
            with open(f) as h:
                r = json.load(h)['runs'][0]
            if png:
                self.assertGreater(os.path.getsize(png[1]), 10000)
        self.assertEqual((r['triangles'], r['N']), (556, 1586))
        self.assertLess(abs(complex(*r['yin'])/FROZEN[0] - 1), 1e-8)
        np.testing.assert_allclose([r['rad'], r['sub']], FROZEN[1:], rtol=1e-8)

    def test_reference_gate(self):
        """--max yin_err: exit 1 when Y_in is off the reference of its cell size (here a reference 5 % off Y_in),
        and when no run has a reference; the reference holds for PEC and 35 um copper."""
        shared, args = ip.run, ['--cell', '2', '--no-power', '--max']
        run = mock.patch.object(ip, 'run', lambda *a, **kw: [ip.judged(r) for r in shared(*a, **kw)])
        with contextlib.redirect_stdout(io.StringIO()), run, mock.patch.dict(ip.REF, {2.0: 1.05*FROZEN[0]}):
            self.assertEqual([ip.main(args + [f'yin_err={x}']) for x in (0.06, 0.03)], [0, 1])
            del ip.REF[2.0]
            self.assertEqual(ip.main(args + ['yin_err=0.06']), 1)
        r = dict(p=1, ie='PMCHWT', eps=ip.EPS)
        self.assertEqual([ip.comparable(dict(r, copper=c)) for c in (0.0, 0.035, 0.07)], [True, True, False])

    def test_copper(self):
        """Copper 35 um (GIBC, c 2e-4: shielding form, Eq. ifimp) moves Y_in from PEC by 0.1-0.5 % (cells 2 mm) and
        equals bare copper (IBC) to 1e-12."""
        Y = []
        for copper, face in ((0.035, None), (0, None), (0, mo.Face('GIBC', 0, 1, law=mo.Stack(back=(ip.SIGMA, 1))))):
            if not copper and not face:
                Y.append(ip.run(2.0, power=False)[0]['yin']/1e3)               # PEC: the shared run, 1 V
                continue
            m, g, S, cu = ip.build(2.0, copper=copper)
            if face:
                m.parts[0][1][1] = face
            Y.append(m.current(np.linalg.solve(m.fill(), m.rhs([g])), g))
        self.assertTrue(1e-3 < abs(Y[0]/Y[1] - 1) < 5e-3)
        self.assertLess(abs(Y[0]/Y[2] - 1), 1e-12)
        with tempfile.TemporaryDirectory() as d, contextlib.redirect_stdout(io.StringIO()):
            ip.main(['--cell', '2', '--copper', '0.035', '--no-power', '--json', f'{d}/r.json'])
            with open(f'{d}/r.json') as f:
                self.assertLess(abs(complex(*json.load(f)['runs'][0]['yin'])/(1e3*Y[0]) - 1), 1e-12)   # CLI --copper

    def test_ps(self):
        """PS and CPS rows on the dielectric faces, cells 2 mm, k 0.195: every PS face meets the PEC rim, so all
        PS sets take the PMCHWT rows at 1/2 (Eq. psmix): Y_in of the 4 x 4 form, also with the gap.  Control:
        one-region rows (no _psmix) move Y_in by more than 0.2."""
        r = ip.run(2.0, ie='PS', power=False)[0]
        self.assertEqual(r['N'], 1586)
        self.assertLess(abs(r['yin']/FROZEN[0] - 1), 1e-8)
        m, g, _, _ = ip.build(2.0)
        m.parts[0][1][0] = mo.Face('PEN', 0, 1, 'CPS')
        b, c = m.port(g)
        self.assertLess(abs(1e3*(c @ np.linalg.solve(m.fill(), b))/FROZEN[0] - 1), 1e-8)
        keep = mo.Model._psmix
        try:
            mo.Model._psmix = lambda self, halves: None
            y = ip.run.__wrapped__(2.0, power=False, ie='PS')[0]['yin']       # not the shared run
        finally:
            mo.Model._psmix = keep
        self.assertGreater(abs(y/FROZEN[0] - 1), 0.2)

    def test_plots(self):
        """Without power: same Y_in, no power; the sweep and convergence figures (needs matplotlib)."""
        a, b = ip.run(3.0)[0], ip.run(3.0, power=False)[0]
        self.assertEqual(a['yin'], b['yin'])
        self.assertTrue(np.isnan(b['rad']) and np.isnan(b['sub']) and a['rad'] > 0)
        try:
            from matplotlib.figure import Figure
        except ImportError:
            return
        with tempfile.TemporaryDirectory() as d:
            r = [ip.run(c, power=False)[0] for c in (3.0, 2.0)]
            ip.main(['--cell', '3,2', '--no-power', '--report', os.path.join(d, 'r')])
            with open(os.path.join(d, 'r_tex', 'report.tex')) as f:
                s = f.read()
        self.assertEqual(s.count('includegraphics'), 3)                # mesh and current, Y_in, run times
        for q in r:
            self.assertIn(f"{q['yin']:.2f}".replace('-', r'\textminus{}'), s)
        res = [dict(cell=c, k=k, yin=complex(10 + c, -k), N=1000/c, times=dict(fill=c, solve=c, post=c),
                    threads=1, p=1, eps=ip.EPS, copper=0.0, ie='PMCHWT') for c in (1.0, 0.75, 0.5) for k in (0.19, 0.2)]
        for fn, rr in ((ip.sweeps, res), (ip.convergence, res[::2])):
            fig = Figure()
            fn(fig, rr)
            self.assertEqual(len(fig.axes), 2)
        for change, n in (({}, 0), (dict(k=0.195), 1), (dict(k=0.195, copper=0.035), 1),
                          (dict(k=0.195, copper=0.07), 0)):            # reference: its case only
            fig = Figure()
            ip.convergence(fig, [dict(r, **change) for r in res[1::2]])
            labels = [h.get_label() for h in fig.axes[0].lines]
            self.assertEqual(labels.count('reference limits'), n)
            self.assertIn('k 0.2 ' if not change else 'k 0.195 ', fig.axes[0].get_title())


if __name__ == '__main__':
    unittest.main()
