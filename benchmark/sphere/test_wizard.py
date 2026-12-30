"""Sphere wizard: spec conversion, computation, plots (with matplotlib), window (with tkinter and a
display).  ctest wizard; exit 77 (skip) without SciPy or mpmath."""
import contextlib
import importlib.util
import io
import json
import os
import sys
import tempfile
import unittest
from unittest import mock

try:
    import mpmath  # noqa: F401
    import scipy  # noqa: F401
except ImportError:
    sys.exit(77)

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import wizard as wz
import layered_plots as lp  # after wizard: it adds mom_core to the path

SMALL = dict(wz.DEFAULT, grid=9, layers=[dict(a, level=1) for a in wz.DEFAULT['layers']])


class Compute(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.res = wz.compute(SMALL, lambda m: None)

    def test_spec(self):
        s = wz.to_layered(dict(SMALL, plane_wave=dict(on=False, theta=0, phi=0, pol=0)))
        self.assertAlmostEqual(s['k0'], 2*np.pi*9.5e9/wz.C0/1e3, 14)
        self.assertEqual([a['r'] for a in s['layers']], [10.0, 6.0])
        self.assertEqual(s['layers'][1]['material'], 'pec')
        self.assertEqual(s['sources'][0]['p'], [0j, 0j, 1 + 0j])
        self.assertEqual(len(s['sources']), 1)

    def test_impedance(self):
        """Sheet text: R -> number; 'eps, mu, S/m, mm; ...' -> Stack layers in S/mm.  IBC core (Zs) under a
        conducting foil on the dielectric, curved p 2: MoM against the series (measured 1.9e-3)."""
        self.assertEqual(wz.sheet(' 200 '), 200)
        self.assertEqual(wz.sheet('2.2, 1, 0, 0.1; 1, 1, 5.8e7, 0.002')['layers'],
                         [[2.2, 1, 0, 0.1], [1, 1, 5.8e4, 0.002]])
        with self.assertRaises(ValueError):
            wz.sheet('1, 2')
        core = dict(SMALL['layers'][1], material='ibc', z='')
        for bad in (dict(core), dict(core, z='20', sheet='100')):              # no Zs; sheet on the core
            with self.assertRaises(ValueError):
                wz.to_layered(dict(SMALL, layers=[SMALL['layers'][0], bad]))
        g = dict(SMALL, dipoles=[], grid=5, geo='curved', p=2,
                 layers=[dict(SMALL['layers'][0], sheet='1, 1, 1e4, 0.05'),
                         dict(SMALL['layers'][1], material='ibc', z='20-20j')])
        s = wz.to_layered(g)
        self.assertEqual((s['layers'][1]['material'], s['layers'][1]['z']), ('ibc', 20 - 20j))
        self.assertEqual(s['layers'][0]['sheet']['layers'], [[1, 1, 10.0, 0.05]])
        self.assertLess(wz.compute(g, lambda m: None)['far_err'], 3e-3)

    def test_layered_spec_is_refused(self):
        """A layered.py spec (k0) gives a message with the right command, not a KeyError."""
        spec = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'coated.json')
        err = io.StringIO()
        with contextlib.redirect_stderr(err), self.assertRaises(SystemExit) as e:
            wz.main(['--spec', spec, '--png', os.devnull])
        self.assertEqual(e.exception.code, 2)
        self.assertIn('sphere/layered.py --spec', err.getvalue())

    def test_results(self):
        r = self.res
        self.assertEqual(r['E'].shape, (9, 9))
        self.assertEqual(r['phi0'][0].shape, (181, 3))
        self.assertLess(r['far_err'], 0.2)
        self.assertLess(r['near_err'], 0.3)
        self.assertFalse(r['rcs'])
        self.assertEqual(np.nanmax(np.abs(r['Er'][4, 4])), 0)          # centre: inside the PEC core

    @unittest.skipUnless(importlib.util.find_spec('matplotlib'), 'no matplotlib')
    def test_plots_and_cli(self):
        import matplotlib
        matplotlib.use('Agg')
        from matplotlib.figure import Figure
        fig = Figure()
        for v in ('far', 'line', 'map', 'mesh'):
            lp.plot(fig, dict(self.res, rcs=v == 'far'), v)
            self.assertTrue(fig.axes)
        with tempfile.TemporaryDirectory() as d:
            spec, png = os.path.join(d, 's.json'), os.path.join(d, 'r.png')
            with open(spec, 'w') as f:
                json.dump(dict(SMALL, dipoles=[], plane='xy'), f)
            self.assertEqual(wz.main(['--spec', spec, '--png', png]), 0)
            self.assertGreater(os.path.getsize(png), 10000)


WINDOW = os.environ.get('DISPLAY') and all(map(importlib.util.find_spec, ('tkinter', '_tkinter', 'matplotlib')))


@unittest.skipUnless(WINDOW, 'no tkinter, matplotlib or display')
class Window(unittest.TestCase):
    def go(self, w, during=lambda: None):
        """Run to its end; the Run button is off meanwhile."""
        w.run()
        self.assertTrue(w.start.instate(['disabled']))
        during()
        for _ in range(6000):
            w.update()
            if w.start.instate(['!disabled']):
                return
            w.after(10)
        self.fail('run does not end')

    def test_window(self):
        w = wz.window(SMALL, loop=False)
        w.lv['r'].set('8.5')
        w.lv['material'].set('dielectric')
        w.lv['eps'].set('3+0.1j')
        w.lv['sheet'].set('300')
        w.add_layer()
        self.assertEqual([a['r'] for a in w.g['layers']], [10.0, 8.5, 6.0])
        self.assertEqual(w.tree.item(w.tree.get_children()[1])['values'][5], 300)      # sheet column
        w.lv['sheet'].set('')
        w.tree.selection_set(w.tree.get_children()[1])
        w.pick_layer()
        w.lv['level'].set('1')
        w.update_layer()
        w.tree.selection_set(w.tree.get_children()[1])
        w.remove_layer()
        self.assertEqual(len(w.g['layers']), 2)
        w.dv['kind'].set('m')
        w.add_dipole()
        w.dtree.selection_set(w.dtree.get_children()[1])
        w.pick_dipole()
        w.dv['phi'].set('45')
        w.update_dipole()
        self.assertEqual(w.g['dipoles'][1]['phi'], 45.0)
        w.dtree.selection_set(w.dtree.get_children()[1])
        w.remove_dipole()
        w.adv['grid'].set('7')
        with mock.patch.object(wz, 'compute', side_effect=RuntimeError('no memory')):
            self.go(w)
        self.assertEqual(w.status.get(), 'failed: no memory')
        self.go(w, lambda: (w.adv['grid'].set('5'), w.collect()))      # a change during the run: not in its result
        self.assertIsNotNone(w.res, w.status.get())
        self.assertEqual(len(w.res['u']), 7)
        w.adv['grid'].set('7')
        for v in ('line', 'map', 'far'):
            w.view.set(v)
            w.draw()
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, 's.json')
            with mock.patch('tkinter.filedialog.asksaveasfilename', return_value=p):
                w.save()
            with mock.patch('tkinter.filedialog.askopenfilename', return_value=p):
                w2 = w.load()
            self.assertEqual(w2.g['grid'], 7)
        w2.lv['r'].set('x')
        with mock.patch('tkinter.messagebox.showerror') as err:
            w2.g['layers'][0]['eps'] = 'bad'
            w2.run()
            err.assert_called()
        w2.destroy()


if __name__ == '__main__':
    unittest.main()
