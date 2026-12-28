"""Conformal PIFA on the C engine against the prototype path (prototype solver with per-pair library
blocks), power balance, threads, CLI.  ctest pifa."""
import importlib.util
import json
import os
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import conformal as cf
import once

# Zin (ohm), size 0.1: prototype solver with library blocks per pair (curved entry; flat: flat mid nodes)
PROTO = {(1, True): 10.220939423709126 + 8.830006351003007j, (1, False): 11.040940133173725 + 10.12430513601754j,
       (2, True): 9.882380742798238 + 10.019651309680537j}


class Pifa(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        once.share(cls, cf)

    def test_prototype_path(self):
        for (p, curved), ref in PROTO.items():
            r = cf.run(0.1, p, curved)
            tol = 1e-11 if curved else 1e-7                         # flat: planar entries, not curved ones
            self.assertLess(abs(r['zin']/ref - 1), tol, (p, curved))
            self.assertLess(abs(r['power_ratio'] - 1), 1e-8, (p, curved))
            self.assertEqual((r['N'], r['junction_rows']), ((114, 5) if p == 1 else (400, 5)))

    def test_feed(self):
        """Feed from the ground into the strip: unit flux density across the strip width; no cut: refused."""
        S, strip, up, on = cf.build(0.1, 1, False)
        m = cf.mo.Model(cf.K, [(1, 1)])
        m.add(S, cf.mo.Face('PEC', 0, 0))
        v = m.port(cf.mo.Feed(on, ~strip, strip))[1]
        self.assertAlmostEqual(np.abs(v).sum(), cf.layout.FEED[1])
        with self.assertRaisesRegex(ValueError, 'no edge unknown'):
            m.rhs([cf.mo.Feed(lambda P: P[:, 2] > 10, ~strip, strip)])
        self.assertTrue(np.all(up[strip]) and up.sum() > strip.sum())

    def test_threads_bitwise(self):
        S = cf.build(0.1, 1, True)[0]
        Z = []
        for n in (1, 3):
            m = cf.mo.Model(cf.K, [(1, 1)])
            m.add(S, cf.mo.Face('PEC', 0, 0))
            Z.append(m.fill(0, n))
        self.assertTrue(np.array_equal(*Z))

    def test_json(self):
        with tempfile.TemporaryDirectory() as d:
            js = os.path.join(d, 'r.json')
            cf.main(['--size', '0.1', '--geo', 'flat', '--p', '1,2', '--json', js, '--threads', '2'])
            with open(js) as f:
                out = json.load(f)['runs']
            self.assertEqual([(o['p'], o['curved']) for o in out], [(1, False), (2, False)])
            self.assertEqual(len(out[0]['gain']['xz']), 181)

    @unittest.skipUnless(importlib.util.find_spec('matplotlib'), 'no matplotlib')
    def test_figures(self):
        """--png for one and two geometries; --report: one result row per run and 3 figures."""
        with tempfile.TemporaryDirectory() as d:
            png = os.path.join(d, 'r.png')
            for geo in ('flat', 'flat,curved'):
                cf.main(['--size', '0.1', '--geo', geo, '--png', png])
                self.assertGreater(os.path.getsize(png), 10000)
            r = [cf.run(0.1, 1, c) for c in (False, True)]
            cf.main(['--size', '0.1', '--report', os.path.join(d, 'r')])
            with open(os.path.join(d, 'r_tex', 'report.tex')) as f:
                s = f.read()
            for q in r:
                self.assertIn(f"& {q['triangles']} & {q['N']} & {q['zin']:.4f} & {q['power_ratio']:.6f}", s)
            self.assertEqual(s.count('includegraphics'), 3)


if __name__ == '__main__':
    unittest.main()
