"""Mesh view.  ctest model_view."""
import importlib.util
import unittest

import numpy as np

from testlib import P, T, UNIT, model_of     # first: skip, paths
import engine as en
import model as mo
import view


class View(unittest.TestCase):
    def test_polygons(self):
        F, C = en.flat(P, T, 1), en.curved(P, T, 1, UNIT)
        np.testing.assert_array_equal(view.polygons(F), P[T])
        Q = view.polygons(C, 4)                                       # (nt, 12, 3): 4 points per edge
        np.testing.assert_allclose(Q[:, ::4], P[T], rtol=0, atol=1e-15)       # edge starts: the vertices
        X = C.x.reshape(C.nt, 6, 3)
        np.testing.assert_allclose(Q[:, 2::4], X[:, [5, 3, 4]], rtol=0, atol=1e-15)   # t = 1/2: the mid nodes
        r = np.linalg.norm(Q, axis=2)
        self.assertLess(np.abs(r - 1).max(), 2e-3)                    # quadratic edges near the sphere
        self.assertGreater(np.abs(np.linalg.norm(view.polygons(en.flat(P, T, 1)).mean(1), axis=1) - 1).max(), 0.05)

    @unittest.skipUnless(importlib.util.find_spec('matplotlib'), 'no matplotlib')
    def test_draw(self):
        from matplotlib.figure import Figure
        m = model_of(1.0, [(1, 1), (2, 1)],
                     (en.flat(P, T, 1), mo.Face('PEN', 0, 1)),
                     (en.flat(0.5*P, T, 1), mo.Face('PEC', 1, -1)))
        ax = Figure().add_subplot(projection='3d')
        self.assertEqual(view.draw(ax, m), [len(T)]*2)
        half = view.draw(ax, m, cut=(0, -1, 0), legend=False)
        self.assertTrue(all(0 < h < len(T) for h in half))
        S = en.flat(P, T, 1)
        up = P[T].mean(1)[:, 2] > 0
        self.assertEqual(view.draw(ax, [(S, 'top', up), (S, 'rest', ~up)]), [up.sum(), (~up).sum()])
        self.assertEqual(view.draw(ax, [(S, 'top', up), (S, 'rest', ~up)], cut=(0, 0, 1)), [0, (~up).sum()])
        m = model_of(1.0, [(1, 1), (2, 1)], (S, [mo.Face('PEN', 0, 1), mo.Face('PEC', 0, 1)], up.astype(int)))
        self.assertEqual(view.draw(ax, m), [(~up).sum(), up.sum()])


if __name__ == '__main__':
    unittest.main()
