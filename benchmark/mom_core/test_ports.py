"""Ports: gaps on curved interfaces, scattering matrix, network.  ctest model_ports."""
import unittest

import numpy as np

from testlib import P, PW, RH, T, UNIT, cap_gap     # first: skip, paths
import engine as en
import model as mo
from ports import _self_pot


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
    """Scattering matrix, ports and loads, gap line fields."""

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


if __name__ == '__main__':
    unittest.main()
