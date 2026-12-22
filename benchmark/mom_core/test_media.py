"""Media: Stack impedances.  ctest model_media."""
import unittest

import numpy as np

import testlib  # noqa: F401     # first: skip, paths
import model as mo


class Laws(unittest.TestCase):
    """Zs and 2 x 2 Z of a Stack: limits, reciprocity, de-embedding."""
    k0 = 1.3

    def test_stack(self):
        k0, sg = self.k0, 1e6
        lz = (1 - 1j)*np.sqrt(k0*mo.ETA0/(2*sg))                       # Leontovich, e^{-iwt}
        d = np.sqrt(2/(k0*mo.ETA0*sg))                                  # skin depth
        bare = mo.Stack([], (sg, 1)).zs(k0)
        self.assertLess(abs(bare/lz - 1), 1e-8)           # displacement current: 2e-9
        self.assertLess(abs(mo.Stack([(1, 1, sg, 12*d)], 'PEC').zs(k0)/bare - 1), 1e-9)     # thick layer
        lay = (2.2, 1.1, 30.0, 0.05)
        self.assertLess(abs(mo.Stack([lay], (sg, 1)).zs(k0)/mo.Stack([lay, (1, 1, sg, 12*d)], 'PEC').zs(k0) - 1),
                        1e-9)
        t = 1e-3*d                                                      # thin sheet: Z = 1/(sigma t)
        np.testing.assert_allclose(mo.Stack([(1, 1, sg, t)]).z(k0)*sg*t, np.ones((2, 2)), rtol=1e-6)
        a, b = (1, 1, 50.0, 0.02), (4.0, 2.0, 0.0, 0.03)
        Z = mo.Stack([a, b]).z(k0)
        np.testing.assert_allclose(Z, Z.T, rtol=1e-12)                 # reciprocal
        np.testing.assert_allclose(mo.Stack([b, a]).z(k0), Z[::-1, ::-1], rtol=1e-12)
        np.testing.assert_allclose(mo.Stack([a[:3] + (0.01,), a[:3] + (0.01,), b]).z(k0), Z, rtol=1e-12)
        self.assertGreater(abs(Z[0, 0] - Z[1, 1]), 0.1*abs(Z[0, 0]))
        st, back = mo.Stack([a, b]), (2.5, 1.5)                        # de-embedding (Eq. stack)
        Zd = st.z(k0, back)
        np.testing.assert_allclose(Zd, Zd.T, rtol=1e-12)
        np.testing.assert_allclose(Zd, mo.Stack([a, b, (*back, 0, -0.05)]).z(k0), rtol=1e-12)
        m = mo.Model(k0, [(1, 1), back])
        np.testing.assert_allclose(m._zmat(mo.Face('GIBC', 0, 1, law=st))*mo.ETA0, Zd, rtol=1e-12)
        np.testing.assert_allclose(m._zmat(mo.Face('GIBC', 0, 1, law=st), False)*mo.ETA0, Z, rtol=1e-12)


if __name__ == '__main__':
    unittest.main()
