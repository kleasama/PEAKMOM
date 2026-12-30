"""Media: wavenumber branch, Stack impedances.  ctest model_media."""
import contextlib
import io
import unittest
import warnings

import mpmath as mp
import numpy as np

import testlib  # noqa: F401     # first: skip, paths
import model as mo


class Laws(unittest.TestCase):
    """Zs and 2 x 2 Z of a Stack: limits, reciprocity, de-embedding."""
    k0 = 1.3

    metal, a, b = 1e6, (1, 1, 50.0, 0.02), (4.0, 2.0, 0.0, 0.03)                 # conductivity; two unlike layers

    def test_metal(self):
        """Bare metal: Leontovich impedance (displacement current: 2e-9); a layer of 12 skin depths = bare metal, also
        under a dielectric; a layer of 1e-3 skin depths: Z = 1/(sigma t) in each entry."""
        k0, sg = self.k0, self.metal
        lz, d = (1 - 1j)*np.sqrt(k0*mo.ETA0/(2*sg)), np.sqrt(2/(k0*mo.ETA0*sg))
        bare, thick, lay = mo.Stack([], (sg, 1)).zs(k0), (1, 1, sg, 12*d), (2.2, 1.1, 30.0, 0.05)
        self.assertLess(abs(bare/lz - 1), 1e-8)
        self.assertLess(abs(mo.Stack([thick], 'PEC').zs(k0)/bare - 1), 1e-9)
        self.assertLess(abs(mo.Stack([lay], (sg, 1)).zs(k0)/mo.Stack([lay, thick], 'PEC').zs(k0) - 1), 1e-9)
        t = 1e-3*d
        np.testing.assert_allclose(mo.Stack([(1, 1, sg, t)]).z(k0)*sg*t, np.ones((2, 2)), rtol=1e-6)

    def test_reciprocal(self):
        """Z of unlike layers: symmetric, unlike sides; turned stack = turned Z; a layer in two halves = one layer."""
        k0, a, b = self.k0, self.a, self.b
        Z, half = mo.Stack([a, b]).z(k0), a[:3] + (a[3]/2,)
        np.testing.assert_allclose(Z, Z.T, rtol=1e-12)
        np.testing.assert_allclose(mo.Stack([b, a]).z(k0), Z[::-1, ::-1], rtol=1e-12)
        np.testing.assert_allclose(mo.Stack([half, half, b]).z(k0), Z, rtol=1e-12)
        self.assertGreater(abs(Z[0, 0] - Z[1, 1]), 0.1*abs(Z[0, 0]))

    def test_refused(self):
        """A layer without 4 values; a back that is not None, 'PEC' or (sigma, mu)."""
        with self.assertRaisesRegex(ValueError, 'layer'):
            mo.Stack([(2, 1, 0.01)])
        for back in ('pec', 5.8e7, (5.8e7,)):
            with self.assertRaisesRegex(ValueError, 'back', msg=back):
                mo.Stack([], back)

    def test_deembed(self):
        """De-embedding (Eq. stack) = a layer of the medium behind with the thickness -t; the Model does it for a face
        between two media."""
        k0, st, back = self.k0, mo.Stack([self.a, self.b]), (2.5, 1.5)
        Z = st.z(k0, back)
        np.testing.assert_allclose(Z, Z.T, rtol=1e-12)
        np.testing.assert_allclose(Z, mo.Stack([self.a, self.b, (*back, 0, -0.05)]).z(k0), rtol=1e-12)
        m, face = mo.Model(k0, [(1, 1), back]), mo.Face('GIBC', 0, 1, law=st)
        np.testing.assert_allclose(m._zmat(face)*mo.ETA0, Z, rtol=1e-12)
        np.testing.assert_allclose(m._zmat(face, False)*mo.ETA0, st.z(k0), rtol=1e-12)

    def test_sigma(self):
        """A layer with sigma = the layer with eps + i sigma ETA0/k0, in ABCD and the normal-polarisation terms;
        two-port and on PEC."""
        k0, sg, t = self.k0, 0.2, 0.05
        for back in (None, 'PEC'):
            a, b = mo.Stack([(2, 1.5, sg, t)], back), mo.Stack([(2 + 1j*sg*mo.ETA0/k0, 1.5, 0, t)], back)
            np.testing.assert_allclose(a.abcd(k0), b.abcd(k0), rtol=1e-13)
            np.testing.assert_allclose(a.npol(k0), b.npol(k0), rtol=1e-13)

    def test_double_negative(self):
        """Passive medium with Re eps, Re mu < 0: the wave decays (Im k > 0), runs backward (Re k < 0) and
        carries power outward (Re eta > 0)."""
        k, eta = mo.medium(self.k0, -3 + 0.1j, -2 + 0.1j)
        self.assertTrue(k.imag > 0 and k.real < 0 and eta.real > 0, (k, eta))
        for eps, mu in ((-3, -2), (complex(-3, -0.0), complex(-2, -0.0))):      # no loss: the limit of small loss
            np.testing.assert_allclose(mo.medium(self.k0, eps, mu), mo.medium(self.k0, -3 + 1e-12j, -2 + 1e-12j),
                                       rtol=1e-11)

    def test_gain(self):
        """Gain (Im eps or Im mu < 0): eta = omega mu/k for the root k with Im k >= 0, with a warning; loss: none."""
        for eps, mu in ((2 - 0.1j, 1), (3, 2 - 0.1j), (2 - 0.1j, 1 - 0.2j)):
            with self.assertWarnsRegex(UserWarning, 'gain'):
                k, eta = mo.medium(self.k0, eps, mu)
            self.assertGreaterEqual(k.imag, 0)
            self.assertLess(abs(eta*k/(self.k0*mo.ETA0*mu) - 1), 1e-14)
            self.assertLess(abs(k**2/(self.k0**2*eps*mu) - 1), 1e-14)
        with warnings.catch_warnings():
            warnings.simplefilter('error')
            mo.medium(self.k0, 2 + 0.1j, 1 + 0.1j, 5.0)

    def test_thick_conductor(self):
        """Copper 0.5 mm at 10 GHz (757 nepers): Zs and Z of the bare metal, no transfer; under a dielectric the
        exact chain in 60 digits (both NaN by cos, sin).  PEC back and thick metal cannot be told apart."""
        k0, cu = 2*np.pi*10e9/299792458, (1, 1, 5.8e7, 5e-4)
        eta = mo.medium(k0, 1, 1, 5.8e7)[1]
        self.assertLess(abs(mo.Stack([cu], 'PEC').zs(k0)/eta - 1), 1e-14)
        np.testing.assert_allclose(mo.Stack([cu]).z(k0), eta*np.eye(2), rtol=1e-14, atol=0)
        lay = (2.2 + 0.01j, 1.3, 0, 1e-3)
        for back in ('PEC', (1e3, 2)):
            z = 0 if back == 'PEC' else mo.medium(k0, 1, 2, 1e3)[1]
            with mp.workdps(400):
                for eps, mu, sg, t in (cu, lay):
                    n = mp.sqrt((mp.mpc(eps) + 1j*sg*mp.mpf(mo.ETA0)/k0)*mu)
                    zc, tn = mo.ETA0*mu/n, -1j*mp.tan(n*k0*t)
                    z = zc*(z + zc*tn)/(zc + z*tn)
            self.assertLess(abs(mo.Stack([lay, cu], back).zs(k0)/complex(z) - 1), 1e-13)

    def test_no_film(self):
        """Film equal to side b: the chain is C = 0, A = D = 1; no layers: Z refused.  Chain = the 2 x 2 law else."""
        st = mo.Stack([(2.5, 1, 0, 0.01)])
        a, b, c, d, e = st.chain(self.k0, (2.5, 1))
        self.assertLess(max(abs(a/e - 1), abs(d/e - 1), abs(b/e), abs(c/e)), 1e-15)
        with self.assertRaisesRegex(ValueError, 'no film'):
            mo.Stack([]).z(self.k0)
        m = mo.Model(self.k0, [(1, 1), (2, 1)])
        st = mo.Stack([(1, 1, 50.0, 0.02), (4.0, 2.0, 0.0, 0.03)])
        h, g = (m._chain(mo.Face('GIBC', 0, 1, law=z)) for z in (st, st.z(self.k0, (2, 1))))
        np.testing.assert_allclose(h/h[2], g, rtol=1e-12)

    def test_opaque_npol(self):
        """Weights of a Stack on its back = the slope of the exact plane-layer impedance in kt^2: dZ_TM = i ETA0 e/k0,
        dZ_TE = -i Zs^2 h/(k0 ETA0).  Under a foil the current is 0: e is far below sum t/eps (5e-2).  Opposite
        signs on the two sides; bare metal: 0."""
        k0 = self.k0

        def slope(st, tm):
            f = []
            with mp.workdps(40):
                for q2 in (mp.mpf(10)**-12, -mp.mpf(10)**-12):
                    z = mp.mpc(0)
                    if st.back != 'PEC':
                        z = mo.ETA0*mp.sqrt(st.back[1]/(1 + 1j*mp.mpf(st.back[0])*mo.ETA0/k0))
                    for eps, mu, sg, t in st.layers[::-1]:
                        ec = mp.mpc(eps) + 1j*mp.mpf(sg)*mo.ETA0/k0
                        q = mp.sqrt(mp.mpf(k0)**2*ec*mu - q2)
                        zc = mo.ETA0*(q/(k0*ec) if tm else k0*mu/q)
                        tn = -1j*mp.tan(q*t)
                        z = zc*(z + zc*tn)/(zc + z*tn)
                    f.append(z)
                return complex((f[0] - f[1])/2e-12)
        for st in (mo.Stack([(1, 1, 100.0, 0.01), (1, 1, 0, 0.05)], 'PEC'), mo.Stack([(12, 1, 0, 0.2)], 'PEC'),
                   mo.Stack([(3, 2, 0, 0.1), (1, 1, 50.0, 0.01)], (1e3, 1))):
            (e, h), z = st.npol(k0), st.zs(k0)
            self.assertLess(abs(slope(st, True)*k0/(1j*mo.ETA0)/e[0, 0] - 1), 1e-9, st.layers)
            self.assertLess(abs(slope(st, False)*k0*mo.ETA0/(-1j*z*z)/h[0, 0] - 1), 1e-9, st.layers)
            np.testing.assert_array_equal([e[1, 1], h[1, 1], e[0, 1], h[1, 0]], [-e[0, 0], -h[0, 0], 0, 0])
        self.assertLess(abs(mo.Stack([(1, 1, 100.0, 0.01), (1, 1, 0, 0.05)], 'PEC').npol(k0)[0][0, 0]), 1e-4)
        self.assertFalse(mo.Stack([], (1e3, 1)).npol(k0).any())


class Tables(unittest.TestCase):
    def test_deembed(self):
        """tables.py, handbook tab:deembed, columns mid radius, outer, de-embedded.  Conductor: measured 4.1e-2, 2.8e-7,
        2.8e-7; eps 4: 0.55, 0.62, 0.10."""
        import tables
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            tables.TABLES['deembed']()
        metal, glass = ([float(x) for x in s.split()[-3:]] for s in out.getvalue().splitlines())
        self.assertGreater(metal[0], 1e-2)
        self.assertLess(max(metal[1:]), 1e-6)
        self.assertGreater(min(glass[:2]), 0.4)
        self.assertLess(glass[2], 0.15)

    def test_npol_core(self):
        """tables.NpolCore: thickness 0 is the impedance core.  A thin coat nears the exact shell as t^2: measured
        3.9e-3, 9.3e-4."""
        import tables
        pec = tables.NpolCore(0, 1e-9).far(tables.RH)
        self.assertLess(tables.rel(pec, tables.ibc_series(1e-9)), 1e-12)
        e = []
        for t in (0.05, 0.025):
            lay = (2 + 0.2j, 1, 0, t)
            zs = mo.Stack([lay], 'PEC').zs(1.3)
            e.append(tables.rel(tables.NpolCore(t/lay[0], zs).far(tables.RH), tables.exact([lay], 'pec')))
        self.assertLess(e[0], 5e-3)
        self.assertLess(e[1], e[0]/3)


if __name__ == '__main__':
    unittest.main()
