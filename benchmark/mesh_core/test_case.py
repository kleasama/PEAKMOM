"""Case files: write, read, model() give the same Z, right-hand side and port current bit for bit as the
scripts that built the model (patch, layered sphere, curved PIFA, IBC and GIBC faces); junction check; text
dump; CLI.  ctest mesh; exit 77 (skip) without SciPy."""
import json
import os
import sys
import tempfile
import unittest

import numpy as np

try:
    import scipy  # noqa: F401
except ImportError:
    sys.exit(77)

HERE = os.path.dirname(os.path.abspath(__file__))
B = os.path.join(HERE, os.pardir)
sys.path[:0] = [HERE] + [os.path.join(B, d) for d in ('mom_core', 'sphere', 'patch', 'pifa')]
import case as ca
import conformal
import engine as en
import inset
import layered
import model as mo
from geometry import icosphere

FOLDER = tempfile.TemporaryDirectory(ignore_cleanup_errors=True)        # goes at exit
TMP = FOLDER.name


def again(m, gaps=(), names=None):
    """Model and gaps after a write and read of the case of m."""
    path = os.path.join(TMP, 'c')
    ca.Case.from_model(m, gaps, names).write(path)
    return ca.read(path).model()


class RoundTrip(unittest.TestCase):
    def same(self, m, sources=(), gaps=()):
        m2, g2 = again(m, gaps)
        Z, Z2 = m.fill(), m2.fill()
        self.assertEqual(Z.shape, Z2.shape)
        self.assertTrue(np.array_equal(Z, Z2))
        s2 = [g for g in g2] + [s for s in sources]
        b, b2 = m.rhs(list(gaps) + list(sources)), m2.rhs(s2)
        self.assertTrue(np.array_equal(b, b2))
        return m2, g2, np.linalg.solve(Z, b)

    def test_patch(self):
        """Interface with PEC faces, delta gap: Z, b and port current equal."""
        m, g, _, _ = inset.build(cell=2.0)
        m2, g2, x = self.same(m, gaps=[g])
        self.assertEqual(m.current(x, g), m2.current(x, g2[0]))

    def test_equal_parts(self):
        """PEC strips of equal properties (nodes at x = 0.5 equal or 1 ulp off): the common edges stay joined, a
        slit inside one part stays open, a gap has the common nodes once; N and far field of the parts."""
        def strip(xs, slit=()):
            P = np.array([(x, y, 0) for x in xs for y in (0, 0.5, 1)])
            q = [3*i + j for i in range(len(xs) - 1) if i not in slit for j in (0, 1)]
            return en.flat(P, np.array([(v, v + a, v + b) for v in q for a, b in ((3, 4), (4, 1))]), 1)
        rhat = mo.directions(3)[0]
        g = mo.Gap((0.5, 0, 0), (0.5, 1, 0), (1, 0, 0))
        for x1 in (0.5, np.nextafter(0.5, 1)):
            for a, b, N in (((0, 0.5), (x1, 1), 8), ((0, 0.25, 0.25, 0.5), (x1, 1), 11)):
                m = mo.Model(1.0, [(1, 1)])
                for xs in (a, b):
                    m.add(strip(xs, (1,) if len(xs) == 4 else ()), mo.Face('PEC', 0, 0))
                c = ca.Case.from_model(m, [g])
                self.assertEqual(c.P[c.ports[0]['verts']].tolist(), [[0.5, y, 0] for y in (0, 0.5, 1)])
                E = []
                for m in (m, again(m)[0]):
                    x = np.linalg.solve(m.fill(), m.rhs([mo.PlaneWave([0, 0, 1], [1, 0, 0])]))
                    E.append(m.far(x, rhat))
                    self.assertEqual(m.N, N)
                self.assertEqual(len(m.parts), 1)
                self.assertLess(np.linalg.norm(E[1] - E[0]), 1e-12*np.linalg.norm(E[0]))

    def test_layered(self):
        """Flat and curved layered sphere with a PEC core (CFIE), plane wave and dipole."""
        for geo in ('flat', 'curved'):
            sp = layered.LayeredSphere(dict(geo=geo, layers=[dict(r=1.0, eps='(2.5+0.2j)', mu=1.0, level=1),
                                                             dict(r=0.6, material='pec', level=1)]))
            self.same(sp.model(), sp.sources)

    def test_pifa(self):
        """Curved PEC sheet with junctions (more than two triangles at an edge)."""
        S, *_ = conformal.build(0.1, 2, True)
        self.assertGreater(len(S.extra[0]), 0)
        m = mo.Model(conformal.K, [(1, 1)])
        m.add(S, mo.Face('PEC', 0, 0))
        self.same(m, [mo.PlaneWave([0, 0, -1], [1, 0, 0])])

    def test_impedance(self):
        """IBC (Stack on a thick conductor, CFIE) and GIBC (2 x 2 Z) faces, curved."""
        P, T = icosphere(1)
        unit = (lambda r: lambda q: r*q/np.linalg.norm(q, axis=1)[:, None])
        st = mo.Stack([(2.0, 1.0, 0.0, 0.05)], back=(5e3, 1.0), deembed=True)
        m = mo.Model(2.0, [(1, 1), (2, 1)])
        m.add(en.curved(P, T, 2, unit(1.0)), mo.Face('GIBC', 0, 1, law=[[3 + 1j, 2], [2, 3 + 1j]]))
        m.add(en.curved(0.6*P, T, 2, unit(0.6)), mo.Face('GIBC', 1, -1, 'CFIE', 0.3, law=st))
        self.same(m, [mo.PlaneWave([0, 0, 1], [1, 0, 0])])
        F = again(m)[0].parts[1][1][0]
        self.assertEqual((F.ie, F.alpha, tuple(F.law.back), F.law.deembed), ('CFIE', 0.3, st.back, True))
        self.assertTrue(np.array_equal(np.array(F.law.layers, complex), np.array(st.layers, complex)))


class Junctions(unittest.TestCase):
    def test_split(self):
        """PEC (EFIE) sphere as two parts (alpha differs, EFIE ignores it): junction functions give the one-part
        far field to 1e-12."""
        P, T = icosphere(1)
        top = P[T].mean(1)[:, 2] > 0
        c = ca.Case(P, T, top.astype(int), 1.0, 1, [dict(name='air', eps=1, mu=1)],
                    [dict(name=n, type='PEC', plus=0, minus=-1, ie='EFIE', alpha=a, law=None)
                     for n, a in (('south', 0.5), ('north', 0.6))])
        J = c.junctions()
        self.assertGreater(len(J), 0)
        both = [set(c.label[(c.T == u).any(1) & (c.T == v).any(1)]) for u, v in J]
        self.assertTrue(all(s == {0, 1} for s in both))
        self.assertIn('junction edges between parts: %d' % len(J), c.summary())
        m = c.model()[0]
        m1 = mo.Model(1.0, [(1, 1)])
        m1.add(en.flat(P, T, 1), mo.Face('PEC', 0, -1))
        pw = mo.PlaneWave([0, 0, 1], [1, 0, 0])
        pw.region = 0
        d = mo.directions()[0]
        F, F1 = (q.far(np.linalg.solve(q.fill(), q.rhs([pw])), d) for q in (m, m1))
        self.assertEqual(m.N, m1.N)
        self.assertLess(np.abs(F - F1).max(), 1e-12*np.abs(F1).max())

    def test_equal_faces(self):
        """Faces with equal properties form one part: no junction; Z equal to the one-face model."""
        P, T = icosphere(1)
        top = P[T].mean(1)[:, 2] > 0
        c = ca.Case(P, T, top.astype(int), 1.0, 1, [dict(name='air', eps=1, mu=1)],
                    [dict(name=n, type='PEC', plus=0, minus=-1, ie='CFIE', alpha=0.5, law=None) for n in 'sn'])
        self.assertEqual((c.parts(), len(c.junctions())), ([[0, 1]], 0))
        m = mo.Model(1.0, [(1, 1)])
        m.add(en.flat(P, T, 1), mo.Face('PEC', 0, -1, 'CFIE'))
        self.assertTrue(np.array_equal(c.model()[0].fill(), m.fill()))

    def test_interface(self):
        """PEN and PEC faces of one region pair form one part: no junction."""
        m = inset.build(cell=2.0)[0]
        c = ca.Case.from_model(m)
        self.assertEqual(c.parts(), [[0, 1]])
        self.assertEqual(len(c.junctions()), 0)

    def test_two_interfaces(self):
        """Faces 0 to 3 = south of the sphere r = 1 and of r = 0.6, then north of both: each interface has two faces
        with numbers not in sequence.  Z equal to the model by hand."""
        P, T = icosphere(1)
        top = (P[T].mean(1)[:, 2] > 0).astype(int)
        face = [('PEN', 0, 1), ('PEN', 1, 2), ('PEC', 0, 1), ('PEC', 1, 2)]
        c = ca.Case(np.concatenate([P, 0.6*P]), np.concatenate([T, T + len(P)]),
                    np.concatenate([2*top, 2*top + 1]), 1.0, 1, [dict(name=str(e), eps=e, mu=1) for e in (1, 2, 3)],
                    [dict(name=str(i), type=t, plus=a, minus=b, ie=None, alpha=0.5, law=None)
                     for i, (t, a, b) in enumerate(face)])
        self.assertEqual(c.parts(), [[0, 2], [1, 3]])
        m = mo.Model(1.0, [(1, 1), (2, 1), (3, 1)])
        for r, (i, j) in ((1.0, (0, 2)), (0.6, (1, 3))):
            m.add(en.flat(r*P, T, 1), [mo.Face(*face[i]), mo.Face(*face[j])], top)
        self.assertTrue(np.array_equal(c.model()[0].fill(), m.fill()))


class Network(unittest.TestCase):
    """Strip x 0..3, y 0..0.2 (k0 1), PEC faces split at x = 1, 2; feeds at both cuts."""

    def setUp(self):
        x, y = np.linspace(0, 3, 25), np.linspace(0, 0.2, 3)
        P = np.array([(a, b, 0.0) for b in y for a in x])
        i = np.array([r*25 + c for r in range(2) for c in range(24)])
        T = np.concatenate([np.stack([i, i + 1, i + 26], 1), np.stack([i, i + 26, i + 25], 1)])
        label = np.digitize(P[T].mean(1)[:, 0], [1, 2])
        faces = [dict(type='PEC', plus=0, minus=0, ie='EFIE', alpha=0.5, law=None, name='f%d' % j) for j in range(3)]
        ports = [dict(name='p%d' % j, faces=[j, j + 1], V=1.0, verts=np.flatnonzero(np.isclose(P[:, 0], j + 1)))
                 for j in range(2)]
        self.case = ca.Case(P, T, label, 1.0, 1, [dict(eps=1, mu=1)], faces, ports)
        self.m, self.ports = self.case.model()
        self.Z = self.m.fill()

    def test_network(self):
        """Y11 = Feed current / V; reciprocity Y12 = Y21; series load at port 2 = network reduction; S symmetric
        and passive; S11 = (Zin - z0)/(Zin + z0)."""
        f = self.ports[0]
        y = self.m.current(np.linalg.solve(self.Z, self.m.rhs([f])), f)/f.V
        Y = self.m.network(self.ports, self.Z.copy(order='F'))
        self.assertLess(abs(Y[0, 1] - Y[1, 0]), 1e-10*abs(Y[0, 1]))
        self.assertGreater(abs(Y[0, 1]), 1e-3*abs(Y[0, 0]))
        self.assertLess(abs(Y[0, 0] - y), 1e-12*abs(Y[0, 0]))
        zl = 30 - 20j
        self.case.ports[1]['load'] = str(zl)
        Yl = self.m.network(self.ports, self.Z.copy(order='F'), self.case.loads())
        self.assertLess(abs(Yl[0, 0] - (Y[0, 0] - Y[0, 1]*Y[1, 0]/(Y[1, 1] + 1/zl))), 1e-10*abs(Y[0, 0]))
        S = mo.sparams(Y, 50.0)
        np.testing.assert_allclose(S, S.T, rtol=0, atol=1e-10)
        self.assertLess(np.linalg.eigvalsh(S.conj().T @ S).max(), 1)
        zin = 1/Y[0, 0]
        self.assertAlmostEqual(mo.sparams(Y[:1, :1])[0, 0], (zin - 50)/(zin + 50), 12)

    def test_impedance_feed(self):
        """Feed on an EFIE IBC face (J and RT M sets): flux on J only; Zs 1e-9 ohm = the PEC face (1e-9)."""
        Y = []
        for kind, z in (('PEC', None), ('GIBC', 1e-9)):
            c = self.case
            faces = [dict(F, type=kind, minus=-1, law=z) for F in c.faces]
            m, ports = ca.Case(c.P, c.T, c.label, 1.0, 1, c.regions, faces, c.ports).model()
            Y.append(m.network(ports))
        self.assertLess(np.abs(Y[1] - Y[0]).max(), 1e-9*np.abs(Y[0]).max())


class Files(unittest.TestCase):
    def test_text(self):
        """JSON holds complex as text; CLI summary; csv dump equal to the arrays."""
        path = os.path.join(TMP, 'demo')
        ca.demo(path)
        with open(path + '.json') as f:
            s = json.load(f)
        self.assertEqual(s['regions'][1]['eps'], '(4+0.1j)')
        self.assertEqual([F['name'] for F in s['faces']], ['coat', 'core'])
        out = os.path.join(TMP, 'csv')
        c = ca.main([path, '--csv', out])
        self.assertTrue(np.array_equal(np.loadtxt(os.path.join(out, 'P.csv'), delimiter=','), c.P))
        self.assertTrue(np.array_equal(np.loadtxt(os.path.join(out, 'mid.csv'), delimiter=',').reshape(-1, 3, 3),
                                       c.mid))
        self.assertEqual(ca.main([]).summary(), c.summary())

    def test_ports_csv(self):
        """Port vertices: the patch gap line x = 0, z = 0.6, y 7 to 9; csv equal."""
        m, g, _, _ = inset.build(cell=2.0)
        c = ca.Case.from_model(m, [g])
        c.csv(os.path.join(TMP, 'pc'))
        v = np.loadtxt(os.path.join(TMP, 'pc', 'port0.csv'), dtype=int)
        self.assertTrue(np.array_equal(v, c.ports[0]['verts']))
        q = c.P[v]
        self.assertTrue(np.all((q[:, 0] == 0) & (q[:, 2] == 0.6) & (q[:, 1] >= 7) & (q[:, 1] <= 9)))


if __name__ == '__main__':
    unittest.main()
