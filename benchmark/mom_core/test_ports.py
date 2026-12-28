"""Ports: gaps on curved interfaces, scattering matrix, network.  ctest model_ports."""
import unittest
import unittest.mock

import numpy as np

from testlib import P, PW, RH, T, UNIT, cap_gap, rel     # first: skip, paths
import engine as en
import model as mo
import sheets
from geometry import octasphere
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

    def test_rim(self):
        """Curved cut that ends on the metal rim, mid nodes on the chords: Y_in of the flat route."""
        cap, y = P[T].mean(1)[:, 2] > 0.3, []
        E = [tuple(sorted((int(t[i]), int(t[i - 1])))) for t in T[cap] for i in range(3)]
        rim = {v for e in E if E.count(e) == 1 for v in e}
        a, b = P[list(next(e for e in sorted(E) if E.count(e) == 2 and len(rim & set(e)) == 1))]
        for S in (en.flat(P, T, 1), en.curved(P, T, 1)):
            m, g = cap_gap(S)
            y.append(m.network([mo.Gap(a, b, np.cross(a + b, b - a))])[0, 0])
        self.assertLess(abs(y[1]/y[0] - 1), 1e-7)

    def test_impedance(self):
        """Impedance metal, Zs -> 0: Y_in of PEC."""
        S, (m, g) = en.flat(P, T, 1), cap_gap(en.flat(P, T, 1))
        z = mo.Model(2.0, m.media)
        z.add(S, [mo.Face('PEN', 0, 1), mo.Face('GIBC', 0, 1, law=1e-6j)], m.parts[0][2])
        self.assertLess(abs(z.network([mo.Gap(g.a, g.b, g.nu)])[0, 0]/m.network([g])[0, 0] - 1), 1e-7)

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
        np.testing.assert_allclose(np.linalg.norm(g.Mt, axis=1), 1, rtol=1e-14)


def prism(al, g):
    """Prism on the parallelogram with the angle al at its edge x = y = 0, grid g on the sides: P, T (normal out),
    label 1 on the two faces that meet there."""
    A, B = np.array([1.0, 0, 0]), np.array([np.cos(al), np.sin(al), 0])
    ids, Q, tri, lab = {}, [], [], []

    def face(f, s, t, l):
        for s0, s1 in zip(s, s[1:]):
            for t0, t1 in zip(t, t[1:]):
                q = [f(*c) for c in ((s0, t0), (s1, t0), (s1, t1), (s0, t1))]
                for c in q:
                    if c not in ids:
                        ids[c] = len(Q)
                        Q.append(c[0]*A + c[1]*B + [0, 0, c[2]])
                a, b, c, d = (ids[c] for c in q)
                tri.extend([(a, b, c), (a, c, d)])
                lab.extend([l, l])
    z = (0, 1/3, 2/3, 1)
    face(lambda s, t: (s, 0, t), g, z, 1)
    face(lambda s, t: (0, t, s), z, g, 1)
    face(lambda s, t: (1, s, t), g, z, 0)
    face(lambda s, t: (t, 1, s), z, g, 0)
    face(lambda s, t: (t, s, 0), g, g, 0)
    face(lambda s, t: (s, t, 1), g, g, 0)
    return np.array(Q), np.array(tri), np.array(lab)


class Fold(unittest.TestCase):
    """Gap on the edge of a metal wedge, eps 1 and 2.5 on its two sides."""

    def model(self, al, metal, surf=lambda Q, t: en.flat(Q, t, 1), g=(0, 0.1, 0.3, 1)):
        Q, tri, lab = prism(al, g)
        m = mo.Model(0.1, [(1, 1), (2.5, 1)])
        m.add(surf(Q, tri), [mo.Face('PEN', 0, 1), metal], lab)
        nu = np.array([1 - np.cos(al), -np.sin(al), 0])
        return m, mo.Gap((0, 0, 0), (0, 0, 1), nu/np.linalg.norm(nu))

    @unittest.mock.patch.object(sheets, 'CSHEET', 0.0)
    def test_voltage(self):
        """Line integral of E round the cut (radius 0.2, k0 0.1), in each region: V, for 60 and 120 degrees; PEC,
        impedance metal and film (mean + sheet form).  Equal halves of the identity term give 0.67 V and
        1.29 V at 60 degrees."""
        q, w = np.polynomial.legendre.leggauss(16)
        for al in np.radians([60, 120]):
            for law in (None, 1e-6j, 1e-6*np.eye(2)):
                m, g = self.model(al, mo.Face('PEC', 0, 1) if law is None else mo.Face('GIBC', 0, 1, law=law))
                x = en.solve(m.fill(), m.rhs([g]))
                for r, end in ((0, 2*np.pi), (1, 0.0)):
                    a = (al + end)/2 + (end - al)/2*q
                    c, s, o = np.cos(a), np.sin(a), 0*a
                    E = m.fields(x, np.stack([0.2*c, 0.2*s, o + 0.513], 1), r, [g])[0]
                    v = 0.1*(end - al)*w @ np.einsum('ij,ij->i', E, np.stack([-s, c, o], 1))
                    self.assertLess(abs(v - 1), 0.04, (al, law, r))

    def test_curved(self):
        """Curved route with straight sides, p = 2: Y of the flat route."""
        y = []
        for S in en.flat, en.curved:
            m, g = self.model(np.radians(60), mo.Face('PEC', 0, 1), lambda Q, t, S=S: S(Q, t, 2), (0, 0.3, 1))
            y.append(m.network([g])[0, 0])
        self.assertLess(abs(y[1]/y[0] - 1), 1e-6)


class Cut(unittest.TestCase):
    """Cuts on the cap z > 0 of an octahedral sphere, media equal: Gap = Feed on the free cap."""
    P, T = octasphere(2)
    cap = P[T].mean(1)[:, 2] > 0

    @classmethod
    def ring(cls):
        """Inner cap vertex c and its neighbours in their order round it."""
        c = int(np.argmin(np.linalg.norm(cls.P - UNIT(np.array([[0.4, 0.3, 0.8]]))[0], axis=1)))
        nx = {}
        for t in cls.T[(cls.T == c).any(1)].tolist():
            i = t.index(c)
            nx[t[(i + 1) % 3]] = t[(i + 2) % 3]
        out = [min(nx)]
        while len(out) < len(nx):
            out.append(nx[out[-1]])
        return c, out

    def pair(self, ch, c, nu=None):
        """((model, Gap), (model, Feed)) for the vertices ch of a cut round vertex c; a: the side of c."""
        on = lambda Q: np.linalg.norm(Q[:, None] - self.P[ch], axis=2).min(1) < 1e-9
        m = mo.Model(1.5, [(1, 1), (1, 1)])
        m.add(en.flat(self.P, self.T, 1), [mo.Face('PEN', 0, 1), mo.Face('PEC', 0, 1)], self.cap.astype(int))
        s = mo.Model(1.5, [(1, 1)])
        s.add(en.flat(self.P, self.T[self.cap], 1), mo.Face('PEC', 0, 0))
        a = (self.T[self.cap] == c).any(1)
        nu = 2*self.P[c] - self.P[ch[0]] - self.P[ch[1]] if nu is None else nu
        return (m, mo.Gap(self.P[ch[0]], self.P[ch[-1]], nu, on=on)), (s, mo.Feed(on, a, ~a))

    def test_turn(self):
        """Cuts of 1 to n - 2 edges round a vertex, up to a turn of more than 180 degrees: Y of the Feed; near
        and far field (first order in the mesh); both directions of the chain."""
        c, ring = self.ring()
        self.assertEqual(len(ring), 6)
        for k in (1, 3, 4):
            (m, g), (s, f) = self.pair(ring[:k + 1], c)
            x, y = en.solve(m.fill(), m.rhs([g])), en.solve(s.fill(), s.rhs([f]))
            self.assertLess(abs(m.current(x, g)/s.current(y, f) - 1), 1e-10, k)
            self.assertLess(rel(m.far(x, RH, sources=[g]), s.far(y, RH)), 0.1, k)
            pin = 0.4*RH[:6]
            for a, b in zip(m.fields(x, pin, 1, [g]), s.fields(y, pin, 0)):
                self.assertLess(rel(a, b), 0.15, k)
            back = mo.Gap(g.b, g.a, 2*self.P[c] - self.P[ring[k]] - self.P[ring[k - 1]], on=g.on)
            self.assertLess(rel(m.rhs([back]), m.rhs([g])), 1e-12, k)

    def test_refused(self):
        """A closed ring, a third edge between cut vertices, ends off the cut, nu along the cut or the normal, a
        triangle in both Feed masks."""
        c, ring = self.ring()
        for ch in (ring, ring[:2] + [c]):
            (m, g), _ = self.pair(ch, c)
            with self.assertRaisesRegex(ValueError, 'one chain'):
                m.rhs([g])
        (m, g), (s, f) = self.pair(ring[:2], c)
        with self.assertRaisesRegex(ValueError, 'end vertices'):
            m.rhs([mo.Gap(g.a, 0.9*g.b, g.nu, on=g.on)])
        for nu in (g.b - g.a, g.a + g.b, 0*g.a):
            with self.assertRaisesRegex(ValueError, 'nu does not cross'):
                m.rhs([mo.Gap(g.a, g.b, nu, on=g.on)])
        with self.assertRaisesRegex(ValueError, 'in a and in b'):
            s.rhs([mo.Feed(f.on, f.a | f.b, f.b)])

    def test_junction(self):
        """A fin on the cut: refused.  A cut between two kinds of metal: refused."""
        c, ring = self.ring()
        (m, g), _ = self.pair(ring[:2], c)
        m.rhs([g])
        m.add(en.flat(np.vstack([g.a, g.b, 1.5*(g.a + g.b)]), np.array([[0, 1, 2]]), 1), mo.Face('PEC', 0, 0))
        with self.assertRaisesRegex(ValueError, 'junction'):
            m.rhs([g])
        m = mo.Model(1.5, [(1, 1), (1, 1)])
        m.add(en.flat(self.P, self.T, 1), [mo.Face('PEN', 0, 1), mo.Face('PEC', 0, 1), mo.Face('GIBC', 0, 1, law=1j)],
              np.where((self.T == c).any(1), 2, self.cap))
        with self.assertRaisesRegex(ValueError, 'junction'):
            m.rhs([g])

    def test_rebuild(self):
        """Fin on another cap edge, added after the first use of the ports: rows and currents of new ports."""
        c, ring = self.ring()
        for (m, g), cls in zip(self.pair(ring[:2], c), (mo.Gap, mo.Feed)):
            m.rhs([g])
            u, v = self.P[ring[3]], self.P[ring[4]]
            m.add(en.flat(np.vstack([u, v, 0.75*(u + v)]), np.array([[0, 1, 2]]), 1), mo.Face('PEC', 0, 0))
            if cls is mo.Feed:                                 # masks over the triangles of all parts
                g.a, g.b = np.append(g.a, False), np.append(g.b, False)
            new = cls(g.on, g.a, g.b) if cls is mo.Feed else cls(g.a, g.b, g.nu, on=g.on)
            for a, b in zip(m.port(g), m.port(new)):
                self.assertGreater(np.abs(b).max(), 0)
                np.testing.assert_array_equal(a, b)

    def test_voltage(self):
        """V set after the first use: rows, far and near field of the present V; port() at V = 0: that of V = 1."""
        c, ring = self.ring()
        for m, g in self.pair(ring[:2], c):
            b, port = m.rhs([g]), m.port(g)
            F, E = m.far(0*b, RH, sources=[g]), m.fields(0*b, 2*RH[:3], 0, [g])
            g.V = 3 - 2j
            self.assertLess(rel(m.rhs([g]), g.V*b), 1e-14)
            np.testing.assert_allclose(m.far(0*b, RH, sources=[g]), g.V*F, rtol=1e-12)
            np.testing.assert_allclose(m.fields(0*b, 2*RH[:3], 0, [g]), g.V*np.array(E), rtol=1e-12)
            g.V = 0.0
            np.testing.assert_allclose(m.port(g), port, rtol=1e-14)
            self.assertEqual(g.V, 0.0)

    def test_parts(self):
        """A second body with its own vertex array: Y of the same bodies on one vertex array, either order."""
        m0, g = cap_gap(en.flat(P, T, 1))
        Q, faces, label = np.vstack([P, 0.5*P + [2.2, 0.3, 0.1]]), *m0.parts[0][1:]

        def y(first, shared):
            m = mo.Model(2.0, [(1, 1), (2.5, 1)])
            A = en.flat(Q if shared else P, T, 1), faces, label
            B = en.flat(Q, T + len(P), 1) if shared else en.flat(Q[len(P):], T, 1), mo.Face('PEC', 0, -1)
            for part in (A, B) if first else (B, A):
                m.add(*part)
            return m.network([mo.Gap(g.a, g.b, g.nu)])[0, 0]
        ref = y(True, True)
        for first in (True, False):
            self.assertLess(abs(y(first, False)/ref - 1), 1e-10)


class Joined(unittest.TestCase):
    """Ports beside films in parts (Junctions._joined): masks and cuts follow the parts of the model."""

    def test_feed(self):
        """Feed on a resistive film (upper half sphere, cut x = 0), a PEC body between its parts in the list: Y
        of the one-part film (1e-12).  Film cut across the feed, along it, and both; masks as functions (parts
        with their own points) and as arrays."""
        Q, Tq = octasphere(2)
        c, Y, P2 = Q[Tq].mean(1), [], np.vstack([Q, 0.3*Q])
        up = c[:, 2] > 0
        feed = (lambda X: np.abs(X[:, 0]) < 1e-9, lambda x: (x[:, 0] > 0) & (np.linalg.norm(x, axis=1) > 0.5),
                lambda x: x[:, 0] < 0)
        for lab in (0*c[:, 0], c[:, 1] > 0, c[:, 0] > 0, (c[:, 0] > 0) + 2*(c[:, 1] > 0)):
            t = [Tq[up & (lab == q)] for q in np.unique(lab)]
            t.insert(1, Tq + len(Q))
            for own in (True, False):
                m = mo.Model(1.0, [(1, 1)])
                for i, ti in enumerate(t):
                    u, tu = np.unique(ti, return_inverse=True)
                    S = en.flat(P2[u], tu.reshape(-1, 3), 1) if own else en.flat(P2, ti, 1)
                    m.add(S, mo.Face('PEC', 0, -1) if i == 1 else mo.Face('GIBC', 0, 0, law=np.full((2, 2), 100.0)))
                cen = P2[np.concatenate(t)].mean(1)
                Y.append(m.network([mo.Feed(*feed) if own else mo.Feed(feed[0](P2), feed[1](cen), feed[2](cen))])[0, 0])
        self.assertLess(np.abs(np.array(Y)/Y[0] - 1).max(), 1e-12)

    def test_gap(self):
        """Gap on an interface after a coated body in 2 parts and before a film in 2 parts: Y of the model with
        both in one part (1e-12)."""
        Q, Tq = octasphere(1)
        x, y = Q[Tq].mean(1)[:, 0] > 0, []
        for cut in (False, True):
            m0, g = cap_gap(en.flat(P, T, 1))
            m = mo.Model(2.0, m0.media)
            for shift, law in (([3, 0, 0], mo.Stack([(4, 1, 0, .06)], 'PEC')), (None, None),
                               ([0, 3, 0], 2000j*np.array([[1, .3], [.3, 1]]))):
                if law is None:
                    m.add(*m0.parts[0])
                    continue
                for t in ((Tq[x], Tq[~x]) if cut else (Tq,)):
                    m.add(en.flat(0.8*Q + shift, t, 1), mo.Face('GIBC', 0, 1 if shift[1] else -1, law=law))
            y.append(m.network([mo.Gap(g.a, g.b, g.nu)])[0, 0])
        self.assertLess(abs(y[1]/y[0] - 1), 1e-12)


class Port(unittest.TestCase):
    """Scattering matrix, ports and loads, gap line fields."""

    def test_sparams(self):
        """Matched Y = 1/z0 gives S = 0, open Y = 0 gives S = 1; a reciprocal Y gives a symmetric S."""
        np.testing.assert_allclose(mo.sparams(np.eye(2)/50), 0, rtol=0, atol=1e-15)
        np.testing.assert_allclose(mo.sparams(np.zeros((2, 2))), np.eye(2), rtol=0)
        Y = np.array([[0.02 + 0.01j, -0.005j], [-0.005j, 0.03]])
        S = mo.sparams(Y)
        np.testing.assert_allclose(S, S.T, rtol=0, atol=1e-15)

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
