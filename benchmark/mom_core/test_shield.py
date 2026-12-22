"""Closed GIBC shield: edge rule, block table (Table shieldtab), eliminated m, nested series.  ctest model_shield."""
import unittest

import numpy as np

from testlib import P, PW, RH, T, UNIT, rel, solve     # first: skip, paths
import engine as en
import model as mo
import series as se
from shield import check_shields

K0 = 1.3
LAW = mo.Stack([(1, 1, 100.0, 0.01)]).z(K0)
GIBC = lambda a, b, law=LAW, **q: mo.Face('GIBC', a, b, law=law, **q)


class Rule(unittest.TestCase):
    """check_shields: closed shield accepted; each other edge refused."""
    top = (P[T].mean(1)[:, 2] > 0).astype(int)

    def model(self, *parts):
        m = mo.Model(K0, [(1, 1), (2, 1), (3, 1)])
        for q in parts:
            m.add(*q)
        return m

    def test_accept(self):
        S = en.flat(P, T)
        check_shields(self.model((S, GIBC(0, 1))))
        check_shields(self.model((S, mo.Face('PEN', 0, 1)), (en.flat(0.5*P, T), GIBC(1, 2))))
        check_shields(self.model((S, [GIBC(0, 1), GIBC(0, 1, LAW.copy())], self.top)))        # equal laws: one shield
        check_shields(self.model((S, [mo.Face('PEN', 0, 1), mo.Face('PEC', 0, 1)], self.top)))  # no shield, no rule

    def test_refuse(self):
        S = en.flat(P, T)
        for other in (mo.Face('PEN', 0, 1), mo.Face('PEC', 0, 1), GIBC(0, 1, 2*LAW), GIBC(0, 2)):
            with self.assertRaisesRegex(ValueError, 'another face'):
                check_shields(self.model((S, [GIBC(0, 1), other], self.top)))
            with self.assertRaisesRegex(ValueError, 'another face'):                           # as two parts
                check_shields(self.model((en.flat(P, T[self.top == 0]), GIBC(0, 1)), (en.flat(P, T[self.top == 1]), other)))
        with self.assertRaisesRegex(ValueError, '1 triangles'):
            check_shields(self.model((en.flat(P, T[self.top == 1]), GIBC(0, 0))))
        a, b = P[T[0][:2]]
        fin = en.flat(np.array([a, b, 2*(a + b)]), np.array([[0, 1, 2]]))
        with self.assertRaisesRegex(ValueError, '3 triangles'):
            check_shields(self.model((S, GIBC(0, 1)), (fin, mo.Face('PEC', 0, 0))))


class Table(unittest.TestCase):
    def test_blocks(self):
        """PEC, GIBC, PEN spheres between the same two regions: fill equals the block table, block by block."""
        S = [en.flat(0.5*P + [d, 0, 0], T) for d in (-1.5, 0, 1.5)]
        media = [(1, 1), (2.5, 1)]
        m = mo.Model(K0, media)
        for s, f in zip(S, (mo.Face('PEC', 0, 1), GIBC(0, 1), mo.Face('PEN', 0, 1))):
            m.add(s, f)
        check_shields(m)
        R = m.fill()
        sf = [S[i] for i in (0, 0, 1, 1, 1, 1, 2, 2)]                       # J1 J2 | J1 J2 M1 M2 | J M
        o = [s.off for s in m.sets] + [m.N]
        self.assertEqual([s.kind for s in m.sets], list('JJJJMMJM'))
        Z, z = np.zeros_like(R), LAW/mo.ETA0
        J, M = [{0: 1, 2: 1, 6: 1}, {1: 1, 3: 1, 6: -1}], [{4: 1, 7: 1}, {5: 1, 7: -1}]
        for i, (eps, mu) in enumerate(media):
            k, eta = mo.medium(K0, eps, mu)
            e = eta/mo.ETA0
            add = lambda r, c, **q: en.block(Z, sf[r], sf[c], k, r0=o[r], c0=o[c], **q)
            for r, a in J[i].items():
                for c, b in J[i].items():
                    add(r, c, L=a*b*e)
                for c, b in M[i].items():
                    add(r, c, K=a*b, iK=(0.5 - i)*(r in (2, 3) and c in (4, 5)))
            for c, b in J[i].items():
                add(7, c, K=-M[i][7]*b)
            for c, b in M[i].items():
                add(7, c, L=M[i][7]*b/e)
        for r, c, g, x in ((4, 4, 1, 0), (4, 2, 0, z[0, 0]), (4, 3, 0, z[0, 1]),
                           (5, 5, 1, 0), (5, 2, 0, -z[1, 0]), (5, 3, 0, -z[1, 1])):
            add(r, c, K=0, nK=0, inK=g, iK=x)
        for i in range(8):
            for j in range(8):
                q = np.s_[o[i]:o[i + 1], o[j]:o[j + 1]]
                self.assertLess(abs(Z[q] - R[q]).max(), 1e-12*abs(R).max(), (i, j))
                self.assertEqual(Z[q].any(), R[q].any(), (i, j))


class Nested(unittest.TestCase):
    """PEN r 1, GIBC r 0.8, PEC core r 0.5, curved, level 1; stored m (EFIE) and eliminated m (CFIE, alpha 1)."""
    r, med = (1.0, 0.8, 0.5), [(1, 1), (2, 1), (1.5, 1)]

    def model(self, p, **q):
        m = mo.Model(K0, self.med)
        for a, f in zip(self.r, (mo.Face('PEN', 0, 1), GIBC(1, 2, **q), mo.Face('PEC', 2))):
            m.add(en.curved(a*P, T, p, lambda x, a=a: a*UNIT(x)), f)
        check_shields(m)
        return m

    def test_eliminate(self):
        """CFIE with alpha 1 is the Schur complement of the stored m (measured 1e-13)."""
        m = self.model(1)
        Z = m.fill()
        g = np.r_[tuple(np.arange(s.off, s.off + s.N) for s in m.sets[4:6])]
        self.assertEqual([s.kind for s in m.sets], list('JMJJMMJ'))
        k = np.setdiff1d(np.arange(m.N), g)
        A = Z[np.ix_(k, k)] - Z[np.ix_(k, g)] @ np.linalg.solve(Z[np.ix_(g, g)], Z[np.ix_(g, k)])
        self.assertLess(rel(self.model(1, ie='CFIE', alpha=1.0).fill(), A), 1e-11)

    def test_series(self):
        """Far field, E between PEN and shield, E in the shield: < 1.5 times the measured 1.3e-3, 4.8e-3, 2.4e-3."""
        ref = se.Layered(K0, list(self.r), self.med, 'pec', [PW], sheets={2: LAW})
        bare = se.Layered(K0, list(self.r), self.med, 'pec', [PW]).far(RH)
        self.assertGreater(rel(bare, ref.far(RH)), 0.1)                     # the shield matters
        for q in ({}, dict(ie='CFIE', alpha=1.0)):
            m = self.model(2, **q)
            x, F = solve(m, [PW])
            self.assertLess(rel(F, ref.far(RH)), 2e-3)
            for i, (a, b) in enumerate(((0.9, 7.2e-3), (0.65, 3.6e-3))):
                self.assertLess(rel(m.fields(x, a*RH[:8], i + 1)[0], ref.fields(a*RH[:8])[0]), b)


if __name__ == '__main__':
    unittest.main()
