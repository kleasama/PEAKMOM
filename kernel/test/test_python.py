"""Python gateway: named status codes; rwg(v).T as a table; curved n x f from fh alone."""
import unittest

import numpy as np

import peakmom as pm

V = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0.0]])
W = V + [2.0, 0.3, 0.4]
SIX, FAR = (np.concatenate([v, (v[[1, 2, 0]] + v[[2, 0, 1]])/2]) for v in (V, W))
EDGE = np.array([2**0.5, 1, 1])                               # edge opposite vertex a
FH = EDGE[:, None, None]*(V[None, :, :2] - V[:, None, :2])    # (nbf, M, 2): l_a (u - u_a)
DH = np.outer(2*EDGE, np.ones(3))


class Gateway(unittest.TestCase):
    def near(self, a, b):
        self.assertLessEqual(np.linalg.norm(a - b), 1e-14*np.linalg.norm(b))

    def test_status(self):
        for status, vt, k, kw in ((pm.NULL_ARGUMENT, V, 1, dict(fam=(pm.TABLES, pm.RWG))),
                                  (pm.INVALID_ARGUMENT, V, 0, {}),
                                  (pm.NONFINITE, V, np.inf, {}),
                                  (pm.DEGENERATE, V[[0, 1, 1]], 1, {})):
            with self.assertRaises(pm.PeakmomError) as e:
                pm.tested_pair(vt, W, k, **kw)
            self.assertEqual(e.exception.status, status)
        self.assertEqual((pm.OK, pm.NULL_ARGUMENT, pm.INVALID_ARGUMENT, pm.NONFINITE, pm.DEGENERATE), (0, 1, 2, 3, 4))

    def test_rwg_table(self):
        df = np.outer(2*EDGE, np.ones(3))                     # div f_a = l_a/A, 2A = 1
        tab = (pm.rwg(V).T, df, 0*df)
        r = pm.tested_pair(V, W, 1.5, fam=(pm.TABLES, pm.RWG), tables=(tab, None))
        self.near(r['L'], pm.tested_pair(V, W, 1.5)['L'])

    def test_curved_rotated(self):
        for tab in ((FH,), (FH, DH), (FH, None)):
            for s in (0, 1):
                fam, tabs, ref = [pm.RWG]*2, [None]*2, [pm.RWG]*2
                fam[s], tabs[s], ref[s] = pm.NXTABLES, tab, pm.NXRWG
                self.near(pm.tested_pair_curved(SIX, FAR, 1.5, fam=fam, tables=tabs)['L'],
                          pm.tested_pair_curved(SIX, FAR, 1.5, fam=ref)['L'])
            a, b = (pm.point_curved(SIX, 1.5, W, fam=f, tables=g) for f, g in ((pm.NXTABLES, tab), (pm.NXRWG, None)))
            for x in b:
                self.near(a[x], b[x])
            self.near(*(pm.pw_curved(SIX, 1.5, [0, 0.6, 0.8], fam=f, tables=g)
                        for f, g in ((pm.NXTABLES, tab), (pm.NXRWG, None))))

    def test_curved_plain_needs_dh(self):
        with self.assertRaises(ValueError):
            pm.point_curved(SIX, 1.5, W, fam=pm.TABLES, tables=(FH,))


if __name__ == '__main__':
    unittest.main()
