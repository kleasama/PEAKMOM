"""Model: fill against per-surface engine blocks, thread bits, cores against the series, stripes, Gram.
ctest model_core."""
import itertools
import unittest
import unittest.mock

import numpy as np

from testlib import P, PW, RH, T, UNIT, rel, solve     # first: skip, paths
import engine as en
import model as mo
import series as se
from geometry import icosphere, octasphere


class Octasphere(unittest.TestCase):
    def test_octant_patches(self):
        """Closed, outward, on the unit sphere; no triangle crosses a plane x_w = 0 (exact zeros); its points
        there equal the outer ring of the octant discs (octants.quarter)."""
        import octants as oc
        for level in range(4):
            n = 2**level
            P, T = octasphere(level)
            self.assertEqual((len(P), len(T)), (4*n*n + 2, 8*n*n))
            self.assertLess(np.abs(np.linalg.norm(P, axis=1) - 1).max(), 4e-16)
            E = np.concatenate([T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]])      # each edge once per direction
            self.assertEqual(len(np.unique(E, axis=0)), len(E))
            self.assertEqual({tuple(e) for e in E}, {tuple(e) for e in E[:, ::-1]})
            V = P[T]
            self.assertGreater(np.einsum('ti,ti->t', np.cross(V[:, 0], V[:, 1]), V[:, 2]).min(), 0)
            self.assertFalse(((V.min(1) < 0) & (V.max(1) > 0)).any())
            for w in range(3):
                Q = np.vstack([oc.quarter(n, w, a, b)[0] for a, b in itertools.product((1, -1), (1, -1))])
                Q = Q[np.linalg.norm(Q, axis=1) > 1 - 1e-12]
                C = P[P[:, w] == 0]
                self.assertEqual(len(C), 4*n)
                self.assertLess(np.linalg.norm(C[:, None] - Q, axis=2).min(1).max(), 1e-15)


class Fill(unittest.TestCase):
    def test_pmchwt_equals_blocks(self):
        """Two interfaces, the outer at level 2 (several row chunks): the region fill equals the PMCHWT assembled
        from engine.block calls; 1 and 3 threads bitwise."""
        k0, med = 1.1, [(1, 1), (2.0 + 0.1j, 1.2), (3.0, 1)]
        Sa, Sb = en.flat(*icosphere(2), 1), en.flat(0.6*P, T, 1)
        m = mo.Model(k0, med)
        m.add(Sa, mo.Face('PEN', 0, 1))
        m.add(Sb, mo.Face('PEN', 1, 2))
        m.build()
        Z = [np.zeros((m.N, m.N), complex, order='F') for _ in range(2)]
        for z, n in zip(Z, (1, 3)):
            en.fill(z, m.S, m.k, m.slots, m.coef, 0, n)
        self.assertTrue(np.array_equal(*Z))
        Z = Z[0]
        e = [x/mo.ETA0 for x in m.eta]
        na, nb = Sa.N, Sb.N
        W = np.zeros_like(Z)
        o = [0, na, 2*na, 2*na + nb, 2*na + 2*nb]

        def T_(r, A, B, ra, ca, sg):
            """sg [ eta L, K; -K, L/eta ] of region r between surfaces A (rows ra) and B (cols ca)."""
            for (i, j), c in {(0, 0): dict(L=e[r]), (0, 1): dict(K=1), (1, 0): dict(K=-1),
                              (1, 1): dict(L=1/e[r])}.items():
                c = {key: sg*v for key, v in c.items()}
                blk = np.zeros((A.N, B.N), complex, order='F')
                en.block(blk, A, B, m.k[r], **c)
                W[o[ra + i]:o[ra + i + 1], o[ca + j]:o[ca + j + 1]] += blk
        T_(0, Sa, Sa, 0, 0, 1)
        T_(1, Sa, Sa, 0, 0, 1)
        T_(1, Sa, Sb, 0, 2, -1)
        T_(1, Sb, Sa, 2, 0, -1)
        T_(1, Sb, Sb, 2, 2, 1)
        T_(2, Sb, Sb, 2, 2, 1)
        self.assertLess(np.abs(Z - W).max(), 1e-13*np.abs(W).max())

    def test_errors(self):
        m = mo.Model(1.0, [(1, 1)])
        m.add(en.flat(P, T, 1), mo.Face('PEC'))
        with self.assertRaises(ValueError):
            m.add(en.flat(P, T, 2), mo.Face('PEC'))
        with self.assertRaises(ValueError):
            mo.Face('PEN', 0, -1)
        m.build()
        with self.assertRaises(ValueError):
            en.fill(np.zeros((2, 2), complex), m.S, m.k, m.slots, m.coef)


class Cores(unittest.TestCase):
    """Sphere on curved p = 2 against the series: every core form, a dipole of each kind."""

    def test_cores(self):
        k0 = 1.3
        S = en.curved(P, T, 2, UNIT)
        src = [PW, mo.Dipole([0, 1.6, 0], [1, 0, 1], 'e', 1/mo.ETA0, region=0),
               mo.Dipole([1.5, 0, 0.5], [0, 1, 0], 'm', 1.0, region=0)]
        for kind, form in (('PEC', 'EFIE'), ('PEC', 'MFIE'), ('PEC', 'CFIE'), ('PMC', 'EFIE'), ('PMC', 'MFIE'),
                           ('PMC', 'CFIE')):
            m = mo.Model(k0, [(1, 1)])
            m.add(S, mo.Face(kind, 0, -1, form, 0.3))
            F = solve(m, src)[1]
            Fr = se.Layered(k0, [1.0], [(1, 1)], kind.lower(), src).far(RH)
            self.assertLess(rel(F, Fr), 3e-3, (kind, form))

    def test_far_region(self):
        """Exterior as region 1: the far field there equals that of the model with regions 0 and 1 exchanged;
        media (2, 1.5) outside, (1, 1.2) inside (2e-15; k, eta of region 0: 1.0)."""
        F, out, inner = [], (2, 1.5), (1, 1.2)
        for r, media in enumerate(([out, inner], [inner, out])):
            m = mo.Model(1.3, media)
            m.add(en.flat(P, T, 1), mo.Face('PEN', r, 1 - r))
            x = np.linalg.solve(m.fill(), m.rhs([mo.PlaneWave([0, 0, 1], [1, 0, 0], r)]))
            F.append(m.far(x, RH, r))
        self.assertLess(rel(F[1], F[0]), 1e-11)


class Matrices(unittest.TestCase):
    """Fill stripes, Gram tables, triplets."""
    k0, S = 1.3, en.curved(P, T, 2, UNIT)

    def test_stripes(self):
        """fill in stripes of 100 kB against one stripe: Z to 1e-12 (rounding; measured 2e-15) for the projected m
        (CFIE two-port wall; row stripes), for the sheet mean fields beside a projected m (closed Stack sheet,
        CFIE opaque core; row stripes) and for the sheet alone (column stripes).  Python peak memory beside Z in
        a warm fill: < 0.3 Z in stripes (measured 0.05 to 0.16), > 1 Z in one stripe (the second matrix)."""
        import tracemalloc
        P2, T2 = icosphere(2)
        S2, sheet = en.flat(P2, T2, 1), mo.Face('GIBC', 0, 0, law=mo.Stack([(2, 1, 0, 0.02)]))
        core = (en.flat(0.6*P, T, 1), mo.Face('GIBC', 0, -1, 'CFIE', law=150 - 150j))
        cases = ([(S2, mo.Face('GIBC', 0, 1, 'CFIE', 0.3, law=mo.Stack([(6, 2, 0, 0.08), (1, 1, 300, 0.004)])))],
                 [(S2, sheet), core], [(S2, sheet)])
        keep = en.STRIPE
        try:
            for parts in cases:
                Z, extra = [], []
                for en.STRIPE in (1 << 40, 100000):
                    m = mo.Model(1.3, [(1, 1), (2, 1)])
                    for S, face in parts:
                        m.add(S, face)
                    m.fill()                                              # Gram tables and LU cached
                    tracemalloc.start()
                    Z.append(m.fill())
                    extra.append(tracemalloc.get_traced_memory()[1]/Z[-1].nbytes - 1)
                    tracemalloc.stop()
                self.assertGreater(len(list(m._stripes(0))), 20)
                self.assertLess(np.abs(Z[1] - Z[0]).max(), 1e-12*np.abs(Z[0]).max())
                self.assertTrue(extra[0] > 1 and extra[1] < 0.3, extra)
        finally:
            en.STRIPE = keep

    def test_sheet_memory(self):
        """Closed Stack sheet, STRIPE 4 MB, Z 14 MB: Python peak beside Z in a warm fill < 2.5 stripes (measured 1.7;
        3.6 with column blocks of one stripe in _npsheet)."""
        import tracemalloc
        with unittest.mock.patch.object(en, 'STRIPE', 1 << 22):
            m = mo.Model(1.3, [(1, 1)])
            m.add(en.flat(*icosphere(2), 1), mo.Face('GIBC', 0, 0, law=mo.Stack([(2, 1, 0, 0.02)])))
            m.build()
            m._npops(0)                                                   # Gram tables and LU cached
            tracemalloc.start()
            Z = m.fill()
            extra = tracemalloc.get_traced_memory()[1] - Z.nbytes
            tracemalloc.stop()
        self.assertGreater(Z.nbytes, 3*(1 << 22))
        self.assertLess(extra, 2.5*(1 << 22))

    def test_gram(self):
        """Gram and mixed Gram by quadrature equal the kernel identity terms on strongly curved and on flat
        triangles (1e-13); div-div Gram: symmetric, positive semi-definite, rank p (p + 1)/2 (div RT(p) =
        P_{p-1})."""
        for p, curved in itertools.product((1, 2, 3), (True, False)):
            S = (en.curved(0.7*P + 0.1, T, p, lambda x: 0.1 + 0.7*UNIT((x - 0.1)/0.7)) if curved
                 else en.flat(0.7*P + 0.1, T, p))
            m = mo.Model(self.k0, [(1, 1)])
            m.add(S, mo.Face('PEC'))
            m.build()
            tri = np.arange(0, S.nt, 9)
            G, X, D = m._gram_tri(tri)
            for d in D:
                ev = np.linalg.eigvalsh(d)
                self.assertTrue(np.allclose(d, d.T) and ev.min() > -1e-12*ev.max())
                self.assertEqual(int(np.sum(ev > 1e-10*ev.max())), p*(p + 1)//2)
            ident = np.arange(1, m.nbf + 1, dtype=np.int32)[None]
            for i, t in enumerate(tri):
                St = en.Surface(S.x[t:t + 1], S.tab if curved else S.tab[t:t + 1], ident, m.nbf, p, curved, S.fam)
                for R, kw in ((G[i], dict(nK=0, inK=1)), (X[i], dict(K=0, iK=1))):
                    z = np.zeros((m.nbf, m.nbf), complex, order='F')
                    en.block(z, St, St, 1.0, **kw)
                    np.testing.assert_allclose(z.real, R, rtol=0, atol=1e-13*np.abs(R).max())

    def test_triplets(self):
        """_gmat (array triplets) equals a loop over the slot-row pairs on one triangle (1e-15) for all set
        pairs and q: film disc at a 3-region edge (sets share part of their triangles), plus a copy of one set
        with a second slot row on two triangles (a junction row, _jslot)."""
        import copy
        import octants as oc
        Ps, Ts = octasphere(1)
        up = Ps[Ts].mean(1)[:, 2] > 0
        m = mo.Model(2.0, [(1, 1), (2.5, 1), (4, 1)])
        for t, r in ((Ts[up], 1), (Ts[~up], 2)):
            m.add(en.flat(Ps, t, 1), mo.Face('PEN', 0, r))
        for su, sv in itertools.product((1, -1), (1, -1)):
            m.add(en.flat(*oc.quarter(2, 1, su, sv), 1), mo.Face('GIBC', 1, 2, law=mo.Stack([(6, 1, 0, 0.02)])))
        m.build()
        sets = [A for A in m.sets if A.tri is not None]
        B = copy.copy(sets[-1])
        r = np.flatnonzero((B.dof != 0).any(1))[[0, -1]]
        B.tri, B.dof = np.r_[B.tri, B.tri[r]], np.vstack([B.dof, -B.dof[r[::-1]]])
        sets.append(B)
        self.assertTrue(len(np.unique(B.tri)) < len(B.tri))
        for A, C, q in itertools.product(sets, sets, range(3)):
            M, ca, cc = m._gmat(A, C, q)
            (_, ia, sa), (_, ic, sc) = m._space(A), m._space(C)
            ref = np.zeros((len(ca), len(cc)))
            tab = m._tables(A.tri)[q]
            for i, j in itertools.product(range(len(A.tri)), range(len(C.tri))):
                if A.tri[i] == C.tri[j]:
                    for a, b in itertools.product(range(m.nbf), range(m.nbf)):
                        if ia[i, a] >= 0 and ic[j, b] >= 0:
                            ref[ia[i, a], ic[j, b]] += sa[i, a]*sc[j, b]*tab[A.tri[i], a, b]
            np.testing.assert_allclose(M.toarray().real, ref, rtol=0, atol=1e-15*max(1, np.abs(ref).max()))

    def test_fin(self):
        """Projected m on a surface with three triangles at an edge (two slot rows on one triangle): mproj equals
        G^-1 X x with G, X summed over all row pairs of each triangle (1e-12)."""
        a, b = T[0][:2]
        Pf = np.vstack([P, 0.7*(P[a] + P[b])])
        m = mo.Model(1.0, [(1, 1)])
        m.add(en.flat(Pf, np.vstack([T, [a, b, len(P)]]), 1), mo.Face('GIBC', 0, -1, 'CFIE', law=100.0))
        m.build()
        B = next(A for A in m.sets if A.proj)
        self.assertGreater(len(B.tri), len(np.unique(B.tri)))
        tab, ref = m._gram_tri(B.tri), np.zeros((2, B.N, B.N))
        for i, j in itertools.product(range(len(B.tri)), repeat=2):
            if B.tri[i] == B.tri[j]:
                for u, v in itertools.product(range(m.nbf), repeat=2):
                    if B.dof[i, u] and B.dof[j, v]:
                        s = np.sign(B.dof[i, u])*np.sign(B.dof[j, v])
                        ref[:, abs(B.dof[i, u]) - 1, abs(B.dof[j, v]) - 1] += s*tab[0][i, u, v], s*tab[1][i, u, v]
        x = np.random.default_rng(2).normal(size=m.N) + 0j
        (j, c), = B.zmap
        xj = x[m.sets[j].off:m.sets[j].off + B.N]
        self.assertLess(rel(m.mproj(x, B), c*np.linalg.solve(ref[0], ref[1] @ xj)), 1e-12)


if __name__ == '__main__':
    unittest.main()
