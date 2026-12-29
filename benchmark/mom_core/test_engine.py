"""C engine against the library entries called one by one, and against Mie (PEC sphere).
ctest engine; exit 77 (skip) without SciPy."""
import itertools
import os
import subprocess
import sys
import unittest

import numpy as np

try:
    import scipy  # noqa: F401
except ImportError:
    sys.exit(77)

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, os.pardir, 'sphere')]
import engine as en
from engine import pm
from geometry import icosphere
from geometry import unit as UNIT

K = 1.3 + 0.05j


def surfaces():
    P, T = icosphere(0)
    return dict(f1=en.flat(P, T, 1), f2=en.flat(P, T, 2), c1=en.curved(P, T, 1, UNIT), c2=en.curved(P, T, 2, UNIT))


SURF = surfaces()


def slots(S, k, ops):
    """Per-pair blocks of the entries assembled in Python: dict op -> (N, N), with i4 terms."""
    nb, out = S.nbf, {}
    names = [o for o in ('L', 'nL', 'K', 'nK') if ops & en.OPS[o]]
    big = {o: np.zeros((S.nt*nb, S.nt*nb), complex) for o in names + ['i4K', 'i4nK']}
    m = (S.p + 1)*(S.p + 2)//2
    for t in range(S.nt):
        for s in range(S.nt):
            if S.curved:
                tab = (S.tab[:2*m*nb].reshape(nb, m, 2), S.tab[2*m*nb:].reshape(nb, m))
                b = pm.tested_pair_curved(S.x[t].reshape(6, 3), S.x[s].reshape(6, 3), k, ops, (pm.TABLES,)*2, S.p,
                                          (nb, nb), (tab, tab))
            elif S.p == 1:
                b = pm.tested_pair(S.x[t].reshape(3, 3), S.x[s].reshape(3, 3), k, ops)
            else:
                def tb(i):
                    r = S.tab[i]
                    return r[:3*m*nb].reshape(nb, m, 3), r[3*m*nb:4*m*nb].reshape(nb, m), r[4*m*nb:].reshape(nb, m)
                b = pm.tested_pair(S.x[t].reshape(3, 3), S.x[s].reshape(3, 3), k, ops, (pm.TABLES,)*2, S.p,
                                   (nb, nb), (tb(t), tb(s)))
            for o in big:
                if o in b:
                    big[o][t*nb:(t + 1)*nb, s*nb:(s + 1)*nb] = b[o]
    P = np.zeros((S.nt*nb, S.N))
    d = S.dof.ravel()
    P[np.nonzero(d)[0], np.abs(d[d != 0]) - 1] = np.sign(d[d != 0])
    for o, z in big.items():
        out[o] = P.T @ z @ P
    return out, P


class Load(unittest.TestCase):

    def test_engine_beside_library(self):
        """The engine and the kernel come from one build."""
        self.assertEqual(*(os.path.realpath(os.path.dirname(f)) for f in (en.LIB._name, pm.dll_path)))


class Block(unittest.TestCase):
    def test_node_shape(self):
        """The binding refuses nodes, points and directions stored by columns (3, n), and other sizes."""
        x = np.arange(18.0).reshape(6, 3)
        T, d = x[[0, 1, 5]] + np.eye(3), np.array([[0, 0, 1.0]])
        for f, v, q in ((pm.pw_curved, x.T, d), (pm.pw_curved, x[:3], d), (pm.point_curved, x.T, d),
                        (pm.pw_moments, x, d), (pm.point_moments, T, x.T), (pm.point_curved, x, x.T),
                        (pm.pw_moments, T, d.T), (pm.point_moments, T, x.ravel())):
            with self.subTest(f=f.__name__, v=v.shape, q=q.shape), self.assertRaises(ValueError):
                f(v, 1.0, q)
        for a, b in ((x.T, x), (x, x.T)):
            with self.assertRaises(ValueError):
                pm.tested_pair_curved(a, b, 1.0)
        one, row = (pm.point_moments(v, 1.0, q)['S'] for v, q in ((T, 9*d[0]), (T.ravel(), 9*d)))
        np.testing.assert_array_equal(one, row)

    def check(self, S, ops, coef, ident):
        ref, _ = slots(S, K, ops)
        want = sum(c*ref[o] for o, c in coef.items()) + sum(c*ref[o] for o, c in ident.items())
        n = S.N
        Z = np.zeros((n + 3, n + 5), complex, order='F')
        en.block(Z, S, S, K, r0=3, c0=5, iK=ident.get('i4K', 0), inK=ident.get('i4nK', 0), **coef)
        self.assertEqual(np.abs(Z[:3]).max() + np.abs(Z[:, :5]).max(), 0)          # offsets: nothing outside
        self.assertLess(np.abs(Z[3:, 5:] - want).max(), 1e-13*np.abs(want).max())
        return Z

    def test_mid_nodes(self):
        """Curved nodes (6, 3): mid node 3 + l on the edge opposite vertex l, the order of the kernel."""
        for name in ('c1', 'c2'):
            S = SURF[name]
            x = S.x.reshape(-1, 6, 3)
            want = UNIT((x[:, [1, 2, 0]] + x[:, [2, 0, 1]]).reshape(-1, 3)).reshape(-1, 3, 3)
            self.assertLess(np.abs(x[:, 3:] - want).max(), 1e-14)
            mid = S.mesh.y(np.arange(S.nt), np.array([[0.5, 0.5], [0, 0.5], [0.5, 0]]))
            self.assertLess(np.abs(mid - want).max(), 1e-14)

    def test_blocks(self):
        """Flat RWG (all four operators, both i4 terms), flat tables, curved."""
        for name, ops, coef, ident in (('f1', 15, dict(L=2 - 1j, nL=0.3, K=-0.7j, nK=1.1), {'i4K': 0.25, 'i4nK': 0.5j}),
                                       ('f2', 9, dict(L=0.4 + 0.2j, nK=1.0), {'i4nK': 0.5}),
                                       ('c1', 5, dict(L=1.0, K=0.6 - 0.1j), {})):
            with self.subTest(name):
                self.check(SURF[name], ops, coef, ident)

    def test_two_surfaces_accumulate(self):
        """T != S (radius 1.5 vs 1): blocks of the outer rows against the inner columns add into Z."""
        P, T = icosphere(0)
        A, B = en.flat(1.5*P, T, 1), SURF['f1']
        Z = np.ones((A.N, B.N), complex, order='F')
        en.block(Z, A, B, K, L=1.0)
        en.block(Z, A, B, K, L=-1.0)
        self.assertLess(np.abs(Z - 1).max(), 1e-15)
        ref = np.zeros((A.N, B.N), complex)
        for t in range(A.nt):
            for s in range(B.nt):
                b = pm.tested_pair(A.x[t].reshape(3, 3), B.x[s].reshape(3, 3), K)['L']
                for i in range(3):
                    for j in range(3):
                        a, c = A.dof[t, i], B.dof[s, j]
                        ref[abs(a) - 1, abs(c) - 1] += np.sign(a)*np.sign(c)*b[i, j]
        Z[:] = 0
        en.block(Z, A, B, K, L=1.0)
        self.assertLess(np.abs(Z - ref).max(), 1e-14*np.abs(ref).max())

    def threaded(self, S):
        """Fill with 1 and 3 threads; bitwise equal."""
        Z = [np.zeros((S.N, S.N), complex, order='F') for _ in range(2)]
        for z, n in zip(Z, (1, 3)):
            en.block(z, S, S, K, L=1.0, nK=0.5, inK=0.25, nthreads=n)
        self.assertTrue(np.array_equal(*Z))
        return Z[0]

    def test_threads_bitwise(self):
        self.threaded(SURF['c2'])

    def test_chunks(self):
        """Many row chunks (level 2, p 2): rows of the interior unknowns of the first and last triangles equal
        the entries called one by one; 1 and 3 threads bitwise."""
        P, T = icosphere(2)
        S = en.flat(P, T, 2)
        Z = self.threaded(S)
        m, nb = 6, S.nbf

        def tb(i):
            r = S.tab[i]
            return r[:3*m*nb].reshape(nb, m, 3), r[3*m*nb:4*m*nb].reshape(nb, m), r[4*m*nb:].reshape(nb, m)
        for t in (0, S.nt - 1):
            ref = np.zeros((nb, S.N), complex)
            for s in range(S.nt):
                b = pm.tested_pair(S.x[t].reshape(3, 3), S.x[s].reshape(3, 3), K, 9, (pm.TABLES,)*2, 2, (nb, nb),
                                   (tb(t), tb(s)))
                v = b['L'] + 0.5*b['nK'] + 0.25*b['i4nK']
                d = S.dof[s]
                ref[:, np.abs(d[d != 0]) - 1] += v[:, d != 0]*np.sign(d[d != 0])
            d = S.dof[t]
            own = [a for a in range(nb) if d[a] and np.count_nonzero(np.abs(S.dof) == abs(d[a])) == 1]
            self.assertEqual(len(own), 2)
            got = Z[np.abs(d[own]) - 1]*np.sign(d[own])[:, None]
            self.assertLess(np.abs(got - ref[own]).max(), 1e-13*np.abs(ref[own]).max())

    def test_errors(self):
        S, C = SURF['f1'], SURF['c1']
        with self.assertRaises(RuntimeError):                     # flat rows against curved columns
            en.block(np.zeros((S.N, C.N), complex, order='F'), S, C, K, L=1.0)
        with self.assertRaises(ValueError):
            en.block(np.zeros((S.N, S.N), complex), S, S, K, L=1.0)
        with self.assertRaises(ValueError):
            en.block(np.zeros((S.N, S.N), complex, order='F'), S, S, K, L=1.0, iK=0.5)
        with self.assertRaises(RuntimeError):                     # curved, |k| d > 16
            en.block(np.zeros((C.N, C.N), complex, order='F'), C, C, 40.0, L=1.0)

    def test_status(self):
        """A degenerate triangle (status 4) and a NaN triangle (3): the largest status, not 4 | 3 = 7."""
        x = SURF['f1'].x.copy()
        x[3, 3:6], x[7, 0] = x[3, :3], np.nan
        S = SURF['f1']
        with self.assertRaisesRegex(RuntimeError, 'status 4$'):
            en.block(np.zeros((S.N, S.N), complex, order='F'), en.Surface(x, S.tab, S.dof, S.N, 1, False, pm.RWG),
                     S, K, L=1.0)


class Input(unittest.TestCase):
    """Sizes and types at the engine calls: an error or a correct result, no write outside an array."""

    def test_empty(self):
        """No directions, no points, no triangles: empty results (was a division by zero, SIGFPE)."""
        S, none = SURF['f1'], np.zeros((0, 3))
        self.assertEqual(en.pw(S, K, none).shape, (S.N, 3, 0))
        self.assertEqual(en.point(S, K, none)['Phi'].shape, (S.N, 0))
        E = en.Surface(S.x[:0], S.tab[:0], S.dof[:0], 0, 1, False, pm.RWG)
        Z = np.zeros((S.N, S.N), complex, order='F')
        en.block(Z, S, E, K, L=1.0)
        en.block(Z, E, S, K, L=1.0)
        self.assertFalse(Z.any())

    def test_surface(self):
        """Tables of any real type are converted; wrong sizes, an unknown above N, p above 3 and calls that need
        tables that the surface has not are refused; the arrays cannot be exchanged (the engine holds their
        addresses)."""
        S, C = SURF['f1'], SURF['c1']
        base = dict(x=S.x, tab=S.tab, dof=S.dof, N=S.N, p=1, curved=False, fam=pm.RWG)
        mk = lambda **kw: en.Surface(**{**base, **kw})
        half = mk(tab=S.tab.astype(np.float32))
        self.assertLess(np.abs(en.pw(half, K, [0, 0, 1]) - en.pw(S, K, [0, 0, 1])).max(), 1e-6)
        for kw in (dict(x=S.x[1:]), dict(tab=S.tab[1:]), dict(N=S.N - 1), dict(tab=None, fam=pm.TABLES),
                   dict(x=C.x[1:], tab=C.tab, curved=True), dict(x=C.x, curved=True),
                   dict(x=C.x, tab=None, curved=True)):
            with self.assertRaises(ValueError, msg=str(list(kw))):
                mk(**kw)
        bare, cur = mk(tab=None), np.zeros(S.N)
        for call in (lambda: en.pw(bare, K, [0, 0, 1]), lambda: en.point(bare, K, [0, 0, 3]),
                     lambda: en.near(bare, K, cur, [0, 0, 3]), lambda: en.far(bare, K, cur, [0, 0, 1])):
            with self.assertRaisesRegex(ValueError, 'without tables'):
                call()
        for surface in (en.flat, en.curved):
            with self.assertRaisesRegex(ValueError, 'p 4', msg=surface):
                surface(S.P, S.T, 4)
        for name in ('x', 'tab', 'dof'):
            with self.assertRaises(AttributeError):
                setattr(bare, name, S.x)

    def test_block(self):
        S = SURF['f1']
        z = lambda n, m=None: np.zeros((n, m or n), complex, order='F')
        ro = z(S.N)
        ro.flags.writeable = False
        for Z, kw in ((z(S.N - 1), {}), (z(S.N, S.N - 1), {}), (z(S.N), dict(r0=1)), (z(S.N), dict(c0=1)),
                      (z(S.N), dict(r0=-1)), (ro, {}), (z(S.N).real, {})):
            with self.assertRaises(ValueError, msg=(Z.shape, kw)):
                en.block(Z, S, S, K, L=1.0, **kw)

    def test_fill(self):
        S, n = SURF['f1'], SURF['f1'].N
        tri, cls = np.arange(S.nt), np.zeros(S.nt, int)
        far = S.dof.copy()
        far[0, 0] = n + 1
        coef, Z = np.zeros((1, 1, 1, 12), complex), lambda m=n: np.zeros((m, m), complex, order='F')
        ok = dict(Z=Z(), k=[K], slots=[(tri, cls, S.dof)], coef=coef, Z2=Z())
        en.fill(S=S, **ok)
        two = np.arange(n)
        two[1] = 0
        for bad in (dict(Z=Z(n - 1)), dict(k=[K, K]), dict(coef=coef[..., :6]), dict(coef=np.zeros((1, 1, 2, 12))),
                    dict(coef=coef[0]), dict(slots=[(tri + 1, cls, S.dof)]), dict(slots=[(tri, cls + 1, S.dof)]),
                    dict(slots=[(tri, cls - 1, S.dof)]), dict(slots=[(tri, cls[1:], S.dof)]),
                    dict(slots=[(tri, cls, S.dof[:, :2])]), dict(slots=[(tri, cls, far)]), dict(Z2=Z(n - 1)),
                    dict(cmap=two), dict(rmap=two[1:]), dict(rows=[[-1, 2]]), dict(cols=[[-1, 2]])):
            with self.assertRaises(ValueError, msg=str(list(bad))):
                en.fill(S=S, **{**ok, **bad})

    def test_project(self):
        import scipy.sparse as sp
        n, E = 6, sp.eye(6).tocsr()
        G, Z = en.Gram(E), lambda r, c: np.zeros((r, c), complex, order='F')
        ok = dict(X=E, Zm=Z(4, n + 1), moff=1, Z=Z(5, n + 2), terms=[(2, 1.0)], rows=[0, 4, 2, 3])
        G.project(**ok)
        for bad in (dict(X=E[:5]), dict(moff=2), dict(moff=-1), dict(terms=[(3, 1.0)]), dict(terms=[(-1, 1.0)]),
                    dict(rows=[0, 5, 2, 3]), dict(rows=[0, 0, 2, 3]), dict(rows=[0, 1]),
                    dict(rows=None, Z=Z(3, n + 2))):
            with self.assertRaises(ValueError, msg=str(list(bad))):
                G.project(**{**ok, **bad})


class Unknowns(unittest.TestCase):
    """Open edges, junctions and orientation of the unknown map (rt.edge_dof)."""
    P = 2*np.array([[0, 0, 0], [1, 0, 0], [0.5, 1, 0], [0.5, -1, 0], [0.5, 0, 1.0], [0.5, 0, -1.0]])

    def entries(self, S):
        """Signed (unknown, triangle) entries of dof and extra rows."""
        out = [(int(d), t) for t in range(S.nt) for d in S.dof[t] if d]
        return out + [(int(d), t) for t, row in zip(*S.extra) for d in row if d]

    def test_junction(self):
        T4 = np.array([[0, 1, 2], [1, 0, 3], [0, 1, 4], [1, 0, 5]])  # m triangles at edge 0-1
        for m, S in [(m, f(self.P, T4[:m], 1)) for m in (3, 4) for f in (en.flat, en.curved)]:
            self.assertEqual((S.N, len(S.extra[0])), (m - 1, m - 2))   # m - 1 unknowns; open edges none
            e = self.entries(S)
            for n in range(1, m):                                       # each unknown: one +, one - side
                self.assertEqual(sorted(np.sign(d) for d, _ in e if abs(d) == n), [-1, 1])
            self.assertTrue(np.all(S.extra[0] == 0))
            np.testing.assert_allclose(S.flux, 1.0 if S.curved else 2.0, rtol=1e-14)   # flat: edge length
            with self.assertRaises(ValueError):
                en.far(S, K, np.ones(S.N), [[0, 0, 1.0]])
            with self.assertRaises(ValueError):
                en.block(np.zeros((S.N, S.N), complex, order='F'), S, S, K, L=1.0)

    def test_orientation(self):
        for T in ([[0, 1, 2], [1, 0, 3]], [[0, 1, 2], [0, 1, 3]]):      # opposite and equal edge directions
            S = en.flat(self.P, np.array(T), 2)
            self.assertEqual(S.N, 2 + 2*2)                               # p = 2: 2 interior per triangle
            self.assertEqual(sorted(d for d, _ in self.entries(S) if abs(d) <= 2), [-2, -1, 1, 2])
            q = [S.dof[t, 4:6] for t in range(2)]                     # p = 2: q runs along the edge
            self.assertTrue(np.array_equal(q[0], -q[1] if T[1][0] == 0 else -q[1][::-1]))


DIRS = np.array([[0, 0, 1.0], [0.6, 0, 0.8], [0, -1.0, 0], [0.48, 0.6, 0.64]])


class PlaneWave(unittest.TestCase):
    def ref(self, S, d, rot):
        """(N, 3, nd) from the per-triangle entries."""
        nb, m = S.nbf, (S.p + 1)*(S.p + 2)//2
        out = np.zeros((S.N, 3, len(d)), complex)
        for t in range(S.nt):
            if S.curved:
                tab = (S.tab[:2*m*nb].reshape(nb, m, 2), S.tab[2*m*nb:].reshape(nb, m))
                v = np.transpose(pm.pw_curved(S.x[t].reshape(6, 3), K, d, pm.TABLES, S.p, nb, tab, rot), (1, 2, 0))
            else:
                P = pm.pw_moments(S.x[t].reshape(3, 3), K, d, p=S.p)                   # (nd, m)
                fk = S.tab[t, :3*m*nb].reshape(nb, m, 3)
                v = np.einsum('ajc,dj->acd', fk, P)
                if rot:
                    v = np.cross(S.n[t][None, :, None], v, axis=1)
            for a in range(nb):
                i = S.dof[t, a]
                out[abs(i) - 1] += np.sign(i)*v[a]
        return out

    def test_pw(self):
        for name, rot in itertools.product(('f1', 'f2', 'c2'), (False, True)):
            S = SURF[name]
            got, want = en.pw(S, K, DIRS, rot), self.ref(S, DIRS, rot)
            self.assertLess(np.abs(got - want).max(), 1e-14*np.abs(want).max(), (name, rot))

    def test_far_is_pw_times_currents(self):
        rng = np.random.default_rng(1)
        rhat = rng.normal(size=(70, 3))                            # more than one block of 32
        rhat /= np.linalg.norm(rhat, axis=1)[:, None]
        for name in ('f2', 'c1'):
            S = SURF[name]
            cur = rng.normal(size=(S.N, 2)) + 1j*rng.normal(size=(S.N, 2))
            got = en.far(S, K, cur, rhat)
            want = np.einsum('icd,ij->djc', en.pw(S, K, -rhat), cur)
            self.assertLess(np.abs(got - want).max(), 1e-13*np.abs(want).max(), name)
            self.assertTrue(np.array_equal(got, en.far(S, K, cur, rhat, nthreads=3)))


PTS = np.array([[0.1, 0.2, -0.1], [0, 0, 2.0], [1.4, -0.3, 0.5]] + [[0.05*i, 0.3, 0.1] for i in range(16)])


class Near(unittest.TestCase):
    def ref(self, S, pts, rot=False):
        """Potentials of each unknown (N, ...) from the per-triangle entries; rot: of n x f."""
        nb, m, n = S.nbf, (S.p + 1)*(S.p + 2)//2, len(pts)
        A, G, C = (np.zeros((S.N, n, 3), complex) for _ in range(3))
        Phi = np.zeros((S.N, n), complex)
        for t in range(S.nt):
            if S.curved:
                tab = (S.tab[:2*m*nb].reshape(nb, m, 2), S.tab[2*m*nb:].reshape(nb, m))
                q = pm.point_curved(S.x[t].reshape(6, 3), K, pts, pm.NXTABLES if rot else pm.TABLES, S.p, nb, tab)
                a, ph, g, c = (np.swapaxes(q[x], 0, 1) for x in ('A', 'Phi', 'gradPhi', 'C'))
            else:
                q = pm.point_moments(S.x[t].reshape(3, 3), K, pts, p=S.p)
                s, gs = q['S'], np.moveaxis(q['gradS'], 0, -1).swapaxes(0, 1)   # S (m, n) -> gs (n, m, 3)
                fk = S.tab[t, :3*m*nb].reshape(nb, m, 3)
                df = S.tab[t, 3*m*nb:4*m*nb].reshape(nb, m)
                if rot:
                    fk, df = np.cross(S.n[t], fk), S.tab[t, 4*m*nb:].reshape(nb, m)
                a = np.einsum('ajc,jn->anc', fk, s)
                ph = np.einsum('aj,jn->an', df, s)
                g = np.einsum('aj,njc->anc', df, gs)
                c = np.cross(gs[None], fk[:, None], axis=3).sum(2)
            for b in range(nb):
                i = S.dof[t, b]
                sg = np.sign(i)
                A[abs(i) - 1] += sg*a[b]
                G[abs(i) - 1] += sg*g[b]
                C[abs(i) - 1] += sg*c[b]
                Phi[abs(i) - 1] += sg*ph[b]
        return A, Phi, G, C

    def test_point_and_near(self):
        rng = np.random.default_rng(2)
        for name in ('f1', 'f2', 'c2'):
            S = SURF[name]
            for rot in (True, False):                            # the last ones serve near below
                A, Phi, G, C = self.ref(S, PTS, rot)
                q = en.point(S, K, PTS, rot=rot)
                for got, want in ((q['A'], A), (q['gradPhi'], G), (q['C'], C)):
                    self.assertLess(np.abs(np.transpose(got, (0, 2, 1)) - want).max(), 1e-13*np.abs(want).max(), name)
                self.assertLessEqual(np.abs(q['Phi'] - Phi).max(), 1e-13*np.abs(A).max(), name)
            cur = rng.normal(size=(S.N, 3)) + 1j*rng.normal(size=(S.N, 3))
            r = en.near(S, K, cur, PTS)
            self.assertLess(np.abs(r['C'] - np.einsum('inc,ij->njc', C, cur)).max(), 1e-12*np.abs(C).max()*S.N)
            self.assertLess(np.abs(r['Phi'] - np.einsum('in,ij->nj', Phi, cur)).max(), 1e-12*np.abs(Phi).max()*S.N)
            r3 = en.near(S, K, cur, PTS, nthreads=3)
            self.assertTrue(all(np.array_equal(r[x], r3[x]) for x in r))

    def test_chunks(self):
        """pw (2000 directions) and point (600 points) on 320 triangles take 2 triangle chunks: equal to
        two single-chunk calls on halves; 1 and 3 threads bitwise."""
        P, T = icosphere(2)
        S = en.flat(P, T, 1)
        x = np.random.default_rng(3).normal(size=(2000, 3))
        d, pts = x/np.linalg.norm(x, axis=1)[:, None], 3*x[:600]/np.linalg.norm(x[:600], axis=1)[:, None]
        w = en.pw(S, K, d, nthreads=1)
        self.assertTrue(np.array_equal(w, en.pw(S, K, d, nthreads=3)))
        h = np.concatenate([en.pw(S, K, d[:1000]), en.pw(S, K, d[1000:])], 2)
        self.assertLess(np.abs(w - h).max(), 1e-14*np.abs(h).max())
        q, q3 = en.point(S, K, pts, nthreads=1), en.point(S, K, pts, nthreads=3)
        self.assertTrue(all(np.array_equal(q[k], q3[k]) for k in q))
        h = [en.point(S, K, pts[:300]), en.point(S, K, pts[300:])]
        for k in q:
            want = np.concatenate([h[0][k], h[1][k]], -1)
            self.assertLess(np.abs(q[k] - want).max(), 1e-14*np.abs(want).max(), k)

    def test_duality(self):
        """E of M equals -eta H of J = M/eta; H of M equals E of J = M/eta, over eta."""
        S, eta = SURF['f2'], 2.0 - 0.3j
        M = np.random.default_rng(3).normal(size=S.N)*(1 + 0.5j)
        Em, Hm = en.fields(S, K, eta, None, M, PTS)
        Ej, Hj = en.fields(S, K, eta, M/eta, None, PTS)
        self.assertLess(np.abs(Em + eta*Hj).max(), 1e-12*np.abs(Em).max())
        self.assertLess(np.abs(Hm - Ej/eta).max(), 1e-12*np.abs(Hm).max())


class Fill(unittest.TestCase):
    """Region fill against block, and its stripe outputs Z2 against the full matrices."""

    def test_fill(self):
        S = SURF['c2']
        sl = [(np.arange(S.nt), np.zeros(S.nt, int), S.dof)]
        c = np.zeros((1, 1, 1, 6), complex)
        c[..., 0], c[..., 2] = 1.0 + 0.2j, 0.5 - 0.3j
        Z, ref = (np.zeros((S.N, S.N), complex, order='F') for _ in range(2))
        en.fill(Z, S, [K], sl, c)
        en.block(ref, S, S, K, L=1.0 + 0.2j, K=0.5 - 0.3j)
        self.assertTrue(np.array_equal(Z, ref))
        c2 = np.concatenate([c, c], -1)
        Z3, Z4 = (np.zeros((S.N, S.N), complex, order='F') for _ in range(2))
        en.fill(Z3, S, [K], sl, c2, Z2=Z4)
        self.assertTrue(np.array_equal(Z3, Z) and np.array_equal(Z4, Z))
        with self.assertRaises(ValueError):
            en.fill(Z3, S, [K], sl, c2, Z2=np.zeros((S.N, S.N), complex))
        with self.assertRaises(ValueError):             # coefficients of a Z2 that is not there
            en.fill(Z3, S, [K], sl, c2)

    def test_fill_stripes(self):
        """Row ranges and a row stripe Z2 (rmap): the stripes give the full Z (bitwise) and Z2 (1e-14); a row out of
        rmap is not written; a short Z2 is refused."""
        S = SURF['c2']
        sl = [(np.arange(S.nt), np.zeros(S.nt, int), S.dof)]
        c = np.zeros((1, 1, 1, 12), complex)
        c[..., 0], c[..., 6], c[..., 8] = 1.0, 0.3, 1j
        Z, Z2, Y, Y2 = (np.zeros((S.N, S.N), complex, order='F') for _ in range(4))
        en.fill(Z, S, [K], sl, c, Z2=Z2)
        cut = [0, 1, S.nt//3, S.nt]
        for g0, g1 in zip(cut, cut[1:]):
            u = np.unique(np.abs(S.dof[g0:g1])) - 1
            rmap = np.full(S.N, -1)
            rmap[u] = np.arange(len(u))
            st = np.zeros((len(u), S.N), complex, order='F')
            en.fill(Y, S, [K], sl, c, Z2=st, rows=[(g0, g1)], rmap=rmap)
            Y2[u] += st
        self.assertTrue(np.array_equal(Y, Z))
        self.assertLess(np.abs(Y2 - Z2).max(), 1e-14*np.abs(Z2).max())      # partial row sums: rounding
        self.assertGreater(np.abs(Z2 - 0.3*Z).max(), 0.01*np.abs(Z).max())   # Z2 has its own coefficients
        rmap = np.full(S.N, -1)
        rmap[5] = 0
        st = np.zeros((1, S.N), complex, order='F')
        en.fill(np.zeros_like(Z), S, [K], sl, c, Z2=st, rmap=rmap)
        self.assertTrue(np.array_equal(st[0], Z2[5]))
        with self.assertRaises(ValueError):
            en.fill(Y, S, [K], sl, c, Z2=np.zeros((2, S.N), complex, order='F'), rmap=np.arange(S.N))

    def test_fill_columns(self):
        """Source ranges and a column stripe Z2 (cols, cmap) beside a row map: the stripes give the full Z and Z2
        (1e-14: the sums of one entry come from two stripes); a column out of cmap is not written; a short map and
        a narrow Z2 are refused."""
        S = SURF['c2']
        sl = [(np.arange(S.nt), np.zeros(S.nt, int), S.dof)]
        c = np.zeros((1, 1, 1, 12), complex)
        c[..., 0], c[..., 6], c[..., 8] = 1.0, 0.3, 1j
        Z, Z2, Y, Y2 = (np.zeros((S.N, S.N), complex, order='F') for _ in range(4))
        en.fill(Z, S, [K], sl, c, Z2=Z2)
        v = np.arange(3, S.N, 2)                                         # rows kept in the stripe
        rmap = np.full(S.N, -1)
        rmap[v] = np.arange(len(v))
        cut = [0, 1, S.nt//3, S.nt]
        for g0, g1 in zip(cut, cut[1:]):
            u = np.unique(np.abs(S.dof[g0:g1])) - 1
            cmap = np.full(S.N, -1)
            cmap[u] = np.arange(len(u))
            st = np.zeros((len(v), len(u)), complex, order='F')
            en.fill(Y, S, [K], sl, c, Z2=st, rmap=rmap, cols=[(g0, g1)], cmap=cmap)
            Y2[np.ix_(v, u)] += st
        self.assertLess(np.abs(Y - Z).max(), 1e-14*np.abs(Z).max())
        self.assertLess(np.abs(Y2[v] - Z2[v]).max(), 1e-14*np.abs(Z2).max())
        self.assertFalse(Y2[::2].any() or Y2[1].any())
        cmap = np.full(S.N, -1)
        cmap[7] = 0
        st = np.zeros((S.N, 1), complex, order='F')
        en.fill(np.zeros_like(Z), S, [K], sl, c, Z2=st, cmap=cmap)
        self.assertTrue(np.array_equal(st[:, 0], Z2[:, 7]))
        for bad in (dict(cmap=np.arange(S.N - 1)),
                    dict(cmap=np.arange(S.N), Z2=np.zeros((S.N, 2), complex, order='F'))):
            with self.assertRaises(ValueError):
                en.fill(Y, S, [K], sl, c, **{'Z2': st, **bad})

    def test_identity_self_pairs(self):
        """An operator that only its identity term needs is taken for same-triangle pairs only: the entry gets K
        in nt of nt^2 calls, and Z equals the block with K on every pair at coefficient 0."""
        import ctypes as ct
        S = SURF['f2']
        sl = [(np.arange(S.nt), np.zeros(S.nt, int), S.dof)]
        c = np.zeros((1, 1, 1, 6), complex)
        c[..., 0], c[..., 4] = 1.0, 0.5                                  # L and i4K
        seen = []
        proto = ct.CFUNCTYPE(ct.c_int, *([ct.c_void_p]*2 + [ct.c_double]*2 + [ct.c_int]*5 + [ct.c_void_p]*6
                                         + [ct.c_int]*2 + [ct.c_void_p]*6))

        def count(*a):
            seen.append(a[15])
            return pm._pair(*a)
        cb, keep = proto(count), en._ENTRIES.pair
        Z, ref = (np.zeros((S.N, S.N), complex, order='F') for _ in range(2))
        try:
            en._ENTRIES.pair = ct.cast(cb, ct.c_void_p)
            en.fill(Z, S, [K], sl, c, nthreads=1)
        finally:
            en._ENTRIES.pair = keep
            en.threads(0)
        self.assertEqual((len(seen), seen.count(5), seen.count(1)), (S.nt**2, S.nt, S.nt**2 - S.nt))
        en.block(ref, S, S, K, L=1.0, K=0.0, iK=0.5)
        self.assertTrue(np.array_equal(Z, ref))
        self.assertGreater(np.abs(Z - slots(S, K, 1)[0]['L']).max(), 0.1)   # the identity term is in Z

    def test_identity_alone(self):
        """A region with identity terms only (after one with L, which leaves data in the buffer): the pairs of
        different triangles add zero."""
        S = SURF['f1']
        sl = [(np.arange(S.nt), np.zeros(S.nt, int), S.dof)]*2
        c = np.zeros((2, 1, 1, 6), complex)
        c[0, ..., 0], c[1, ..., 4] = 1.0, 0.5
        Z, ref = (np.zeros((S.N, S.N), complex, order='F') for _ in range(2))
        en.fill(Z, S, [K, K], sl, c)
        en.block(ref, S, S, K, L=1.0)
        en.block(ref, S, S, K, K=0.0, iK=0.5)
        self.assertLess(np.abs(Z - ref).max(), 1e-14*np.abs(ref).max())

    def test_fill_several(self):
        """Several Z2 in one pass equal one fill each (bitwise); a stripe with zero coefficients stays zero."""
        S = SURF['c2']
        sl = [(np.arange(S.nt), np.zeros(S.nt, int), S.dof)]
        c = np.zeros((1, 1, 1, 24), complex)
        c[..., 0], c[..., 6], c[..., 9], c[..., 12] = 1.0, 0.3, 1j, 2.0
        Z, A, B, C = (np.zeros((S.N, S.N), complex, order='F') for _ in range(4))
        en.fill(Z, S, [K], sl, c, Z2=[A, B, C])
        for i, z in enumerate((A, B, C)):
            Y, Y2 = (np.zeros((S.N, S.N), complex, order='F') for _ in range(2))
            en.fill(Y, S, [K], sl, np.concatenate([c[..., :6], c[..., 6 + 6*i:12 + 6*i]], -1), Z2=Y2)
            self.assertTrue(np.array_equal(Y, Z) and np.array_equal(Y2, z))
        self.assertFalse(C.any())
        self.assertGreater(np.abs(B).max(), 0.1*np.abs(Z).max())
        with self.assertRaises(ValueError):
            en.fill(Z, S, [K], sl, c, Z2=[A, np.zeros((2, S.N), complex, order='F')])


class GramFill(unittest.TestCase):
    def test_ordering(self):
        """Gram LU of the RT(1) sphere, 480 unknowns: entries of L + U below 0.7 of the SciPy default ordering
        (measured 0.57)."""
        import scipy.sparse.linalg as sl

        import model as mo
        P, T = icosphere(2)
        m = mo.Model(1.0, [(1, 1)])
        m.add(en.flat(P, T, 1), mo.Face('PEC', 0, -1))
        m.build()
        G = m._gmat(m.sets[0], m.sets[0], 0)[0]
        lu = sl.splu(G.real.copy())
        c = en.Gram(G)._keep
        self.assertLess(len(c[2]) + len(c[5]), 0.7*(lu.L.nnz + lu.U.nnz))


class GramSolve(unittest.TestCase):
    """en.Gram (sparse LU in the engine) against SciPy: solve of one and of several right-hand sides, B kept;
    project Z[rows, off + j] += c (Zm G^-1 X)_j, other rows untouched; any thread count gives the same bits."""

    def test_solve_project(self):
        import scipy.sparse as sp
        import scipy.sparse.linalg as sl
        rng = np.random.default_rng(3)
        n = 150
        A = sp.random(n, n, 0.03, random_state=1)
        G = A @ A.T + 3*sp.kron(sp.eye(n//2), [[0, 1], [1, 0]])          # small diagonal: the LU exchanges rows
        G, X = G.tocsc(), sp.random(n, n, 0.03, random_state=2)
        F, lu = en.Gram(G.astype(complex)), sl.splu(G.astype(complex))
        self.assertFalse(np.array_equal(*F._keep[7:]))
        B = rng.normal(size=(n, 5)) + 1j*rng.normal(size=(n, 5))
        B0 = B.copy()
        for rhs in (B, B[:, 0], np.asfortranarray(B)):
            np.testing.assert_allclose(F.solve(rhs), lu.solve(np.array(rhs)), rtol=1e-12)
        self.assertTrue(np.array_equal(B, B0))
        Zm = np.asfortranarray(rng.normal(size=(37, n + 5)) + 1j*rng.normal(size=(37, n + 5)))
        rows = rng.permutation(50)[:37]
        W = (X.T @ lu.solve(np.ascontiguousarray(Zm[:, 5:].T))).T
        out = []
        for thr in (1, 3):
            Z = np.zeros((50, 2*n + 9), complex, order='F')
            F.project(X, Zm, 5, Z, [(3, 2.0), (n + 9, 1 - 1j)], rows, thr)
            out.append(Z)
        en.threads(0)
        self.assertTrue(np.array_equal(*out))
        np.testing.assert_allclose(Z[rows, 3:3 + n], 2*W, rtol=0, atol=1e-12)
        np.testing.assert_allclose(Z[rows, n + 9:], (1 - 1j)*W, rtol=0, atol=1e-12)
        self.assertFalse(Z[np.setdiff1d(np.arange(50), rows)].any() or Z[:, :3].any())
        Y = np.zeros((37, n), complex, order='F')
        F.project(X, Zm, 5, Y, [(0, 1.0)])                               # rows None: the same rows
        np.testing.assert_allclose(Y, W, rtol=0, atol=1e-12)
        with self.assertRaises(ValueError):
            F.project(X, np.ascontiguousarray(Zm), 5, Y, [(0, 1.0)])


class Solve(unittest.TestCase):
    def test_in_place(self):
        """x of Z x = b (one and two right-hand sides) equals NumPy's; LU overwrites Z; C order refused."""
        rng = np.random.default_rng(1)
        A = rng.normal(size=(40, 40)) + 1j*rng.normal(size=(40, 40)) + 10*np.eye(40)
        b = rng.normal(size=(40, 2)) + 0j
        for rhs in (b[:, 0], b):
            Z = np.asfortranarray(A)
            x = en.solve(Z, rhs)
            np.testing.assert_allclose(x, np.linalg.solve(A, rhs), rtol=1e-12)
            self.assertFalse(np.array_equal(Z, A))                  # Z holds the LU factors now
        with self.assertRaises(ValueError):
            en.solve(np.ascontiguousarray(A), b)
        with self.assertRaises(np.linalg.LinAlgError):
            en.solve(np.zeros((3, 3), complex, order='F'), np.ones(3))


class Threads(unittest.TestCase):
    def test_solve_follows_engine(self):
        """threads(n) sets the engine and, in solve, every OpenBLAS (wheels, else system) to n; 1 BLAS thread outside
        solve; a count given to one call holds for that call alone."""
        if not en.blas() or en.threads(2) != 2:
            self.skipTest('BLAS is not OpenBLAS, or no OpenMP')
        try:
            for n in (1, 2):
                self.assertEqual(en.threads(n), n)
                self.assertEqual(set(en.blas().values()), {n})
                self.assertIn(f'engine {n}, {next(iter(en.blas()))} OpenBLAS {n}', en.thread_note(n))
            count = lambda: {get() for _, get, _ in en._openblas()}
            self.assertEqual(count(), {1})
            with self.assertRaises(KeyError), en.dense():
                self.assertEqual(count(), {2})
                raise KeyError
            self.assertEqual(count(), {1})
            with en.dense(3):
                self.assertEqual(count(), {3})
            en.far(SURF['f1'], K, np.ones(SURF['f1'].N), [[0, 0, 1.0]], nthreads=1)
            self.assertEqual(en.LIB.pmb_threads(-1), 2)
        finally:
            en.threads(0)

    def test_zero(self):
        """threads(0) after threads(2): OMP_NUM_THREADS if it is set, else all cores."""
        code = 'import engine as en; print(en.threads(2), en.threads(0))'
        env = {k: v for k, v in os.environ.items() if k != 'OMP_NUM_THREADS'}
        cores = len(os.sched_getaffinity(0)) if hasattr(os, 'sched_getaffinity') else os.cpu_count()
        for e, n in ((env, cores), (dict(env, OMP_NUM_THREADS='3'), 3)):
            out = subprocess.run([sys.executable, '-c', code], env=e, cwd=os.path.dirname(os.path.abspath(__file__)),
                                 capture_output=True, text=True, check=True).stdout.split()
            if out[0] != '2':
                self.skipTest('no OpenMP')
            self.assertEqual(out[1], str(n))


class PecSphere(unittest.TestCase):
    """EFIE on the C engine: far field against Mie; E and H vanish inside (extinction).
    Measured: far 0.029, 1.2e-4, bound 0.05, 0.002; E, H inside 8.4e-4, 9.7e-6, bound 0.1, 0.01 (flat, curved)."""

    def test_efie(self):
        import mie
        P, T = icosphere(2)
        k, eta = 2.0, 1.0
        for S, far_tol, ext in ((en.flat(P, T, 1), 0.05, 0.1), (en.curved(P, T, 2, UNIT), 0.002, 0.01)):
            Z = np.zeros((S.N, S.N), complex, order='F')
            en.block(Z, S, S, k, L=eta)
            V = en.pw(S, k, [[0, 0, 1.0]])[:, 0, 0]                            # E_inc = x e^{ikz}
            J = np.linalg.solve(Z, V)
            th = np.radians(np.arange(1.0, 180, 4))
            rh = np.stack([np.sin(th), 0*th, np.cos(th)], 1)                    # phi = 0: E_theta
            F = en.far_field(S, k, eta, J, None, rh)
            Fth = np.einsum('dc,dc->d', F, np.stack([np.cos(th), 0*th, -np.sin(th)], 1))
            ref = mie.far_field(k, th)[0]
            self.assertLess(np.linalg.norm(Fth - ref)/np.linalg.norm(ref), far_tol, S.curved)
            x = np.array([[0, 0, 0], [0.3, -0.2, 0.4], [-0.5, 0.4, 0.1]])
            E, H = en.fields(S, k, eta, J, None, x)
            ph = np.exp(1j*k*x[:, 2])[:, None]
            Ei, Hi = ph*[1, 0, 0], ph*[0, 1/eta, 0]
            self.assertLess(np.abs(E + Ei).max(), ext, S.curved)
            self.assertLess(np.abs(H + Hi).max()*eta, ext, S.curved)


if __name__ == '__main__':
    unittest.main()
