"""Python gateway: every argument has its effect, constants equal peakmom.h, errors raise; n x f from fh alone."""
import contextlib
import io
import os
import re
import subprocess
import sys
import tempfile
import unittest

import numpy as np

import peakmom as pm

HEADER = os.path.join(os.path.dirname(os.path.realpath(__file__)), os.pardir, 'peakmom.h')
T = np.array([[0, 0, 0], [1, 0.05, 0.1], [0.45, 0.8, 0]])
S = T + [0.3, 0.2, 0.25]
K = 2 + 0.3j
# Test 2 x 3, source 3 x 3: combinations of the RWG of one side.
CT = np.array([[1, 2, 0], [0, -1, 3.]])
CS = np.array([[2, 0, 0], [1, 1, 0], [0, 3, -1.]])
P = np.array([[0.4, 0.3, 0.2], [1.5, 1, 0.8], [3, 1, 2]])
D = np.array([[0, 0, 1], [0.6, 0, 0.8], [0, -1, 0]])


def six(v, h):
    """Nodes of v, mid nodes moved by h along z."""
    return np.concatenate([v, (v[[1, 2, 0]] + v[[2, 0, 1]])/2 + [0, 0, h]])


XT, XS = six(T, 0.04), six(S, -0.03)
SINGLE = ((pm.point_moments, T, P), (pm.point_curved, XT, P), (pm.pw_moments, T, D), (pm.pw_curved, XT, D))


def edges(v):
    return np.linalg.norm(v[[1, 2, 0]] - v[[2, 0, 1]], axis=1)


def flat_tables(v, c):
    """fk, df, dnxf of the functions c f, f the RWG of v."""
    area2 = np.linalg.norm(np.cross(v[1] - v[0], v[2] - v[0]))
    df = c @ (2*edges(v)/area2)
    return np.einsum('ab,bjx->ajx', c, pm.rwg(v).T), np.repeat(df[:, None], 3, 1), np.zeros((len(c), 3))


def curved_tables(v, c):
    """fh, dh of the functions c f: f_a = l_a (u - u_a, v - v_a) on the reference triangle."""
    uv = np.array([[0, 0], [1, 0], [0, 1.]])
    fh = edges(v)[:, None, None]*(uv[None] - uv[:, None])
    return np.einsum('ab,bjx->ajx', c, fh), np.repeat((c @ (2*edges(v)))[:, None], 3, 1)


def slope(f, i, h=1e-4):
    e = h*np.eye(3)[i]
    return (f(P + e) - f(P - e))/(2*h)


class Gateway(unittest.TestCase):
    def same(self, a, b, tol=1e-12):
        self.assertEqual(np.shape(a), np.shape(b))
        self.assertLess(np.abs(a - b).max(), tol*np.abs(b).max())

    def tables(self, pair, vt, vs, make):
        """Tables of combinations of RWG give the combinations of the RWG blocks."""
        z = pair(vt, vs, K, ops=15)
        tt, ts = make(T, CT), make(S, CS)
        for fam, tables, cs in (((pm.TABLES, pm.TABLES), (tt, ts), CS), ((pm.TABLES, pm.RWG), (tt, None), np.eye(3))):
            y = pair(vt, vs, K, ops=15, fam=fam, nbf=(2, 3), tables=tables)
            for b in ('L', 'nL', 'K', 'nK'):
                with self.subTest(fam=fam, block=b):
                    self.same(y[b], CT @ z[b] @ cs.T)

    def test_flat_tables(self):
        self.tables(pm.tested_pair, T, S, flat_tables)

    def test_curved_tables(self):
        self.tables(pm.tested_pair_curved, XT, XS, curved_tables)

    def test_pointers(self):
        """Read-only input gives the same block; no points: the library's error; a pointer keeps its array."""
        t = T.copy()
        t.flags.writeable = False
        np.testing.assert_array_equal(pm.tested_pair(t, S, K)['L'], pm.tested_pair(T, S, K)['L'])
        with self.assertRaises(pm.PeakmomError) as e:
            pm.point_moments(T, K, np.zeros((0, 3)))
        self.assertEqual(e.exception.status, pm.INVALID_ARGUMENT)
        for a in (T.copy(), t):
            n = sys.getrefcount(a)
            p = pm._ptr(a)
            self.assertGreater(sys.getrefcount(a), n)
            del p
            self.assertEqual(sys.getrefcount(a), n)

    def test_defaults(self):
        """Defaults: L, RWG, order 0; the fast preset differs."""
        for pair, vt, vs in ((pm.tested_pair, T, S), (pm.tested_pair_curved, XT, XS)):
            z = pair(vt, vs, K)
            self.assertEqual(list(z), ['L'])
            np.testing.assert_array_equal(z['L'], pair(vt, vs, K, ops=pm.L, fam=(pm.RWG, pm.RWG), order=0)['L'])
            self.assertTrue((z['L'] != pair(vt, vs, K, order=pm.FAST)['L']).any())
        for f, v, x in SINGLE:
            z, y, y2 = (q if isinstance(q, dict) else {'P': q}
                        for q in (f(v, K, x), f(v, K, x, order=0), f(v, K, x, order=2)))
            for b in z:
                np.testing.assert_array_equal(z[b], y[b])
                self.assertTrue((z[b] != y2[b]).any())

    def test_identity_terms(self):
        """Self pair: real, i4nK = <f, f>, i4K = <f, n x f>."""
        fk = pm.rwg(T)
        area = np.linalg.norm(np.cross(T[1] - T[0], T[2] - T[0]))/2
        n = np.cross(T[1] - T[0], T[2] - T[0])/(2*area)
        mass = area*(1 + np.eye(3))/12
        nxf = np.cross(n, fk, axisb=0, axisc=0)
        gram = np.einsum('xia,ij,xjb->ab', fk, mass, fk)
        skew = np.einsum('xia,ij,xjb->ab', fk, mass, nxf)
        for z in (pm.tested_pair(T, T, K, ops=15), pm.tested_pair_curved(six(T, 0), six(T, 0), K, ops=15)):
            for b, w in (('i4nK', gram), ('i4K', skew)):
                self.assertEqual(z[b].dtype, np.float64)
                self.same(z[b], w)

    def test_point_curved(self):
        """gradPhi and C against central differences of Phi and A."""
        q = pm.point_curved(XT, K, P)
        g = [slope(lambda x: pm.point_curved(XT, K, x)['Phi'], i) for i in range(3)]
        self.same(q['gradPhi'], np.stack(g, -1), 1e-5)
        g = [slope(lambda x: pm.point_curved(XT, K, x)['A'], i) for i in range(3)]
        self.same(q['C'], np.stack([g[i - 2][..., i - 1] - g[i - 1][..., i - 2] for i in range(3)], -1), 1e-5)

    def test_plane_wave(self):
        """rot is n x f; the moments of order 2 add to those of order 1."""
        n = np.cross(T[1] - T[0], T[2] - T[0])
        x = six(T, 0)
        self.same(pm.pw_curved(x, K, D, rot=True), np.cross(n/np.linalg.norm(n), pm.pw_curved(x, K, D)))
        self.same(pm.pw_moments(T, K, D, p=2).sum(1), pm.pw_moments(T, K, D).sum(1))
        self.same(pm.point_moments(T, K, P, p=2)['S'].sum(0), pm.point_moments(T, K, P)['S'].sum(0))

    def test_curved_rotated(self):
        fh, dh = curved_tables(T, np.eye(3))
        for tab in ((fh,), (fh, dh), (fh, None)):
            for s in (0, 1):
                fam, tabs, ref = [pm.RWG]*2, [None]*2, [pm.RWG]*2
                fam[s], tabs[s], ref[s] = pm.NXTABLES, tab, pm.NXRWG
                self.same(pm.tested_pair_curved(XT, XS, K, fam=fam, tables=tabs)['L'],
                          pm.tested_pair_curved(XT, XS, K, fam=ref)['L'])
            a, b = (pm.point_curved(XT, K, P, fam=f, tables=g) for f, g in ((pm.NXTABLES, tab), (pm.NXRWG, None)))
            for x in b:
                self.same(a[x], b[x])
            self.same(*(pm.pw_curved(XT, K, D, fam=f, tables=g)
                        for f, g in ((pm.NXTABLES, tab), (pm.NXRWG, None))))

    def test_curved_plain_needs_dh(self):
        with self.assertRaises(ValueError):
            pm.point_curved(XT, K, P, fam=pm.TABLES, tables=curved_tables(T, CT)[:1], nbf=2)

    def test_errors(self):
        """Each status raises PeakmomError, a wrong shape ValueError."""
        flat = np.array([T[0], T[0], T[2]])
        for status, k, v, kw in ((pm.NULL_ARGUMENT, K, T, {'fam': (pm.TABLES, pm.RWG)}),
                                 (pm.INVALID_ARGUMENT, K, T, {'ops': 16}),
                                 (pm.NONFINITE, np.nan, T, {}), (pm.DEGENERATE, K, flat, {})):
            for pair, vt, vs in ((pm.tested_pair, v, S), (pm.tested_pair_curved, six(v, 0), XS)):
                with self.subTest(status=status, pair=pair.__name__), self.assertRaises(pm.PeakmomError) as e:
                    pair(vt, vs, k, **kw)
                self.assertEqual(e.exception.status, status)
        for f, v, x in SINGLE:
            with self.subTest(f=f.__name__), self.assertRaises(pm.PeakmomError) as e:
                f(v, K, x, order=65)
            self.assertEqual(e.exception.status, pm.INVALID_ARGUMENT)
            self.assertRaises(ValueError, f, v, K, x[:, :2])

    def test_header(self):
        """The enums of peakmom.h and the names of the module."""
        with open(HEADER) as f:
            h = {n: int(v) for n, v in re.findall(r'PEAKMOM_(\w+) = (-?\d+)', f.read())}
        self.assertEqual(h, {n: getattr(pm, n[3:] if n.startswith('OP_') else n) for n in h})
        self.assertEqual(len(h), 14)

    def test_first_call(self):
        """The Python and C programs of README.md equal those of the handbook and print the stated value."""
        def read(name):
            with open(os.path.join(os.path.dirname(HEADER), os.pardir, name), encoding='utf-8') as f:
                return f.read()
        readme, book = read('README.md'), read(os.path.join('docs', 'peakmom.tex'))
        py, c = (re.search(rf'```{x}\n(.*?)```', readme, re.S).group(1) for x in ('python', 'c'))
        for text in (py.split('#')[0].rstrip(), py.split('\n', 1)[1], c):      # line 1: other comment
            self.assertIn(text, book)
        re_im = [float(x) for x in re.search(r'`(-\S+) - (\S+)i`', readme).groups()]
        want = complex(re_im[0], -re_im[1])
        self.assertIn(f'${re_im[0]}-{re_im[1]}\\,\\ii$', book)
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            exec(py, {})
        self.assertAlmostEqual(complex(out.getvalue()), want, delta=1e-6)
        if sys.platform == 'linux':
            with tempfile.TemporaryDirectory() as d:
                src, exe = os.path.join(d, 'first.c'), os.path.join(d, 'first')
                with open(src, 'w') as f:
                    f.write(c)
                lib = os.path.realpath(pm.dll_path)
                subprocess.run(['cc', src, '-I' + os.path.dirname(HEADER), lib, '-Wl,-rpath,' + os.path.dirname(lib),
                                '-o', exe], check=True)
                st, a, b = subprocess.run([exe], check=True, capture_output=True, text=True).stdout.split()
            self.assertEqual(st, '0')
            self.assertAlmostEqual(complex(float(a), float(b)), want, delta=1e-6)


if __name__ == '__main__':
    unittest.main()
