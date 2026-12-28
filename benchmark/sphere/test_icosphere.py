"""Icosphere benchmark: RT basis, convergence, Mie series, solvers, result files, options.  ctest benchmark;
exit 77 (skip) without SciPy."""
import contextlib
import io
import json
import os
import sys
import tempfile
import unittest
from unittest import mock

import numpy as np

try:
    import scipy  # noqa: F401
except ImportError:
    sys.exit(77)

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import icosphere as ico
from geometry import split
from rt import RT, nodes, physical

en, pm = ico.en, ico.en.pm


def options(*args):
    return ico.parser().parse_args(['--ka', '1', *args])


def far(r):
    return r['rows'][:, 2] + 1j*r['rows'][:, 3]


def rel(a, b):
    return np.linalg.norm(a - b)/np.linalg.norm(b)


class Basis(unittest.TestCase):
    def test_tables(self):
        """p = 1 caller tables equal the built-in RWG: self, touching and far pairs."""
        V = en.flat(*ico.icosphere(1)).V
        fk, df, dnx = physical(V, *RT(1).eval(nodes(1)), 3, 1)[:3]
        for t, s in ((0, 0), (0, 1), (0, 5), (0, 40), (7, 3)):
            a = pm.tested_pair(V[t], V[s], 2.0, ops=pm.L | pm.NK)
            b = pm.tested_pair(V[t], V[s], 2.0, ops=pm.L | pm.NK, fam=(pm.TABLES, pm.TABLES),
                               tables=((fk[t], df[t], dnx[t]), (fk[s], df[s], dnx[s])))
            for o in a:
                self.assertLess(np.abs(a[o] - b[o]).max(), 1e-12*max(np.abs(q).max() for q in a.values()), (t, s))

    def test_flux(self):
        """Normal flux of each unknown continuous across each edge, p = 2, 3."""
        ref, t = np.array([[0, 0], [1, 0], [0, 1.0]]), np.linspace(0.05, 0.95, 7)
        for p in (2, 3):
            S, seen, worst, top = en.flat(*ico.icosphere(1), p), {}, 0.0, 0.0
            for tri in range(S.nt):
                for l in range(3):
                    a, b = (l + 1) % 3, (l + 2) % 3
                    f = physical(S.V[tri:tri + 1], *RT(p).eval(ref[a] + t[:, None]*(ref[b] - ref[a])), S.nbf, p)[0][0]
                    m = np.cross(S.V[tri, b] - S.V[tri, a], S.n[tri])
                    flux = np.zeros((S.N, len(t)))
                    np.add.at(flux, np.abs(S.dof[tri]) - 1, np.sign(S.dof[tri])[:, None]*(f @ (m/np.linalg.norm(m))))
                    key = tuple(sorted(S.T[tri, [a, b]]))
                    if key in seen:                      # the neighbour runs the edge in reverse
                        worst = max(worst, np.abs(flux + seen.pop(key)[:, ::-1]).max())
                    else:
                        seen[key], top = flux, max(top, np.abs(flux).max())
            self.assertFalse(seen)
            self.assertGreater(top, 0.5)
            self.assertLess(worst, 1e-12, p)


class Run(unittest.TestCase):
    def test_p_convergence(self):
        """Level 0: far field of p = 1, 2, 3 against p = 3 on the same facets in 16 parts each."""
        parts = split(*ico.icosphere(0), 2, unit=False)
        with mock.patch.object(ico, 'icosphere', lambda level: parts):
            ref = far(ico.run(options(), 0, 3, 'L|nK'))
        e = [rel(far(ico.run(options(), 0, p, 'L|nK')), ref) for p in (1, 2, 3)]
        self.assertLess(max(e[1]/e[0], e[2]/e[1]), 0.5)          # measured 0.41
        self.assertLess(e[2], 1e-2)                               # measured 4.2e-3

    def test_mie(self):
        """Level 2, ka 1: each form, a rotated wave, a lossy medium against Mie (measured 2.1e-2 to 2.3e-2);
        GMRES equals LU."""
        r = {f: ico.run(options(), 2, 1, f) for f in ico.FORMS}
        for f, q in r.items():
            self.assertLess(q['far'], 3e-2, f)
        rot = ico.run(options('--dir', '90', '30', '--pol', '45'), 2, 1, 'L|nK')
        self.assertLess(abs(rot['far']/r['L|nK']['far'] - 1), 0.1)
        self.assertLess(rot['current'], 1.1*r['L|nK']['current'])
        self.assertLess(ico.run(options('--eps', '1+0.2j'), 2, 1, 'L|nK')['far'], 3e-2)
        g = ico.run(options('--solver', 'gmres', '--tol', '1e-8'), 2, 1, 'L|nK')
        self.assertGreater(g['iterations'], 5)
        self.assertLess(rel(far(g), far(r['L|nK'])), 1e-7)

    def test_units(self):
        """--freq and --radius: the same ka gives the same relative errors; F scales with the radius."""
        a = ico.run(options(), 1, 1, 'L')
        b = ico.run(options('--freq', repr(ico.C0/(2*np.pi*0.5)), '--radius', '0.5'), 1, 1, 'L')
        self.assertAlmostEqual(b['keys']['ka'], 1, 12)
        self.assertLess(rel(far(b), 0.5*far(a)), 1e-9)

    def test_gmres_fails(self):
        with self.assertRaises(np.linalg.LinAlgError):
            ico.solve(np.array([[0, 1], [0, 0]], complex), np.array([1, 1], complex), 'gmres', 1e-8, 2)


class Files(unittest.TestCase):
    def main(self, *args):
        with contextlib.redirect_stdout(io.StringIO()) as out:
            code = ico.main(list(args))
        return code, out.getvalue()

    def test_round_trip(self):
        """A file in e^{+jwt} reads back in e^{-iwt}."""
        r = ico.run(options(), 0, 1, 'L')
        rows = r['rows'].copy()
        rows[:, [3, 5]] *= -1
        with tempfile.TemporaryDirectory() as d:
            f = os.path.join(d, 'a.txt')
            ico.write_result(f, dict(r['keys'], time='exp(+jwt)'), rows)
            keys, back = ico.read_result(f)
        self.assertEqual((keys['unknowns'], keys['form']), ('30', 'L'))
        self.assertLess(np.abs(back - r['rows']).max(), 1e-11*np.abs(r['rows'][:, 2:]).max())

    def test_command(self):
        """--truth, --json, --max, --out for a list of runs, then --compare of the files."""
        with tempfile.TemporaryDirectory() as d:
            f, j = os.path.join(d, 'r.txt'), os.path.join(d, 'r.json')
            code, _ = self.main('--ka', '1', '--level', '0', '--form', 'L,L|nK', '--order', '-1', '--truth', '0',
                                '--out', f, '--json', j, '--max', 'entry=1e-2', '--max', 'far=1e-9')
            self.assertEqual(code, 1)
            with open(j) as h:
                res = json.load(h)
            self.assertEqual([q.split(' ')[0] for q in res['failed']], ['far', 'far'])       # entry holds
            self.assertEqual([(q['form'], q['N']) for q in res['runs']], [('L', 30), ('L|nK', 30)])
            for q in res['runs']:
                self.assertGreater(q['entry'], 1e-9)               # fast against frozen: not the same fill
                self.assertEqual(list(q['times']), ['mesh', 'fill', 'rhs', 'solve', 'post'])
            files = [os.path.join(d, f'r_L0_p1_{n}.txt') for n in ('L', 'LnK')]
            code, out = self.main('--compare', *files)
            self.assertEqual(code, 0)
            row = out.splitlines()[2].split('|')
            self.assertAlmostEqual(float(row[6]), res['runs'][0]['rcs_db'], 3)
            self.assertEqual(float(row[7]), 0)
            self.assertGreater(float(out.splitlines()[3].split('|')[7]), 0)

    def test_library(self):
        """--lib runs the script again with that library; its exit code is the result."""
        with tempfile.TemporaryDirectory() as d, mock.patch.dict(os.environ, PEAKMOM_DLL=''):
            f = os.path.join(d, 'r.txt')
            args = ('--level', '0', '--out', f, '--lib', pm.dll_path)
            with mock.patch.object(ico.subprocess, 'call', wraps=lambda c, env: ico.subprocess.run(
                    c, env=env, capture_output=True).returncode) as call:
                self.assertEqual(self.main(*args, '--max', 'far=1e-9')[0], 1)
            self.assertEqual(call.call_args.kwargs['env']['PEAKMOM_DLL'], os.path.abspath(pm.dll_path))
            self.assertEqual(ico.read_result(f)[0]['library'], os.path.basename(pm.dll_path))


if __name__ == '__main__':
    unittest.main()
