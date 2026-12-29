"""PDF report: LaTeX text, machine facts, tables of a Model, surface current, compile and its failures;
gates of cli.finish; table of run.py.  ctest report;
the figures need matplotlib, the PDF a LaTeX engine."""
import contextlib
import importlib.util
import io
import json
import os
import re
import subprocess
import sys
import tempfile
import unittest
from unittest import mock

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, os.pardir, 'sphere')]
import report as rp


class Text(unittest.TestCase):
    def test_tex(self):
        self.assertEqual(rp.tex('50% of a_b & c'), r'50\% of a\_b \& c')
        self.assertEqual(rp.tex('Z_in, $k_0$'), r'Z$_{\mathrm{in}}$, $k_0$')
        self.assertEqual(rp.tex('-7.78'), r'\textminus{}7.78')
        self.assertEqual(rp.tex('6.1e-14'), r'6.1$\cdot10^{-14}$')
        self.assertEqual(rp.tex('13.82-13.02j'), r'13.82\textminus{}13.02j')
        self.assertEqual(rp.esc('--n \u03bb C:\\x'), r'{-}{-}n ? C:\textbackslash{}x')
        self.assertEqual((rp.num(2.5 + 0j), rp.num(2.2 + 0.044j)), ('2.5', '2.2+0.044j'))


class Machine(unittest.TestCase):
    def test_facts(self):
        """Peak memory grows by an array that is written; installed memory above it."""
        total, before = rp.memory()
        a = np.ones(40*2**20)                                        # 320 MB
        after = rp.memory()[1]
        self.assertGreater(after, max(before, 0.3))
        self.assertGreater(total, after)
        self.assertEqual(a[-1], 1)
        m = rp.machine()
        self.assertTrue(all(str(v) for v in m.values()))
        self.assertIn('.'.join(map(str, rp.en.pm.version())), m['PEAKMOM library'])

    def test_commit(self):
        """Clean and changed checkout; no repository."""
        with tempfile.TemporaryDirectory() as d, mock.patch.object(rp, 'ROOT', d):
            self.assertEqual(rp.commit()[::2], ('unknown', False))
            git = ['git', '-C', d, '-c', 'user.name=t', '-c', 'user.email=t@t', '-c', 'commit.gpgsign=false']
            try:
                subprocess.run([*git, 'init', '-q', '-b', 'work'], check=True)
            except OSError:
                self.skipTest('no git')
            f = os.path.join(d, 'f')
            for text in 'ab':
                with open(f, 'w') as h:
                    h.write(text)
                if text == 'a':
                    subprocess.run([*git, 'add', 'f'], check=True)
                    subprocess.run([*git, 'commit', '-q', '-m', 'm'], check=True)
                sha, branch, dirty = rp.commit()
                self.assertRegex(sha, '^[0-9a-f]{10}$')
                self.assertEqual((branch, dirty), ('work', text == 'b'))

    def test_option(self):
        self.assertIsNone(rp.start(None, 'x', 'X'))
        with mock.patch.dict(sys.modules, matplotlib=None), self.assertRaisesRegex(SystemExit, 'matplotlib'):
            rp.start('', 'x', 'X')


class Current(unittest.TestCase):
    def test_sample(self):
        """J of view.sample (4 parts per triangle) on a PEC sphere, level 2, against the Mie current (relative L2): flat
        p 1 0.13, curved p 1 0.12, curved p 2 4.8e-3; its parts at 0, 90 and 180 deg."""
        try:
            import mie
        except ImportError:
            self.skipTest('no SciPy')
        import model as mo
        import view
        from geometry import icosphere
        P, T = icosphere(2)
        unit = lambda q: q/np.linalg.norm(q, axis=1)[:, None]
        for S, tol in ((rp.en.flat(P, T, 1), 0.16), (rp.en.curved(P, T, 1, unit), 0.15),
                       (rp.en.curved(P, T, 2, unit), 6e-3)):
            m = mo.Model(2.0, [(1, 1)])
            m.add(S, mo.Face('PEC', 0, -1, 'CFIE'))
            X, c, J = view.sample(m, rp.en.solve(m.fill(), m.rhs([mo.PlaneWave([0, 0, 1], [1, 0, 0])])), n=2)
            ref = mie.surface_current(2.0, unit(c), mo.ETA0)
            self.assertEqual(X.shape, (4*len(T), 3, 3))
            area = np.linalg.norm(np.cross(X[:, 1] - X[:, 0], X[:, 2] - X[:, 0]), axis=1).sum()/2
            self.assertAlmostEqual(area/(4*np.pi), 1, delta=0.05 if not S.curved else 0.015)
            self.assertLess(np.linalg.norm(J - ref)/np.linalg.norm(ref), tol, (S.curved, S.p))
            for phase, part in ((0, ref.real), (90, ref.imag), (180, -ref.real)):
                self.assertLess(np.linalg.norm(view.instant(J, phase) - part)/np.linalg.norm(ref), tol)

    @unittest.skipUnless(importlib.util.find_spec('matplotlib'), 'no matplotlib')
    def test_arrows(self):
        """Arrows of a z-directed current on a sphere: along J, tangent, apart, none where J(t) = 0; colour scale; view
        from the side of the current."""
        import view
        from geometry import icosphere
        from matplotlib.figure import Figure
        P, T = icosphere(2)
        c = P[T].mean(1)
        J = np.array([0, 0, 1]) - c*c[:, 2:]/np.sum(c*c, 1)[:, None]            # tangent part of z: sin(theta)
        n = c/np.linalg.norm(c, axis=1)[:, None]
        k = view._spread(c, 0.3, np.arange(len(c)))
        gap = np.linalg.norm(c[k][:, None] - c[k], axis=2) + 9*np.eye(len(k))
        self.assertGreaterEqual(gap.min(), 0.3)
        self.assertLess(np.linalg.norm(c[:, None] - c[k], axis=2).min(1).max(), 0.3)      # no hole
        A = view._arrows(c[k], J[k], n[k], np.full(len(k), 0.2))
        tip = A[:, 3] - (A[:, 0] + A[:, 6])/2
        np.testing.assert_allclose(tip, 0.2*J[k]/np.linalg.norm(J[k], axis=1)[:, None], rtol=0, atol=1e-12)
        self.assertLess(np.abs(np.einsum('avc,ac->av', A - c[k][:, None], n[k])).max(), 1e-12)
        ax = Figure().add_subplot(projection='3d')
        for phase, some in ((90, True), (0, False)):                       # J imaginary: nothing at wt = 0
            s = view.current(ax, (P[T], c, J*(c[:, 2:] > 0)*1j), phase=phase)
            white = len(s.get_facecolor()) - len(T)
            self.assertEqual(white > 20, some)
            self.assertEqual(s.get_clim()[0], 0)
            self.assertGreater(s.get_clim()[1], 0.9)
        side = (P[T], c, J*(c[:, 1:2] > 0.5))                                # current at +y only
        view.current(ax, side)
        self.assertAlmostEqual(ax.azim, 90 + 30, delta=3)
        view.current(ax, side, azim=-80)
        self.assertEqual(ax.azim, -80)


@unittest.skipUnless(importlib.util.find_spec('matplotlib'), 'no matplotlib')
class Pdf(unittest.TestCase):
    def setUp(self):
        import matplotlib
        self.addCleanup(matplotlib.rcParams.update, matplotlib.rcParams.copy())
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.dir = tmp.name

    def build(self, latex, runs=1):
        """Report of a PEC sphere (level 0) with every element; returns (path, LaTeX source, printed text)."""
        import model as mo
        from geometry import icosphere
        m = mo.Model(2*np.pi, [(1, 1)])
        m.add(rp.en.flat(*icosphere(0)), mo.Face('PEC', 0, -1))
        x = rp.en.solve(m.fill(), m.rhs([mo.PlaneWave([0, 0, 1], [1, 0, 0])]))
        with contextlib.redirect_stderr(io.StringIO()) as out, mock.patch.object(
                rp.shutil, 'which', lambda e: latex if e == 'pdflatex' else None):
            R = rp.start(os.path.join(self.dir, 'a b'), 'demo', '100% test', ['--n', 5, '--form', 'L|nK'], 1, 90)
            if latex:
                R.latex = latex
            for i in range(5):
                R.key(f'key {i}', i)
            R.section('Mesh')
            R.surface(m, x, 'Mesh & current')
            R.model(m)
            R.values({'a': 'x_in'})
            R.table([f'column {i}' for i in range(30)], [range(30)], 'wide: shrinks')
            R.runtime([('run', 1000, dict(fill=2.0, solve=0.0, other=1.0))]*runs)
            path = R.write()
        with open(os.path.join(self.dir, 'a b_tex', 'report.tex'), encoding='utf-8') as f:
            return path, f.read(), out.getvalue()

    def test_source(self):
        """No LaTeX: the source stays, with the run facts, mean edge of the icosahedron and rates."""
        path, src, out = self.build(None)
        self.assertEqual(path, os.path.join(self.dir, 'a b_tex', 'report.tex'))
        self.assertIn('no LaTeX', out)
        self.assertIn(r'100\% test', src)
        self.assertIn(rp.esc("demo.py --n 5 --form 'L|nK'"), src)   # quoted for a shell
        self.assertIn(r'engine threads & 1\\', src)
        self.assertIn(rp.esc(rp.cpu()), src)
        edge = f'{4/np.sqrt(10 + 2*np.sqrt(5)):.3f}'                 # icosahedron, radius 1 wavelength
        self.assertRegex(src, rf'0 & PEC & EFIE & 0 & \S+ & 20 & {edge} & {edge}')
        self.assertIn(r'run & 1000 & 2.00 & 0.00 & 1.00 & 3.00 & 0.5 & {-}', src)     # 1 M entries in 2 s
        for f in re.findall(r'includegraphics.*?\{(.*?)\}', src):
            self.assertGreater(os.path.getsize(os.path.join(self.dir, 'a b_tex', f)), 1000)

    def test_failed(self):
        """LaTeX fails: its output is printed and the source path returned."""
        old = os.path.join(self.dir, 'a b.pdf')
        open(old, 'w').close()
        path, _, out = self.build(sys.executable)                    # python rejects the LaTeX options
        self.assertFalse(os.path.exists(old))                        # no stale report
        self.assertTrue(path.endswith('report.tex'))
        self.assertIn('failed', out)

    @unittest.skipUnless(rp.shutil.which('pdflatex'), 'no pdflatex')
    def test_pdf(self):
        """100 runs: chart and tables stay on their pages."""
        path = self.build(rp.shutil.which('pdflatex'), 100)[0]
        self.assertEqual(path, os.path.join(self.dir, 'a b.pdf'))
        with open(path, 'rb') as f:
            self.assertEqual(f.read(5), b'%PDF-')
        with open(os.path.join(self.dir, 'a b_tex', 'report.log'), errors='replace') as f:
            self.assertNotIn('Overfull', f.read())

    def test_default_path(self):
        with mock.patch.object(rp, 'ROOT', self.dir), contextlib.redirect_stderr(io.StringIO()):
            R = rp.start('', 'demo', 'Demo', [])
        self.assertRegex(os.path.relpath(R.pdf, self.dir), r'^reports.demo_\d{8}-\d{6}_unknown\.pdf$')


class Finish(unittest.TestCase):
    def test_gates(self):
        """cli.finish: 0 below the limit; 1 above it, for NaN and for a key without a value; the file names the gate.
        Every run counts; --max replaces a limit of the script; bad text is a usage error."""
        import cli
        with tempfile.TemporaryDirectory() as d, contextlib.redirect_stdout(io.StringIO()):
            f = os.path.join(d, 'r.json')
            for value, gate, code in ((0.1, 'far=0.2', 0), (0.3, 'far=0.2', 1), (np.nan, 'far=0.2', 1),
                                      (0.1, 'fra=1', 1), (None, 'far=0.2', 1)):
                a = cli.parser('x', 'x', 'x').parse_args(['--max', gate, '--json', f])
                self.assertEqual(cli.finish(a, 'x', [], [dict(far=value, zin=1 + 2j)], ('far', 'zin')), code, gate)
                with open(f) as h:
                    r = json.load(h)
                self.assertEqual((len(r['failed']), r['runs'][0]['zin']), (code, [1, 2]))
            runs = [dict(far=0.3), dict(far=None), dict(far=0.1)]
            for args, code in ([], 1), (['--max', 'far=0.4'], 0):
                a = cli.parser('x', 'x', 'x').parse_args(args)
                self.assertEqual(cli.finish(a, 'x', args, runs, ('far',), {'far': 0.2}), code)
            with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
                cli.parser('x', 'x', 'x').parse_args(['--max', 'far'])


SCRIPT = """
import json, sys
kind, args = sys.argv[1], sys.argv
if kind == 'crash':
    sys.exit(3)
runs = [dict(N=2000, far=0.1, rec=0.02, times=dict(fill=2.0, solve=0.5)),
        dict(N=10, far=None, times=dict(fill=1, solve=0))]
json.dump(dict(limits=dict(far=0.4, rec=0.04), failed=['far 0.5 > 0.4']*(kind == 'bad'), runs=runs),
          open(args[args.index('--json') + 1], 'w'))
sys.exit(kind == 'bad' or '--report' in args)
"""


class Suite(unittest.TestCase):
    """benchmark/run.py: the table of all benchmarks."""
    @classmethod
    def setUpClass(cls):
        spec = importlib.util.spec_from_file_location('suite', os.path.join(HERE, os.pardir, 'run.py'))
        cls.run_py = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(cls.run_py)

    def test_table(self):
        """Each line names a script and has a gate; one line per script in a tier (one result file each)."""
        for tier, lines in self.run_py.SUITE.items():
            scripts = [line.split()[0] for line in lines]
            self.assertEqual(len(set(scripts)), len(scripts), tier)
            for line in lines:
                self.assertTrue(os.path.exists(os.path.join(self.run_py.HERE, line.split()[0])), line)
                self.assertRegex(line, r' --max \w+=| --check$')

    def test_run(self):
        """Exit 1 for a failed gate and for a crash, after all scripts; a crash does not show the last result."""
        with tempfile.TemporaryDirectory() as d:
            for name in 'abc':
                with open(os.path.join(d, name + '.py'), 'w') as f:
                    f.write(SCRIPT)
            suite = {'ci': ('a.py ok',), 'validate': ('a.py crash', 'b.py bad', 'c.py ok')}

            def run(*args):
                with mock.patch.multiple(self.run_py, HERE=d, OUT=os.path.join(d, 'out'), SUITE=suite), \
                        contextlib.redirect_stdout(io.StringIO()):
                    code = self.run_py.main(list(args))
                with open(os.path.join(d, 'out', 'suite.md')) as f:
                    return code, f.read().splitlines()[2:]
            good = ['2000 | 2.00 | 2 | 0.50 | 2.50 | rec 0.02 (limit 0.04) |', '10 | 1.00 | 0.0001 | 0.00 | 1.00 | - |']
            self.assertEqual(run(), (0, ['| a | ' + g for g in good]))
            self.assertEqual(run('ci', '--report')[0], 1)                # the script gets the option
            code, table = run('validate')
            self.assertEqual((code, table), (1, [
                '| a | - | - | - | - | - | FAIL: exit code 3, no result file |', *('| b | ' + g for g in good),
                '| b | - | - | - | - | - | FAIL: far 0.5 > 0.4 |', *('| c | ' + g for g in good)]))


if __name__ == '__main__':
    unittest.main()
