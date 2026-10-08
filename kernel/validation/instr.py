"""Instruction counts of PEAKMOM under callgrind: load-independent numbers for a change to be judged by.

    python instr.py [--lib ../lib/peakmom.so] [--pairs 20] [--level 2]     markdown table

The SSE2 library is the one valgrind can execute; per-class pairs are L|nK RWG at k diam 2.4 and 24, tol 1e-6
and 1e-8, and the fill is an icosphere (level 2: 320 triangles) at ka 4.5, tol 1e-6, L|nK on one thread.
"""
import argparse
import os
import re
import shutil
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)


def run(exe, args):
    r = subprocess.run(['valgrind', '--tool=callgrind', '--callgrind-out-file=/dev/null', exe] + [str(a) for a in args],
                       capture_output=True, text=True)
    m = re.search(r'Collected : (\d+)', r.stderr)
    if r.returncode != 0 or not m:
        sys.exit(f'{exe} {args}: rc {r.returncode}\n{r.stdout}{r.stderr[-800:]}')
    return int(m.group(1)), r.stdout.strip()


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--lib', default=os.path.join(HERE, os.pardir, os.pardir, 'lib', 'peakmom' + ('.dylib' if sys.platform == 'darwin' else '.so')))
    ap.add_argument('--pairs', type=int, default=20)
    ap.add_argument('--level', type=int, default=2)
    a = ap.parse_args()
    if not shutil.which('valgrind'):
        sys.exit('valgrind not found')
    from sphere import icosphere, Mesh
    with tempfile.TemporaryDirectory() as tmp:
        exe = os.path.join(tmp, 'instr')
        subprocess.check_call(['cc', '-O1', '-o', exe, os.path.join(HERE, 'instr.c'), '-I' + os.path.join(HERE, os.pardir),
                               os.path.abspath(a.lib), '-Wl,-rpath,' + os.path.dirname(os.path.abspath(a.lib)), '-lm'])
        mesh = Mesh(*icosphere(a.level))
        fn = os.path.join(tmp, 'mesh.txt')
        with open(fn, 'w') as f:
            f.write(f'{len(mesh.V)}\n')
            np.savetxt(f, mesh.V.reshape(len(mesh.V), 9), fmt='%.17g')
        base, _ = run(exe, ['self', 1])
        print(f'PEAKMOM instruction counts ({os.path.basename(a.lib)}, callgrind): per pair, the difference between '
              f'{2*a.pairs} and {a.pairs} identical pairs over {a.pairs}\n')
        print('| case | k diam 2.4, tol 1e-6 | k diam 2.4, tol 1e-8 | k diam 24, tol 1e-8 |\n|---|---|---|---|')
        for cls in ('self', 'edge', 'vertex', 'near', 'far'):
            cells = []
            for kd, tol in ((2.4, 1e-6), (2.4, 1e-8), (24.0, 1e-8)):
                n1, _ = run(exe, [cls, a.pairs, kd, tol])
                n2, _ = run(exe, [cls, 2*a.pairs, kd, tol])
                cells.append(f'{(n2 - n1)/a.pairs/1e3:.1f} k')
            print(f'| {cls} | ' + ' | '.join(cells) + ' |', flush=True)
        n, out = run(exe, ['fill', fn, 4.5, 1e-6])
        print(f'\n| fill | instructions | per pair |\n|---|---|---|\n| icosphere level {a.level}, {len(mesh.V)} triangles, '
              f'ka 4.5, tol 1e-6, L\\|nK | {(n - base)/1e9:.3f} G | {(n - base)/len(mesh.V)**2/1e3:.1f} k |')
        print(f'\n{out}')
