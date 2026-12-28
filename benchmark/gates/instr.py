"""Instruction counts of PEAKMOM under callgrind: load-independent numbers for a change to be judged by.

    python instr.py [--lib ../lib/peakmom.so] [--pairs 20] [--level 2]     markdown table
                    [--save FILE] [--compare FILE] [--tol 0.5]

The SSE2 library is the one valgrind can execute; a baseline of another SIMD target (PM_MARCH of the build) is
refused.  Cases: L|nK RWG pairs per class at k diam 2.4 and 24, default
orders, one call per pair; point (potentials 0.1 diam above the centroid); pw (plane-wave moments, n directions in
one call); fill (icosphere level 2, 320 triangles, ka 4.5, L|nK, one call per pair).  The runs go in parallel,
longest first.  --save writes the counts per pair as a baseline (gates/instr.json is the tracked one).  --compare
runs at the baseline's library, pairs and level.  Exit 1: a count rose by more than --tol percent, or the cases
differ.  Exit 2: a count fell by more than --tol percent (stale baseline: the change that moves a count saves it
again in the same commit).
"""
import argparse
import concurrent.futures
import itertools
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, os.pardir, os.pardir)
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'mom_core'))
CLASSES = ('self', 'edge', 'vertex', 'near', 'far', 'point', 'pw')
COLS = ('2.4', '24')


def march(lib):
    """PM_MARCH of the release build that made lib; None: another library, or no build tree."""
    cache = os.path.join(ROOT, 'kernel', 'build', 'release', 'CMakeCache.txt')
    here = os.path.realpath(os.path.dirname(lib)) == os.path.realpath(os.path.join(ROOT, 'lib'))
    if not here or not os.path.exists(cache):
        return None
    with open(cache) as f:
        return next((s.strip().split('=')[1] for s in f if s.startswith('PM_MARCH:')), None)


def run(exe, args):
    r = subprocess.run(['valgrind', '--tool=callgrind', '--callgrind-out-file=/dev/null', exe] + [str(a) for a in args],
                       capture_output=True, text=True)
    m = re.search(r'Collected : (\d+)', r.stderr)
    if r.returncode != 0 or not m:
        sys.exit(f'{exe} {args}: rc {r.returncode}\n{r.stdout}{r.stderr[-800:]}')
    return int(m.group(1)), r.stdout.strip()


def measure(exe, mesh, nt, pairs):
    """Instructions per pair, rounded, keyed 'class k-diam' (the difference of 2n and n identical pairs over n,
    so that the fixed cost of a run drops out; n = pairs) and 'fill' (the fill less a one-pair
    run over nt^2); and the driver's line of the fill."""
    cases = list(itertools.product(CLASSES, COLS))
    jobs = {(cls, kd, n): [cls, n, kd] for cls, kd in cases for n in (pairs, 2*pairs)}
    jobs.update(one=['self', 1], fill=['fill', mesh, 4.5])
    keys = sorted(jobs, key=lambda j: (jobs[j][0] != 'fill', jobs[j][0] != 'near'))
    cpus = len(os.sched_getaffinity(0)) if hasattr(os, 'sched_getaffinity') else os.cpu_count()
    with concurrent.futures.ThreadPoolExecutor(cpus) as ex:
        r = dict(zip(keys, ex.map(lambda j: run(exe, jobs[j]), keys)))
    out = {f'{cls} {kd}': round((r[cls, kd, 2*pairs][0] - r[cls, kd, pairs][0])/pairs) for cls, kd in cases}
    out['fill'] = round((r['fill'][0] - r['one'][0])/nt**2)
    return out, r['fill'][1]


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--lib', default=os.path.join(
        ROOT, 'lib', 'peakmom' + ('.dylib' if sys.platform == 'darwin' else '.so')))
    ap.add_argument('--pairs', type=int, default=20)
    ap.add_argument('--level', type=int, default=2)
    ap.add_argument('--save', help='write the counts per pair to this JSON baseline')
    ap.add_argument('--compare', help='JSON baseline to compare with; exit 1 on a rise, 2 on a fall above --tol')
    ap.add_argument('--tol', type=float, default=0.5, help='percent a count may move from the baseline')
    a = ap.parse_args()
    if not shutil.which('valgrind'):
        sys.exit('valgrind not found')
    base, simd = json.load(open(a.compare)) if a.compare else None, march(a.lib)
    if base is not None:
        if base.get('library') != os.path.basename(a.lib):
            sys.exit(f'baseline of {base.get("library")}, library {os.path.basename(a.lib)}')
        if simd and simd != base['march']:
            sys.exit(f'baseline of an {base["march"]} build, library of an {simd} build: '
                     f'make build MARCH={base["march"]}')
        a.pairs, a.level = base['pairs'], base['level']
    from geometry import icosphere
    with tempfile.TemporaryDirectory() as tmp:
        exe = os.path.join(tmp, 'instr')
        subprocess.check_call(['cc', '-O1', '-o', exe, os.path.join(HERE, 'instr.c'),
                               '-I' + os.path.join(ROOT, 'kernel'),
                               os.path.abspath(a.lib), '-Wl,-rpath,' + os.path.dirname(os.path.abspath(a.lib)), '-lm'])
        P, T = icosphere(a.level)
        V, nt = P[T], len(T)
        fn = os.path.join(tmp, 'mesh.txt')
        with open(fn, 'w') as f:
            f.write(f'{nt}\n')
            np.savetxt(f, V.reshape(nt, 9), fmt='%.17g')
        c, out = measure(exe, fn, nt, a.pairs)
    print(f'PEAKMOM instruction counts ({os.path.basename(a.lib)}, callgrind): per pair, point or direction, the '
          f'difference between 2n and n identical ones over n, n = {a.pairs}\n')
    print('| case | ' + ' | '.join(f'k diam {kd}' for kd in COLS) + ' |\n' + '|---'*(len(COLS) + 1) + '|')
    for cls in CLASSES:
        print(f'| {cls} | ' + ' | '.join(f'{c[f"{cls} {kd}"]/1e3:.1f} k' for kd in COLS) + ' |')
    print(f'\n| fill | instructions | per pair |\n|---|---|---|\n| icosphere level {a.level}, {nt} triangles, '
          f'ka 4.5, L\\|nK | {c["fill"]*nt**2/1e9:.3f} G | {c["fill"]/1e3:.1f} k |\n\n{out}')
    if a.save:
        with open(a.save, 'w') as f:
            json.dump(dict(library=os.path.basename(a.lib), march=simd, pairs=a.pairs, level=a.level, counts=c),
                      f, indent=1)
            f.write('\n')
    if base is not None:
        b = base['counts']
        print('\n| case | baseline | now | change |\n|---|---|---|---|')
        for k in list(c) + [k for k in b if k not in c]:
            cell = [f'{x[k]/1e3:.1f} k' if k in x else '—' for x in (b, c)]
            change = f'{100*(c[k]/b[k] - 1):+.2f} %' if b.get(k) and k in c else '—'
            print(f'| {k} | {cell[0]} | {cell[1]} | {change} |')
        worse = [k for k in b if k in c and c[k] > b[k]*(1 + a.tol/100)]
        stale = [k for k in b if k in c and c[k] < b[k]*(1 - a.tol/100)]
        diff = sorted(set(b) ^ set(c))
        if worse or diff:
            code, verdict = 1, (f'instruction counts above the baseline by more than {a.tol} %: '
                                f'{", ".join(worse) or "none"}; cases added or removed: {", ".join(diff) or "none"}')
        elif stale:
            code, verdict = 2, (f'baseline stale, re-save with --save: {", ".join(stale)} below it by more than '
                                f'{a.tol} %')
        else:
            code, verdict = 0, f'every count within {a.tol} % of the baseline'
        print(f'\n{verdict}')
        if code:
            print(verdict, file=sys.stderr)
        sys.exit(code)
