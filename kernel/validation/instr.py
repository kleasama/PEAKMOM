"""Instruction counts of PEAKMOM under callgrind: load-independent numbers for a change to be judged by.

    python instr.py [--lib ../lib/peakmom.so] [--pairs 20] [--level 2]     markdown table
                    [--save FILE] [--compare FILE] [--tol 0.5]

The SSE2 library is the one valgrind can execute; per-class pairs are L|nK RWG at k diam 2.4 and 24, tol 1e-6
and 1e-8 (piercing and overlap pairs a tenth as many), point the potentials at a point 0.1 diam above the
centroid, pw the plane-wave moments for one direction, and the fill is an icosphere (level 2: 320 triangles) at
ka 4.5, tol 1e-6, L|nK on one thread.  The runs go in parallel, one per CPU, the longest first.  --save writes
the counts per pair as a baseline (data/instr.json is the tracked one); --compare runs at the baseline's library,
pairs and level and exits 1 when a count rises by more than --tol percent or the cases differ, 2 when one falls by
more than --tol (the baseline is stale: the change that moves a count saves it again in the same commit).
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
sys.path.insert(0, HERE)
CLASSES = ('self', 'edge', 'vertex', 'contact', 'piercing', 'overlap', 'near', 'far', 'point', 'pw')
FEW = ('piercing', 'overlap')
COLS = (('2.4', '1e-6'), ('2.4', '1e-8'), ('24', '1e-8'))


def run(exe, args):
    r = subprocess.run(['valgrind', '--tool=callgrind', '--callgrind-out-file=/dev/null', exe] + [str(a) for a in args],
                       capture_output=True, text=True)
    m = re.search(r'Collected : (\d+)', r.stderr)
    if r.returncode != 0 or not m:
        sys.exit(f'{exe} {args}: rc {r.returncode}\n{r.stdout}{r.stderr[-800:]}')
    return int(m.group(1)), r.stdout.strip()


def measure(exe, mesh, nt, pairs):
    """Instructions per pair, rounded, keyed 'class k-diam tol' (the difference of 2n and n identical pairs over
    n, so that the fixed cost of a call drops out; n = pairs, a tenth for FEW) and 'fill' (the fill less a
    one-pair call over nt^2); the cases with status 5 (not met) and the driver's line of the fill."""
    cases = list(itertools.product(CLASSES, COLS))
    m = {cls: max(1, pairs//10) if cls in FEW else pairs for cls in CLASSES}
    jobs = {(cls, kd, tol, n): [cls, n, kd, tol] for cls, (kd, tol) in cases for n in (m[cls], 2*m[cls])}
    jobs.update(one=['self', 1], fill=['fill', mesh, 4.5, 1e-6])
    keys = sorted(jobs, key=lambda j: (jobs[j][0] != 'fill', jobs[j][0] not in ('near',) + FEW))
    cpus = len(os.sched_getaffinity(0)) if hasattr(os, 'sched_getaffinity') else os.cpu_count()
    with concurrent.futures.ThreadPoolExecutor(cpus) as ex:
        r = dict(zip(keys, ex.map(lambda j: run(exe, jobs[j]), keys)))
    out = {f'{cls} {kd} {tol}': round((r[cls, kd, tol, 2*m[cls]][0] - r[cls, kd, tol, m[cls]][0])/m[cls])
           for cls, (kd, tol) in cases}
    out['fill'] = round((r['fill'][0] - r['one'][0])/nt**2)
    nm = sorted({' '.join(j[:3]) if isinstance(j, tuple) else j for j in r if re.search(r'\brc 5\b', r[j][1])})
    return out, nm, r['fill'][1]


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--lib', default=os.path.join(HERE, os.pardir, os.pardir, 'lib', 'peakmom' + ('.dylib' if sys.platform == 'darwin' else '.so')))
    ap.add_argument('--pairs', type=int, default=20)
    ap.add_argument('--level', type=int, default=2)
    ap.add_argument('--save', help='write the counts per pair to this JSON baseline')
    ap.add_argument('--compare', help='JSON baseline to compare with; exit 1 on a rise, 2 on a fall above --tol')
    ap.add_argument('--tol', type=float, default=0.5, help='percent a count may move from the baseline')
    a = ap.parse_args()
    if not shutil.which('valgrind'):
        sys.exit('valgrind not found')
    base = json.load(open(a.compare)) if a.compare else None
    if base is not None:
        if base.get('library') != os.path.basename(a.lib):
            sys.exit(f'baseline of {base.get("library")}, library {os.path.basename(a.lib)}')
        a.pairs, a.level = base['pairs'], base['level']
    from sphere import icosphere, Mesh
    with tempfile.TemporaryDirectory() as tmp:
        exe = os.path.join(tmp, 'instr')
        subprocess.check_call(['cc', '-O1', '-o', exe, os.path.join(HERE, 'instr.c'), '-I' + os.path.join(HERE, os.pardir),
                               os.path.abspath(a.lib), '-Wl,-rpath,' + os.path.dirname(os.path.abspath(a.lib)), '-lm'])
        mesh = Mesh(*icosphere(a.level))
        nt = len(mesh.V)
        fn = os.path.join(tmp, 'mesh.txt')
        with open(fn, 'w') as f:
            f.write(f'{nt}\n')
            np.savetxt(f, mesh.V.reshape(nt, 9), fmt='%.17g')
        c, nm, out = measure(exe, fn, nt, a.pairs)
    print(f'PEAKMOM instruction counts ({os.path.basename(a.lib)}, callgrind): per pair, point or direction, the '
          f'difference between 2n and n identical ones over n, n = {a.pairs} ({max(1, a.pairs//10)} for '
          f'{" and ".join(FEW)})\n')
    print('| case | ' + ' | '.join(f'k diam {kd}, tol {tol}' for kd, tol in COLS) + ' |\n' + '|---'*(len(COLS) + 1)
          + '|')
    for cls in CLASSES:
        print(f'| {cls} | ' + ' | '.join(f'{c[f"{cls} {kd} {tol}"]/1e3:.1f} k' for kd, tol in COLS) + ' |')
    print(f'\n| fill | instructions | per pair |\n|---|---|---|\n| icosphere level {a.level}, {nt} triangles, '
          f'ka 4.5, tol 1e-6, L\\|nK | {c["fill"]*nt**2/1e9:.3f} G | {c["fill"]/1e3:.1f} k |\n\n{out}\n'
          f'status 5 (not met): {", ".join(nm) or "none"}')
    if a.save:
        with open(a.save, 'w') as f:
            json.dump(dict(library=os.path.basename(a.lib), pairs=a.pairs, level=a.level, counts=c), f, indent=1)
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
