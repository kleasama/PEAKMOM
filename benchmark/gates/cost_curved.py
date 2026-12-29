"""Cost of the curved entries, one call per case: handbook tab:cv-instr, tab:cv-time.

    python3 cost_curved.py            instructions [M] under callgrind (library of make build MARCH=sse2)
    python3 cost_curved.py --time     least time of 20 calls [ms], one core (default build)

Columns: L (code 1), then L, nL, K, nK (code 15).  Triangles: cost_curved.c and the notes of tab:cv-instr.
"""
import argparse
import concurrent.futures
import os
import re
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, os.pardir, os.pardir)
sys.path[:0] = [os.path.join(ROOT, 'benchmark', 'mom_core')]
from engine import curved_tables

# name, mode, a, b, source of L, of the four blocks (0 plain, 1 rotated; None: no such run)
PAIRS = (('self', 'self', 0), ('edge', 'edge', 1), ('edge, skewed', 'edge', 0), ('vertex', 'vertex', 0))
TOUCH = [(*c, 0, 0, 1) for c in PAIRS]
CASES = [*TOUCH, *((f'far, shift {s}', 'far', s, 0, 0, 0) for s in (1.6, 2.5, 5)),
         ('100 points, 1.6 to 4', 'point', 1.6, 0, None, 0),
         *((f'100 plane waves, k {k}', 'pw', k, 0, None, 0) for k in (2, 8)),
         *((f'near, {("plain", "rotated")[r]}, q {c/4:g}, gap {g}', 'near', g, c, r, r)
           for g, c, r in ((.1, .15, 0), (.1, .05, 0), (.1, .15, 1), (.1, .05, 1), (.002, .15, 0), (.002, .15, 1)))]
TIMED = [*((*c, 0, 0, 0) for c in PAIRS), ('far, shift 2.5', 'far', 2.5, 0, 0, 0),
         ('near, q 0.0375, gap 0.1', 'near', .1, .15, 0, 0)]


def one(exe, folder, timed, mode, p, ops, rot, a, b):
    """Milliseconds or 10^6 instructions of one case."""
    cmd = [exe, os.path.join(folder, f'p{p}.txt'), mode, *map(str, (p, ops, rot, a, b))]
    if timed:
        return float(subprocess.run([*cmd, '20'], capture_output=True, text=True, check=True).stdout)
    entry = {'point': 'point', 'pw': 'pw'}.get(mode, 'tested_pair')
    tool = ['valgrind', '--tool=callgrind', '--callgrind-out-file=/dev/null',
            f'--toggle-collect=peakmom_eval_{entry}_curved']
    e = subprocess.run([*tool, *cmd], capture_output=True, text=True, check=True)
    return int(re.search(r'Collected : (\d+)', e.stderr)[1])/1e6


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--time', action='store_true', help='milliseconds in place of instructions')
    ap.add_argument('--lib', default=os.path.join(ROOT, 'lib', 'peakmom.so'))
    a = ap.parse_args()
    lib, orders = os.path.abspath(a.lib), (1, 2, 3) if a.time else (1, 3)
    with tempfile.TemporaryDirectory() as tmp, \
            concurrent.futures.ThreadPoolExecutor(1 if a.time else os.cpu_count()) as ex:
        exe = os.path.join(tmp, 'cost')
        subprocess.check_call(['cc', '-O2', '-o', exe, os.path.join(HERE, 'cost_curved.c'),
                               '-I' + os.path.join(ROOT, 'kernel'), lib, '-Wl,-rpath,' + os.path.dirname(lib), '-lm'])
        for p in orders:
            np.savetxt(os.path.join(tmp, f'p{p}.txt'), np.concatenate([np.ravel(t) for t in curved_tables(p)]))
        rows = [(name, [ex.submit(one, exe, tmp, a.time, mode, p, ops, rot, x, y) if rot is not None else None
                        for p in orders for ops, rot in ((1, plain), (15, four))])
                for name, mode, x, y, plain, four in (TIMED if a.time else CASES)]
        print('| case | ' + ' | '.join(f'p {p} {c}' for p in orders for c in ('L', 'four')) + ' |')
        print('|---' * (1 + 2*len(orders)) + '|')
        for name, jobs in rows:
            print(f'| {name} | ' + ' | '.join(f'{j.result():.3g}' if j else '' for j in jobs) + ' |', flush=True)
