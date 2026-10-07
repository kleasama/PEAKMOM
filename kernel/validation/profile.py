"""Where a single-threaded PEAKMOM fill spends its time: runs profile_peakmom (-DPM_PROFILE=ON)
and turns its program-counter samples into source lines through addr2line.
"""
import argparse
import collections
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
EXE = os.path.join(HERE, os.pardir, 'build', 'release', 'bin', 'profile_peakmom.exe')


def resolve(exe, addrs):
    """(routine, file:line) of each address: the enclosing symbol and the line, inlined or not."""
    out = subprocess.run(['addr2line', '-f', '-C', '-e', exe] + ['0x%x' % a for a in addrs],
                         capture_output=True, text=True, check=True).stdout.splitlines()
    return list(zip(out[0::2], out[1::2]))


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--exe', default=EXE)
    ap.add_argument('--cells', type=int, default=16, help='plate cells per side (2 n^2 triangles)')
    ap.add_argument('--order', type=int, default=1, help='fixed quadrature order, 0 for the tol ladder')
    ap.add_argument('--tol', type=int, default=6, help='log10(1/tol)')
    ap.add_argument('--reps', type=int, default=40)
    ap.add_argument('--ops', type=int, default=1, help='1 L, 2 nL, 4 K, 8 nK, added')
    ap.add_argument('--sep', type=int, default=0, help='plate widths to a second plate: all far')
    ap.add_argument('--top', type=int, default=25)
    a = ap.parse_args()
    a.exe = os.path.abspath(a.exe)
    if not os.path.exists(a.exe):
        sys.exit(f'{a.exe} not found: cmake --preset release -DPM_PROFILE=ON && '
                 'cmake --build --preset release --target profile_peakmom')
    run = subprocess.run([a.exe, str(a.cells), str(a.order), str(a.tol), str(a.reps),
                          str(a.ops), str(a.sep)],
                         cwd=HERE, capture_output=True, text=True, check=True)
    print(run.stdout.strip())
    with open(os.path.join(HERE, 'pm_samples.txt')) as f:
        head, rest = f.readline(), f.read().split()
    load = int(head.split()[-1], 16)
    want = subprocess.run(['objdump', '-p', a.exe], capture_output=True, text=True, check=True).stdout
    base = int([l for l in want.splitlines() if 'ImageBase' in l][0].split()[-1], 16)
    lo, hi = load, load + 0x10000000                          # samples outside the image are the OS
    pcs = [int(x, 16) - load + base for x in rest if lo <= int(x, 16) < hi]
    print(f'{len(rest) - len(pcs)} of {len(rest)} samples outside the image, dropped')
    if not pcs:
        sys.exit('no samples')
    hits = collections.Counter(pcs)
    addrs = list(hits)
    frames = resolve(a.exe, addrs)
    assert len(frames) == len(addrs), (len(frames), len(addrs))
    fun, line = collections.Counter(), collections.Counter()
    for addr, (f, where) in zip(addrs, frames):               # outermost real frame of the sample
        fun[f] += hits[addr]
        line[(f, os.path.basename(where))] += hits[addr]
    n = sum(hits.values())
    print(f'\n{n} samples\n\n| % | samples | routine |\n|---|---|---|')
    for f, c in fun.most_common(a.top):
        print(f'| {100*c/n:.1f} | {c} | {f} |')
    print(f'\n| % | routine | line |\n|---|---|---|')
    for (f, where), c in line.most_common(a.top):
        print(f'| {100*c/n:.1f} | {f} | {where} |')
