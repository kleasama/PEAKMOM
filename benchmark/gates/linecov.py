"""Line coverage of the kernel from a coverage build: python3 linecov.py OBJ [min %] [min % of a file].

Runs gcov over the notes of the baseline library objects, prints a markdown table per source file
with the unexecuted lines, and exits 1 when the total or a file is below its minimum.
"""
import argparse
import glob
import os
import shutil
import subprocess
import sys
import tempfile

ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
ap.add_argument('obj', help='kernel/build/coverage/CMakeFiles/peakmom_core.dir/src')
ap.add_argument('need', nargs='?', type=float, default=0, help='minimum of the total [%%]')
ap.add_argument('floor', nargs='?', type=float, default=0, help='minimum of each file [%%]')
a = ap.parse_args()
obj, need, floor = os.path.abspath(a.obj), a.need, a.floor
SRC = os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, os.pardir, 'kernel', 'src')
with tempfile.TemporaryDirectory() as tmp:
    for f in glob.glob(os.path.join(SRC, '*.inc')):      # gcov looks for an include file in its own folder
        shutil.copy(f, tmp)
    subprocess.run(['gcov', '-o', obj] + sorted(glob.glob(os.path.join(obj, '*.gcno'))), cwd=tmp,
                   capture_output=True, text=True, check=True)
    rows, tot = [], [0, 0]
    for fn in sorted(glob.glob(os.path.join(tmp, '*.gcov'))):
        src, seen = None, {}
        for line in open(fn):
            if line.count(':') < 2:
                continue
            count, num, text = (s.strip() for s in line.split(':', 2))
            if num == '0':
                src = text[7:] if text.startswith('Source:') else src
            elif count != '-':
                seen[int(num)] = seen.get(int(num), False) or count not in ('#####', '=====')
        if src is None or not os.path.isfile(os.path.join(SRC, os.path.basename(src))):
            continue
        miss = sorted(ln for ln, ok in seen.items() if not ok)
        gaps = []
        for ln in miss:
            if gaps and ln == gaps[-1][1] + 1:
                gaps[-1][1] = ln
            else:
                gaps.append([ln, ln])
        tot[0] += len(seen) - len(miss)
        tot[1] += len(seen)
        rows.append((os.path.basename(src), len(seen), len(seen) - len(miss),
                     ' '.join(f'{a}-{b}' if a != b else f'{a}' for a, b in gaps)))
print('| file | lines | executed | % | missing |\n|---|---|---|---|---|')
for name, n, hit, missing in rows:
    print(f'| {name} | {n} | {hit} | {100*hit/max(n, 1):.1f} | {missing} |')
pct = 100*tot[0]/max(tot[1], 1)
print(f'| **total** | {tot[1]} | {tot[0]} | **{pct:.1f}** | |')
low = [r[0] for r in rows if 100*r[2] < floor*r[1]]
if low:
    print(f'\nbelow {floor:g} %:', *low)
sys.exit(0 if rows and pct >= need and not low else 1)
