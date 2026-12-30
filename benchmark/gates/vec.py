"""SIMD gate: each loop or array statement after a '! vec' line in kernel/src must be
vectorised, and TAGS loops have the tag.

    python vec.py [BUILD_DIR]     configure + build with -fopt-info-vec-optimized (gfortran);
                                  exit 1 when a tagged loop has no 'loop vectorized' note
                                  or the number of tags is not TAGS
"""
import glob
import os
import re
import subprocess
import sys

SRC = os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, os.pardir, 'kernel', 'src')
TAGS = 24                                                  # change it with the '! vec' lines


def tagged():
    """(file, first line, last line) of the loop or statement after each '! vec' line."""
    out = []
    for f in sorted(glob.glob(os.path.join(SRC, '*.f90')) + glob.glob(os.path.join(SRC, '*.inc'))):
        lines = open(f).read().splitlines()
        for i, s in enumerate(lines):
            if s.strip() != '! vec':
                continue
            ind = len(lines[i + 1]) - len(lines[i + 1].lstrip())
            if lines[i + 1].lstrip().startswith('do '):
                j = next(j for j in range(i + 2, len(lines))
                         if lines[j].startswith(' '*ind + 'end do'))
            else:
                j = next(j for j in range(i + 1, len(lines)) if not lines[j].endswith('&'))
            out.append((os.path.basename(f), i + 2, j + 1))
    return out


if __name__ == '__main__':
    b = sys.argv[1] if len(sys.argv) > 1 else os.path.join(SRC, os.pardir, 'build', 'vec')
    subprocess.run(['cmake', '-S', os.path.join(SRC, os.pardir), '-B', b, '-G', 'Ninja',
                    '-DCMAKE_BUILD_TYPE=Release', '-DCMAKE_Fortran_FLAGS=-fopt-info-vec-optimized'],
                   check=True, capture_output=True)
    log = subprocess.run(['cmake', '--build', b, '--target', 'peakmom_core', '--clean-first'],
                         check=True, capture_output=True, text=True)
    log = log.stdout + log.stderr
    notes = {(m[0], int(m[1])) for m in re.findall(r'([\w.]+):(\d+):\d+: optimized: loop vectorized', log)}
    bad = [t for t in tagged() if not any((t[0], n) in notes for n in range(t[1], t[2] + 1))]
    for f, i, j in bad:
        print(f'{f}:{i}: tagged loop not vectorised')
    n = len(tagged())
    print(f'{n - len(bad)} of {n} tagged loops vectorised, {TAGS} tags expected')
    sys.exit(1 if bad or n != TAGS else 0)
