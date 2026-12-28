"""Gate: the library exports the entries of exports.def and peakmom.h, no other symbol (Linux, macOS).

    python exports.py LIB [--nm NM]
"""
import argparse
import pathlib
import re
import subprocess
import sys

R = pathlib.Path(__file__).resolve().parents[2]
MAC = sys.platform == 'darwin'  # Mach-O names have one more leading underscore

ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
ap.add_argument('lib', type=pathlib.Path)
ap.add_argument('--nm', default='nm')
a = ap.parse_args()

out = subprocess.run([a.nm, *(['-gU'] if MAC else ['-D', '--defined-only']), a.lib],
                     capture_output=True, text=True, check=True).stdout
got = {f[-1][MAC:] for f in map(str.split, out.splitlines()) if len(f) == 3}
if MAC:  # weak symbols of the GCC runtime (libemutls_w, libheapt_w): one copy per process
    got = {n for n in got if not n.startswith(('__emutls_', '__gcc_nested_func_ptr_'))}
want = set((R / 'kernel/exports.def').read_text().split()[1:])
head = set(re.findall(r'^int (peakmom_\w+)\(', (R / 'kernel/peakmom.h').read_text(), re.M))
bad = [f'{what}: {", ".join(sorted(names)[:5])} ({len(names)})' for what, names in (
    ('exported, not in exports.def', got - want), ('in exports.def, not exported', want - got),
    ('exports.def and peakmom.h differ', want ^ head)) if names]
sys.exit('exports: ' + '; '.join(bad) if bad else print(f'exports ok: {len(got)} symbols'))
