"""Run all benchmarks from one table: every script with its gates, then one table of errors and times.

    python3 benchmark/run.py [ci|nightly|validate] [--report]

Writes reports/<script>.json and the table to reports/suite.md; --report: a PDF per script too.
Exit code 1: a gate failed or a script crashed; the other scripts still run.
"""
import argparse
import json
import os
import shlex
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, os.pardir, 'reports')
HEAD = ('script', 'N', 'fill s', 'M entries/s', 'solve s', 'total s', 'gate')
SUITE = {                                                # one line per script and tier; comment: measured value
    'ci': (
        "sphere/icosphere.py --level 1 --ka 1 --form 'L,nK,L|nK' --threads 0 --max far=0.15",       # 8.9e-2
        'sphere/layered.py --max far=3.6e-2',                                                       # 2.4e-2
        'sphere/junction.py --curved --p 2 --level 2 --max far=2e-3',   # metal core at the cut: 1.4e-3
        'pifa/conformal.py --max power_err=1e-6',
        'patch/inset.py --max yin_err=0.03',                                                        # 0.7 %
        'yagi/yagi.py --check'),                                        # limits: yagi.checks; Z21 0.47 %
    'nightly': (                                                        # best results; needs gmsh
        'sphere/layered.py --geo curved --p 2 --levels 2 --max far=1e-4',                           # 6.6e-5
        'pifa/conformal.py --mesher gmsh --geo curved --p 2 --max zin_err=0.02 --max power_err=1e-6',   # Zin 0.6 %
        'patch/inset.py --copper 0.035 --max yin_err=0.01'),                                        # 0.3 %
    'validate': (                                                       # mesh and degree series of the handbook
        "sphere/icosphere.py --level 2 --p 1,2,3 --form 'L,nK,L|nK' --threads 0 --max far=0.15",
        'sphere/layered.py --levels 2,3 --max far=3.6e-2',
        'sphere/octants.py --level 3 --max far=3.6e-2',
        'pifa/conformal.py --p 1,2 --max power_err=1e-6',
        'patch/inset.py --cell 1,0.5 --max yin_err=0.03',
        'yagi/yagi.py --n 80,160,240 --check')}


def rows(name, path, code):
    """Table rows of one script: a row per run with the gated value nearest to its limit, then the failed gates."""
    if not os.path.exists(path):
        return [(name, *'-----', f'FAIL: exit code {code}, no result file')]
    with open(path) as f:
        res = json.load(f)
    lim, out = res['limits'], []
    for r in res['runs']:
        N, t = r['N'], r['times']
        near = max((k for k in lim if r.get(k) is not None), key=lambda k: r[k]/lim[k], default=None)
        out.append((name, N, f"{t['fill']:.2f}", f"{N*N/1e6/t['fill']:.3g}", f"{t['solve']:.2f}",
                    f'{sum(t.values()):.2f}', f'{near} {r[near]:.2g} (limit {lim[near]:g})' if near else '-'))
    return out + [(name, *'-----', f'FAIL: {text}') for text in res['failed']]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('tier', nargs='?', default='ci', choices=SUITE, help='lines of the table to run (default ci)')
    ap.add_argument('--report', action='store_true', help='also a PDF report per script')
    a = ap.parse_args(argv)
    os.makedirs(OUT, exist_ok=True)
    table, failed = [HEAD, ['---']*len(HEAD)], False
    for line in SUITE[a.tier]:
        script, *args = shlex.split(line)
        name = os.path.splitext(os.path.basename(script))[0]
        path = os.path.join(OUT, name + '.json')
        if os.path.exists(path):
            os.remove(path)                              # a crash must not show the last result
        print(f'\n== {line}', flush=True)
        code = subprocess.call([sys.executable, os.path.join(HERE, script), *args, '--json', path,
                                *['--report']*a.report])
        failed |= code != 0
        table += rows(name, path, code)
    text = ''.join('| ' + ' | '.join(map(str, r)) + ' |\n' for r in table)
    print('\n' + text, end='')
    with open(os.path.join(OUT, 'suite.md'), 'w') as f:
        f.write(text)
    return int(failed)


if __name__ == '__main__':
    sys.exit(main())
