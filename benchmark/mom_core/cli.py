"""Command line of the benchmark scripts: shared options, stage times, Markdown table, gates, JSON result."""
import argparse
import datetime
import json
import shlex
import sys

import numpy as np

import engine as en
import report as rp


STAGES = ('mesh', 'fill', 'rhs', 'solve', 'post')         # one clock per stage, the same in every script


def limit(text):
    """(KEY, limit) of --max KEY=LIMIT."""
    key, _, value = text.rpartition('=')
    return key, float(value)


def parser(doc, name, png=None):
    """ArgumentParser of the script name: --order, --threads, --json, --max, --report, --phase; --png if its
    help text png is given."""
    ap = argparse.ArgumentParser(description=doc.splitlines()[0])
    ap.add_argument('--order', type=int, default=0, help='0 frozen orders, -1 fast preset')
    ap.add_argument('--threads', type=int, default=0, help='engine and solve threads (0: OMP_NUM_THREADS or all cores)')
    ap.add_argument('--json', help='write results to this file')
    ap.add_argument('--max', type=limit, action='append', default=[], metavar='KEY=LIMIT',
                    help='exit 1 when the result KEY of a run is above LIMIT (repeatable)')
    if png:
        ap.add_argument('--png', help=png + ' (needs matplotlib)')
    rp.option(ap, name, phase=True)
    return ap


def start(a, argv, name, title):
    """Set the threads and print their note; the report of --report, or None."""
    R = rp.start(a.report, name, title, argv, a.threads, a.phase)
    print(en.thread_note(a.threads))
    return R


def times(t):
    """{stage: seconds} of the six perf_counter readings t around the STAGES."""
    return {s: b - a for s, a, b in zip(STAGES, t, t[1:])}


def numbers(text):
    """Floats of a comma list."""
    return [float(v) for v in text.split(',')]


def row(cells):
    """One row of a Markdown table on stdout."""
    print('| ' + ' | '.join(map(str, cells)) + ' |', flush=True)


def header(names):
    """Head of a Markdown table."""
    row(names)
    print('|' + '---|'*len(names))


def finish(a, name, argv, runs, keys, limits=()):
    """Gates and result file of a script; exit code 0 or 1.  Gates {KEY: LIMIT}: limits, then --max, on every run.
    NaN fails, and so does a KEY without a value (None) in all runs.  --json: command, commit, date, machine,
    threads, limits, failed gates, the keys of each run; complex as [re, im]."""
    limits = {**dict(limits), **dict(a.max)}
    values = {k: [r[k] for r in runs if r.get(k) is not None] for k in limits}
    failed = [f'{k}: no value' for k, v in values.items() if not v]
    failed += [f'{k} {v:.3g} > {limits[k]:g}' for k in limits for v in values[k] if not v <= limits[k]]
    if a.json:
        sha, _, dirty = rp.commit()
        plain = lambda z: z.tolist() if isinstance(z, (np.ndarray, np.generic)) else [z.real, z.imag]
        with open(a.json, 'w') as f:
            json.dump(dict(command=shlex.join([f'{name}.py', *(sys.argv[1:] if argv is None else argv)]),
                           commit=sha + ' + local changes'*dirty,
                           date=datetime.datetime.now().astimezone().isoformat(timespec='seconds'),
                           machine=rp.machine(), threads=en.threads(a.threads), limits=limits, failed=failed,
                           runs=[{k: r[k] for k in keys} for r in runs]), f, indent=1, default=plain)
    if failed:
        print('failed: ' + '; '.join(failed))
    return int(bool(failed))
