"""Command line of the benchmark scripts: shared options, Markdown table, JSON results."""
import argparse
import json

import numpy as np

import engine as en
import report as rp


def parser(doc, name, png):
    """ArgumentParser of the script name: --order, --threads, --json, --png (help: png), --report, --phase."""
    ap = argparse.ArgumentParser(description=doc.splitlines()[0])
    ap.add_argument('--order', type=int, default=0, help='0 frozen orders, -1 fast preset')
    ap.add_argument('--threads', type=int, default=0, help='engine and solve threads (0: all)')
    ap.add_argument('--json', help='write results to this file')
    ap.add_argument('--png', help=png + ' (needs matplotlib)')
    rp.option(ap, name, phase=True)
    return ap


def start(a, argv, name, title):
    """Set the threads and print their note; the report of --report, or None."""
    R = rp.start(a.report, name, title, argv, a.threads, a.phase)
    print(en.thread_note(a.threads))
    return R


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


def save_json(path, results, keys):
    """The keys of each result dict as a JSON list; complex values as [re, im], arrays as lists."""
    plain = lambda z: z.tolist() if isinstance(z, np.ndarray) else [z.real, z.imag]
    with open(path, 'w') as f:
        json.dump([{k: r[k] for k in keys} for r in results], f, indent=1, default=plain)
