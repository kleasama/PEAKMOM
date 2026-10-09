"""The far tables of the calibrated mode (docs/peakmom.tex, chapter 6, F3) by calib.py, saved by calib.save:

    OMP_NUM_THREADS=1 nice -n 10 python3 far.py [--pairs 500] [--seed 1000] [--procs 2] [--out far.npz]

Cells at their corners (calib.corner), cell maxima (6.4) and margin (6.7) by population size, the table by (6.5);
the cost rule (calib.price) on the instructions of the far rules (pm_far_tri) under callgrind on the SSE2 library;
r_s against the exact r on the far fill of the sphere of Table 6.1 by (6.8).
"""
import argparse
import multiprocessing
import os
import pickle
import re
import subprocess as sp
import sys
import tempfile

import numpy as np

import calib as c

pm = c.pm
SIZES = (125, 250, 500, 1000, 2000, 4000)
COST_PAIRS, DIST_INSTR = 20, 3100
BATCH = '__pm_api_MOD_tested_batch'
NPTS = (1, 3, 6, 7, 12, 16, 19, 25, 33, 37, 42, 61, 67, 81, 99, 114, 132, 150, 171, 192, 216, 243, 267, 294)


def cell(job):
    """A far cell's maxima (6.4) by family, its reference error, its last COST_PAIRS pairs and the ratios of (6.7) by
    family over its first m pairs, m in SIZES below its size and the whole."""
    key, seed, n, exact = job
    vt, vs, k = c.corner(key, seed, n, exact)
    m, rng = c.measure(vt, vs, k), np.random.default_rng([seed, *key])
    sizes = SIZES[:np.searchsorted(SIZES, len(vt))] + (len(vt),)
    return dict(cell=list(key), k=k, pairs=len(vt), ref=float(f"{m['ref'].max():.4g}"),
                max={f: [float(f'{x:.4g}') for x in m[f].max(0)] for f in c.FAMILIES},
                ratios={s: np.concatenate([c.halves(m[f][:s], rng) for f in c.FAMILIES]) for s in sizes},
                sub=(vt[-COST_PAIRS:], vs[-COST_PAIRS:], k))


def instr(jobs, procs):
    """Instructions per pair of jobs [(vt, vs, k, ops, fixed_order, tol)], all and those of the far rules (pm_far_tri),
    by callgrind on the SSE2 library, one thread, procs processes: a dump after each call of the batched entry, a first
    call filling the rule tables."""
    env = dict(os.environ, PEAKMOM_DLL=os.path.join(c.HERE, *[os.pardir]*3, 'lib', 'peakmom.so'))
    with tempfile.TemporaryDirectory() as tmp:
        runs = []
        for p in range(procs):
            with open(f'{tmp}/{p}.pkl', 'wb') as f:
                pickle.dump(jobs[p::procs], f)
            runs.append(sp.Popen(['valgrind', '--tool=callgrind', '--collect-atstart=no', '--compress-strings=no',
                                  '--toggle-collect=' + BATCH, '--dump-after=' + BATCH,
                                  f'--callgrind-out-file={tmp}/cg{p}', sys.executable, __file__, 'instr',
                                  f'{tmp}/{p}.pkl'], env=env, stdout=sp.DEVNULL, stderr=sp.DEVNULL))
        if any([r.wait() for r in runs]):
            raise RuntimeError('callgrind failed')
        out = []
        for j in range(len(jobs)):
            with open(f'{tmp}/cg{j % procs}.{j//procs + 2}') as f:
                x = f.read().split('\n')
            out.append(np.array([int(re.search(r'^totals: (\d+)', '\n'.join(x), re.M)[1]),
                                 sum(int(x[i + 2].split()[1]) for i, y in enumerate(x)
                                     if y == 'cfn=__pm_far_MOD_pm_far_tri')])/len(jobs[j][0]))
    return out


def _instr_child(path):
    with open(path, 'rb') as f:
        jobs = pickle.load(f)
    pm.tested_pairs(*jobs[0][:3], ops=c.ALL, tol=1e-12, threads=1)
    for vt, vs, k, ops, n, tol in jobs:
        pm.tested_pairs(vt, vs, k, ops=ops, threads=1, fixed_order=n, tol=tol)


def sphere_far(level=3, ka=4.8):
    """Bins of kappa_d, of r_s (4.1), of the bound r_c = |c_T - c_T'|/d_m of r and of the exact r of the far pairs
    of sphere.py's icosphere (unordered, no shared vertex, r_s from 0.25)."""
    import sphere
    P, F = sphere.icosphere(level)
    i, j = np.triu_indices(len(F), 1)
    m = ~(F[i][:, :, None] == F[j][:, None]).any((1, 2))
    vt, vs = P[F[i[m]]], P[F[j[m]]]
    g = c.geom(vt, vs)
    m = g['rs'] >= c.RS[0]
    vt, vs, dm = vt[m], vs[m], g['dm'][m]
    r = (g['rs'][m], np.linalg.norm(vt.mean(1) - vs.mean(1), axis=1)/dm, c.gap(vt, vs)/dm)
    return (np.searchsorted(c.KD[:-1], ka*dm, 'right'),) + tuple(np.searchsorted(c.RS, x, 'right') - 1 for x in r)


def project(ts, tr, w1):
    """Per L row: pairs, rule instructions per far pair of the sphere of Table 6.1 by tables ts (by r_s) and tr (by
    the exact r), the latter with DIST_INSTR where r_c gives another degree than r_s, and that share; pairs on the
    certified route by either table are left out."""
    kb, s, rc, r = sphere_far()
    q2 = dict(zip(c.STEPS[0], np.array(NPTS, float)**2))
    out = []
    for i in range(len(c.ROWS)):
        ds, (es, ec, er) = ts['order'][0, i, 0, 0, 0][kb, s], (tr['order'][0, i, 0, 0, 0][kb, x] for x in (s, rc, r))
        m = (ds > 0) & (es > 0)
        dist = np.mean(es[m] != ec[m])
        out.append([m.sum(), w1*np.mean([q2[d] for d in ds[m]]), w1*np.mean([q2[d] for d in er[m]]) + DIST_INSTR*dist,
                    dist])
    return np.array(out)


def far(n, seed, procs, path, commit):
    """The far tables to path: cells at their corners from seed (COST_PAIRS pairs in the bin of kappa_d to 60, where no
    real-k reference holds, and the certified route), the margin (6.7) by population size, the table by (6.5); r_s
    against the exact r by project, with a table of the regular real-k cells of the sphere's kappa_d at the exact r
    (seed + 1000); the cost rule by calib.price on instr: the far rules of a cell's last COST_PAIRS pairs at the row's
    tol at its order and certified, and (6.1) fitted to the rules of the degrees of STEPS at kappa_d 1.4, r_s 1, tol
    1e-6."""
    jobs = [(key, seed, COST_PAIRS if key[2] == len(c.KD) - 1 else n, False) for key in np.ndindex(c.SHAPE[3:])]
    with multiprocessing.Pool(procs) as pool:
        cells = pool.map(cell, sorted(jobs, key=lambda j: -j[2]*(j[0][2] + 1)), 1)
        exact = pool.map(cell, [((0, 0, kd, ax), seed + 1000, n, True) for kd, ax in np.ndindex(3, len(c.RS))], 1)
    cells.sort(key=lambda x: x['cell'])
    ms = [{tuple(x['cell']): {f: np.array(x['max'][f])[None] for f in c.FAMILIES} | {'ref': np.array([x['ref']])}
           for x in cs if x['pairs'] >= n} for cs in (cells, exact)]
    good = [x for x in cells if x['ref'] <= 10.0**-(c.ROWS[0] + 2) and x['pairs'] >= n]
    zeta = {s: max(3.0, np.percentile(np.concatenate([x['ratios'][s] for x in good]), 99)) for s in good[0]['ratios']}
    tables = [c.build(c.maxima({(0,) + key: m for key, m in x.items()}), zeta[max(zeta)]) for x in ms]
    t, sub, ops, ns = tables[0], {tuple(x['cell']): x['sub'] for x in cells}, (pm.L, c.ALL), len(c.STEPS[0])
    todo = [(0, i, f) + key for key in sub for i in range(len(c.ROWS)) for f in range(2) if t['order'][(0, i, f) + key]]
    w = instr([sub[0, 0, 2, 2] + (o, d, 1e-6) for o in ops for d in c.STEPS[0]] +
              [sub[key[3:]] + (ops[key[2]], m*int(t['order'][key]), 10.0**-c.ROWS[key[1]]) for m in (0, 1)
               for key in todo], procs)
    sweep = np.reshape(w[:2*ns], (2, ns, 2))[..., 1]
    fit = [np.polyfit(np.array(NPTS, float)**2, sweep[f], 1) for f in range(2)]
    cost = np.full((2,) + c.SHAPE, np.nan)
    for i, key in enumerate(todo):
        cost[(0,) + key], cost[(1,) + key] = w[2*ns + len(todo) + i][1], w[2*ns + i][1]
    c.save(path, c.price(t, cost), {(0,) + key: m for key, m in ms[0].items()}, commit, pairs=n, seed=seed,
           sizes=np.array(list(zeta)), zeta=np.array(list(zeta.values())), sweep=sweep, w1=np.array(fit)[:, 0],
           sphere=project(*tables, fit[0][0]), exact=tables[1]['order'][0, :, :, 0, 0, :3],
           exact_ref=np.array([x['ref'] for x in exact]))


if __name__ == '__main__':
    if sys.argv[1:2] == ['instr']:
        _instr_child(sys.argv[2])
        sys.exit()
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--pairs', type=int, default=500)
    ap.add_argument('--seed', type=int, default=1000)
    ap.add_argument('--procs', type=int, default=2)
    ap.add_argument('--out', default=os.path.join(c.HERE, 'far.npz'))
    a = ap.parse_args()
    far(a.pairs, a.seed, a.procs, a.out, sp.run(['git', 'rev-parse', '--short', 'HEAD'], cwd=c.HERE,
                                                        capture_output=True, text=True).stdout.strip())
