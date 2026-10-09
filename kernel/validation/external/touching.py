"""Touching pairs against DIRECTFN and DEMCEM: cost at matched accuracy (docs/BENCHMARKS.md, chapter 4).

Blocks L, K and nK of the self, edge and vertex pairs of pairs.py.  The competitors run through the driver that
build.sh makes in $PEAKMOM_EXTERNAL; their e^{jwt} values are conjugated, DEMCEM's divided by 4 pi.  References: L as
in pairs.py, K and nK where PEAKMOM at tol 1e-14 and DIRECTFN at order 30 agree.  A competitor is credited with its
cheapest order meeting the target, PEAKMOM with its cost at tol = target and with its cheapest tol meeting it.  Both
competitors must reach the reference to 1e-13 at order 30 before any timing.
"""
import argparse
import os
import subprocess

import pairs  # first: it holds the BLAS and Numba pools to one thread before NumPy loads
import numpy as np
from stress import rel

EXE = os.path.join(os.environ.get('PEAKMOM_EXTERNAL', os.path.expanduser('~/.cache/peakmom-external')), 'touching')
CLS = dict(self='st', edge='ea', vertex='va')


def driver(code, cls, ker, pts, k, n, reps):
    """µs per call, best of reps calls in each of three processes (one process in 30 runs slower throughout), and
    the values."""
    args = [EXE, code, cls, ker, '%.17g' % k, str(n), str(reps), *('%.17g' % x for x in np.ravel(pts))]
    out = [subprocess.run(args, capture_output=True, text=True, check=True).stdout.split() for _ in range(3)]
    v = np.array(out[0][1:], float)
    return min(float(o[0]) for o in out), v[0::2] + 1j*v[1::2]


def competitor(code, cls, op, P, Q, k, n, reps):
    """Block op at order n in PEAKMOM's convention, and µs per pair (DIRECTFN's L: its ws and const kernels)."""
    shared = {'st': [0, 1, 2], 'ea': [1, 0], 'va': [0]}[cls]  # Q opens with P's shared vertices in this order
    assert np.array_equal(Q[:len(shared)], P[shared])
    pts = {'st': P, 'ea': [*P, Q[2]], 'va': [*P, Q[1], Q[2]]}[cls]
    if code == 'dem' or op != 'L':
        t, v = driver(code, cls, dict(L='ws', K='ss', nK='nxss')[op], pts, k, n, reps)
        return np.conj(v.reshape(3, 3))/(4*np.pi if code == 'dem' else 1), t
    (t1, W), (t2, C) = driver(code, cls, 'ws', pts, k, n, reps), driver(code, cls, 'const', pts, k, n, reps)
    return -1j*k*(np.conj(W.reshape(3, 3)) - np.outer(pairs.rwg(P)[1], pairs.rwg(Q)[1])*np.conj(C[0])/k**2), t1 + t2


def reference(cls, op, P, Q, k):
    """PEAKMOM at tol 1e-14 and the other routes' agreement with it: reference.py (L only), DIRECTFN and DEMCEM at
    order 30."""
    Z, agree = pairs.reference(P, Q, k)[:2] if op == 'L' else (pairs.peakmom(P, Q, k, 1e-14, 1, 1, op)[0], None)
    top = {c: rel(competitor(c, cls, op, P, Q, k, 30, 1)[0], Z) for c in ('dfn', 'dem')}
    assert max(top.values()) <= 1e-13, top
    return Z, ', '.join(f'{c} {v:.0e}' for c, v in (('reference.py', agree), *top.items()) if v is not None)


def sweep(code, cls, op, P, Q, k, ref, reps):
    """(order, µs, error) up to the order whose error is below every target."""
    out = []
    for n in range(1, 31):
        Z, us = competitor(code, cls, op, P, Q, k, n, reps)
        out.append((n, us, rel(Z, ref)))
        if out[-1][2] < 0.1*min(pairs.TOLS):
            break
    return out


def cheapest(runs, eps):
    ok = [r for r in runs if r[2] <= eps]
    return min(ok, key=lambda r: r[1]) if ok else None


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--repeat', type=int, default=5)
    a = ap.parse_args()
    k = pairs.K
    print('| pair | block | target | routes agree to | PEAKMOM at tol = target | PEAKMOM, cheapest tol | DIRECTFN | DEMCEM |')
    print('|---|---|---|---|---|---|---|---|')
    for name, kind, P, Q in pairs.pairs()[:3]:
        cls = CLS[kind]
        for op in ('L',) if cls == 'st' else ('L', 'K', 'nK'):
            ref, agree = reference(cls, op, P, Q, k)
            pk = {t: pairs.peakmom(P, Q, k, t, 200, a.repeat, op) for t in (float(f'1e-{n}') for n in range(1, 15))}
            own = [(t, us, rel(Z, ref)) for t, (Z, _, _, us) in pk.items()]
            comp = {c: sweep(c, cls, op, P, Q, k, ref, a.repeat) for c in ('dfn', 'dem')}
            for eps in pairs.TOLS:
                Z, _, _, us = pk[eps]
                o = cheapest(own, eps)
                cells = [f'{pairs.fmt(us)} µs, {rel(Z, ref):.1e}', f'{pairs.fmt(o[1])} µs (tol {o[0]:.0e})' if o else '—']
                for c in ('dfn', 'dem'):
                    r = cheapest(comp[c], eps)
                    cells.append(f'{pairs.fmt(r[1])} µs (N {r[0]})' if r else '—')
                print(f'| {name} | {op} | {eps:.0e} | {agree} | ' + ' | '.join(cells) + ' |', flush=True)
