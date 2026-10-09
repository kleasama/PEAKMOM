"""Accuracy against cost of one triangle pair: PEAKMOM on the common test pairs (docs/BENCHMARKS.md, chapter 3).

Block: the 3 x 3 half-RWG EFIE block L, e^{-iwt}, g = e^{ikR}/(4 pi R).  Error: max|L - Lref| / max|Lref| against the
reference of two independent routes, PEAKMOM at tol 1e-14 and the moments of validation/reference.py.  Cost:
microseconds per pair on one thread, best of --repeat batched calls.  Needs NumPy, SciPy and Numba.
"""
import argparse
import os
import sys

os.environ.update(OMP_NUM_THREADS='1', NUMBA_NUM_THREADS='1')  # BLAS and Numba pools on one thread beside the timed one
import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, os.pardir, os.pardir), os.path.join(HERE, os.pardir)]
import peakmom as pm  # noqa: E402
import reference as ref  # noqa: E402
from bench import best, steady  # noqa: E402
from stress import rel  # noqa: E402

D, K = 0.1, 2*np.pi                       # DIRECTFN's examples: squares of side 0.1 at k0 = 2 pi
TOLS = (1e-3, 1e-4, 1e-6, 1e-8, 1e-10, 1e-12)


def pairs():
    """Name, class and the triangles (P, Q) of every test pair, in DIRECTFN's examples/Full_Paper_Examples/c++: ST is
    T11 of tri_vs_quad.cpp; EA and VA pair it with a half of the square folded into x = d of ss_ea_one_N.cpp and
    ss_va_one_N.cpp.  The near and far pairs move ST's triangle."""
    r1, r2, r3 = [0, 0, 0], [D, 0, 0], [D, D, 0]
    T = np.array([r3, r1, r2], float)
    out = [('ST', 'self', T, T),
           ('EA', 'edge', np.array([r2, r3, r1], float), np.array([r3, r2, [D, 0, D]], float)),
           ('VA', 'vertex', T, np.array([r3, [D, 2*D, D], [D, 2*D, 0]], float))]
    out += [(f'gap {g:g} d', 'far' if g > 0.3 else 'near', T, T + [0.3*D, 0.2*D, g*D]) for g in (0.5, 0.1, 0.01, 0.001)]
    return out + [('3 d', 'far', T, T + [3*D, 0.4*D, 0.7*D])]


def rwg(P):
    """F[i, a] = f_i(p_a) of the half-RWG function with free vertex i, and its divergence."""
    ell = np.linalg.norm(P[[1, 2, 0]] - P[[2, 0, 1]], axis=1)
    area = 0.5*np.linalg.norm(np.cross(P[1] - P[0], P[2] - P[0]))
    return (ell/(2*area))[:, None, None]*(P[None, :, :] - P[:, None, :]), ell/area


def efie_from_moments(P, Q, A, k):
    """L from the nodal moments A_ab = int N_a int g N_b: -ik [int int f.f' g - k^-2 int int div f div' f' g]."""
    (F, dF), (G, dG) = rwg(P), rwg(Q)
    return -1j*k*(np.einsum('iax,jbx,ab->ij', F, G, A) - np.outer(dF, dG)*A.sum()/k**2)


def fmt(us):
    """Three significant figures without an exponent."""
    return f'{float(f"{us:.3g}"):g}'


def peakmom(P, Q, k, tol, n=1, repeat=1, op='L'):
    """Block op (L, K or nK) of the pair, its est and status, and µs per pair (best of repeat calls on n copies)."""
    vt, vs, r = np.tile(P, (n, 1, 1)), np.tile(Q, (n, 1, 1)), {}
    t = best(repeat, lambda: r.update(pm.tested_pairs(vt, vs, k, ops=getattr(pm, op.upper()), tol=tol, threads=1)))
    return r[op][0], r['est'][0], r['status'][0], 1e6*t/n


def reference(P, Q, k):
    """PEAKMOM at tol 1e-14 with its est and status, and its disagreement with the independent integrator."""
    L, est, st = peakmom(P, Q, k, 1e-14)[:3]
    Lr = efie_from_moments(P, Q, ref.ref_moments(P, Q, k, p=1, parts='A', h_ts=0.05, ng=24)['A'], k)
    return L, rel(Lr, L), est, st


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--repeat', type=int, default=5)
    a = ap.parse_args()
    steady()
    print(f"PEAKMOM {'.'.join(map(str, pm.version()))} ({os.path.basename(pm.dll_path)}), one thread, k = 2 pi, "
          f"d {D:g}\n")
    print('| pair | class | routes agree to | ' + ' | '.join(f'tol {t:g}' for t in TOLS) + ' |')
    print('|---|---|---|' + '---|'*len(TOLS))
    for name, cls, P, Q in pairs():
        Lref, agree, est, st = reference(P, Q, K)
        cells = []
        for tol in TOLS:
            L, _, s, us = peakmom(P, Q, K, tol, 20 if cls == 'near' else 200, a.repeat)
            cells.append(f'{fmt(us)} µs, {rel(L, Lref):.1e}' + (f' (status {s})' if s else ''))
        floor = f' (reference status {st}, est {est:.0e})' if st else ''
        print(f'| {name} | {cls} | {agree:.0e}{floor} | ' + ' | '.join(cells) + ' |', flush=True)
