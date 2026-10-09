"""Bempp-cl on the test pairs of pairs.py: error and µs per pair of block L at each order of its singular rule
(touching pairs) or regular rule (every other pair), until the error falls below 1e-13 or order 20, the highest of
its regular rules (docs/BENCHMARKS.md, chapter 5).  Cost: best of --repeat calls.  Needs bempp-cl 0.4.2.
"""
import argparse

import pairs  # first: it holds the BLAS and Numba pools to one thread before NumPy loads
import numpy as np
import bempp_cl.api as bempp
from bempp_cl.core.dense_assembler import assemble_dense
from bempp_cl.core.singular_assembler import assemble_singular_part
from bench import best
from stress import rel

bempp.DEFAULT_DEVICE_INTERFACE = 'numba'  # faster per pair here than its OpenCL backend (chapter 5)


def grid(tris, copies=1, gap=1e3):
    """Grid of the triangles (shared vertices merged), repeated copies times gap apart; triangle j in domain j + 1."""
    V, E = [], []
    for c in range(copies):
        base = len(V)
        for T in tris:
            e = []
            for p in T + [gap*c, 0, 0]:
                hit = [i for i in range(base, len(V)) if np.allclose(V[i], p, rtol=0, atol=1e-14)]
                e.append(hit[0] if hit else len(V))
                if not hit:
                    V.append(p)
            E.append(e)
    dom = np.tile(np.arange(1, len(tris) + 1, dtype=np.uint32), copies)
    return bempp.Grid(np.array(V).T, np.array(E, np.uint32).T, dom)


def spaces(tris, k, copies=1):
    """Test space on the first triangle's copies, trial space on the last's, and the single layer between them."""
    g = grid(tris, copies)
    test, trial = (bempp.function_space(g, 'DP', 1, segments=[s]) for s in (1, len(tris)))
    return test, trial, bempp.operators.boundary.helmholtz.single_layer(trial, test, test, k)


def block(P, Q, k):
    """L of the pair from Bempp's DP1 single-layer moments."""
    tris = [P] if P is Q else [P, Q]
    return pairs.efie_from_moments(P, Q, spaces(tris, k)[2].weak_form().to_dense(), k)


def cost(kind, P, Q, k, repeat):
    """µs per pair, the marginal cost between m and 4m copies of the pair (test space on P's copies, trial space on
    Q's), so that the per-call costs cancel: touching pairs through the singular assembler (m pairs), the others
    through the dense assembler, whose one regular rule serves all m^2 pairs and which finds no singular pair; m makes
    the smaller call last about 0.05 s."""
    tris, touch = ([P] if P is Q else [P, Q]), kind in ('self', 'edge', 'vertex')
    count = (lambda m: m) if touch else (lambda m: m*m)

    def run(m):
        test, trial, op = spaces(tris, k, m)
        f = assemble_singular_part if touch else assemble_dense
        args = (trial.localised_space, test.localised_space) if touch else (trial, test)
        args += (op._parameters, op.descriptor, 'numba')
        f(*args)
        return best(repeat, lambda: f(*args))
    c = run(10)/count(10)
    m = int(np.clip(0.05/c, 10, 1000)) if touch else int(np.clip((0.05/c)**0.5, 10, 60))
    return 1e6*(run(4*m) - run(m))/(count(4*m) - count(m))


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--repeat', type=int, default=3)
    a = ap.parse_args()
    k = pairs.K
    q = bempp.GLOBAL_PARAMETERS.quadrature
    print('| pair | rule | order | error | µs |\n|---|---|---|---|---|')
    for name, kind, P, Q in pairs.pairs():
        ref = pairs.reference(P, Q, k)[0]
        rule = 'singular' if kind in ('self', 'edge', 'vertex') else 'regular'
        for o in range(1, 21):
            setattr(q, rule, o)
            e = rel(block(P, Q, k), ref)
            print(f'| {name} | {rule} | {o} | {e:.1e} | {pairs.fmt(cost(kind, P, Q, k, a.repeat))} |', flush=True)
            if e < 1e-13:
                break
        q.singular = q.regular = 4
