"""Reference blocks of the curved entry from the prototype benchmark/curved/, as Fortran literals for
kernel/test/test_curved.f90; RWG scaling and the factor -ik of the library.

Far (default): pair of test_common (vt, vs), mid nodes moved along the chord normal by BULGE; rule 16.
Touching (argument touch): nodes xc of three triangles on the surface SURF and blocks of the pairs
(1, 1), (1, 2), (1, 3) = self, edge, vertex at k = KS[1]; rules 14, 16, 14.
Near (argument near): VT against VT moved by NEAR, bulges NEAR_BULGE, k = KS[1]; frozen orders.
Callbacks (argument callbacks): VT with bulge NEAR_BULGE[0], k = KS[1]; potentials A, Phi, grad Phi, C at
the points centroid + CB_H x chord normal (near, far); plane-wave moments of f and n x f, directions CB_D.
Rotated source (argument rot): n x RWG on the callback triangle, potentials at the same points by the rule
ROT_N[1]; blocks of the near pair with the source n x RWG by the rules ROT_N (test, source).
python3 curved_reference.py [touch|near|callbacks|rot]"""
import os
import sys

import numpy as np

sys.path[:0] = [os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, os.pardir, os.pardir, 'benchmark', d)
                for d in ('curved', 'mom_core')]
import callbacks                 # noqa: E402
import rotated                   # noqa: E402
import orders                    # noqa: E402
import solver                    # noqa: E402
from basis import Space          # noqa: E402
from geometry import Mesh        # noqa: E402
from near import _tested, near_blocks     # noqa: E402
from quad import tri_rule        # noqa: E402
from solver import far_blocks    # noqa: E402
from touch import touch_blocks   # noqa: E402

VT = np.array([0.1, -0.2, 0.3, 1.2, 0.1, 0.25, 0.35, 0.9, 0.6]).reshape(3, 3)
VS = np.array([2.6, 1.1, -0.9, 3.4, 1.9, -1.0, 2.9, 1.2, -0.1]).reshape(3, 3)
BULGE = (0.08, -0.06)
KS = (3.0, 1.5 + 0.3j)
PT = np.array([[0, 0, 0], [1, 0, 0.1], [0.3, 0.9, 0.05], [1.2, 0.9, -0.2], [-0.7, 0.6, 0.2], [-0.5, -0.6, 0.1]])
TT = np.array([[0, 1, 2], [1, 3, 2], [0, 4, 5]])
OPS = (('L', -1j), ('nL', -1j), ('K', 0), ('nK', 0))
NEAR = (0.1, 0.05, 0.2)
NEAR_BULGE = (0.08, 0.06)
CB_H = (0.15, 1.5)
CB_D = np.array([[0, 0, 1], [0.6, 0, -0.8]])
ROT_N = (40, 96)


def SURF(x):
    y = np.array(x, float)
    y[..., 2] += 0.25*(x[..., 0]**2 + 0.7*x[..., 1]**2)
    return y


def literal(z):
    for x in np.ravel(z):
        print(f'       ({x.real:.12e}_dp, {x.imag:.12e}_dp), &')


def touch():
    p = SURF(PT)
    mesh = Mesh(p, TT, surface=SURF)
    space = Space(mesh, 1)
    for t in range(3):
        v = p[TT[t]]
        print(f'! nodes of triangle {t + 1}')
        for x in np.vstack([v, SURF((v[1] + v[2])/2), SURF((v[2] + v[0])/2), SURF((v[0] + v[1])/2)]):
            print('       ' + ', '.join(f'{c:.15e}_dp' for c in x) + ', &')
    k = KS[1]
    for s, n in ((0, 14), (1, 16), (2, 14)):
        b = touch_blocks(space, k, np.array([[0, s]]), [o for o, _ in OPS], (n, n, n))
        scale = edges(p[TT[0]])[:, None]*edges(p[TT[s]])[None]
        for op, f in OPS:
            print(f'! {op}, pair (1, {s + 1})')
            literal(((f*k if f else 1)*b[op][0]*scale).T)


def mids(v, b):
    n = np.cross(v[1] - v[0], v[2] - v[0])
    return np.array([(v[1] + v[2])/2, (v[2] + v[0])/2, (v[0] + v[1])/2]) + b*n/np.linalg.norm(n)


def edges(v):
    return np.array([np.linalg.norm(v[2] - v[1]), np.linalg.norm(v[0] - v[2]), np.linalg.norm(v[1] - v[0])])


def main():
    mesh = Mesh(np.vstack([VT, VS]), np.array([[0, 1, 2], [3, 4, 5]]),
                mid=np.array([mids(VT, BULGE[0]), mids(VS, BULGE[1])]))
    space = Space(mesh, 1)
    scale = edges(VT)[:, None]*edges(VS)[None]
    for k in KS:
        b = far_blocks(space, k, np.array([[0, 1]]), ('L', 'nL', 'K', 'nK'), 16)
        for op, f in OPS:
            print(f'! {op}, k = {k}')
            literal(((f*k if f else 1)*b[op][0]*scale).T)                # column-major


def near():
    vs = VT + np.array(NEAR)
    mesh = Mesh(np.vstack([VT, vs]), np.array([[0, 1, 2], [3, 4, 5]]),
                mid=np.array([mids(VT, NEAR_BULGE[0]), mids(vs, NEAR_BULGE[1])]))
    code, r = solver.classify(mesh)
    print(f'! class {solver.CLASSES[code[0, 1]]}, r = {r[0, 1]:.6f}')
    space = Space(mesh, 1)
    k = KS[1]
    b = near_blocks(space, k, np.array([[0, 1]]), [o for o, _ in OPS], orders.NEAR_Q, orders.NEAR_OUTER,
                    (12, 12), sinh=True)
    scale = edges(VT)[:, None]*edges(vs)[None]
    for op, f in OPS:
        print(f'! {op}')
        literal(((f*k if f else 1)*b[op][0]*scale).T)


def cb():
    mesh = Mesh(VT, np.array([[0, 1, 2]]), mid=np.array([mids(VT, NEAR_BULGE[0])]))
    space = Space(mesh, 1)
    n = np.cross(VT[1] - VT[0], VT[2] - VT[0])
    x = VT.mean(0) + np.outer(CB_H, n/np.linalg.norm(n))
    k, s = KS[1], np.zeros(len(x), int)
    for name, v in zip(('A', 'Phi', 'grad Phi', 'C'), callbacks.point_moments(space, s, x, k)):
        print(f'! {name}')
        literal(v*edges(VT).reshape((1, 3) + (1,)*(v.ndim - 2)))     # (3, nbf, npts) column-major
    for rot in (False, True):
        print(f'! plane wave, rotated = {rot}')
        v = callbacks.pw_moments(space, k, CB_D, rot)[0]*edges(VT)[:, None, None]      # (nbf, nd, 3)
        literal(np.einsum('adc->dac', v))

def rot():
    vs = VT + np.array(NEAR)
    mesh = Mesh(np.vstack([VT, vs]), np.array([[0, 1, 2], [3, 4, 5]]),
                mid=np.array([mids(VT, NEAR_BULGE[0]), mids(vs, NEAR_BULGE[1])]))
    space = Space(mesh, 1)
    r, k = rotated.Rotated(space), KS[1]
    n = np.cross(VT[1] - VT[0], VT[2] - VT[0])
    x = VT.mean(0) + np.outer(CB_H, n/np.linalg.norm(n))
    for name, v in zip(('A', 'Phi', 'grad Phi', 'C'), r.rule_potentials(np.zeros(len(x), int), x, k, ROT_N[1])):
        print(f'! {name}')
        literal(v*edges(VT).reshape((1, 3) + (1,)*(v.ndim - 2)))
    xq, wq = tri_rule(ROT_N[0])
    W, Wn = space.weights(xq, wq)[:1], space.weights(xq, wq, rotated=True)[:1]
    X = mesh.y(np.array([0]), xq)[0]
    pot = [v[None] for v in r.rule_potentials(np.ones(len(X), int), X, k, ROT_N[1])]
    b = _tested([o for o, _ in OPS], k, W, Wn, pot)
    scale = edges(VT)[:, None]*edges(vs)[None]
    for op, f in OPS:
        print(f'! {op}')
        literal(((f*k if f else 1)*b[op][0]*scale).T)


if __name__ == '__main__':
    {'touch': touch, 'near': near, 'callbacks': cb, 'rot': rot}.get((sys.argv[1:] + [''])[0], main)()
