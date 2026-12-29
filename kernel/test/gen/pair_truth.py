"""Curved pairs of kernel/test/test_cnear.f90 (check truth): nodes and checksums sum w Z of L, nL, K, nK, RWG on T,
source RWG and n x RWG, w = 1 .. 9 by columns, from benchmark/gates/truth_curved.py, as Fortran literals.

beside  triangle of the icosahedron beside another one: outer points far from T'
moved   flat source, mid nodes moved in its plane: series of the extraction does not hold
cross   criss-cross plates: the near edge of T starts at the vertex farthest from T'
small   test triangle of 0.07 source diameters beside a curved source
edge    two 75, 75, 30 degree triangles on their short edge, k d 15.9
bent    edge pair: wedge of the chords 49 degrees, of the surfaces 17 at one end
open45  open edge pair, height / diameter 0.450, mid nodes moved: a worst pair of the search for the orders open_n
open65  as open45, height / diameter 0.701
unlike  vertex pair, diameters 1 and less: ratio variable of the vertex rule
askew   self pair, mid nodes moved in the plane by up to 0.18 heights
askew2  edge pair, as askew, 0.12 heights
slim    (check slim_source) test triangle of 0.02 diameters beside a slim curved source; p = 3, f = (u^3, 0) both sides
python3 pair_truth.py"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), *[os.pardir]*3, 'benchmark', 'gates'))
import accuracy as flat
import truth
import truth_curved as tc


def flat_nodes(*v):
    v = np.array(v, float)
    return np.concatenate([v, (np.roll(v, -1, 0) + np.roll(v, -2, 0))/2])


def on_sphere(v):
    x = flat_nodes(*(v/np.linalg.norm(v, axis=1)[:, None]))
    return x/np.linalg.norm(x, axis=1)[:, None]


def rwg(x, rot):
    """RWG of the curved entry: chord length x (u - u_l) on the reference triangle."""
    s = np.array([np.linalg.norm(x[i] - x[(i + 1) % 3]) for i in (1, 2, 0)])
    return tc.Side(x, 1, s[:, None, None]*(tc.CORNER[None] - tc.CORNER[:, None]), np.tile(2*s[:, None], 3), rot)


ICO = np.array([[0, 1, (1 + 5**0.5)/2], [0, -1, (1 + 5**0.5)/2], [(1 + 5**0.5)/2, 0, 1]])
A, B, C = [0, 0, 0], [0.5176, 0, 0], [0.2588, 0.9659, 0]
PAIRS = dict(
    beside=(on_sphere(ICO @ flat.rot([-0.328, -0.937, 0.125], 1.28).T), on_sphere(ICO), 1.0),
    moved=(flat_nodes([0.12, 0.13, 0.03], [0.25, 0.75, 0.02], [0.75, 0.35, 0.1]),
           np.array([[0, 0, 0], [-0.57, 0.82, 0], [-0.71, -0.11, 0], [-0.59, 0.32, 0], [-0.28, -0.06, 0],
                     [-0.27, 0.49, 0]]), 2.0),
    cross=(flat_nodes([0, 0.75, 0], [0.25, 0.75, 0], [0.125, 0.875, 0]),
           flat_nodes([0.2, 0.75, 3e-4], [0.2, 0.5, 3e-4], [0.3, 0.625, 3e-4]), 4.0),
    small=(np.array([[0.0505, 0.0487, 0.0091], [0.0451, 0.062, 0.007], [0.0413, 0.034, -0.0609],
                     [0.0435, 0.0471, -0.0269], [0.0464, 0.04, -0.0257], [0.0478, 0.0553, 0.0083]]),
           np.array([[0.1265, -0.2479, 0.1834], [0.2515, -0.1891, 0.1384], [-0.378, 0.437, -0.3218],
                     [-0.0642, 0.1259, -0.0914], [-0.1293, 0.0929, -0.0661], [0.1866, -0.2159, 0.159]]), 8.0),
    edge=(flat_nodes(A, B, C), flat_nodes(B, A, [0.2588, -0.9659, 0]), 15.9),
    bent=(np.array([[0.3181, -0.4851, 0.402], [-0.4812, -1.5122, 0.1746], [-0.2317, 0.3409, 0.5263],
                    [-0.3408, -0.5515, 0.1594], [0.0445, -0.0618, 0.4017], [-0.0781, -0.9874, 0.2257]]),
          np.array([[0.3181, -0.4851, 0.402], [-0.2317, 0.3409, 0.5263], [-0.248, -0.0388, 0.1358],
                    [-0.2417, 0.1529, 0.3294], [0.0364, -0.2635, 0.2634], [0.0445, -0.0618, 0.4017]]), 1.0),
    open45=(np.array([[0, 0, 0], [1, 0, 0], [-0.0817, 0.8573, 0],
                      [0.4323, 0.4258, -0.0238], [-0.0576, 0.4307, 0.0276], [0.5102, 0.0169, -0.002]]),
            np.array([[1, 0, 0], [0, 0, 0], [0.834, -0.4732, 0.0007],
                      [0.4058, -0.2378, 0.0123], [0.9212, -0.2284, -0.0155], [0.5102, 0.0169, -0.002]]), 3.38),
    open65=(np.array([[0, 0, 0], [1, 0, 0], [0.635, 1.0371, 0],
                      [0.8294, 0.5359, -0.0302], [0.3185, 0.539, -0.0513], [0.5106, -0.0162, 0.0131]]),
            np.array([[1, 0, 0], [0, 0, 0], [0.5899, 0.0324, 0.7001],
                      [0.3023, -0.0245, 0.3679], [0.8009, -0.0158, 0.3582], [0.5106, -0.0162, 0.0131]]), 15.71),
    unlike=(np.array([[0.3892, -0.22, 0.174], [0.2847, 0.3494, 0.3193], [-0.0721, -0.5449, 0.0493],
                      [0.1078, -0.0863, 0.1814], [0.1685, -0.3921, 0.1189], [0.3503, 0.0815, 0.2144]]),
            np.array([[0.3892, -0.22, 0.174], [0.4315, -0.1908, 0.1475], [0.3463, -0.1617, 0.0783],
                      [0.3908, -0.178, 0.1137], [0.3662, -0.1896, 0.1292], [0.4083, -0.203, 0.1618]]), 1.99),
    askew=(np.array([[-0.0462, 0.6395, 0.3098], [0.0235, 0.094, 0.4208], [0.148, -0.3404, 0.263],
                      [0.1273, -0.1238, 0.3286], [0.0083, 0.1179, 0.2783], [-0.0176, 0.3628, 0.3693]]),
            np.array([[-0.0462, 0.6395, 0.3098], [0.0235, 0.094, 0.4208], [0.148, -0.3404, 0.263],
                      [0.1273, -0.1238, 0.3286], [0.0083, 0.1179, 0.2783], [-0.0176, 0.3628, 0.3693]]), 1.99),
    askew2=(np.array([[-0.2231, -0.7822, 0.3551], [-0.7053, -0.1847, -0.2769], [-0.0447, 0.0607, -0.1525],
                      [-0.3756, -0.0437, -0.1892], [-0.1634, -0.3326, 0.0586], [-0.4574, -0.3846, 0.0491]]),
            np.array([[-0.2231, -0.7822, 0.3551], [-0.4145, 0.2519, 0.9672], [-0.0447, 0.0607, -0.1525],
                      [-0.4179, 0.1256, 0.4175], [-0.1634, -0.3326, 0.0586], [-0.4295, -0.3299, 0.6998]]), 3.6))

SLIM = (np.array([[1.3832, -1.215, -0.6121], [1.3791, -1.238, -0.618], [1.3785, -1.2151, -0.6122],
                  [1.3787, -1.2266, -0.6152], [1.3808, -1.2151, -0.6122], [1.381, -1.2264, -0.615]]),
        np.array([[1.5193, -0.504, -0.4281], [1.3489, -1.4581, -0.6746], [1.6407, -0.5411, -0.434],
                  [1.4907, -1.0024, -0.5552], [1.5838, -0.5196, -0.4302], [1.4329, -0.9772, -0.5504]]), 15.9)


def literals(a):
    a = np.asarray(a).ravel()
    s = [f'({z.real:.12e}_dp, {z.imag:.12e}_dp)' if a.dtype == complex else f'{z:.4f}_dp' for z in a]
    n = 1 if a.dtype == complex else 6
    return ', &\n       '.join(', '.join(s[i:i + n]) for i in range(0, len(s), n))


if __name__ == '__main__':
    for name, (xt, xs, kd) in PAIRS.items():
        xt, xs = np.round(xt, 4), np.round(xs, 4)
        k = kd/max(truth.diam(xt[:3]), truth.diam(xs[:3]))
        w = np.arange(1, 10).reshape(3, 3).T
        kind = 'near' if name in ('beside', 'moved', 'cross', 'small') else 'touch'
        z = [tc.blocks(kind, rwg(xt, False), rwg(xs, rot), k, 2) for rot in (False, True)]
        print(f'! {name}\n{literals([xt, xs])}\n{literals(np.einsum("ij,srij->sr", w, z))}')
    xt, xs, kd = SLIM
    u = np.array(tc.NODE[3])[:, 1]/3
    s = [tc.Side(x, 3, np.stack([u**3, 0*u], -1)[None], 3*u[None]**2) for x in (xt, xs)]
    z = tc.blocks('near', *s, kd/truth.diam(xs[:3]), 2)
    print(f'! slim\n{literals([xt, xs])}\n{literals(z)}')
