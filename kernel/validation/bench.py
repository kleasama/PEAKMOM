"""Cost of PEAKMOM: microseconds per L|nK RWG pair by pair class, per point potential and per plane-wave
direction, and a PEC sphere fill, one call per pair, default orders.

The tables of the measured-cost section of docs/peakmom.tex; the best of --repeat runs.  The pair loop calls
the C entry through ctypes with bound buffers (about 1 us a call of Python is included).
"""
import argparse
import ctypes as ct
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir))
import peakmom as pm  # noqa: E402
from sphere import icosphere  # noqa: E402


def steady():
    """Windows: this process out of power throttling (EcoQoS) and at high priority, else one thread wanders to the
    efficiency cores of a hybrid CPU and the timings with it."""
    if os.name == 'nt':
        k = ct.windll.kernel32
        k.GetCurrentProcess.restype = ct.c_void_p
        k.SetProcessInformation.argtypes = [ct.c_void_p, ct.c_int, ct.c_void_p, ct.c_ulong]
        k.SetPriorityClass.argtypes = [ct.c_void_p, ct.c_ulong]
        state = (ct.c_ulong*3)(1, 1, 0)                        # version, control EXECUTION_SPEED, state off
        k.SetProcessInformation(k.GetCurrentProcess(), 4, state, ct.sizeof(state))
        k.SetPriorityClass(k.GetCurrentProcess(), 0x80)


def best(repeat, call):
    t = []
    for _ in range(repeat):
        t0 = time.perf_counter()
        call()
        t.append(time.perf_counter() - t0)
    return min(t)


def pair_call(vt, vs, k, ops, order):
    """A bound C call of one tested pair: buffers and pointers made once."""
    vt, vs = (np.ascontiguousarray(v, np.float64) for v in (vt, vs))
    blk = [pm._buf(3, 3, dtype=t) if ops & bit else None for _, bit, t in pm._BLOCKS]
    args = (pm._ptr(vt), pm._ptr(vs), k, 0.0, pm.RWG, pm.RWG, 1, 3, 3, None, None, None, None, None, None, ops, order,
            *map(pm._ptr, blk))
    return lambda: pm._pair(*args)


def classes(kd, order, repeat, d=1.2):
    """T with diameter d against itself, a common-edge, a common-vertex, a contact (vertex on an edge), a piercing,
    an overlapping coplanar, a near (0.1 d above) and a far (3 d) copy; the potentials of T at a point 0.1 d above its
    centroid and its plane-wave moment for one direction."""
    T = np.array([[0, 0, 0], [d, 0, 0], [0.3*d, 0.8*d, 0]])
    S = dict(self=T, edge=np.array([T[1], T[0], [0.5*d, -0.7*d, 0.4*d]]),
             vertex=np.array([T[0], [-0.9*d, -0.2*d, 0.3*d], [-0.4*d, -0.9*d, -0.2*d]]),
             contact=np.array([[0.5*d, 0, 0], [0.6*d, -0.7*d, 0.3*d], [0.2*d, -0.6*d, -0.4*d]]),
             piercing=np.array([[0.4*d, 0.3*d, -0.5*d], [0.2*d, 0.2*d, 0.6*d], [0.9*d, -0.4*d, 0.3*d]]),
             overlap=T + [0.3*d, 0.1*d, 0], near=T + [0.1*d, 0.05*d, 0.1*d], far=T + [3*d, 0.4*d, 0.7*d])
    out = {}
    for name, s in S.items():
        n = 4 if name in ('piercing', 'overlap') else 20 if name in ('contact', 'near') else 400
        f = pair_call(T, s, kd/d, pm.L | pm.NK, order)

        def run():
            for _ in range(n):
                f()
        out[name] = 1e6/n*best(repeat, run)
    x = np.tile(T.mean(0) + [0, 0, 0.1*d], (400, 1))
    out['point'] = 1e6/400*best(repeat, lambda: pm.point_moments(T, kd/d, x, order=order))
    u = np.array([0.36, 0.48, 0.8])

    def pw():
        for _ in range(400):
            pm.pw_moment(T, kd/d, u, order=order)
    out['pw'] = 1e6/400*best(repeat, pw)
    return out


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--level', type=int, default=3, help='icosphere level of the fill (3: 1280 triangles)')
    ap.add_argument('--ka', type=float, default=4.5)
    ap.add_argument('--repeat', type=int, default=3)
    a = ap.parse_args()
    steady()
    print(f"PEAKMOM {'.'.join(map(str, pm.version()))} ({os.path.basename(pm.dll_path)})\n")
    cols = (2.4, 24)
    res = [classes(kd, 0, a.repeat) for kd in cols]
    print('| case | ' + ' | '.join(f'k diam {kd:g}' for kd in cols) + ' |\n|---|---|---|')
    for name in res[0]:
        print(f'| {name} | ' + ' | '.join(f'{r[name]:.3g}' for r in res) + ' |')
    P, F = icosphere(a.level)
    V = P[F]
    print(f'\n| {len(V)}-triangle sphere, ka {a.ka:g} | us per pair |\n|---|---|')
    for label, ops in (('L', pm.L), ('L, nK', pm.L | pm.NK)):
        calls = [pair_call(vt, vs, a.ka, ops, 0) for vt in V for vs in V]

        def fill():
            for f in calls:
                f()
        print(f'| {label} | {1e6*best(a.repeat, fill)/len(V)**2:.3f} |', flush=True)
        del calls
