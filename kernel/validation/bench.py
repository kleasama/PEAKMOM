"""Cost of PEAKMOM: microseconds per L|nK half-RWG pair by pair class, per point potential and per plane-wave
direction on one thread, and a PEC sphere fill by threads.

The tables of the measured-cost section of docs/peakmom.tex; the best of --repeat runs.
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


def classes(kd, tol, repeat, d=1.2):
    """T with diameter d against itself, a common-edge, a common-vertex, a contact (vertex on an edge), a piercing,
    an overlapping coplanar, a near (0.1 d above) and a far (3 d) copy; the potentials of T at a point 0.1 d above its
    centroid and its plane-wave moments for one direction."""
    T = np.array([[0, 0, 0], [d, 0, 0], [0.3*d, 0.8*d, 0]])
    S = dict(self=T, edge=np.array([T[1], T[0], [0.5*d, -0.7*d, 0.4*d]]),
             vertex=np.array([T[0], [-0.9*d, -0.2*d, 0.3*d], [-0.4*d, -0.9*d, -0.2*d]]),
             contact=np.array([[0.5*d, 0, 0], [0.6*d, -0.7*d, 0.3*d], [0.2*d, -0.6*d, -0.4*d]]),
             piercing=np.array([[0.4*d, 0.3*d, -0.5*d], [0.2*d, 0.2*d, 0.6*d], [0.9*d, -0.4*d, 0.3*d]]),
             overlap=T + [0.3*d, 0.1*d, 0], near=T + [0.1*d, 0.05*d, 0.1*d], far=T + [3*d, 0.4*d, 0.7*d])
    out = {}
    for name, s in S.items():
        n = 4 if name in ('piercing', 'overlap') else 20 if name in ('contact', 'near') else 400
        vt, vs = np.tile(T, (n, 1, 1)), np.tile(s, (n, 1, 1))
        out[name] = 1e6/n*best(repeat, lambda: pm.tested_pairs(vt, vs, kd/d, ops=pm.L | pm.NK, tol=tol, threads=1))
    x, u = np.tile(T.mean(0) + [0, 0, 0.1*d], (400, 1)), np.tile([0.36, 0.48, 0.8], (400, 1))
    out['point'] = 1e6/400*best(repeat, lambda: pm.point_moments(T, kd/d, x, tol=tol, threads=1))
    out['pw'] = 1e6/400*best(repeat, lambda: pm.pw_moments(T, kd/d, u, tol=tol, threads=1))
    return out


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--level', type=int, default=3, help='icosphere level of the fill (3: 1280 triangles)')
    ap.add_argument('--ka', type=float, default=4.5)
    ap.add_argument('--threads', default=f'1,{os.cpu_count()}')
    ap.add_argument('--repeat', type=int, default=3)
    a = ap.parse_args()
    steady()
    print(f"PEAKMOM {'.'.join(map(str, pm.version()))} ({os.path.basename(pm.dll_path)})\n")
    cols = ((2.4, 1e-6), (2.4, 1e-8), (24, 1e-8))
    res = [classes(kd, tol, a.repeat) for kd, tol in cols]
    print('| case | ' + ' | '.join(f'k diam {kd:g}, tol {tol:g}' for kd, tol in cols) + ' |\n|---|---|---|---|')
    for name in res[0]:
        print(f'| {name} | ' + ' | '.join(f'{r[name]:.3g}' for r in res) + ' |')
    P, F = icosphere(a.level)
    V = P[F]
    print(f'\n| {len(V)}-triangle sphere, ka {a.ka:g}, tol 1e-6 | threads | us per pair |\n|---|---|---|')
    for label, ops, sym in (('L, sym', pm.L, True), ('L', pm.L, False), ('L, nK', pm.L | pm.NK, False)):
        for th in map(int, a.threads.split(',')):
            def fill():
                for i in range(0, len(V), len(V) if sym else 64):      # sym: one call, else blocks of 64 rows
                    pm.tested_blocks(V if sym else V[i:i + 64], V, a.ka, ops=ops, sym=sym, tol=1e-6, threads=th)
            print(f'| {label} | {th} | {1e6*best(a.repeat, fill)/len(V)**2:.3f} |', flush=True)
