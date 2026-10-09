"""Fill throughput on the PEC sphere of sphere.py: wall time per RWG entry of the EFIE matrix eta <f, L f>, and of
it with the magnetic-field matrix <f, K f>, and the entry error (2.1) of each against PEAKMOM at tol 1e-10, for PEAKMOM
at each tol and for Bempp-cl 0.4.2 at each quadrature order on its OpenCL backend, whose magnetic_field with its SNC
dual is -<f, K f> (docs/BENCHMARKS.md, chapter 6).  Cost: best of --repeat fills.  With --rcs, the EFIE alone, each
fill solved for sphere.py's plane wave and its far field graded against Mie.  Needs PoCL.
"""
import argparse
import os
import time

ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument('--level', type=int, default=3, help='icosphere level: 20 * 4**level triangles')
ap.add_argument('--ka', type=float, default=4.8, help='wavenumber times radius')
ap.add_argument('--threads', type=int, default=1, help='threads of both codes')
ap.add_argument('--repeat', type=int, default=3, help='fills per setting, the best kept')
ap.add_argument('--tols', default='1e-3,1e-4,1e-6,1e-8', help="PEAKMOM's tols, comma-separated")
ap.add_argument('--orders', default='2,3,4,5,6,8,10', help="Bempp-cl's orders, comma-separated")
ap.add_argument('--rcs', action='store_true', help='the EFIE alone, with the RMS dB and L2 error of its far field')
a = ap.parse_args()
os.environ.update(POCL_MAX_PTHREAD_COUNT=str(a.threads), POCL_CPU_MAX_CU_COUNT=str(a.threads))

import pairs  # noqa: E402  first: it holds the BLAS and Numba pools to one thread before NumPy loads
import numpy as np  # noqa: E402
import scipy.sparse as sp  # noqa: E402
import bempp_cl.api as bempp  # noqa: E402
from bench import best, steady  # noqa: E402
import mie  # noqa: E402
from sphere import ETA, Mesh, icosphere, moments, solve  # noqa: E402

pm = pairs.pm
bempp.DEFAULT_DEVICE_INTERFACE = 'opencl'


def fill(mesh, k, tol, threads, mfie, rows=256):
    """eta <f, L f> and, with mfie, <f, K f> over the RWG DOFs, from the blocks of chunks of rows triangles (the
    EFIE alone from the chunk pairs I <= J, mirrored), and the seconds spent in PEAKMOM."""
    n, N = len(mesh.V), len(mesh.plus)
    sign = np.where(mesh.isplus, 1.0, -1.0)
    sides = []
    for i in range(0, n, rows):
        s = np.arange(3*i, 3*min(i + rows, n))
        d, j = np.unique(mesh.dof[s], return_inverse=True)
        sides.append((slice(i, i + rows), d, sp.csr_matrix((sign[s], (np.arange(len(s)), j)), (len(s), len(d)))))
    Z, t = [np.zeros((N, N), complex) for _ in range(1 + mfie)], 0.0
    for ci, (I, dI, RI) in enumerate(sides):
        for cj, (J, dJ, RJ) in enumerate(sides):
            if cj < ci and not mfie:
                continue
            t -= time.perf_counter()
            r = pm.tested_blocks(mesh.V[I], mesh.V[J], k, ops=pm.L | (pm.K if mfie else 0), sym=ci == cj and not mfie,
                                 tol=tol, threads=threads)
            t += time.perf_counter()
            for z, b in zip(Z, (r['L'], r['K']) if mfie else (r['L'],)):
                C = (RI.T @ b.transpose(0, 2, 1, 3).reshape(RI.shape[0], -1)) @ RJ
                z[np.ix_(dI, dJ)] += C
                if cj > ci and not mfie:
                    z[np.ix_(dJ, dI)] += C.T
    Z[0] *= ETA
    return Z, t


def bempp_fill(rwg, snc, k, mfie):
    """Bempp-cl's eta <f, L f> and, with mfie, <f, K f> on fresh operators."""
    op = bempp.operators.boundary.maxwell
    return [ETA*op.electric_field(rwg, rwg, snc, k).weak_form().A] + \
        [-op.magnetic_field(rwg, rwg, snc, k).weak_form().A for _ in range(mfie)]


def signs(A, R):
    """Signs of Bempp-cl's DOFs against the reference's, spread from DOF 0 through the strong entries of R."""
    s = np.zeros(len(A))
    s[0], todo = 1, [0]
    while todo:
        j = todo.pop()
        m = (s == 0) & (np.abs(R[:, j]) > 0.1*np.abs(R[:, j]).max())
        s[m] = s[j]*np.where((A[m, j]*R[m, j].conj()).real < 0, -1, 1)
        todo += list(np.flatnonzero(m))
    assert np.all(s != 0)
    return np.outer(s, s)


def error(Z, R):
    return max(np.abs(z - r).max()/np.abs(r).max() for z, r in zip(Z, R))


def excitation(mesh, k):
    """<f, E^inc> of sphere.py's plane wave, the map from RWG currents to the far field on the cuts phi = 0 and
    90 degrees, and Mie's far field there."""
    th = np.radians(np.arange(181.0))
    z, s, c = np.zeros_like(th), np.sin(th), np.cos(th)
    rhat = np.vstack([np.stack([s, z, c], 1), np.stack([z, s, c], 1)])
    uhat = np.vstack([np.stack([c, z, -s], 1), np.tile([-1.0, 0, 0], (th.size, 1))])
    H = moments(mesh, k, np.vstack([[0, 0, 1.0], -rhat]))
    return (mesh.todof(H[:, 0, 0]), 1j*k*ETA/(4*np.pi)*np.einsum('dc,ndc->dn', uhat, mesh.todof(H[:, 1:])),
            np.concatenate(mie.far_field(k, th)))


def graded(Z, p, exc):
    """RMS dB and L2 error against Mie of the far field of the EFIE solution of Z, whose DOFs are PEAKMOM's p;
    Z is overwritten."""
    if exc is None:
        return ''
    V, M, F0 = exc
    F = M[:, p] @ solve(Z, V[p])[0]
    db = 20*np.log10(np.abs(F/F0))
    return f' {np.sqrt(np.mean(db**2)):.4f} | {np.linalg.norm(F - F0)/np.linalg.norm(F0):.2e} |'


if __name__ == '__main__':
    steady()
    P, T = icosphere(a.level)
    mesh, k, run = Mesh(P, T), a.ka, {}
    N = len(mesh.plus)
    grid = bempp.Grid(P.T.copy(), T.T.astype(np.uint32).copy())
    rwg, snc = bempp.function_space(grid, 'RWG', 0), bempp.function_space(grid, 'SNC', 0)
    edge = np.empty(rwg.global_dof_count, int)
    edge[rwg.local2global] = grid.element_edges.T
    dof = {tuple(sorted((T[t, (i + 1) % 3], T[t, (i + 2) % 3]))): d for d, (t, i) in enumerate(zip(*mesh.tsp[0]))}
    order = np.array([dof[tuple(sorted(grid.edges[:, e]))] for e in edge])
    q = bempp.GLOBAL_PARAMETERS.quadrature
    h = np.linalg.norm(mesh.V - mesh.V[:, [1, 2, 0]], axis=2).mean()
    print(f'level {a.level}, {len(T)} triangles, {N} RWG, ka {k:g}, mean edge lambda/{2*np.pi/(k*h):.1f}, '
          f'{a.threads} threads, best of {a.repeat}\n\n| form | code | setting | entry error | ns per entry | '
          'of it in PEAKMOM |' + ' RMS dB | L2 |'*a.rcs + '\n|---|---|---|---|---|---|' + '---|---|'*a.rcs)
    exc = excitation(mesh, k) if a.rcs else None
    for mfie in (False,) if a.rcs else (False, True):
        form = 'L and K' if mfie else 'EFIE'
        ref = fill(mesh, k, 1e-10, os.cpu_count(), mfie)[0]
        if a.rcs:
            print(f'| EFIE | PEAKMOM | tol 1e-10 | reference | | |{graded(ref[0].copy(), slice(None), exc)}',
                  flush=True)
        for tol in map(float, a.tols.split(',')):
            calls = []

            def peakmom():
                run.clear()                                 # each fill reuses the memory of the one before
                run['Z'], s = fill(mesh, k, tol, a.threads, mfie)
                calls.append(s)
            t = best(a.repeat, peakmom)
            e = error(run['Z'], ref)
            print(f'| {form} | PEAKMOM | tol {tol:g} | {e:.1e} | {1e9*t/N**2:.0f} | {1e9*min(calls)/N**2:.0f} |'
                  f'{graded(run["Z"][0], slice(None), exc)}', flush=True)
        ref = [r[np.ix_(order, order)] for r in ref]
        sgn = signs(bempp_fill(rwg, snc, k, mfie)[0], ref[0])        # at its default orders, compiling its kernels
        for o in map(int, a.orders.split(',')):
            q.singular = q.regular = o
            t = best(a.repeat, lambda: (run.clear(), run.update(Z=bempp_fill(rwg, snc, k, mfie))))
            Z = [sgn*z for z in run['Z']]
            print(f'| {form} | Bempp-cl | order {o} | {error(Z, ref):.1e} | {1e9*t/N**2:.0f} | |'
                  f'{graded(Z[0], order, exc)}', flush=True)
            del Z
        q.singular = q.regular = 4
