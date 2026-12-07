"""PEC sphere (a = 1 m) by RWG Galerkin EFIE, MFIE and CFIE through PEAKMOM, compared with the Mie series.

e^{-iwt}, E^inc = x e^{ikz}.  EFIE: eta <f, L f> I = <f, E^inc>.  MFIE: (<n x f, K f> + i4/2) I = <f, n x H^inc>.
CFIE: (EFIE + eta MFIE)/2.  Far field F = (ik eta/4 pi) u.N with N = int J e^{-ik r.r'} from plane-wave moments.
"""
import argparse
import ctypes
import glob
import os
import sys
import time

import numpy as np
import scipy
from scipy.linalg import lapack

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir))
import peakmom as pm  # noqa: E402
import mie  # noqa: E402

ETA = 376.730313668
TH = np.radians(np.arange(181.0))  # theta, directions and co-polar unit vectors on the cuts phi = 0 and 90 degrees
RHAT = np.vstack([np.stack([np.sin(TH), 0*TH, np.cos(TH)], 1), np.stack([0*TH, np.sin(TH), np.cos(TH)], 1)])
UHAT = np.vstack([np.stack([np.cos(TH), 0*TH, -np.sin(TH)], 1), np.tile([-1.0, 0, 0], (TH.size, 1))])


def icosphere(level):
    t = (1 + 5**0.5)/2
    P = [np.array(p, float)/np.linalg.norm(p) for p in
         ((-1, t, 0), (1, t, 0), (-1, -t, 0), (1, -t, 0), (0, -1, t), (0, 1, t),
          (0, -1, -t), (0, 1, -t), (t, 0, -1), (t, 0, 1), (-t, 0, -1), (-t, 0, 1))]
    F = [(0, 11, 5), (0, 5, 1), (0, 1, 7), (0, 7, 10), (0, 10, 11), (1, 5, 9), (5, 11, 4), (11, 10, 2), (10, 7, 6),
         (7, 1, 8), (3, 9, 4), (3, 4, 2), (3, 2, 6), (3, 6, 8), (3, 8, 9), (4, 9, 5), (2, 4, 11), (6, 2, 10),
         (8, 6, 7), (9, 8, 1)]
    for _ in range(level):
        mid = {}

        def m(i, j):
            key = min(i, j), max(i, j)
            if key not in mid:
                q = P[i] + P[j]
                P.append(q/np.linalg.norm(q))
                mid[key] = len(P) - 1
            return mid[key]

        F = [f for i, j, k in F for f in ((i, m(i, j), m(k, i)), (j, m(j, k), m(i, j)), (k, m(k, i), m(j, k)),
                                          (m(i, j), m(j, k), m(k, i)))]
    return np.array(P), np.array(F)


class Mesh:
    """Closed triangulation P[T] oriented outward; slot 3t + l is the RWG half basis of triangle t with free
    vertex l; DOF value = slot(plus) - slot(minus)."""

    def __init__(self, P, T):
        self.P, self.T = P, T
        tri = self.P[self.T]
        cross = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0])
        assert np.all(np.einsum('ij,ij->i', cross, tri.sum(1) - 3*P.mean(0)) > 0)
        self.V, self.n = tri, cross/np.linalg.norm(cross, axis=1)[:, None]
        self.area, self.cen = 0.5*np.linalg.norm(cross, axis=1), tri.mean(1)
        u, v = self.T[:, [1, 2, 0]].ravel(), self.T[:, [2, 0, 1]].ravel()
        order = np.argsort(np.minimum(u, v)*len(self.P) + np.maximum(u, v), kind='stable')
        self.plus, self.minus = order[0::2], order[1::2]
        assert np.all(u[self.plus] == v[self.minus]) and np.all(v[self.plus] == u[self.minus])
        self.dof = np.empty(len(order), int)
        self.dof[self.plus] = self.dof[self.minus] = np.arange(len(self.plus))
        self.isplus = np.zeros(len(order), bool)
        self.isplus[self.plus] = True
        ell = np.linalg.norm(tri[:, [2, 0, 1]] - tri[:, [1, 2, 0]], axis=2)
        self.fc = ell[:, :, None]/(2*self.area[:, None, None])*(self.cen[:, None] - tri)

        self.tsp = [(s//3, s % 3) for s in (self.plus, self.minus)]     # triangle and slot of a DOF

    def todof(self, x):
        return x[self.plus] - x[self.minus]


def slots(mesh, k, ops, order=0, sym=False):
    """Slot-level blocks {op: (3n, 3n)} from one PEAKMOM call per triangle pair; sym: pairs s >= t only, the
    rest by transposition (complex symmetric operators only)."""
    n = len(mesh.V)
    out = {}
    for t in range(n):
        for s in range(t if sym else 0, n):
            for op, b in pm.tested_pair(mesh.V[t], mesh.V[s], k, ops=ops, order=order).items():
                S = out.setdefault(op, np.zeros((3*n, 3*n), b.dtype))
                S[3*t:3*t + 3, 3*s:3*s + 3] = b
                if sym:
                    S[3*s:3*s + 3, 3*t:3*t + 3] = b.T
    return out


def dof_matrix(mesh, S):
    """RWG DOF matrix of a slot-level matrix: rows and columns slot(plus) - slot(minus)."""
    p, m = mesh.plus, mesh.minus
    return S[np.ix_(p, p)] - S[np.ix_(p, m)] - S[np.ix_(m, p)] + S[np.ix_(m, m)]


def fill(mesh, k, order=0):
    """eta <f, L f> and <n x f, K f> + i4/2 over the RWG DOFs."""
    r = slots(mesh, k, pm.L | pm.NK, order)
    return ETA*dof_matrix(mesh, r['L']), dof_matrix(mesh, r['nK'] + 0.5*r['i4nK'])


def moments(mesh, k, dirs):
    """Slot-level vector moments int f e^{ik d.r} dS, (3 ntri, ndir, 3)."""
    H = np.empty((3*len(mesh.V), len(dirs), 3), complex)
    for t, v in enumerate(mesh.V):
        H[3*t:3*t + 3] = np.einsum('cja,jd->adc', pm.rwg(v), np.array([pm.pw_moment(v, k, d) for d in dirs]).T)
    return H


def excitation(mesh, k):
    """<f, E^inc>, <f, n x H^inc>, the map from RWG currents to the far field at RHAT, and Mie's far field
    there."""
    H = moments(mesh, k, np.vstack([[0, 0, 1.0], -RHAT]))
    nxy = np.repeat(np.stack([-mesh.n[:, 2], np.zeros(len(mesh.n)), mesh.n[:, 0]], 1), 3, axis=0)
    M = 1j*k*ETA/(4*np.pi)*np.einsum('dc,ndc->dn', UHAT, mesh.todof(H[:, 1:]))
    return (mesh.todof(H[:, 0, 0]), mesh.todof(np.einsum('sc,sc->s', nxy, H[:, 0]))/ETA, M,
            np.concatenate(mie.far_field(k, TH)))


def openblas():
    """The OpenBLAS of scipy (scipy/.libs or scipy.libs) as (file, get, set) of its thread count, or None."""
    d = os.path.dirname(scipy.__file__)
    for path in glob.glob(os.path.join(d, '.libs', '*openblas*')) + glob.glob(d + '.libs/*openblas*'):
        lib = ctypes.CDLL(path)
        for p in ('openblas_', 'scipy_openblas_'):
            if hasattr(lib, p + 'set_num_threads'):
                return os.path.basename(path), getattr(lib, p + 'get_num_threads'), getattr(lib, p + 'set_num_threads')
    return None


BLAS = openblas()
CPUS = len(os.sched_getaffinity(0)) if hasattr(os, 'sched_getaffinity') else os.cpu_count() or 1
LDL_MAX, LDL_THREADS = 2500, 8  # LDL^T below LDL_MAX unknowns on at most LDL_THREADS: 1.0.0's crossover and cap


def blas_threads(n):
    """Lowers the thread count of the OpenBLAS of scipy to at most n, CPUS and its current count; the old count."""
    if BLAS is None:
        return 0
    old = BLAS[1]()
    BLAS[2](min(n, CPUS, old))
    return old


def solve(Z, V, sym=False):
    """Solution by LU, or by LDL^T of a complex symmetric Z below LDL_MAX unknowns, factored in place through the
    transpose of the C-ordered Z, and the 1-norm condition estimate."""
    anorm = np.abs(Z).sum(0).max()
    if sym and len(Z) < LDL_MAX:
        old = blas_threads(LDL_THREADS)
        f, piv, x, info = lapack.zsysv(Z.T, V, lwork=int(lapack.zsysv_lwork(len(Z), lower=1)[0].real), lower=1,
                                       overwrite_a=1)
        rcond = lapack.zsycon(f, piv, anorm, lower=1)[0]
        if old:
            BLAS[2](old)
    else:
        f, piv, info = lapack.zgetrf(Z.T, overwrite_a=1)
        x, rcond = lapack.zgetrs(f, piv, V, trans=1)[0], lapack.zgecon(f, anorm, norm='I')[0]
    if info != 0:
        raise np.linalg.LinAlgError(f'lapack info {info}')
    return x, 1/rcond


def run(level, ka, order=0):
    mesh = Mesh(*icosphere(level))
    t0 = time.perf_counter()
    ZL, ZM = fill(mesh, ka, order)
    t_fill = time.perf_counter() - t0
    VE, VH, M, Fref = excitation(mesh, ka)
    Jref = mie.surface_current(ka, mesh.cen/np.linalg.norm(mesh.cen, axis=1)[:, None], ETA)
    Jref -= mesh.n*np.einsum('tc,tc->t', mesh.n, Jref)[:, None]
    sym = np.abs(ZL - ZL.T).max()/np.abs(ZL).max()
    rows, far = [], {}
    for name, Z, V, sy in (('EFIE', ZL, VE, True), ('MFIE', ZM, VH, False),
                           ('CFIE', 0.5*(ZL + ETA*ZM), 0.5*(VE + ETA*VH), False)):
        coeffs, cond = solve(Z, V, sy)                     # the EFIE matrix is complex symmetric
        F = far[name] = M @ coeffs
        slot = np.zeros(3*len(mesh.V), complex)
        slot[mesh.plus], slot[mesh.minus] = coeffs, -coeffs
        J = np.einsum('ta,tac->tc', slot.reshape(-1, 3), mesh.fc)
        db = 10*np.log10(np.abs(F)**2/np.abs(Fref)**2)
        rows.append((name, np.sqrt(np.mean(db**2)), np.linalg.norm(F - Fref)/np.linalg.norm(Fref),
                     np.sqrt(np.sum(mesh.area[:, None]*np.abs(J - Jref)**2)/np.sum(mesh.area[:, None]*np.abs(Jref)**2)),
                     cond))
    return dict(level=level, N=len(mesh.plus), ka=ka, order=order, fill=t_fill, sym=sym, rows=rows,
                theta=TH, far_mie=Fref, far=far)


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--levels', default='2,3')
    ap.add_argument('--ka', default='1,2.744,4.493')
    ap.add_argument('--order', type=int, default=0, help='0: default orders; > 0: that order on every route')
    a = ap.parse_args()
    print(f"PEAKMOM {'.'.join(map(str, pm.version()))} ({os.path.basename(pm.dll_path)}), order {a.order}, "
          + (f"{BLAS[0]}: LDL^T on {min(LDL_THREADS, CPUS, BLAS[1]())} of "
          f"{LDL_THREADS} threads ({CPUS} CPUs)\n" if BLAS else "OpenBLAS of scipy not found\n"))
    print('| level | N | ka | form | RMS dB | L2 far field | L2 current | cond1 | '
          '\\|Z-Z^T\\|/\\|Z\\| | fill s |')
    print('|---|---|---|---|---|---|---|---|---|---|')
    for level in map(int, a.levels.split(',')):
        for ka in map(float, a.ka.split(',')):
            r = run(level, ka, a.order)
            for name, db, l2f, l2j, cond in r['rows']:
                print(f"| {level} | {r['N']} | {ka:g} | {name} | {db:.3f} | {l2f:.2e} | {l2j:.2e} | {cond:.1e} | "
                      f"{r['sym']:.1e} | {r['fill']:.1f} |", flush=True)
