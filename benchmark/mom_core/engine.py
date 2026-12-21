"""Python side of the C engine (engine.c, lib/peakmom_bench): surfaces, fill, plane-wave moments, far and
near fields.  The engine calls the library entries in threads; Python only orchestrates.  e^{-iwt}.

    S = flat(P, T, p) or curved(P, T, p, project, mid)
    block(Z, T, S, k, L=c, K=c, ...)      Z[rows of T, columns of S] += sum c B
    solve(Z, b)                            x of Z x = b, LU in place of Z
    fields(S, k, eta, J, M, pts)           E, H of the currents J, M at points off S
"""
import ctypes as ct
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, os.pardir, os.pardir, 'kernel'), HERE, os.path.join(HERE, os.pardir, 'curved')]
import peakmom as pm                               # noqa: E402
from rt import RT, edge_dof, nodes, physical       # noqa: E402

_P, _I, _D, _L = ct.c_void_p, ct.c_int, ct.c_double, ct.c_long
OPS = dict(L=1, nL=2, K=4, nK=8)
# reference nodes of the curved tables (barycentric numerators over p): vertices, edges, interior
ABC = {1: [(1, 0, 0), (0, 1, 0), (0, 0, 1)],
       2: [(2, 0, 0), (0, 2, 0), (0, 0, 2), (0, 1, 1), (1, 0, 1), (1, 1, 0)],
       3: [(3, 0, 0), (0, 3, 0), (0, 0, 3), (0, 2, 1), (0, 1, 2), (1, 0, 2), (2, 0, 1), (2, 1, 0), (1, 2, 0),
           (1, 1, 1)]}


class _Lib(ct.Structure):
    _fields_ = [(n, _P) for n in ('pair', 'cpair', 'point', 'cpoint', 'pw', 'cpw')]


class _Slots(ct.Structure):
    _fields_ = [('n', _I), ('tri', _P), ('cls', _P), ('dof', _P)]


class _Surf(ct.Structure):
    _fields_ = [('nt', _I), ('curved', _I), ('fam', _I), ('p', _I), ('nbf', _I), ('x', _P), ('tab', _P),
                ('dof', _P)]


def _load():
    ext = os.path.splitext(pm.dll_path)[1]
    for d in (os.path.dirname(pm.dll_path), os.path.join(HERE, os.pardir, os.pardir, 'lib')):
        f = os.path.join(d, 'peakmom_bench' + ext)
        if os.path.isfile(f):
            lib = ct.CDLL(f)
            for name in ('pmb_block', 'pmb_fill', 'pmb_pw', 'pmb_far', 'pmb_near', 'pmb_point', 'pmb_threads',
                         'pmb_gsolve', 'pmb_project'):
                getattr(lib, name).restype = _I
            return lib
    raise FileNotFoundError('peakmom_bench' + ext + ' (make build)')


LIB = _load()
_ENTRIES = _Lib(*(ct.cast(f, _P) for f in (pm._pair, pm._cpair, pm._point, pm._cpoint, pm._pw, pm._cpw)))


_BLAS = []


def _openblas():
    """[(name, get, set)] of each OpenBLAS in the NumPy and SciPy wheels; empty for another BLAS."""
    import glob
    import importlib
    if not _BLAS:
        for mod in ('numpy', 'scipy'):
            try:
                d = os.path.dirname(importlib.import_module(mod).__file__)
            except ImportError:
                continue
            for path in sorted(sum((glob.glob(x) for x in (os.path.join(d, '.libs', '*openblas*'),
                                                             os.path.join(d, '.dylibs', '*openblas*'),
                                                             d + '.libs/*openblas*')), [])):
                lib = ct.CDLL(path)
                for p, q in (('scipy_openblas_', '64_'), ('scipy_openblas_', ''), ('openblas_', '')):
                    if hasattr(lib, p + 'set_num_threads' + q):
                        _BLAS.append((mod, getattr(lib, p + 'get_num_threads' + q), getattr(lib, p + 'set_num_threads' + q)))
                        break
                else:
                    continue
                break
    return _BLAS


def threads(n=0):
    """Threads of the engine (OpenMP) and of the dense solve (NumPy and SciPy OpenBLAS): n > 0 sets them,
    0 takes all cores.  Returns the count."""
    t = LIB.pmb_threads(_I(n))
    for _, _, put in _openblas():
        put(t)
    return t


def blas():
    """{'numpy': threads, 'scipy': threads} of the OpenBLAS that the solve uses; empty for another BLAS."""
    return {name: get() for name, get, _ in _openblas()}


def thread_note(n=0):
    """Set threads(n); one line with the engine and BLAS thread counts."""
    t = threads(n)
    b = blas()
    lib = ', '.join(f'{k} OpenBLAS {v}' for k, v in b.items())
    return f'threads: engine {t}, ' + (lib or 'BLAS unknown (set its own variable)')


def solve(Z, b):
    """x of Z x = b (b: (N,) or (N, m)) by LU in place of Z: Z is lost, peak memory stays Z.  Z complex,
    Fortran order (as fill makes it).  Without SciPy: a NumPy copy (peak 2 Z)."""
    try:
        from scipy.linalg import lapack
    except ImportError:                            # pragma: no cover
        return np.linalg.solve(Z, b)
    if not (Z.flags.f_contiguous and Z.dtype == complex):
        raise ValueError('Z must be complex, Fortran order')
    lu, piv, info = lapack.zgetrf(Z, overwrite_a=1)
    if info:
        raise np.linalg.LinAlgError(f'zgetrf info {info}')
    return lapack.zgetrs(lu, piv, np.asarray(b, complex))[0]


def _check(st, what):
    if st:
        raise RuntimeError(f'{what}: status {st}')


def _ptr(a):
    return None if a is None else a.ctypes.data_as(_P)


def _plain(*surfs):
    if any(len(S.extra[0]) for S in surfs):
        raise ValueError('surface with junctions: use Model')


class Surface:
    """Triangles of one interface: nodes x, tables tab, signed unknowns dof (nt, nbf), N unknowns; extra
    (tri, dof): further unknowns of junction functions (Model only; the other calls take dof)."""

    def __init__(self, x, tab, dof, N, p, curved, fam=0, extra=None):
        self.x, self.tab = np.ascontiguousarray(x, np.float64), None if tab is None else np.ascontiguousarray(tab)
        self.dof, self.N, self.p, self.curved, self.fam = np.ascontiguousarray(dof, np.int32), N, p, curved, fam
        self.nt, self.nbf = self.dof.shape
        self.extra = extra if extra is not None else (np.zeros(0, np.int32), np.zeros((0, self.nbf), np.int32))
        self.c = _Surf(self.nt, int(curved), fam, p, self.nbf, _ptr(self.x), _ptr(self.tab), _ptr(self.dof))


def flat(P, T, p=1):
    """Flat triangles T (nt, 3) on points P; RT(p) by caller tables (p = 1: the pair entries use RWG)."""
    V = np.asarray(P, np.float64)[np.asarray(T)]
    rt = RT(p)
    val, jac = rt.eval(nodes(p))
    fk, df, dnx, n, D = physical(V, val, jac, rt.nbf, p)
    nt = len(V)
    tab = np.concatenate([fk.reshape(nt, -1), df.reshape(nt, -1), dnx.reshape(nt, -1)], 1)
    dof, N, extra, edge, flux = unknowns(T, P, p, False)
    S = Surface(V.reshape(nt, 9), tab, dof, N, p, False, pm.RWG if p == 1 else pm.TABLES, extra)
    S.V, S.n, S.area, S.edge, S.flux, S.P, S.T = V, n, D/2, edge, flux, np.asarray(P, np.float64), np.asarray(T)
    return S


def unknowns(T, P, p, curved):
    """rt.edge_dof of triangles T on points P, with the flux of each edge unknown (edge length times weight
    on flat triangles; the weight on curved, Piola)."""
    dof, N, extra, edge, w = edge_dof(np.asarray(T), p)
    P = np.asarray(P, np.float64)
    return dof, N, extra, edge, w if curved else w*np.linalg.norm(P[edge[:, 0]] - P[edge[:, 1]], axis=1)


def curved_tables(p):
    """Reference tables of RT(p) for the curved entries: fh (nbf, M, 2), dh (nbf, M) as one array."""
    from basis import RT as CRT
    val, div = CRT(p).eval(np.array([(b, c) for _, b, c in ABC[p]])/p)
    return np.ascontiguousarray(val), np.ascontiguousarray(div)


def curved(P, T, p=1, project=None, mid=None):
    """6-node triangles: mid nodes project((a + b)/2), or mid (nt, 3, 3) (edge l opposite vertex l), else
    flat; RT(p) by Piola."""
    from geometry import NODES6, Mesh
    mesh = Mesh(np.asarray(P, np.float64), np.asarray(T), project, mid)
    x = np.concatenate([mesh.V, mesh.y(np.arange(mesh.nt), NODES6[3:])], 1)       # (nt, 6, 3)
    dof, N, extra, edge, flux = unknowns(T, P, p, True)
    fh, dh = curved_tables(p)
    S = Surface(x.reshape(mesh.nt, 18), np.concatenate([fh.ravel(), dh.ravel()]), dof, N, p, True, pm.TABLES,
                extra)
    S.mesh, S.edge, S.flux, S.P, S.T = mesh, edge, flux, np.asarray(P, np.float64), np.asarray(T)
    return S


def rotated(S):
    """Twin of S with n x f for f (same unknowns): pair source, far and near fields.  Flat: tables
    n x f, div(n x f), div(n x n x f) = -div f (p = 1: family NXRWG); curved: family NXTABLES."""
    if S.curved:
        R = Surface(S.x, S.tab, S.dof, S.N, S.p, True, pm.NXTABLES, S.extra)
    else:
        nt, nbf, m = S.nt, S.nbf, (S.p + 1)*(S.p + 2)//2
        f, V = S.tab[:, :3*m*nbf].reshape(nt, nbf, m, 3), S.x.reshape(nt, 3, 3)
        n = np.cross(V[:, 1] - V[:, 0], V[:, 2] - V[:, 0])
        n /= np.linalg.norm(n, axis=1)[:, None]
        tab = np.concatenate([np.cross(n[:, None, None], f).reshape(nt, -1), S.tab[:, 4*m*nbf:],
                              -S.tab[:, 3*m*nbf:4*m*nbf]], 1)
        R = Surface(S.x, tab, S.dof, S.N, S.p, False, pm.NXRWG if S.fam == pm.RWG else pm.TABLES, S.extra)
    return R


def block(Z, T, S, k, order=0, r0=0, c0=0, iK=0, inK=0, nthreads=0, **coef):
    """Z[r0 + rows of T, c0 + columns of S] += sum coef[op] B_op + iK i4K + inK i4nK; ops L, nL, K, nK.
    Z complex, Fortran order.  Returns (pair seconds, assembly seconds)."""
    if not (Z.flags.f_contiguous and Z.dtype == complex):
        raise ValueError('Z must be complex, Fortran order')
    _plain(T, S)
    ops = sum(OPS[o] for o in coef)
    if iK and not ops & 4 or inK and not ops & 8:
        raise ValueError('identity term without its operator')
    c = np.zeros(12)
    for i, (o, v) in enumerate([(o, coef.get(o, 0)) for o in OPS] + [('iK', iK), ('inK', inK)]):
        c[2*i], c[2*i + 1] = complex(v).real, complex(v).imag
    sec, k = (_D*2)(), complex(k)
    _check(LIB.pmb_block(ct.byref(_ENTRIES), ct.byref(T.c), ct.byref(S.c), _D(k.real), _D(k.imag), _I(ops),
                         _I(order), _ptr(c), _ptr(Z), _L(Z.shape[0]), _L(r0), _L(c0), _I(nthreads), sec), 'block')
    return tuple(sec)


def fill(Z, S, k, slots, coef, order=0, nthreads=0, R=None, Z2=None, rows=None, rmap=None, cols=None, cmap=None):
    """Region fill: Z += blocks of every region r at k[r] over its slots (tri, cls, dof (n, nbf)) sorted
    by triangle, with coef (nreg, ncls, ncls, 6, 12 + 6 n2) for L, nL, K, nK, i4K, i4nK of source f, then
    of source n x f (R = rotated(S)), then of source f into each Z2[s] (Z2: one array or a list of n2;
    same pair calls).  rows, cols (nreg, 2): row and source triangle groups [g0, g1) per region (None: all).
    rmap, cmap (N,): row and column of Z2 of each unknown, < 0: none (None: identity); Z2 are then row or
    column stripes.  Returns (pair s, assembly s)."""
    if not (Z.flags.f_contiguous and Z.dtype == complex):
        raise ValueError('Z must be complex, Fortran order')
    Z2 = [] if Z2 is None else [Z2] if isinstance(Z2, np.ndarray) else list(Z2)
    keep = [[np.ascontiguousarray(a, np.int32) for a in sl] for sl in slots]
    arr = (_Slots*len(slots))(*[_Slots(len(t), *map(_ptr, (t, c, d))) for t, c, d in keep])
    kk = np.ascontiguousarray(np.stack([np.real(k), np.imag(k)], 1), np.float64)
    cf = np.asarray(coef, complex)
    nc = 12 + 6*len(Z2)
    if cf.shape[-1] > nc:
        cf = cf[..., :nc]
    cf = np.concatenate([cf, np.zeros(cf.shape[:-1] + (nc - cf.shape[-1],), complex)], -1)
    need = []
    for m in (rmap, cmap):
        if m is not None and len(m) != Z.shape[0]:
            raise ValueError('rmap, cmap: one entry per unknown')
        need.append(Z.shape[0] if m is None else int(np.max(m)) + 1)
    rmap, cmap = (None if m is None else np.ascontiguousarray(m, np.int32) for m in (rmap, cmap))
    ld2 = Z2[0].shape[0] if Z2 else Z.shape[0]
    for z in Z2:
        if not (z.flags.f_contiguous and z.dtype == complex and z.shape[0] == ld2 and z.shape[0] >= need[0]
                and z.shape[1] >= need[1]):
            raise ValueError('Z2 must be complex, Fortran order, (rows of rmap, columns of cmap)')
    rows, cols = (None if q is None else np.ascontiguousarray(q, np.int32).reshape(len(slots), 2)
                  for q in (rows, cols))
    c = np.ascontiguousarray(np.stack([cf.real, cf.imag], -1), np.float64)
    sec = (_D*2)()
    tw = None if R is None else ct.byref(R.c)
    zp = (_P*max(1, len(Z2)))(*[z.ctypes.data for z in Z2])
    _check(LIB.pmb_fill(ct.byref(_ENTRIES), ct.byref(S.c), tw, _I(len(slots)), _ptr(kk), arr, _I(cf.shape[1]),
                        _ptr(c), _I(order), _ptr(Z), zp, _I(len(Z2)), _L(Z.shape[0]), _I(nthreads), sec,
                        _ptr(rows), _ptr(rmap), _L(ld2), _ptr(cols), _ptr(cmap)), 'fill')
    return tuple(sec)


class _Lu(ct.Structure):
    _fields_ = [('n', _I)] + [(n, _P) for n in ('lp', 'li', 'lx', 'up', 'ui', 'ux', 'ud', 'pr', 'pc')]


class Gram:
    """Sparse LU of a real symmetric matrix G (scipy sparse) for the engine: solve and project run in
    threads, one right-hand side or row per task."""

    def __init__(self, G):
        import scipy.sparse as sp
        import scipy.sparse.linalg as sl
        G = sp.csc_matrix(G)
        lu = sl.splu(sp.csc_matrix((np.ascontiguousarray(G.data.real, float), G.indices, G.indptr), G.shape))
        L, U = lu.L.tocsc(), lu.U.tocsc()
        self.n = G.shape[0]
        self._keep = [np.ascontiguousarray(a, t) for a, t in (
            (L.indptr, np.int32), (L.indices, np.int32), (L.data, float), (U.indptr, np.int32),
            (U.indices, np.int32), (U.data, float), (U.diagonal(), float), (lu.perm_r, np.int32),
            (lu.perm_c, np.int32))]
        self.c = _Lu(self.n, *map(_ptr, self._keep))

    def solve(self, B, nthreads=0):
        """G^-1 B for B (n,) or (n, m), complex; B is kept."""
        A = np.asarray(B)
        X = np.array(A.reshape(self.n, -1), complex, order='F')
        _check(LIB.pmb_gsolve(ct.byref(self.c), _I(X.shape[1]), _ptr(X), _L(max(1, self.n)), _I(nthreads)), 'gsolve')
        return X.reshape(A.shape)

    def project(self, X, Zm, moff, Z, terms, rows=None, nthreads=0):
        """Z[rows, off + j] += c (Zm[:, moff:moff + n] G^-1 X)_j for each (off, c) in terms; X (n, n) scipy
        sparse, real; Zm, Z complex, Fortran order; rows: row of Z of each row of Zm (None: the same)."""
        X = X.tocsr()
        xp, xi, xx = (np.ascontiguousarray(a, t) for a, t in ((X.indptr, np.int32), (X.indices, np.int32),
                                                               (X.data.real, float)))
        if not all(a.flags.f_contiguous and a.dtype == complex for a in (Zm, Z)):
            raise ValueError('Zm, Z must be complex, Fortran order')
        rows = None if rows is None else np.ascontiguousarray(rows, np.int32)
        off = np.array([o for o, _ in terms], np.int32)
        c = np.array([[complex(v).real, complex(v).imag] for _, v in terms])
        _check(LIB.pmb_project(ct.byref(self.c), _ptr(xp), _ptr(xi), _ptr(xx), _I(Zm.shape[0]), _ptr(Zm),
                               _L(Zm.shape[0]), _L(moff), _ptr(rows), _ptr(Z), _L(Z.shape[0]), _I(len(terms)),
                               _ptr(off), _ptr(c), _I(nthreads)), 'project')


def pw(S, k, dirs, rot=False, order=0, nthreads=0):
    """int f_i exp(ik d.y) dS (rot: n x f_i) of the unknowns: (N, 3, nd)."""
    _plain(S)
    d = np.ascontiguousarray(np.asarray(dirs, np.float64).reshape(-1, 3))
    out, k = np.zeros((S.N, 3, len(d)), complex, order='F'), complex(k)
    _check(LIB.pmb_pw(ct.byref(_ENTRIES), ct.byref(S.c), _D(k.real), _D(k.imag), _I(int(rot)), _I(len(d)),
                      _ptr(d), _I(order), _L(S.N), _ptr(out), _I(nthreads)), 'pw')
    return out


def _cur(S, cur):
    _plain(S)
    c = np.asfortranarray(np.asarray(cur, complex).reshape(S.N, -1))
    return c, c.shape[1]


def far(S, k, cur, rhat, order=0, nthreads=0):
    """Radiation vectors int J e^{-ik rhat.y} dS of currents cur (N,) or (N, ncur): (nd, ncur, 3)."""
    c, nc = _cur(S, cur)
    d = np.ascontiguousarray(-np.asarray(rhat, np.float64).reshape(-1, 3))
    out, k = np.zeros((len(d), nc, 3), complex), complex(k)
    _check(LIB.pmb_far(ct.byref(_ENTRIES), ct.byref(S.c), _D(k.real), _D(k.imag), _I(nc), _ptr(c), _L(S.N),
                       _I(len(d)), _ptr(d), _I(order), _ptr(out), _I(nthreads)), 'far')
    return out


def near(S, k, cur, pts, order=0, nthreads=0):
    """Potentials of currents cur (N,) or (N, ncur) at points off S: A, gradPhi, C (np, ncur, 3),
    Phi (np, ncur); A = int g J, Phi = int g div J, C = curl A, g = e^{ikR}/(4 pi R)."""
    c, nc = _cur(S, cur)
    x = np.ascontiguousarray(np.asarray(pts, np.float64).reshape(-1, 3))
    n, k = len(x), complex(k)
    a, g, cc = (np.zeros((n, nc, 3), complex) for _ in range(3))
    phi = np.zeros((n, nc), complex)
    _check(LIB.pmb_near(ct.byref(_ENTRIES), ct.byref(S.c), _D(k.real), _D(k.imag), _I(nc), _ptr(c), _L(S.N),
                        _I(n), _ptr(x), _I(order), *map(_ptr, (a, phi, g, cc)), _I(nthreads)), 'near')
    return dict(A=a, Phi=phi, gradPhi=g, C=cc)


def point(S, k, pts, order=0, nthreads=0, rot=False):
    """Potentials of each unknown (rot: n x f) at points off S: A, gradPhi, C (N, 3, np), Phi (N, np)."""
    _plain(S)
    x = np.ascontiguousarray(np.asarray(pts, np.float64).reshape(-1, 3))
    n, k = len(x), complex(k)
    a, g, cc = (np.zeros((S.N, 3, n), complex, order='F') for _ in range(3))
    phi = np.zeros((S.N, n), complex, order='F')
    _check(LIB.pmb_point(ct.byref(_ENTRIES), ct.byref(S.c), _D(k.real), _D(k.imag), _I(int(rot)), _I(n), _ptr(x),
                         _I(order), _L(S.N), *map(_ptr, (a, phi, g, cc)), _I(nthreads)), 'point')
    return dict(A=a, Phi=phi, gradPhi=g, C=cc)


def _jm(S, J, M):
    """Currents J, M (N,) as columns (N, 2); None: zero."""
    return np.stack([np.zeros(S.N) if J is None else J, np.zeros(S.N) if M is None else M], 1)


def fields(S, k, eta, J, M, pts, order=0, nthreads=0):
    """E, H (np, 3) in a medium (k, eta) of electric J and magnetic M currents (N,) on S, at points off S:
    E = ik eta A_J + (i eta/k) grad Phi_J - curl A_M,  H = curl A_J + (ik/eta) A_M + (i/(k eta)) grad Phi_M."""
    cur = _jm(S, J, M)
    q = near(S, k, cur, pts, order, nthreads)
    A, G, C = q['A'], q['gradPhi'], q['C']
    E = 1j*k*eta*A[:, 0] + 1j*eta/k*G[:, 0] - C[:, 1]
    H = C[:, 0] + 1j*k/eta*A[:, 1] + 1j/(k*eta)*G[:, 1]
    return E, H


def far_field(S, k, eta, J, M, rhat, order=0, nthreads=0):
    """Far field F (nd, 3), E = F e^{ikr}/r: ik/(4 pi) [eta (N - rhat (rhat.N)) - rhat x L], N, L of J, M."""
    rhat = np.asarray(rhat, np.float64).reshape(-1, 3)
    cur = _jm(S, J, M)
    R = far(S, k, cur, rhat, order, nthreads)
    N, L = R[:, 0], R[:, 1]
    return 1j*k/(4*np.pi)*(eta*(N - rhat*np.einsum('dc,dc->d', rhat, N)[:, None]) - np.cross(rhat, L))
