"""Python side of the C engine (engine.c, lib/peakmom_bench): surfaces, fill, plane-wave moments, far and
near fields.  The engine calls the library entries in threads; Python only orchestrates.  e^{-iwt}.

Ownership: Python makes and frees all arrays, C keeps no pointer after a call.  A struct holds addresses only: the
object that made it holds the arrays (Surface._a, Gram._keep, keep of fill).  Outputs are written in place.

    S = flat(P, T, p) or curved(P, T, p, project, mid)
    block(Z, T, S, k, L=c, K=c, ...)      Z[rows of T, columns of S] += sum c B
    solve(Z, b)                            x of Z x = b, LU in place of Z
    fields(S, k, eta, J, M, pts)           E, H of the currents J, M at points off S
"""
import contextlib
import ctypes as ct
import os
import re
import sys

import numpy as np
try:                                               # here: not in the time of the first solve
    from scipy.linalg import lapack
except ImportError:                                # pragma: no cover
    lapack = None

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, os.pardir, os.pardir, 'kernel'), HERE]
import peakmom as pm
from basis import RT as RefRT
from geometry import NODES6, Mesh
from rt import RT, edge_dof, nodes, physical

_P, _I, _D, _L = ct.c_void_p, ct.c_int, ct.c_double, ct.c_long
OPS = dict(L=1, nL=2, K=4, nK=8)
L, NL, K, NK, IK, INK = range(6)      # coefficient columns of fill
STRIPE = 64 << 20     # bytes of a stripe or work block of the model (memory beside Z); sets the last bits of Z
# reference nodes of the curved tables (barycentric numerators over p): vertices, edges, interior; the nodes of
# rt.nodes to rounding: not bit-equal, do not merge
ABC = {1: [(1, 0, 0), (0, 1, 0), (0, 0, 1)],
       2: [(2, 0, 0), (0, 2, 0), (0, 0, 2), (0, 1, 1), (1, 0, 1), (1, 1, 0)],
       3: [(3, 0, 0), (0, 3, 0), (0, 0, 3), (0, 2, 1), (0, 1, 2), (1, 0, 2), (2, 0, 1), (2, 1, 0), (1, 2, 0),
           (1, 1, 1)]}


class _Lib(ct.Structure):          # pmb_lib
    _fields_ = [(n, _P) for n in ('pair', 'cpair', 'point', 'cpoint', 'pw', 'cpw')]


class _Slots(ct.Structure):        # pmb_slots
    _fields_ = [('n', _I), ('tri', _P), ('cset', _P), ('dof', _P)]


class _Surf(ct.Structure):         # pmb_surf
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


def _mapped():
    """[(name, path)] of a system OpenBLAS that this process loaded (Linux; e.g. libopenblas0-pthread)."""
    try:
        with open('/proc/self/maps') as f:
            m = {s.split()[-1] for s in f if re.search(r'/libopenblas[^/]*\.so', s)}
    except OSError:
        return []
    return [('system', p) for p in sorted(m)]


def _openblas():
    """[(name, get, set)] of each OpenBLAS: NumPy and SciPy wheels, system; empty for another BLAS."""
    import glob
    import importlib
    if not _BLAS:
        found = []
        for mod in ('numpy', 'scipy'):
            try:
                d = os.path.dirname(importlib.import_module(mod).__file__)
            except ImportError:
                continue
            found += [(mod, f) for x in ('/.libs/*openblas*', '/.dylibs/*openblas*', '.libs/*openblas*')
                      for f in sorted(glob.glob(d + x))][:1]
        for mod, path in found or _mapped():
            lib = ct.CDLL(path)
            for p, q in (('scipy_openblas_', '64_'), ('scipy_openblas_', ''), ('openblas_', '')):
                if hasattr(lib, p + 'set_num_threads' + q):
                    _BLAS.append((mod, getattr(lib, p + 'get_num_threads' + q),
                                  getattr(lib, p + 'set_num_threads' + q)))
                    break
    return _BLAS


def threads(n=0):
    """Threads of the engine (OpenMP) and of solve (OpenBLAS of the wheels or the system) until the next call: n > 0,
    or 0: OMP_NUM_THREADS if it is set, else all cores.  Other BLAS calls get 1 thread, but in a dense() block.
    Returns the count."""
    t = LIB.pmb_threads(_I(max(n, 0)))
    for _, _, put in _openblas():
        put(1)
    return t


@contextlib.contextmanager
def dense(n=0):
    """OpenBLAS with n threads (0: as the engine) in the block: LU, SVD, GMRES of a large matrix."""
    lib = _openblas()
    old, t = [get() for _, get, _ in lib], n if n > 0 else LIB.pmb_threads(_I(-1))
    for _, _, put in lib:
        put(t)
    try:
        yield
    finally:
        for (_, _, put), t in zip(lib, old):
            put(t)


def blas():
    """{'numpy': threads, 'scipy': threads} or {'system': threads} of OpenBLAS in solve; empty for another BLAS."""
    with dense():
        return {name: get() for name, get, _ in _openblas()}


def thread_note(n=0):
    """Set threads(n); one line with the engine and BLAS thread counts."""
    t = threads(n)
    b = blas()
    lib = ', '.join(f'{k} OpenBLAS {v}' for k, v in b.items())
    return f'threads: engine {t}, ' + (lib or 'BLAS unknown (set its own variable)')


def solve(Z, b, nthreads=0):
    """x of Z x = b (b: (N,) or (N, m)) by LU in place of Z: Z is lost, peak memory stays Z.  Z complex,
    Fortran order (as fill makes it).  Without SciPy: a NumPy copy (peak 2 Z)."""
    if lapack is None:                             # pragma: no cover
        with dense(nthreads):
            return np.linalg.solve(Z, b)
    if not (Z.flags.f_contiguous and Z.dtype == complex):
        raise ValueError('Z must be complex, Fortran order')
    with dense(nthreads):
        lu, piv, info = lapack.zgetrf(Z, overwrite_a=1)
        if info:
            raise np.linalg.LinAlgError(f'zgetrf info {info}')
        return lapack.zgetrs(lu, piv, np.asarray(b, complex))[0]


def _check(st, what):
    if st:
        raise RuntimeError(f'{what}: status {st}')


def _ptr(a):
    return None if a is None else a.ctypes.data_as(_P)


def _need(ok, what):
    if not ok:
        raise ValueError(what)


def _mat(name, Z, nr, nc):
    """Z: complex, Fortran order, writeable, at least (nr, nc)."""
    _need(Z.ndim == 2 and Z.flags.f_contiguous and Z.flags.writeable and Z.dtype == complex,
          name + ' must be complex, Fortran order, 2-D, writeable')
    _need(Z.shape[0] >= nr and Z.shape[1] >= nc, f'{name}: {Z.shape} is smaller than ({nr}, {nc})')


def _index(name, a, n):
    """All entries of a in 0 .. n - 1."""
    _need(not a.size or a.min() >= 0 and a.max() < n, f'{name}: entry not in 0 .. {n - 1}')


def _tabs(S):
    _need(S.tab is not None, 'surface without tables: use flat()')


def _plain(*surfs):
    if any(len(S.extra[0]) for S in surfs):
        raise ValueError('surface with junctions: use Model')


def scatter(out, dof, v, off=0):
    """out[off + |dof| - 1] += sign(dof) v over the nonzero signed unknowns dof."""
    d, v = dof.ravel(), v.ravel()
    on = d != 0
    np.add.at(out, off + np.abs(d[on]) - 1, np.sign(d[on])*v[on])


class Surface:
    """Triangles of one interface: nodes x, tables tab, signed unknowns dof (nt, nbf), N unknowns; extra
    (tri, dof): further unknowns of junction functions (Model only; the other calls take dof).
    Set by flat and curved (None on the identity surfaces of Model): points P, corners T; edge, flux of the edge
    unknowns (unknowns); flat: vertices V, normals n, area; curved: mesh (geometry.Mesh)."""
    P = T = edge = flux = V = n = area = mesh = None

    def __init__(self, x, tab, dof, N, p, curved, fam=0, extra=None):
        self._a = (np.ascontiguousarray(x, np.float64), None if tab is None else np.ascontiguousarray(tab, np.float64),
                   np.ascontiguousarray(dof, np.int32))
        self.N, self.p, self.curved, self.fam = N, p, curved, fam
        self.nt, self.nbf = self.dof.shape
        m = (p + 1)*(p + 2)//2*self.nbf
        _need(self.x.size == (18 if curved else 9)*self.nt, 'x: nodes of each triangle')
        _need(fam and not curved if tab is None else self.tab.size == (3*m if curved else 5*m*self.nt),
              'tab: wrong size, or none on a curved or fam 0 surface')
        _need(not self.dof.size or max(self.dof.max(), -self.dof.min()) <= N, 'dof: unknown above N')
        self.extra = extra if extra is not None else (np.zeros(0, np.int32), np.zeros((0, self.nbf), np.int32))
        self.c = _Surf(self.nt, int(curved), fam, p, self.nbf, _ptr(self.x), _ptr(self.tab), _ptr(self.dof))

    x, tab, dof = (property(lambda self, i=i: self._a[i]) for i in range(3))       # read-only: c holds the addresses


def flat(P, T, p=1):
    """Flat triangles T (nt, 3) on points P; RT(p) by caller tables (p = 1: the pair entries use RWG)."""
    _need(p in ABC, 'p %s: 1 to 3' % p)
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
    val, div = RefRT(p).eval(np.array([(b, c) for _, b, c in ABC[p]])/p)
    return np.ascontiguousarray(val), np.ascontiguousarray(div)


def curved(P, T, p=1, project=None, mid=None):
    """6-node triangles: mid nodes project((a + b)/2), or mid (nt, 3, 3) (edge l opposite vertex l), else
    flat; RT(p) by Piola."""
    _need(p in ABC, 'p %s: 1 to 3' % p)
    mesh = Mesh(np.asarray(P, np.float64), np.asarray(T), project, mid)
    x = np.concatenate([mesh.V, mesh.y(np.arange(mesh.nt), NODES6[3:])], 1)       # (nt, 6, 3)
    dof, N, extra, edge, flux = unknowns(T, P, p, True)
    fh, dh = curved_tables(p)
    S = Surface(x.reshape(mesh.nt, 18), np.concatenate([fh.ravel(), dh.ravel()]), dof, N, p, True, pm.TABLES,
                extra)
    S.mesh, S.edge, S.flux, S.P, S.T = mesh, edge, flux, np.asarray(P, np.float64), np.asarray(T)
    return S


def block(Z, T, S, k, order=0, r0=0, c0=0, iK=0, inK=0, nthreads=0, **coef):
    """Z[r0 + rows of T, c0 + columns of S] += sum coef[op] B_op + iK i4K + inK i4nK; ops L, nL, K, nK.
    Z complex, Fortran order.  Returns (pair seconds, assembly seconds)."""
    _need(r0 >= 0 and c0 >= 0, 'r0, c0 < 0')
    _mat('Z', Z, r0 + T.N, c0 + S.N)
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


def fill(Z, S, k, slots, coef, order=0, nthreads=0, Z2=None, rows=None, rmap=None, cols=None, cmap=None):
    """Region fill: Z += blocks of every region r at k[r] over its slots (tri, cset, dof (n, nbf)) sorted
    by triangle (cset: number of the current set), with coef (nreg, ncset, ncset, 6 + 6 n2) for L, nL, K, nK,
    i4K, i4nK into Z, then into each Z2[s] (stripe outputs: one array or a list of n2; same pair calls).
    rows, cols (nreg, 2): row and source triangle groups [g0, g1) per region (None: all).  rmap, cmap (N,): row
    and column of Z2 of each unknown, < 0: none (None: identity); Z2 are then row or column stripes.
    Returns (pair s, assembly s)."""
    Z2 = [] if Z2 is None else [Z2] if isinstance(Z2, np.ndarray) else list(Z2)
    keep = [[np.ascontiguousarray(a, np.int32) for a in sl] for sl in slots]
    arr = (_Slots*len(slots))(*[_Slots(len(t), *map(_ptr, (t, c, d))) for t, c, d in keep])
    kk = np.ascontiguousarray(np.stack([np.real(k), np.imag(k)], 1), np.float64)
    cf = np.asarray(coef, complex)
    _need(len(k) == len(slots) and cf.ndim == 4 and cf.shape == (len(slots), cf.shape[1], cf.shape[1], 6 + 6*len(Z2)),
          'k (nreg), coef (nreg, ncset, ncset, 6 for Z and for each Z2)')
    N = 0
    for t, c, d in keep:
        _need(t.shape == c.shape == (len(d),) and d.shape == (len(t), S.nbf), 'slots: tri (n), cset (n), dof (n, nbf)')
        _index('slots: tri', t, S.nt)
        _index('slots: cset', c, cf.shape[1])
        N = max(N, int(d.max(initial=0)), -int(d.min(initial=0)))
    _mat('Z', Z, N, N)
    need = []
    for m in (rmap, cmap):
        if m is not None and len(m) != Z.shape[0]:
            raise ValueError('rmap, cmap: one entry per unknown')
        need.append(Z.shape[0] if m is None else int(np.max(m)) + 1)
    rmap, cmap = (None if m is None else np.ascontiguousarray(m, np.int32) for m in (rmap, cmap))
    ld2 = Z2[0].shape[0] if Z2 else Z.shape[0]
    for z in Z2:
        _mat('Z2', z, *need)
        _need(z.shape[0] == ld2, 'Z2: equal rows')
    if cmap is not None:                           # threads own columns
        on = cmap[cmap >= 0]
        _need(not on.size or np.bincount(on).max() == 1, 'cmap: one column for two unknowns')
    rows, cols = (None if q is None else np.ascontiguousarray(q, np.int32).reshape(len(slots), 2)
                  for q in (rows, cols))
    _need(all(q is None or not q.size or q.min() >= 0 for q in (rows, cols)), 'rows, cols < 0')
    c = np.ascontiguousarray(np.stack([cf.real, cf.imag], -1), np.float64)
    sec = (_D*2)()
    zp = (_P*max(1, len(Z2)))(*[z.ctypes.data for z in Z2])
    _check(LIB.pmb_fill(ct.byref(_ENTRIES), ct.byref(S.c), _I(len(slots)), _ptr(kk), arr, _I(cf.shape[1]),
                        _ptr(c), _I(order), _ptr(Z), zp, _I(len(Z2)), _L(Z.shape[0]), _I(nthreads), sec,
                        _ptr(rows), _ptr(rmap), _L(ld2), _ptr(cols), _ptr(cmap)), 'fill')
    return tuple(sec)


class _Lu(ct.Structure):           # pmb_lu
    _fields_ = [('n', _I)] + [(n, _P) for n in ('lp', 'li', 'lx', 'up', 'ui', 'ux', 'ud', 'pr', 'pc')]


class Gram:
    """Sparse LU of a real symmetric matrix G (scipy sparse) for the engine: solve and project run in
    threads, one right-hand side or row per task."""

    def __init__(self, G):
        import scipy.sparse as sp
        import scipy.sparse.linalg as sl
        G = sp.csc_matrix(G)
        lu = sl.splu(sp.csc_matrix((np.ascontiguousarray(G.data.real, float), G.indices, G.indptr), G.shape),
                     permc_spec='MMD_AT_PLUS_A')           # symmetric G: less fill-in than COLAMD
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
        rows = None if rows is None else np.ascontiguousarray(rows, np.int32)
        off = np.array([o for o, _ in terms], np.int32)
        c = np.array([[complex(v).real, complex(v).imag] for _, v in terms])
        _need(X.shape == (self.n, self.n) and moff >= 0 and off.min(initial=0) >= 0, 'X (n, n); moff, off >= 0')
        _mat('Zm', Zm, 0, moff + self.n)
        _mat('Z', Z, len(Zm) if rows is None else 0, off.max(initial=0) + self.n)
        if rows is not None:                       # threads own rows
            _index('rows', rows, len(Z))
            _need(len(rows) == len(Zm) and (not rows.size or np.bincount(rows).max() == 1), 'rows: one per row of Zm')
        _check(LIB.pmb_project(ct.byref(self.c), _ptr(xp), _ptr(xi), _ptr(xx), _I(Zm.shape[0]), _ptr(Zm),
                               _L(Zm.shape[0]), _L(moff), _ptr(rows), _ptr(Z), _L(Z.shape[0]), _I(len(terms)),
                               _ptr(off), _ptr(c), _I(nthreads)), 'project')


def pw(S, k, dirs, rot=False, order=0, nthreads=0):
    """int f_i exp(ik d.y) dS (rot: n x f_i) of the unknowns: (N, 3, nd)."""
    _plain(S)
    _tabs(S)
    d = np.ascontiguousarray(np.asarray(dirs, np.float64).reshape(-1, 3))
    out, k = np.zeros((S.N, 3, len(d)), complex, order='F'), complex(k)
    _check(LIB.pmb_pw(ct.byref(_ENTRIES), ct.byref(S.c), _D(k.real), _D(k.imag), _I(int(rot)), _I(len(d)),
                      _ptr(d), _I(order), _L(S.N), _ptr(out), _I(nthreads)), 'pw')
    return out


def _cur(S, cur):
    _plain(S)
    _tabs(S)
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
    _tabs(S)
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
