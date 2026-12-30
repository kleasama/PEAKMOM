"""NumPy binding of the peakmom library; definitions, layouts: peakmom.h.

Results, n points or directions, M = (p + 1)(p + 2)/2 shapes:
  tested_pair, tested_pair_curved   L, nL, K, nK, i4K, i4nK (nbf_t, nbf_s); only those of ops
  point_moments                     S, Sp (M, n), gradS (3, M, n)
  pw_moments                        array (n, M)
  point_curved                      A, gradPhi, C (n, nbf, 3), Phi (n, nbf)
  pw_curved                         array (n, nbf, 3)
Triangle (3, 3): one vertex per row.  k: 1/(unit of the coordinates).  Pairs take fam, nbf, tables
as (test, source).  order: 0 default, FAST fast preset, n forced (table in peakmom.h).
Failed call: PeakmomError, its status one of NULL_ARGUMENT, INVALID_ARGUMENT, NONFINITE, DEGENERATE.
Curved nodes (6, 3): vertices 1, 2, 3, then the mid nodes of the edges (2,3), (3,1), (1,2).  Gmsh, VTK
order: pass x[[0, 1, 2, 4, 5, 3]]; a wrong order is not detected.
"""
import ctypes as ct
import os
import sys

import numpy as np

OK, NULL_ARGUMENT, INVALID_ARGUMENT, NONFINITE, DEGENERATE = range(5)
L, NL, K, NK = 1, 2, 4, 8
TABLES, RWG, NXRWG, NXTABLES = 0, 1, 2, 3
FAST = -1
EXT = '.dll' if sys.platform == 'win32' else '.dylib' if sys.platform == 'darwin' else '.so'


class PeakmomError(RuntimeError):
    def __init__(self, status, message):
        super().__init__(message)
        self.status = status


def _load():
    """PEAKMOM_DLL, else peakmom or peakmom_debug from the first of package dir (wheel), parent
    (install tree), ../lib (source tree) holding one."""
    if os.environ.get('PEAKMOM_DLL'):
        return ct.CDLL(os.environ['PEAKMOM_DLL'])
    here = os.path.dirname(os.path.realpath(__file__))
    dirs = [os.path.normpath(os.path.join(here, *p)) for p in ((), (os.pardir,), (os.pardir, 'lib'))]
    lib = next((d for d in dirs for n in ('peakmom', 'peakmom_debug')
                if os.path.isfile(os.path.join(d, n + EXT))), None)
    if lib is None:
        raise PeakmomError(None, 'no peakmom' + EXT + ' in ' + ', '.join(dirs) + ' (make build, or set PEAKMOM_DLL)')
    name = 'peakmom' if os.path.isfile(os.path.join(lib, 'peakmom' + EXT)) else 'peakmom_debug'
    return ct.CDLL(os.path.join(lib, name + EXT))


_dll = _load()
dll_path = _dll._name
_P, _I, _D = ct.c_void_p, ct.c_int, ct.c_double


def _fn(name, *argtypes):
    f = getattr(_dll, name)
    f.argtypes, f.restype = argtypes, ct.c_int
    return f


_version = _fn('peakmom_version', _P, _P, _P)
_pair = _fn('peakmom_eval_tested_pair', _P, _P, _D, _D, _I, _I, _I, _I, _I,
            _P, _P, _P, _P, _P, _P, _I, _I, _P, _P, _P, _P, _P, _P)
_cpair = _fn('peakmom_eval_tested_pair_curved', _P, _P, _D, _D, _I, _I, _I, _I, _I,
             _P, _P, _P, _P, _I, _I, _P, _P, _P, _P, _P, _P)
_cpoint = _fn('peakmom_eval_point_curved', _P, _D, _D, _I, _I, _I, _P, _P, _I, _P, _I, _P, _P, _P, _P)
_cpw = _fn('peakmom_eval_pw_curved', _P, _D, _D, _I, _I, _I, _P, _P, _I, _I, _P, _I, _P)
_point = _fn('peakmom_eval_point_moments', _P, _D, _D, _I, _I, _P, _I, _P, _P, _P)
_pw = _fn('peakmom_eval_pw_moments', _P, _D, _D, _I, _I, _P, _I, _P)
_BLOCKS = (('L', L, complex), ('nL', NL, complex), ('K', K, complex), ('nK', NK, complex),
           ('i4K', K, float), ('i4nK', NK, float))
_TEXT = {NULL_ARGUMENT: 'null argument', INVALID_ARGUMENT: 'invalid argument',
         NONFINITE: 'nonfinite input or result', DEGENERATE: 'degenerate triangle'}


def _ptr(a):
    """Pointer that keeps a alive.  byref is 7 times faster than data_as; it refuses read-only and empty arrays."""
    if a is None:
        return None
    try:
        return ct.byref(ct.c_char.from_buffer(a))
    except (TypeError, ValueError):
        return a.ctypes.data_as(_P)


def _buf(*shape, dtype=complex):
    """C-order buffer with Fortran layout of this shape (use .T)."""
    return np.zeros(shape[::-1], dtype)


def _nodes(v, n=3):
    """Flat float64 copy of one triangle (n, 3): 3 vertices, or 6 curved nodes."""
    v = np.asarray(v, np.float64)
    if v.shape not in ((n, 3), (3*n,)):
        raise ValueError(f'one triangle ({n}, 3) expected, got shape {v.shape}')
    return np.ascontiguousarray(v.reshape(-1))


def _points(x):
    """Points or directions (n, 3), or one (3,)."""
    x = np.asarray(x, np.float64)
    if x.shape != (3,) and (x.ndim != 2 or x.shape[1] != 3):
        raise ValueError(f'points or directions (n, 3) expected, got shape {x.shape}')
    return np.ascontiguousarray(x.reshape(-1, 3))


def _tables(t, shapes, names):
    """Caller tables t of one side, shapes checked; None: null pointers."""
    if t is None:
        return [None]*len(shapes)
    if [np.shape(a) for a in t] != shapes:
        raise ValueError(f'tables must be {names}, shapes {shapes}')
    return [np.ascontiguousarray(a, np.float64) for a in t]


def _check(status, name):
    if status != OK:
        raise PeakmomError(status, f'{name}: {_TEXT.get(status, status)}')


def version():
    v = [ct.c_int() for _ in range(3)]
    _version(*map(ct.byref, v))
    return tuple(x.value for x in v)


def tested_pair(vt, vs, k, ops=L, fam=(RWG, RWG), p=1, nbf=(3, 3), tables=(None, None), order=0):
    """vt, vs (3, 3).  Blocks L, nL, K, nK, real i4K, i4nK: (nbf_t, nbf_s).

    Caller tables (fam TABLES; NXTABLES: the same tables of f, side n x f) per side: fk (nbf, M, 3), df,
    dnxf (nbf, M).
    """
    k, m = complex(k), (p + 1)*(p + 2)//2
    tab = [a for n, t in zip(nbf, tables) for a in _tables(t, [(n, m, 3), (n, m), (n, m)], 'fk, df, dnxf')]
    blk = {x: _buf(nbf[0], nbf[1], dtype=t) for x, bit, t in _BLOCKS if ops & bit}
    _check(_pair(_ptr(_nodes(vt)), _ptr(_nodes(vs)), k.real, k.imag, fam[0], fam[1], p, nbf[0], nbf[1],
                 *map(_ptr, tab), ops, order, *(_ptr(blk.get(x)) for x, _, _ in _BLOCKS)), 'tested_pair')
    return {x: b.T for x, b in blk.items()}


def tested_pair_curved(xt, xs, k, ops=L, fam=(RWG, RWG), p=1, nbf=(3, 3), tables=(None, None), order=0):
    """xt, xs (6, 3): vertices, then mid nodes (order: module docstring).  Blocks as tested_pair.

    Caller reference tables (fam TABLES) per side: fh (nbf, M, 2), dh (nbf, M).
    n x f on either side: NXRWG, or NXTABLES with the table (fh,) of f; a dh is not used.
    Curved entries, order 0 or -1: |k| d <= 16 (d: larger chord diameter), else PeakmomError
    (invalid argument); also a near pair in contact (gap <= 1e-6 d).  Handbook tab:cv-range.
    """
    k = complex(k)
    (xt, tt), (xs, ts) = (_curved(v, p, *side) for v, *side in zip((xt, xs), fam, nbf, tables))
    blk = {b: _buf(nbf[0], nbf[1], dtype=t) for b, bit, t in _BLOCKS if ops & bit}
    _check(_cpair(_ptr(xt), _ptr(xs), k.real, k.imag, fam[0], fam[1], p, nbf[0], nbf[1],
                  *map(_ptr, tt + ts), ops, order, *(_ptr(blk.get(b)) for b, _, _ in _BLOCKS)), 'tested_pair_curved')
    return {b: v.T for b, v in blk.items()}


def _curved(x, p, fam, nbf, tables):
    """Nodes (18,) and reference tables fh (nbf, M, 2), dh (nbf, M) of one curved side; NXTABLES: fh only."""
    m = (p + 1)*(p + 2)//2
    if fam == NXTABLES and tables is not None:
        return _nodes(x, 6), _tables(tables[:1], [(nbf, m, 2)], 'fh') + [None]
    return _nodes(x, 6), _tables(tables, [(nbf, m, 2), (nbf, m)], 'fh, dh')


def point_curved(xs, k, pts, fam=RWG, p=1, nbf=3, tables=None, order=0):
    """A, gradPhi, C (n, nbf, 3), Phi (n, nbf) of curved source xs (6, 3) at points pts (n, 3) off the surface
    (on it: NaN).  fam NXRWG, NXTABLES: n x f in place of f."""
    k = complex(k)
    x, tab = _curved(xs, p, fam, nbf, tables)
    pts = _points(pts)
    n = len(pts)
    a, phi, g, c = _buf(3, nbf, n), _buf(nbf, n), _buf(3, nbf, n), _buf(3, nbf, n)
    _check(_cpoint(_ptr(x), k.real, k.imag, fam, p, nbf, *map(_ptr, tab), n, _ptr(pts), order,
                   *map(_ptr, (a, phi, g, c))), 'point_curved')
    return dict(A=a, Phi=phi, gradPhi=g, C=c)


def pw_curved(x, k, dirs, fam=RWG, p=1, nbf=3, tables=None, rot=False, order=0):
    """P (n, nbf, 3) = int f exp(ik d.y) dS (rot: n x f) of curved triangle x (6, 3), unit directions dirs (n, 3)."""
    k = complex(k)
    x, tab = _curved(x, p, fam, nbf, tables)
    d = _points(dirs)
    out = _buf(3, nbf, len(d))
    _check(_cpw(_ptr(x), k.real, k.imag, fam, p, nbf, *map(_ptr, tab), int(rot), len(d), _ptr(d), order,
                _ptr(out)), 'pw_curved')
    return out


def point_moments(vs, k, pts, p=1, order=0):
    """S, Sp (M, n), gradS (3, M, n) of source vs at field points pts (n, 3)."""
    k, m = complex(k), (p + 1)*(p + 2)//2
    pts = _points(pts)
    n = len(pts)
    s, sp, gs = _buf(m, n), _buf(m, n), _buf(3, m, n)
    _check(_point(_ptr(_nodes(vs)), k.real, k.imag, p, n, _ptr(pts), order, _ptr(s), _ptr(sp), _ptr(gs)),
           'point_moments')
    return dict(S=s.T, Sp=sp.T, gradS=gs.T)


def pw_moments(vs, k, dirs, p=1, order=0):
    """P (n, M) = int_T N_j exp(ik d.y) of triangle vs, unit directions dirs (n, 3)."""
    k, m = complex(k), (p + 1)*(p + 2)//2
    d = _points(dirs)
    out = _buf(m, len(d))
    _check(_pw(_ptr(_nodes(vs)), k.real, k.imag, p, len(d), _ptr(d), order, _ptr(out)), 'pw_moments')
    return out


def rwg(v):
    """RWG nodal values fk[c, j, a] = f_a(p_j).c of triangle v (3, 3), f_a = l_a/(2A) (r - p_a).
    As fk in tables=: rwg(v).T."""
    v = np.asarray(v, np.float64)
    a2 = np.linalg.norm(np.cross(v[1] - v[0], v[2] - v[0]))
    ell = np.linalg.norm(v[[1, 2, 0]] - v[[2, 0, 1]], axis=1)
    return np.einsum('a,jac->cja', ell/a2, v[:, None, :] - v[None, :, :])
