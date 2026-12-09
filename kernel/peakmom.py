"""NumPy binding of the peakmom library; definitions, layouts: peakmom.h.

Outputs are views in C API index order.  order: 0 default orders, > 0 that order everywhere,
FAST (-1) fast preset (tested pair; point and plane wave: default).
"""
import ctypes as ct
import os
import sys

import numpy as np

OK = 0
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
_TEXT = {1: 'null argument', 2: 'invalid argument', 3: 'nonfinite input or result', 4: 'degenerate triangle'}


def _ptr(a):
    return None if a is None else a.ctypes.data_as(_P)


def _buf(*shape, dtype=complex):
    """C-order buffer with Fortran layout of this shape (use .T)."""
    return np.zeros(shape[::-1], dtype)


def _tri(v):
    v = np.ascontiguousarray(np.asarray(v, np.float64).reshape(-1))
    if v.size != 9:
        raise ValueError(f'one triangle (3, 3) expected, got {v.size} values')
    return v


def _check(status, name):
    if status != OK:
        raise PeakmomError(status, f'{name}: {_TEXT.get(status, status)}')


def version():
    v = [ct.c_int() for _ in range(3)]
    _version(*map(ct.byref, v))
    return tuple(x.value for x in v)


def tested_pair(vt, vs, k, ops=L, fam=(RWG, RWG), p=1, nbf=(3, 3), tables=(None, None), order=0):
    """vt, vs (3, 3).  Blocks L, nL, K, nK, real i4K, i4nK: (nbf_t, nbf_s).

    Caller tables (fam TABLES) per side: fk (nbf, M, 3), df, dnxf (nbf, M).
    """
    k, m = complex(k), (p + 1)*(p + 2)//2
    tab = []
    for side, t in enumerate(tables):
        if t is not None and [np.shape(a) for a in t] != [(nbf[side], m, 3), (nbf[side], m), (nbf[side], m)]:
            raise ValueError(f'tables[{side}] must be fk (nbf, M, 3), df and dnxf (nbf, M)')
        t = t if t is not None else (None,) * 3
        tab += [None if a is None else np.ascontiguousarray(a, np.float64) for a in t]
    blk = {x: _buf(nbf[0], nbf[1], dtype=t) for x, bit, t in _BLOCKS if ops & bit}
    _check(_pair(_ptr(_tri(vt)), _ptr(_tri(vs)), k.real, k.imag, fam[0], fam[1], p, nbf[0], nbf[1],
                 *map(_ptr, tab), ops, order, *(_ptr(blk.get(x)) for x, _, _ in _BLOCKS)), 'tested_pair')
    return {x: b.T for x, b in blk.items()}


def tested_pair_curved(xt, xs, k, ops=L, fam=(RWG, RWG), p=1, nbf=(3, 3), tables=(None, None), order=0):
    """xt, xs (6, 3): vertices, then the mid node of the edge opposite vertex l.  Blocks as tested_pair.

    Caller reference tables (fam TABLES) per side: fh (nbf, M, 2), dh (nbf, M).
    Source n x f: fam[1] NXRWG, or NXTABLES with the tables of f (dh not used).
    Curved entries, order 0 or -1: |k| d <= 16 (d: larger chord diameter), else PeakmomError
    (invalid argument); also a near pair in contact (gap <= 1e-6 d).  Handbook tab:cv-range.
    """
    k, m = complex(k), (p + 1)*(p + 2)//2
    tab = []
    for side, t in enumerate(tables):
        if t is not None and [np.shape(a) for a in t] != [(nbf[side], m, 2), (nbf[side], m)]:
            raise ValueError(f'tables[{side}] must be fh (nbf, M, 2) and dh (nbf, M)')
        t = t if t is not None else (None,) * 2
        tab += [None if a is None else np.ascontiguousarray(a, np.float64) for a in t]
    x = [np.ascontiguousarray(np.asarray(v, np.float64).reshape(-1)) for v in (xt, xs)]
    if any(v.size != 18 for v in x):
        raise ValueError('curved triangles (6, 3) expected')
    blk = {b: _buf(nbf[0], nbf[1], dtype=t) for b, bit, t in _BLOCKS if ops & bit}
    _check(_cpair(_ptr(x[0]), _ptr(x[1]), k.real, k.imag, fam[0], fam[1], p, nbf[0], nbf[1],
                  *map(_ptr, tab), ops, order, *(_ptr(blk.get(b)) for b, _, _ in _BLOCKS)), 'tested_pair_curved')
    return {b: v.T for b, v in blk.items()}


def _curved(x, fam, p, nbf, tables):
    """Nodes (18,) and reference tables fh (nbf, M, 2), dh (nbf, M) of one curved side."""
    m = (p + 1)*(p + 2)//2
    x = np.ascontiguousarray(np.asarray(x, np.float64).reshape(-1))
    if x.size != 18:
        raise ValueError('curved triangle (6, 3) expected')
    if tables is not None and [np.shape(a) for a in tables] != [(nbf, m, 2), (nbf, m)]:
        raise ValueError('tables must be fh (nbf, M, 2) and dh (nbf, M)')
    return x, [None if a is None else np.ascontiguousarray(a, np.float64) for a in tables or (None, None)]


def point_curved(xs, k, pts, fam=RWG, p=1, nbf=3, tables=None, order=0):
    """A, gradPhi, C (n, nbf, 3), Phi (n, nbf) of curved source xs (6, 3) at points pts (n, 3) off the surface.
    fam NXRWG, NXTABLES: n x f in place of f."""
    k = complex(k)
    x, tab = _curved(xs, fam, p, nbf, tables)
    pts = np.ascontiguousarray(np.asarray(pts, np.float64).reshape(-1, 3))
    n = len(pts)
    a, phi, g, c = _buf(3, nbf, n), _buf(nbf, n), _buf(3, nbf, n), _buf(3, nbf, n)
    _check(_cpoint(_ptr(x), k.real, k.imag, fam, p, nbf, *map(_ptr, tab), n, _ptr(pts), order,
                   *map(_ptr, (a, phi, g, c))), 'point_curved')
    return dict(A=a, Phi=phi, gradPhi=g, C=c)


def pw_curved(x, k, dirs, fam=RWG, p=1, nbf=3, tables=None, rot=False, order=0):
    """P (n, nbf, 3) = int f exp(ik d.y) dS (rot: n x f) of curved triangle x (6, 3), unit directions dirs (n, 3)."""
    k = complex(k)
    x, tab = _curved(x, fam, p, nbf, tables)
    d = np.ascontiguousarray(np.asarray(dirs, np.float64).reshape(-1, 3))
    out = _buf(3, nbf, len(d))
    _check(_cpw(_ptr(x), k.real, k.imag, fam, p, nbf, *map(_ptr, tab), int(rot), len(d), _ptr(d), order,
                _ptr(out)), 'pw_curved')
    return out


def point_moments(vs, k, pts, p=1, order=0):
    """S, Sp (n, M), gradS (n, M, 3) of source vs at field points pts (n, 3)."""
    k, m = complex(k), (p + 1)*(p + 2)//2
    pts = np.ascontiguousarray(np.asarray(pts, np.float64).reshape(-1, 3))
    n = len(pts)
    s, sp, gs = _buf(m, n), _buf(m, n), _buf(3, m, n)
    _check(_point(_ptr(_tri(vs)), k.real, k.imag, p, n, _ptr(pts), order, _ptr(s), _ptr(sp), _ptr(gs)),
           'point_moments')
    return dict(S=s.T, Sp=sp.T, gradS=gs.T)


def pw_moments(vs, k, dirs, p=1, order=0):
    """P (n, M) = int_T N_j exp(ik d.y) of test triangle vs, unit directions dirs (n, 3)."""
    k, m = complex(k), (p + 1)*(p + 2)//2
    d = np.ascontiguousarray(np.asarray(dirs, np.float64).reshape(-1, 3))
    out = _buf(m, len(d))
    _check(_pw(_ptr(_tri(vs)), k.real, k.imag, p, len(d), _ptr(d), order, _ptr(out)), 'pw_moments')
    return out


def rwg(v):
    """RWG nodal values fk[c, j, a] = f_a(p_j).c of triangle v (3, 3), f_a = l_a/(2A) (r - p_a)."""
    v = np.asarray(v, np.float64)
    a2 = np.linalg.norm(np.cross(v[1] - v[0], v[2] - v[0]))
    ell = np.linalg.norm(v[[1, 2, 0]] - v[[2, 0, 1]], axis=1)
    return np.einsum('a,jac->cja', ell/a2, v[:, None, :] - v[None, :, :])
