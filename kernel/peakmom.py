"""NumPy binding of the peakmom library; definitions, layouts: peakmom.h.

Outputs are views in C API index order.  order: 0 default orders, > 0 that order everywhere.
"""
import ctypes as ct
import os
import sys

import numpy as np

OK = 0
L, NL, K, NK = 1, 2, 4, 8
TABLES, RWG, NXRWG = 0, 1, 2
EXT = '.dll' if sys.platform == 'win32' else '.dylib' if sys.platform == 'darwin' else '.so'


class PeakmomError(RuntimeError):
    def __init__(self, status, message):
        super().__init__(message)
        self.status = status


def _load():
    """PEAKMOM_DLL, else widest CPU-supported peakmom_v4 (AVX-512), peakmom_v3 (AVX2/FMA), else
    peakmom, else peakmom_debug; from the first of package dir (wheel), parent (install tree),
    ../lib (source tree) holding peakmom or peakmom_debug."""
    if os.environ.get('PEAKMOM_DLL'):
        return ct.CDLL(os.environ['PEAKMOM_DLL'])
    here = os.path.dirname(os.path.realpath(__file__))
    dirs = [os.path.normpath(os.path.join(here, *p)) for p in ((), (os.pardir,), (os.pardir, 'lib'))]
    lib = next((d for d in dirs for n in ('peakmom', 'peakmom_debug')
                if os.path.isfile(os.path.join(d, n + EXT))), None)
    if lib is None:
        raise PeakmomError(None, 'no peakmom' + EXT + ' in ' + ', '.join(dirs) + ' (make build, or set PEAKMOM_DLL)')
    for name, ask in (('peakmom_v4', 'peakmom_cpu_v4'), ('peakmom_v3', 'peakmom_cpu_v3')):
        try:
            d = ct.CDLL(os.path.join(lib, name + EXT))
            if getattr(d, ask)():
                return d
        except (OSError, AttributeError):
            pass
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
_point = _fn('peakmom_eval_point_moments', _P, _D, _D, _I, _I, _P, _I, _P, _P, _P)
_pw = _fn('peakmom_eval_pw_moment', _P, _D, _D, _I, _P, _I, _P)
_BLOCKS = (('L', L, complex), ('nL', NL, complex), ('K', K, complex), ('nK', NK, complex),
           ('i4K', K, float), ('i4nK', NK, float))
_TEXT = {1: 'null argument', 2: 'invalid argument', 3: 'nonfinite input or result', 4: 'degenerate triangle',
         6: 'overlapping triangles'}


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


def point_moments(vs, k, pts, p=1, order=0):
    """S, Sp (n, M), gradS (n, M, 3) of source vs at field points pts (n, 3)."""
    k, m = complex(k), (p + 1)*(p + 2)//2
    pts = np.ascontiguousarray(np.asarray(pts, np.float64).reshape(-1, 3))
    n = len(pts)
    s, sp, gs = _buf(m, n), _buf(m, n), _buf(3, m, n)
    _check(_point(_ptr(_tri(vs)), k.real, k.imag, p, n, _ptr(pts), order, _ptr(s), _ptr(sp), _ptr(gs)),
           'point_moments')
    return dict(S=s.T, Sp=sp.T, gradS=gs.T)


def pw_moment(vs, k, d, p=1, order=0):
    """P (M,) = int_T N_j exp(ik d.y) of test triangle vs, unit direction d."""
    k, m = complex(k), (p + 1)*(p + 2)//2
    d = np.ascontiguousarray(np.asarray(d, np.float64).reshape(3))
    out = np.zeros(m, complex)
    _check(_pw(_ptr(_tri(vs)), k.real, k.imag, p, _ptr(d), order, _ptr(out)), 'pw_moment')
    return out


def rwg(v):
    """RWG nodal values fk[c, j, a] = f_a(p_j).c of triangle v (3, 3), f_a = l_a/(2A) (r - p_a)."""
    v = np.asarray(v, np.float64)
    a2 = np.linalg.norm(np.cross(v[1] - v[0], v[2] - v[0]))
    ell = np.linalg.norm(v[[1, 2, 0]] - v[[2, 0, 1]], axis=1)
    return np.einsum('a,jac->cja', ell/a2, v[:, None, :] - v[None, :, :])
