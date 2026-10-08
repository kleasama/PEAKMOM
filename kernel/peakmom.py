"""NumPy binding of the PEAKMOM shared library; definitions and array layouts in PEAKMOM_KERNEL.md.

Outputs are views in the C API index order, except that batched blocks put the pair first.
"""
import ctypes as ct
import os
import sys

import numpy as np

OK, NOT_MET = 0, 5
L, NL, K, NK = 1, 2, 4, 8
TABLES, RWG, NXRWG = 0, 1, 2
EXT = '.dll' if sys.platform == 'win32' else '.dylib' if sys.platform == 'darwin' else '.so'


class Opts(ct.Structure):
    _fields_ = [('tol', ct.c_double), ('far_ratio', ct.c_double), ('snap', ct.c_double),
                ('fixed_order', ct.c_int), ('threads', ct.c_int)]


class PeakmomError(RuntimeError):
    def __init__(self, status, message):
        super().__init__(message)
        self.status = status


def _load():
    """PEAKMOM_DLL, else the widest of peakmom_v4 (AVX-512) and peakmom_v3 (AVX2/FMA) the CPU
    supports, else peakmom, else peakmom_debug, from the first of the package's directory (wheel),
    its parent (install tree) and ../lib (source tree) that holds peakmom or peakmom_debug."""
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
_last_error = _fn('peakmom_get_last_error', ct.c_char_p, _I)
_opts_default = _fn('peakmom_opts_default', _P)
_basis = _fn('peakmom_basis_builtin', _I, _P, _P, _P, _P, _P, _P)
_pair = _fn('peakmom_eval_moments_pair', _P, _P, _D, _D, _I, _I, _P, _P, _P, _P, _P, _P)
_point = _fn('peakmom_eval_point_moments', _P, _D, _D, _I, _I, _P, _P, _P, _P, _P, _P)
_pw = _fn('peakmom_eval_pw_moments', _P, _D, _D, _I, _I, _P, _P, _P, _P)
_pairs = _fn('peakmom_eval_tested_pairs', _I, _P, _P, _D, _D, _I, _I, _I, _I, _I,
             _P, _P, _P, _P, _P, _P, _I, _P, _P, _P, _P, _P, _P, _P, _P, _P)
_blocks = _fn('peakmom_eval_tested_blocks', _I, _P, _I, _P, _D, _D, _I, _I, _I, _I, _I,
              _P, _P, _P, _P, _P, _P, _I, _I, _P, _P, _P, _P, _P, _P, _P, _P, _P)
_BLOCKS = (('L', L, complex), ('nL', NL, complex), ('K', K, complex), ('nK', NK, complex),
           ('i4K', K, float), ('i4nK', NK, float))


def _ptr(a):
    return None if a is None else a.ctypes.data_as(_P)


def _buf(*shape, dtype=complex):
    """C-order buffer with the memory layout of the Fortran array of this shape (use .T)."""
    return np.zeros(shape[::-1], dtype)


def _rows(a, width):
    return np.ascontiguousarray(np.asarray(a, np.float64).reshape(-1, width))


def _one(v):
    v = _rows(v, 9)
    if len(v) != 1:
        raise ValueError(f'one triangle expected, got {len(v)}')
    return v


def _check(status, per_pair=None):
    """Raises on an input error; a batch whose per-pair statuses were filled (some pairs rejected, the rest
    evaluated) is returned with them instead."""
    if status not in (OK, NOT_MET) and (per_pair is None or (per_pair < 0).any()):
        msg = ct.create_string_buffer(512)
        _last_error(msg, len(msg))
        raise PeakmomError(status, msg.value.decode())
    return status


def version():
    v = [ct.c_int() for _ in range(3)]
    _version(*map(ct.byref, v))
    return tuple(x.value for x in v)


def opts(**kw):
    o = Opts()
    _opts_default(ct.byref(o))
    for name, value in kw.items():
        if name not in dict(Opts._fields_):
            raise TypeError(f'unknown option {name}')
        setattr(o, name, value)
    return o


def basis_builtin(family, v):
    """fk[c, j, a]: component c of f_a at vertex j; df[j, a], dnxf[j, a]: div f_a, div(n x f_a)."""
    p, nbf = ct.c_int(), ct.c_int()
    fk, df, dnxf = _buf(3, 3, 3, dtype=float), _buf(3, 3, dtype=float), _buf(3, 3, dtype=float)
    _check(_basis(family, _ptr(_one(v)), ct.byref(p), ct.byref(nbf), _ptr(fk), _ptr(df), _ptr(dnxf)))
    return dict(fk=fk.T, df=df.T, dnxf=dnxf.T)


def moments_pair(vt, vs, k, p=1, parts=15, **kw):
    """A, C (M, M); B, D (M, M, 3); parts: 1 A, 2 B, 4 C, 8 D."""
    m, k = (p + 1)*(p + 2)//2, complex(k)
    shapes = dict(A=(m, m), B=(m, m, 3), C=(m, m), D=(m, m, 3))
    out = {x: _buf(*shapes[x]) if parts & bit else None for x, bit in zip('ABCD', (1, 2, 4, 8))}
    est = np.zeros(1)
    st = _check(_pair(_ptr(_one(vt)), _ptr(_one(vs)), k.real, k.imag, p, parts, ct.byref(opts(**kw)),
                      *(_ptr(out[x]) for x in 'ABCD'), _ptr(est)))
    return dict({x: None if a is None else a.T for x, a in out.items()}, est=est[0], status=st)


def point_moments(vs, k, pts, p=1, **kw):
    """S, Sp (M, npts); gradS (3, M, npts)."""
    pts = _rows(pts, 3)
    m, n, k = (p + 1)*(p + 2)//2, len(pts), complex(k)
    s, sp, gs, est = _buf(m, n), _buf(m, n), _buf(3, m, n), np.zeros(1)
    st = _check(_point(_ptr(_one(vs)), k.real, k.imag, p, n, _ptr(pts), ct.byref(opts(**kw)),
                       _ptr(s), _ptr(sp), _ptr(gs), _ptr(est)))
    return dict(S=s.T, Sp=sp.T, gradS=gs.T, est=est[0], status=st)


def pw_moments(vs, k, dirs, p=1, **kw):
    """P (M, ndir) = int N_j exp(ik d.r')."""
    dirs = _rows(dirs, 3)
    m, n, k = (p + 1)*(p + 2)//2, len(dirs), complex(k)
    pm, est = _buf(m, n), np.zeros(1)
    st = _check(_pw(_ptr(_one(vs)), k.real, k.imag, p, n, _ptr(dirs), ct.byref(opts(**kw)), _ptr(pm), _ptr(est)))
    return dict(P=pm.T, est=est[0], status=st)


def _tables(tables, counts, nbf, m):
    for side, t in enumerate(tables):
        n = counts[side]
        if t is not None and [np.shape(a) for a in t] != [(n, nbf[side], m, 3), (n, nbf[side], m), (n, nbf[side], m)]:
            raise ValueError(f'tables[{side}] must be fk (n, nbf, M, 3), df and dnxf (n, nbf, M)')
    return [None if a is None else np.ascontiguousarray(a, np.float64)
            for t in tables for a in (t if t is not None else (None,) * 3)]


def tested_pairs(vt, vs, k, ops=L, fam=(RWG, RWG), p=1, nbf=(3, 3), tables=(None, None), **kw):
    """vt, vs (n, 3, 3). Blocks L, nL, K, nK and real i4K, i4nK: (n, nbf_t, nbf_s).

    Caller tables (fam TABLES) per side: (fk (n, nbf, M, 3), df (n, nbf, M), dnxf (n, nbf, M)).  An input error of
    the whole call raises PeakmomError; pairs rejected one by one keep their status in status[i] (their blocks are
    left untouched).
    """
    vt, vs, k = _rows(vt, 9), _rows(vs, 9), complex(k)
    n, m = len(vt), (p + 1)*(p + 2)//2
    if len(vs) != n:
        raise ValueError(f'vt holds {n} triangles, vs {len(vs)}')
    tab = _tables(tables, (n, n), nbf, m)
    blk = {x: _buf(nbf[0], nbf[1], n, dtype=t) for x, bit, t in _BLOCKS if ops & bit}
    est, status = np.zeros(n), np.full(n, -1, np.int32)
    _check(_pairs(n, _ptr(vt), _ptr(vs), k.real, k.imag, fam[0], fam[1], p, nbf[0], nbf[1], *map(_ptr, tab), ops,
                  ct.byref(opts(**kw)), *(_ptr(blk.get(x)) for x, _, _ in _BLOCKS), _ptr(est), _ptr(status)), status)
    return dict({x: b.transpose(0, 2, 1) for x, b in blk.items()}, est=est, status=status)


def tested_blocks(vt, vs, k, ops=L, sym=False, fam=(RWG, RWG), p=1, nbf=(3, 3), tables=(None, None), **kw):
    """All pairs of vt (nt, 3, 3) and vs (ns, 3, 3): blocks (nt, ns, nbf_t, nbf_s), est and status (nt, ns).

    Caller tables per side as in tested_pairs with n = nt or ns.  sym (vt is vs, ops within L | K) computes
    the pairs is >= it and mirrors the rest.
    """
    vt, vs, k = _rows(vt, 9), _rows(vs, 9), complex(k)
    nt, ns, m = len(vt), len(vs), (p + 1)*(p + 2)//2
    tab = _tables(tables, (nt, ns), nbf, m)
    blk = {x: _buf(nbf[0], nbf[1], nt, ns, dtype=t) for x, bit, t in _BLOCKS if ops & bit}
    est, status = _buf(nt, ns, dtype=float), np.full((ns, nt), -1, np.int32)
    _check(_blocks(nt, _ptr(vt), ns, _ptr(vs), k.real, k.imag, fam[0], fam[1], p, nbf[0], nbf[1], *map(_ptr, tab),
                   ops, int(bool(sym)), ct.byref(opts(**kw)), *(_ptr(blk.get(x)) for x, _, _ in _BLOCKS),
                   _ptr(est), _ptr(status)), status)
    return dict({x: b.transpose(1, 0, 3, 2) for x, b in blk.items()}, est=est.T, status=status.T)
