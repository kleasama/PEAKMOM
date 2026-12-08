"""Icosphere benchmark: PEC sphere by Galerkin EFIE (L), MFIE (nK) or CFIE (L|nK), against the Mie series.

Bases: Raviart-Thomas of degree p (p = 1: RWG; p = 2, 3: caller tables).  Time convention e^{-iwt}.
Handbook: section "Icosphere benchmark" (sec:bench).  Result file format: write_result.
"""
import argparse
import ctypes as ct
import os
import platform
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, os.pardir))
sys.path.insert(0, os.path.join(HERE, os.pardir, 'validation'))

ETA0, C0 = 376.730313668, 299792458.0
FORMS = {'L': 1, 'nK': 8, 'L|nK': 9}
TH = np.radians(np.arange(181.0))
FORMAT = 1


# ---- Raviart-Thomas basis of degree p on the reference triangle (0,0), (1,0), (0,1)

def _monomials(k):
    return [(i, d - i) for d in range(k + 1) for i in range(d, -1, -1)]


def _poly(c, x, y, dx=0, dy=0):
    """sum c[(i, j)] x^i y^j, or its dx, dy derivative."""
    out = np.zeros_like(x)
    for (i, j), a in c.items():
        if i >= dx and j >= dy:
            f = a*np.prod(range(i - dx + 1, i + 1))*np.prod(range(j - dy + 1, j + 1))
            out = out + f*x**(i - dx)*y**(j - dy)
    return out


def tri_rule(n):
    """Collapsed Gauss rule on the reference triangle: points (q, 2), weights (q,), sum 1/2."""
    g, w = np.polynomial.legendre.leggauss(n)
    g, w = (g + 1)/2, w/2
    u, v = np.meshgrid(g, g, indexing='ij')
    wu, wv = np.meshgrid(w, w, indexing='ij')
    return np.stack([u.ravel(), (v*(1 - u)).ravel()], 1), (wu*wv*(1 - u)).ravel()


def nodes(p):
    """Lagrange nodes of order p in the handbook order: vertices, edge interiors, interior."""
    v = np.array([[0, 0], [1, 0], [0, 1.0]])
    pts = list(v)
    for l in range(3):
        a, b = v[(l + 1) % 3], v[(l + 2) % 3]
        pts += [a + i/p*(b - a) for i in range(1, p)]
    if p == 3:
        pts.append(np.array([1/3, 1/3]))
    return np.array(pts)


class RT:
    """Degree p (RT_{p-1}).  Functions: 3p edge functions (edge l, Gauss point q: index l p + q; unit
    outward flux density at point q, zero at the others and on the other edges), then p (p - 1) interior
    functions (zero normal on every edge)."""

    def __init__(self, p):
        k = p - 1
        self.p, self.nbf = p, p*(p + 2)
        span = [({m: 1.0}, {}) for m in _monomials(k)] + [({}, {m: 1.0}) for m in _monomials(k)]
        span += [({(i + 1, k - i): 1.0}, {(i, k - i + 1): 1.0}) for i in range(k + 1)]
        self.gauss = (np.polynomial.legendre.leggauss(p)[0] + 1)/2
        v = np.array([[0, 0], [1, 0], [0, 1.0]])
        dof = []
        for l in range(3):
            a, b = v[(l + 1) % 3], v[(l + 2) % 3]
            nl = np.array([(b - a)[1], -(b - a)[0]])            # outward normal times edge length
            dof += [lambda f, x=a + t*(b - a), nl=nl: f(x[None])[0] @ nl for t in self.gauss]
        x, w = tri_rule(p + 2)
        for c in (0, 1):
            dof += [lambda f, m=m, c=c: w @ (f(x)[:, c]*x[:, 0]**m[0]*x[:, 1]**m[1]) for m in _monomials(k - 1)]
        self.span = span
        V = np.array([[d(lambda z, s=s: self._span_val(s, z)) for s in span] for d in dof])
        self.coef = np.linalg.inv(V)                             # basis a = sum_s coef[s, a] span_s

    @staticmethod
    def _span_val(s, x):
        return np.stack([_poly(s[0], x[:, 0], x[:, 1]), _poly(s[1], x[:, 0], x[:, 1])], 1)

    def eval(self, x):
        """Values (nbf, npts, 2) and Jacobians d f_c / d x_e (nbf, npts, 2, 2) at reference points x."""
        val = np.stack([self._span_val(s, x) for s in self.span])
        jac = np.stack([[[_poly(c, x[:, 0], x[:, 1], e == 0, e == 1) for e in (0, 1)] for c in s] for s in self.span])
        return np.einsum('sa,snc->anc', self.coef, val), np.einsum('sa,scen->ance', self.coef, jac)


def physical(V, val, jac, nbf, p):
    """Piola map of reference values to triangles V (nt, 3, 3): f (nt, nbf, npts, 3), div f, div(n x f);
    edge functions times their edge length (unit normal component at their point)."""
    J = np.stack([V[:, 1] - V[:, 0], V[:, 2] - V[:, 0]], 2)            # (nt, 3, 2)
    cr = np.cross(J[:, :, 0], J[:, :, 1])
    D = np.linalg.norm(cr, axis=1)
    n = cr/D[:, None]
    G = np.linalg.solve(np.einsum('tci,tcj->tij', J, J), np.transpose(J, (0, 2, 1)))   # (nt, 2, 3)
    N = np.zeros((len(V), 3, 3))
    N[:, 0, 1], N[:, 0, 2], N[:, 1, 2] = -n[:, 2], n[:, 1], -n[:, 0]
    N -= np.transpose(N, (0, 2, 1))
    ell = np.linalg.norm(V[:, [2, 0, 1]] - V[:, [1, 2, 0]], axis=2)    # edge l opposite vertex l
    s = np.repeat(np.sqrt(D)[:, None], nbf, axis=1)                    # interior: O(1) values
    s[:, :3*p] = np.repeat(ell, p, axis=1)
    s /= D[:, None]
    f = np.einsum('tce,ane->tanc', J, val)*s[:, :, None, None]
    div = np.einsum('ancc->an', jac)[None]*s[:, :, None]
    dnx = np.einsum('tcd,tde,anef,tfc->tan', N, J, jac, G)*s[:, :, None]
    return f, div, dnx, n, D


# ---- Mesh and unknowns

def subdivide(P, T, times):
    """Each triangle into four, midpoints not projected: the same flat facets (check)."""
    P = list(P)
    for _ in range(times):
        mid = {}

        def m(i, j):
            key = min(i, j), max(i, j)
            if key not in mid:
                P.append((P[i] + P[j])/2)
                mid[key] = len(P) - 1
            return mid[key]
        T = [f for i, j, k in T for f in ((i, m(i, j), m(k, i)), (j, m(j, k), m(i, j)), (k, m(k, i), m(j, k)),
                                          (m(i, j), m(j, k), m(k, i)))]
    return np.array(P), np.array(T)


class Problem:
    """Icosphere of radius a at level `level`, RT degree p: triangles V, tables, signed unknown map."""

    def __init__(self, level, p, a=1.0, flat=0):
        from sphere import icosphere
        P, T = icosphere(level)
        P, T = subdivide(P, T, flat)
        self.V, self.T, self.p, self.a = a*P[T], T, p, a
        self.rt = RT(p)
        nbf, nt = self.rt.nbf, len(T)
        val, jac = self.rt.eval(nodes(p))
        self.fk, self.df, self.dnxf, self.n, self.D = physical(self.V, val, jac, nbf, p)
        assert np.all(np.einsum('tc,tc->t', self.n, self.V.mean(1)) > 0), 'inward triangle'
        self.tab = None if p == 1 else np.ascontiguousarray(np.concatenate(
            [self.fk.reshape(nt, -1), self.df.reshape(nt, -1), self.dnxf.reshape(nt, -1)], 1))
        edges, dof = {}, np.zeros((nt, nbf), np.int32)
        for t, tri in enumerate(T):
            for l in range(3):
                u, v = tri[(l + 1) % 3], tri[(l + 2) % 3]
                e = edges.setdefault((min(u, v), max(u, v)), len(edges))
                for q in range(p):
                    dof[t, l*p + q] = 1 + p*e + q if u < v else -(1 + p*e + p - 1 - q)
        ne, ni = p*len(edges), p*(p - 1)
        dof[:, 3*p:] = 1 + ne + ni*np.arange(nt)[:, None] + np.arange(ni)
        self.dof, self.N = dof, ne + ni*nt

    def scatter(self, x):
        """Unknown vector from slot values x (nt, nbf, ...)."""
        out = np.zeros((self.N,) + x.shape[2:], complex)
        np.add.at(out, np.abs(self.dof).ravel() - 1, np.sign(self.dof).reshape(-1, *[1]*(x.ndim - 2))
                  * x.reshape(-1, *x.shape[2:]))
        return out

    def gather(self, I):
        """Slot coefficients (nt, nbf) of unknowns I."""
        return np.sign(self.dof)*I[np.abs(self.dof) - 1]

    def current(self, I, x):
        """J (nt, npts, 3) at reference points x of every triangle."""
        val, jac = self.rt.eval(x)
        f = physical(self.V, val, jac, self.rt.nbf, self.p)[0]
        return np.einsum('ta,tanc->tnc', self.gather(I), f)

    def points(self, x):
        return self.V[:, :1] + np.einsum('ne,tec->tnc', x, np.stack([self.V[:, 1] - self.V[:, 0],
                                                                      self.V[:, 2] - self.V[:, 0]], 1))


# ---- Fill through the C helper

def bench_lib(pm):
    ext = os.path.splitext(pm.dll_path)[1]
    for d in (os.path.dirname(pm.dll_path), os.path.join(HERE, os.pardir, os.pardir, 'lib')):
        f = os.path.join(d, 'peakmom_bench' + ext)
        if os.path.isfile(f):
            lib = ct.CDLL(f)
            lib.bench_fill.restype = lib.bench_threads.restype = ct.c_int
            return lib
    raise FileNotFoundError('peakmom_bench' + ext + ' (make build)')


def ladder(prob, k, ops, kind):
    """Per-pair orders (nt, nt) of the reference ladder (sec:ladder): D centroid distance, L largest source
    centroid-to-vertex distance.  Far bands: Dunavant degree 5 (7 points), 3 (6 points), 2 (3 points).
    D < 2L: 0 (frozen) for 'ref'; for 'ref-all' base order 3 (L), 4 (with nK)."""
    c = prob.V.mean(1)
    D = np.linalg.norm(c[:, None] - c[None], axis=2)
    L = np.linalg.norm(prob.V - c[:, None], axis=2).max(1)[None]
    lam = 2*np.pi/abs(k)
    o = np.where(D < 4*L, 5, np.where(D < np.maximum(10*L, 2*lam), 3, 2))
    o[D < 2*L] = 0 if kind == 'ref' else 4 if ops & 8 else 3
    return np.ascontiguousarray(o, np.int32)


def fill(pm, lib, prob, k, ops, cl, ck, order=0, threads=1, orders=None):
    """Z (N, N) Fortran order, and (pair seconds, assembly seconds)."""
    Z = np.zeros((prob.N, prob.N), complex, order='F')
    V = np.ascontiguousarray(prob.V.reshape(-1, 9))
    sec = (ct.c_double*2)()
    P, D, I = ct.c_void_p, ct.c_double, ct.c_int
    st = lib.bench_fill(ct.cast(pm._pair, P), I(len(V)), V.ctypes.data_as(P), D(k.real), D(k.imag),
                        I(pm.RWG if prob.tab is None else pm.TABLES), I(prob.p), I(prob.rt.nbf),
                        None if prob.tab is None else prob.tab.ctypes.data_as(P),
                        np.ascontiguousarray(prob.dof).ctypes.data_as(P), I(ops), I(order),
                        None if orders is None else orders.ctypes.data_as(P),
                        D(cl.real), D(cl.imag), D(ck.real), D(ck.imag), I(threads), I(prob.N),
                        Z.ctypes.data_as(P), sec)
    if st:
        raise RuntimeError(f'fill status {st}')
    return Z, tuple(sec)


# ---- Incident wave, observation, Mie reference

def frame(dir_deg, pol_deg):
    """Propagation d, polarisation e, d x e from theta, phi of d and the angle of e from theta-hat."""
    th, ph = np.radians(dir_deg)
    ps = np.radians(pol_deg)
    d = np.array([np.sin(th)*np.cos(ph), np.sin(th)*np.sin(ph), np.cos(th)])
    tht = np.array([np.cos(th)*np.cos(ph), np.cos(th)*np.sin(ph), -np.sin(th)])
    pht = np.array([-np.sin(ph), np.cos(ph), 0.0])
    e = np.cos(ps)*tht + np.sin(ps)*pht
    return np.stack([e, np.cross(d, e), d])                          # rows x', y', z' of the Mie frame


def cuts(R):
    """Directions r and co-polar units u on the E plane (x'z') and H plane (y'z'), theta 0..180 deg."""
    c, s, z = np.cos(TH), np.sin(TH), 0*TH
    r = np.vstack([np.stack([s, z, c], 1), np.stack([z, s, c], 1)])
    u = np.vstack([np.stack([c, z, -s], 1), np.tile([-1.0, 0, 0], (TH.size, 1))])
    return r @ R, u @ R


# ---- Solve

def solve(Z, V, solver, tol, restart, threads):
    """Solution, iterations (0: LU).  Z is overwritten by LU."""
    from scipy.linalg import lapack
    from sphere import blas_threads, BLAS
    old = blas_threads(threads)
    try:
        if solver == 'lu':
            lu, piv, info = lapack.zgetrf(Z, overwrite_a=1)
            if info:
                raise np.linalg.LinAlgError(f'zgetrf info {info}')
            return lapack.zgetrs(lu, piv, V)[0], 0
        from scipy.sparse.linalg import gmres
        it = [0]
        kw = dict(restart=restart, maxiter=max(1, 2000//restart), callback_type='pr_norm',
                  callback=lambda r: it.__setitem__(0, it[0] + 1))
        try:
            x, info = gmres(Z, V, rtol=tol, **kw)
        except TypeError:                              # SciPy < 1.12 names it tol
            x, info = gmres(Z, V, tol=tol, atol=0, **kw)
        if info:
            raise np.linalg.LinAlgError(f'gmres no convergence after {it[0]} iterations')
        return x, it[0]
    finally:
        if old and BLAS:
            BLAS[2](old)


# ---- One run

def run(a, pm=None):
    """One benchmark run from the parsed arguments a: dict of keys and the far field rows."""
    import mie
    import peakmom
    pm = pm or peakmom
    lib = bench_lib(pm)
    eps = complex(a.eps)
    ka0 = 2*np.pi*a.freq*a.radius/C0 if a.freq else a.ka
    root = np.sqrt(eps)
    k, eta = ka0*root/a.radius, ETA0/root
    prob = Problem(a.level, a.p, a.radius, getattr(a, 'flat', 0))
    ops = FORMS[a.form]
    cl = eta*(1.0 if a.form == 'L' else a.alpha)
    ck = 0.0 if a.form == 'L' else eta*(1 - a.alpha) if a.form == 'L|nK' else 1.0
    threads = lib.bench_threads(a.threads)

    t0 = time.perf_counter()
    orders = None if getattr(a, 'ladder', 'none') == 'none' else ladder(prob, k, ops, a.ladder)
    Z, (t_pair, t_asm) = fill(pm, lib, prob, complex(k), ops, complex(cl), complex(ck), a.order, a.threads, orders)
    if getattr(a, 'truth', -1) >= 0:                    # entry error against order a.truth (0: frozen)
        Zt = fill(pm, lib, prob, complex(k), ops, complex(cl), complex(ck), a.truth, max(a.threads, 4))[0]
        entry = np.abs(Z - Zt).max()/np.abs(Zt).max()
        del Zt
    t_fill = time.perf_counter() - t0

    R = frame(a.dir, a.pol)
    d, e = R[2], R[0]
    rhat, uhat = cuts(R)
    t0 = time.perf_counter()
    P = np.stack([pm.pw_moments(v, k, np.vstack([d, -rhat]), p=a.p, order=a.order) for v in prob.V])
    VE = np.einsum('c,tajc,tj->ta', e, prob.fk, P[:, 0])
    nxh = np.cross(prob.n, np.cross(d, e))/eta
    VH = np.einsum('tc,tajc,tj->ta', nxh, prob.fk, P[:, 0])
    rhs = prob.scatter(VE if a.form == 'L' else VH if a.form == 'nK' else a.alpha*VE + (1 - a.alpha)*eta*VH)
    Nf = prob.scatter(np.einsum('tajc,tdj->tadc', prob.fk, P[:, 1:]))           # (N, ndir, 3)
    t_exc = time.perf_counter() - t0

    t0 = time.perf_counter()
    I, its = solve(Z, rhs, a.solver, a.tol, a.restart, a.threads)
    t_solve = time.perf_counter() - t0
    del Z

    F = 1j*k*eta/(4*np.pi)*np.einsum('dc,ndc,n->d', uhat, Nf, I)
    Fm = np.concatenate(mie.far_field(ka0*root, TH, a.radius))
    db = 10*np.log10(np.abs(F)**2/np.abs(Fm)**2)
    x, w = tri_rule(6)
    J = prob.current(I, x)
    y = prob.points(x)
    rl = y/np.linalg.norm(y, axis=2)[..., None]
    Jm = mie.surface_current(ka0*root, rl.reshape(-1, 3) @ R.T, eta).reshape(J.shape) @ R
    Jm -= prob.n[:, None]*np.einsum('tc,tnc->tn', prob.n, Jm)[..., None]
    wa = w[None]*prob.D[:, None]
    cur = np.sqrt(np.sum(wa*np.sum(np.abs(J - Jm)**2, 2))/np.sum(wa*np.sum(np.abs(Jm)**2, 2)))
    keys = dict(format=FORMAT, code='PEAKMOM', version='.'.join(map(str, pm.version())),
                library=os.path.basename(pm.dll_path), time='exp(-iwt)', cpu=platform.processor() or platform.machine(),
                level=a.level, triangles=len(prob.V), radius=a.radius, p=a.p, unknowns=prob.N, form=a.form,
                alpha=a.alpha if a.form == 'L|nK' else '', ka=ka0, eps_r=eps, k=k, dir_deg=tuple(a.dir),
                pol_deg=a.pol, order=a.order, solver=a.solver, tol=a.tol if a.solver == 'gmres' else '',
                iterations=its, threads=threads, fill_s=t_fill, pairs_s=t_pair, assembly_s=t_asm,
                ladder=getattr(a, 'ladder', 'none'), entry_err=entry if getattr(a, 'truth', -1) >= 0 else '',
                excitation_s=t_exc, solve_s=t_solve, us_per_pair=1e6*t_pair/len(prob.V)**2,
                rcs_rms_db=np.sqrt(np.mean(db**2)), far_l2=np.linalg.norm(F - Fm)/np.linalg.norm(Fm),
                current_l2=cur)
    return keys, np.column_stack([np.repeat([0, 1], TH.size), np.tile(np.degrees(TH), 2),
                                  F.real, F.imag, Fm.real, Fm.imag])


# ---- Result file: '# key = value' lines, then columns plane (0 E, 1 H), theta_deg, re F, im F, re F_mie, im F_mie

def _fmt(v):
    if isinstance(v, complex):
        return f'{v.real:.15g} {v.imag:.15g}'
    if isinstance(v, (tuple, list)):
        return ' '.join(map(_fmt, v))
    if isinstance(v, (float, np.floating)):
        return f'{float(v):.6g}'
    return str(v)


def write_result(path, keys, rows):
    with open(path, 'w') as f:
        for kk, v in keys.items():
            f.write(f'# {kk} = {_fmt(v)}\n')
        f.write('# plane theta_deg re_F im_F re_F_mie im_F_mie\n')
        np.savetxt(f, rows, fmt=['%d', '%g'] + ['%.12e']*4)


def read_result(path):
    """Keys (str values) and rows; complex columns in e^{-iwt} (conjugated if the file says exp(+jwt))."""
    keys = {}
    with open(path) as f:
        for line in f:
            if line.startswith('#') and '=' in line:
                kk, v = line[1:].split('=', 1)
                keys[kk.strip()] = v.strip()
    rows = np.loadtxt(path, comments='#', ndmin=2)
    if keys.get('time', 'exp(-iwt)').replace(' ', '') in ('exp(+jwt)', 'exp(jwt)'):
        rows[:, [3, 5]] *= -1
    return keys, rows


def compare(paths):
    """Table of two or more result files on the same cuts: errors against Mie and against the first file."""
    res = [read_result(p) for p in paths]
    F0 = res[0][1][:, 2] + 1j*res[0][1][:, 3]
    print('| file | code | unknowns | fill s | solve s | RMS dB vs Mie | RMS dB vs first |\n|---|---|---|---|---|---|---|')
    for p, (k, r) in zip(paths, res):
        F, Fm = r[:, 2] + 1j*r[:, 3], r[:, 4] + 1j*r[:, 5]
        rms = lambda A, B: np.sqrt(np.mean((20*np.log10(np.abs(A)/np.abs(B)))**2))  # noqa: E731
        print(f"| {os.path.basename(p)} | {k.get('code')} | {k.get('unknowns')} | {k.get('fill_s')} | "
              f"{k.get('solve_s')} | {rms(F, Fm):.4f} | {rms(F, F0):.4f} |")


# ---- Self check (ctest benchmark)

def check():
    import peakmom as pm
    ok = True

    def gate(name, val, lim):
        nonlocal ok
        ok &= bool(val <= lim)
        print(f"  {'PASS' if val <= lim else 'FAIL'}  {name}: {val:.3e} (limit {lim:.0e})")

    pr = Problem(1, 1)                                 # p = 1 tables are the built-in RWG
    f = RT(1)
    val, jac = f.eval(nodes(1))
    fk, df, dnx = physical(pr.V, val, jac, 3, 1)[:3]
    err = 0
    for t, s in ((0, 0), (0, 1), (0, 5), (0, 40), (7, 3)):
        a = pm.tested_pair(pr.V[t], pr.V[s], 2.0, ops=pm.L | pm.NK)
        b = pm.tested_pair(pr.V[t], pr.V[s], 2.0, ops=pm.L | pm.NK, fam=(pm.TABLES, pm.TABLES),
                           tables=((fk[t], df[t], dnx[t]), (fk[s], df[s], dnx[s])))
        err = max(err, max(np.abs(a[o] - b[o]).max() for o in a)/max(np.abs(a[o]).max() for o in a))
    gate('p = 1 tables equal built-in RWG, rel', err, 1e-12)

    for p in (2, 3):                                   # normal flux continuous across every edge
        pr = Problem(1, p)
        ref = np.array([[0, 0], [1, 0], [0, 1.0]])
        t = np.linspace(0.05, 0.95, 7)
        seen, worst = {}, 0.0
        for tri in range(len(pr.T)):
            for l in range(3):
                a0, a1 = (l + 1) % 3, (l + 2) % 3
                val, jac = pr.rt.eval(ref[a0] + t[:, None]*(ref[a1] - ref[a0]))
                fv = physical(pr.V[tri:tri + 1], val, jac, pr.rt.nbf, p)[0][0]
                m = np.cross(pr.V[tri, a1] - pr.V[tri, a0], pr.n[tri])
                flux = np.zeros((pr.N, len(t)))
                np.add.at(flux, np.abs(pr.dof[tri]) - 1, np.sign(pr.dof[tri])[:, None]*(fv @ (m/np.linalg.norm(m))))
                u, v = pr.T[tri, a0], pr.T[tri, a1]
                key = (min(u, v), max(u, v))
                if key in seen:                        # outward flux of the neighbour runs the edge reversed
                    worst = max(worst, np.abs(flux + seen.pop(key)[:, ::-1]).max())
                else:
                    seen[key] = flux
        gate(f'p = {p} normal flux jump across edges', worst, 1e-12)

    def args(**kw):
        d = dict(level=0, p=1, form='L|nK', alpha=0.5, ka=1.0, freq=0.0, radius=1.0, eps='1', dir=(0.0, 0.0),
                 pol=0.0, order=0, solver='lu', tol=1e-6, restart=100, threads=1, flat=0)
        d.update(kw)
        return argparse.Namespace(**d)

    def far(r):
        return r[:, 2] + 1j*r[:, 3]

    ref = far(run(args(p=3, flat=2))[1])               # same flat facets, 16 x the triangles
    e = [np.linalg.norm(far(run(args(p=p))[1]) - ref)/np.linalg.norm(ref) for p in (1, 2, 3)]
    gate('p convergence on flat facets, e2/e1, e3/e2', max(e[1]/e[0], e[2]/e[1]), 0.5)
    gate('p = 3 far field vs refined facets, L2', e[2], 1e-2)

    lib = bench_lib(pm)
    if lib.bench_threads(2) == 2:
        pr, k = Problem(1, 2), complex(2.0)
        Z1 = fill(pm, lib, pr, k, 9, 1 + 0j, 0.5 + 0j, threads=1)[0]
        Z2 = fill(pm, lib, pr, k, 9, 1 + 0j, 0.5 + 0j, threads=2)[0]
        gate('fill bits, 1 vs 2 threads (0: equal)', float(not np.array_equal(Z1, Z2)), 0)

    k0, r0 = run(args(level=2))
    k1 = run(args(level=2, dir=(90.0, 30.0), pol=45.0))[0]
    gate('rotated wave vs z wave, far L2 ratio - 1', abs(k1['far_l2']/k0['far_l2'] - 1), 0.1)
    gate('level 2 CFIE far L2 vs Mie, ka 1', k0['far_l2'], 3e-2)
    k2 = run(args(level=2, eps='1+0.2j'))[0]
    gate('lossy medium eps 1+0.2j, far L2 vs Mie', k2['far_l2'], 3e-2)
    k3 = run(args(level=2, solver='gmres', tol=1e-8))[0]
    gate('GMRES vs LU, far L2 difference', abs(k3['far_l2'] - k0['far_l2']), 1e-7)

    import tempfile                                    # e^{+jwt} file: conjugate values read back equal
    with tempfile.TemporaryDirectory() as d:
        r = r0.copy()
        r[:, [3, 5]] *= -1
        write_result(os.path.join(d, 'a.txt'), dict(k0, time='exp(+jwt)'), r)
        rb = read_result(os.path.join(d, 'a.txt'))[1]
    gate('result file round trip, exp(+jwt) conjugated', np.abs(rb - r0).max()/np.abs(r0[:, 2:]).max(), 1e-11)
    return ok


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--level', default='2', help='icosphere level(s), comma list; 20 4^level triangles')
    ap.add_argument('--p', default='1', help='basis degree(s) 1..3, comma list')
    ap.add_argument('--form', default='L|nK', help="'L' (EFIE), 'nK' (MFIE), 'L|nK' (CFIE); comma list")
    ap.add_argument('--alpha', type=float, default=0.5, help='CFIE: alpha EFIE + (1 - alpha) eta MFIE')
    ap.add_argument('--ka', type=float, default=4.5, help='k0 a (free space)')
    ap.add_argument('--freq', type=float, default=0.0, help='frequency [Hz]; > 0 sets ka from --radius')
    ap.add_argument('--radius', type=float, default=1.0, help='sphere radius a [m]')
    ap.add_argument('--eps', default='1', help='relative permittivity of the medium; Im > 0: loss (e^{-iwt})')
    ap.add_argument('--dir', type=float, nargs=2, default=(0.0, 0.0), metavar=('THETA', 'PHI'),
                    help='propagation direction [deg]')
    ap.add_argument('--pol', type=float, default=0.0, help='E angle from theta-hat of the direction [deg]')
    ap.add_argument('--order', type=int, default=0, help='0: frozen orders; > 0: that order on every route')
    ap.add_argument('--ladder', choices=('none', 'ref', 'ref-all'), default='none',
                    help='per-pair orders of a reference solver (sec:ladder); none: --order')
    ap.add_argument('--truth', type=int, default=-1, help='>= 0: also report the entry error against that order')
    ap.add_argument('--solver', choices=('lu', 'gmres'), default='lu')
    ap.add_argument('--tol', type=float, default=1e-6, help='GMRES relative residual')
    ap.add_argument('--restart', type=int, default=100, help='GMRES restart')
    ap.add_argument('--threads', type=int, default=1, help='fill (OpenMP) and BLAS threads')
    ap.add_argument('--lib', help='peakmom library to test (else PEAKMOM_DLL, else lib/)')
    ap.add_argument('--out', help='result file; with lists: one file per run, suffix _L<level>_p<p>_<form>')
    ap.add_argument('--compare', nargs='+', metavar='FILE', help='compare result files and exit')
    ap.add_argument('--check', action='store_true', help='self check and exit')
    a = ap.parse_args(argv)
    if a.lib:
        os.environ['PEAKMOM_DLL'] = os.path.abspath(a.lib)
    if a.compare:
        return compare(a.compare)
    if a.check:
        try:
            import scipy  # noqa: F401
        except ImportError:
            return 77
        return 0 if check() else 1
    import copy
    runs = [(lv, p, fm) for lv in map(int, a.level.split(',')) for p in map(int, a.p.split(','))
            for fm in a.form.split(',')]
    print('| level | p | form | N | threads | fill s | us/pair | solve s | its | RMS dB | far L2 | current L2 | entry |')
    print('|---|---|---|---|---|---|---|---|---|---|---|---|---|')
    for lv, p, fm in runs:
        b = copy.copy(a)
        b.level, b.p, b.form = lv, p, fm
        keys, rows = run(b)
        print(f"| {lv} | {p} | {fm} | {keys['unknowns']} | {keys['threads']} | {keys['fill_s']:.2f} | "
              f"{keys['us_per_pair']:.2f} | {keys['solve_s']:.2f} | {keys['iterations']} | {keys['rcs_rms_db']:.4f} | "
              f"{keys['far_l2']:.2e} | {keys['current_l2']:.2e} | {_fmt(keys['entry_err'])} |", flush=True)
        if a.out:
            path = a.out if len(runs) == 1 else (
                f"{os.path.splitext(a.out)[0]}_L{lv}_p{p}_{fm.replace('|', '')}{os.path.splitext(a.out)[1]}")
            write_result(path, keys, rows)
    return 0


if __name__ == '__main__':
    sys.exit(main())
