"""Icosphere benchmark: PEC sphere by Galerkin EFIE (L), MFIE (nK) or CFIE (L|nK), against the Mie series.

Bases: Raviart-Thomas of degree p (p = 1: RWG; p = 2, 3: caller tables).  Time convention e^{-iwt}.
Handbook: section "Icosphere benchmark" (sec:bench).  Result file format: write_result.
"""
import argparse
import copy
import os
import platform
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, os.pardir, d) for d in (os.path.join(os.pardir, 'kernel'), 'mom_core', 'curved')]
from quad import tri_rule                               # noqa: E402
from rt import RT, edge_dof, nodes, physical           # noqa: E402

C0 = 299792458.0
FORMS = {'L': 1, 'nK': 8, 'L|nK': 9}
FORMAT = 1


# ---- Mesh and unknowns

class Problem:
    """Icosphere of radius a at level `level`, RT degree p: triangles V, tables, signed unknown map."""

    def __init__(self, level, p, a=1.0, flat=0):
        from geometry import icosphere, split
        P, T = split(*icosphere(level), flat, unit=False)        # flat > 0: the same facets, split
        self.V, self.T, self.p, self.a = a*P[T], T, p, a
        self.rt = RT(p)
        nbf, nt = self.rt.nbf, len(T)
        val, jac = self.rt.eval(nodes(p))
        self.fk, self.df, self.dnxf, self.n, self.D = physical(self.V, val, jac, nbf, p)
        assert np.all(np.einsum('tc,tc->t', self.n, self.V.mean(1)) > 0), 'inward triangle'
        self.tab = None if p == 1 else np.ascontiguousarray(np.concatenate(
            [self.fk.reshape(nt, -1), self.df.reshape(nt, -1), self.dnxf.reshape(nt, -1)], 1))
        self.dof, self.N = edge_dof(T, p)[:2]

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

def fill(prob, k, ops, cl, ck, order=0, threads=1):
    """Z (N, N) Fortran order by the C engine, and (pair seconds, assembly seconds)."""
    import engine
    S = engine.Surface(prob.V.reshape(-1, 9), prob.tab, prob.dof, prob.N, prob.p, False,
                       engine.pm.RWG if prob.tab is None else engine.pm.TABLES)
    Z = np.zeros((prob.N, prob.N), complex, order='F')
    coef = dict(L=cl) if ops == 1 else dict(nK=ck, inK=0.5*ck) if ops == 8 else dict(L=cl, nK=ck, inK=0.5*ck)
    return Z, engine.block(Z, S, S, k, order, nthreads=threads, **coef)


def max_ratio(Z, Zt, cols=256):
    """max |Z - Zt| / max |Zt| in column blocks: no N x N temporary."""
    d = m = 0.0
    for c in range(0, Z.shape[1], cols):
        b = slice(c, c + cols)
        d, m = max(d, np.abs(Z[:, b] - Zt[:, b]).max()), max(m, np.abs(Zt[:, b]).max())
    return d/m


# ---- Solve

def solve(Z, V, solver, tol, restart):
    """Solution, iterations (0: LU).  Z is overwritten by LU.  BLAS threads: engine.threads."""
    if solver == 'lu':
        import engine
        return engine.solve(Z, V), 0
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


# ---- One run

def run(a, pm=None):
    """One benchmark run from the parsed arguments a: dict of keys and the far field rows."""
    import engine
    import mie
    import model
    import peakmom
    pm = pm or peakmom
    eps = complex(a.eps)
    ka0 = 2*np.pi*a.freq*a.radius/C0 if a.freq else a.ka
    root = np.sqrt(eps)
    k, eta = ka0*root/a.radius, model.ETA0/root
    prob = Problem(a.level, a.p, a.radius, getattr(a, 'flat', 0))
    ops = FORMS[a.form]
    cl = eta*(1.0 if a.form == 'L' else a.alpha)
    ck = 0.0 if a.form == 'L' else eta*(1 - a.alpha) if a.form == 'L|nK' else 1.0
    threads = engine.threads(a.threads)

    t0 = time.perf_counter()
    Z, (t_pair, t_asm) = fill(prob, complex(k), ops, complex(cl), complex(ck), a.order, a.threads)
    t_fill = time.perf_counter() - t0
    if getattr(a, 'truth', -1) >= 0:                    # entry error against order a.truth (0: frozen); not timed
        Zt = fill(prob, complex(k), ops, complex(cl), complex(ck), a.truth, max(a.threads, 4))[0]
        entry = max_ratio(Z, Zt)
        del Zt

    d, e = model.frame(*a.dir, a.pol)
    R = np.stack([e, np.cross(d, e), d])                             # rows x', y', z' of the Mie frame
    rhat, uhat = mie.cuts(R)
    t0 = time.perf_counter()
    P = np.stack([pm.pw_moments(v, k, np.vstack([d, -rhat]), p=a.p, order=a.order) for v in prob.V])
    VE = np.einsum('c,tajc,tj->ta', e, prob.fk, P[:, 0])
    nxh = np.cross(prob.n, np.cross(d, e))/eta
    VH = np.einsum('tc,tajc,tj->ta', nxh, prob.fk, P[:, 0])
    rhs = prob.scatter(VE if a.form == 'L' else VH if a.form == 'nK' else a.alpha*VE + (1 - a.alpha)*eta*VH)
    Nf = prob.scatter(np.einsum('tajc,tdj->tadc', prob.fk, P[:, 1:]))           # (N, ndir, 3)
    t_exc = time.perf_counter() - t0

    t0 = time.perf_counter()
    I, its = solve(Z, rhs, a.solver, a.tol, a.restart)
    t_solve = time.perf_counter() - t0
    del Z
    a.solution = prob, I                                             # for the report

    F = 1j*k*eta/(4*np.pi)*np.einsum('dc,ndc,n->d', uhat, Nf, I)
    Fm = np.concatenate(mie.far_field(ka0*root, mie.TH, a.radius))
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
                entry_err=entry if getattr(a, 'truth', -1) >= 0 else '',
                excitation_s=t_exc, solve_s=t_solve, us_per_pair=1e6*t_pair/len(prob.V)**2,
                rcs_rms_db=np.sqrt(np.mean(db**2)), far_l2=np.linalg.norm(F - Fm)/np.linalg.norm(Fm),
                current_l2=cur)
    return keys, np.column_stack([np.repeat([0, 1], mie.TH.size), np.tile(np.degrees(mie.TH), 2),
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
    import mie
    import peakmom as pm
    gate = mie.Gate()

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

    import engine
    if engine.threads(2) == 2:
        pr, k = Problem(1, 2), complex(2.0)
        Z1 = fill(pr, k, 9, 1 + 0j, 0.5 + 0j, threads=1)[0]
        Z2 = fill(pr, k, 9, 1 + 0j, 0.5 + 0j, threads=2)[0]
        gate('fill bits, 1 vs 2 threads (0: equal)', float(not np.array_equal(Z1, Z2)), 0)

    k0, r0 = run(args(level=2))
    k1 = run(args(level=2, dir=(90.0, 30.0), pol=45.0))[0]
    gate('rotated wave vs z wave, far L2 ratio - 1', abs(k1['far_l2']/k0['far_l2'] - 1), 0.1)
    gate('level 2 CFIE far L2 vs Mie, ka 1', k0['far_l2'], 3e-2)
    for fm in ('L', 'nK'):
        gate(f'level 2 {fm} far L2 vs Mie, ka 1', run(args(level=2, form=fm))[0]['far_l2'], 3e-2)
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
    return gate.ok


def document(R, runs, solution):
    """Report of the runs [(keys, rows)]; mesh and current of the last one, solution = (Problem, unknowns)."""
    import engine
    import report
    import view
    from geometry import icosphere
    k, _ = runs[-1]
    name = lambda q: f"L{q['level']} p{q['p']} {q['form']}"
    for lab, v in (('RMS error of the RCS', f"{k['rcs_rms_db']:.3f} dB"), ('far error', f"{k['far_l2']:.1e}"),
                   ('current error', f"{k['current_l2']:.1e}"), ('unknowns', k['unknowns'])):
        R.key(lab, v)
    R.section('Geometry and mesh')
    P, T = icosphere(k['level'])
    prob, I = solution
    w, u = view.split(len(prob.V))
    R.surface((prob.points(w).reshape(-1, 3, 3), prob.points(u).reshape(-1, 3), prob.current(I, u).reshape(-1, 3)), None,
              f'Mesh and electric current of the last run ({name(k)})',
              [(engine.flat(k['radius']*P, T), f"PEC, level {k['level']}")], elev=-20)          # default wave: from below
    R.values({'triangles': k['triangles'], 'radius': f"{k['radius']:g} m", '$k_0 a$': f"{k['ka']:.4g}",
              'medium $\\varepsilon_r$': report.num(k['eps_r']), 'wave direction, polarisation [deg]':
              f"{k['dir_deg']}, {k['pol_deg']:g}"}, 'Problem')
    R.section('Results')
    R.table(('run', 'N', 'RCS RMS [dB]', 'far L2', 'current L2'),
            [(name(q), q['unknowns'], f"{q['rcs_rms_db']:.4f}", f"{q['far_l2']:.2e}", f"{q['current_l2']:.2e}")
             for q, _ in runs], "Errors against the Mie series; L: EFIE, nK: MFIE, L|nK: CFIE")
    fig = R.canvas(7, 5)
    axs = fig.subplots(2, 2, sharex=True, sharey='row')
    for j, plane in enumerate('EH'):
        for i, (q, r) in enumerate(runs):
            s = r[:, 0] == j
            F, Fm = (np.abs(r[s, c] + 1j*r[s, c + 1])**2 for c in (2, 4))
            if i == 0:
                axs[0, j].plot(r[s, 1], 10*np.log10(4*np.pi*Fm), 'k-', lw=1, label='Mie')
            axs[0, j].plot(r[s, 1], 10*np.log10(4*np.pi*F), color=f'C{i % 8}', ls=('--', ':')[i//8 % 2], label=name(q))
            axs[1, j].plot(r[s, 1], 10*np.log10(F/Fm), color=f'C{i % 8}', ls=('-', ':')[i//8 % 2])
        axs[0, j].set_title(f'{plane}-plane')
        axs[1, j].set_xlabel(r'$\theta$ [deg]')
        for a in axs[:, j]:
            a.grid(alpha=0.3)
    axs[0, 0].set_ylabel('bistatic RCS [dBsm]')
    axs[1, 0].set_ylabel('MoM / Mie [dB]')
    axs[0, 1].legend(fontsize=7, loc='upper left', bbox_to_anchor=(1, 1))      # beside the curves
    R.figure(fig, 'Bistatic RCS and its difference from the Mie series')
    lu = k['solver'] == 'lu'
    R.runtime([(name(q) + ('' if lu else f", {q['iterations']} iterations"), q['unknowns'],
                {'fill': q['fill_s'], 'rhs': q['excitation_s'], 'solve' if lu else 'gmres': q['solve_s']}) for q, _ in runs])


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
    ap.add_argument('--order', type=int, default=0,
                    help='0: frozen orders; > 0: that order on every route; -1: fast preset')
    ap.add_argument('--truth', type=int, default=-1, help='>= 0: also report the entry error against that order')
    ap.add_argument('--solver', choices=('lu', 'gmres'), default='lu')
    ap.add_argument('--tol', type=float, default=1e-6, help='GMRES relative residual')
    ap.add_argument('--restart', type=int, default=100, help='GMRES restart')
    ap.add_argument('--threads', type=int, default=1, help='fill (OpenMP) and BLAS threads')
    ap.add_argument('--lib', help='peakmom library to test (else PEAKMOM_DLL, else lib/)')
    ap.add_argument('--out', help='result file; with lists: one file per run, suffix _L<level>_p<p>_<form>')
    ap.add_argument('--compare', nargs='+', metavar='FILE', help='compare result files and exit')
    ap.add_argument('--check', action='store_true', help='self check and exit')
    # report.option not used: its import loads the library before --lib
    ap.add_argument('--report', nargs='?', const='', metavar='PDF', help='write a PDF report (mom_core/report.py)')
    ap.add_argument('--phase', type=float, default=0, metavar='DEG', help='report: surface current at wt = DEG')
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
    runs = [(lv, p, fm) for lv in map(int, a.level.split(',')) for p in map(int, a.p.split(','))
            for fm in a.form.split(',')]
    import engine
    import report
    R = report.start(a.report, 'icosphere', 'PEC sphere against the Mie series', argv, a.threads, a.phase)
    done = []
    print(engine.thread_note(a.threads))
    print('| level | p | form | N | threads | fill s | us/pair | solve s | its | RMS dB | far L2 | current L2 | entry |')
    print('|---|---|---|---|---|---|---|---|---|---|---|---|---|')
    for lv, p, fm in runs:
        b = copy.copy(a)
        b.level, b.p, b.form = lv, p, fm
        keys, rows = run(b)
        done.append((keys, rows))
        print(f"| {lv} | {p} | {fm} | {keys['unknowns']} | {keys['threads']} | {keys['fill_s']:.2f} | "
              f"{keys['us_per_pair']:.2f} | {keys['solve_s']:.2f} | {keys['iterations']} | {keys['rcs_rms_db']:.4f} | "
              f"{keys['far_l2']:.2e} | {keys['current_l2']:.2e} | {_fmt(keys['entry_err'])} |", flush=True)
        if a.out:
            path = a.out if len(runs) == 1 else (
                f"{os.path.splitext(a.out)[0]}_L{lv}_p{p}_{fm.replace('|', '')}{os.path.splitext(a.out)[1]}")
            write_result(path, keys, rows)
    if R:
        document(R, done, b.solution)
        R.write()
    return 0


if __name__ == '__main__':
    sys.exit(main())
