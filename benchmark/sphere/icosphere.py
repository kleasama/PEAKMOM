"""Icosphere benchmark: PEC sphere by EFIE (L), MFIE (nK) or CFIE (L|nK), against the Mie series.

Model: one PEC face on flat triangles, Raviart-Thomas degree p (p = 1: RWG).  Time convention e^{-iwt}.
Handbook: section "Solve modes" (sec:bench).  Result file for other codes: write_result.
"""
import os
import platform
import subprocess
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, os.pardir, 'mom_core')]
import cli
import engine as en
import mie
import model as mo
from geometry import icosphere
from quad import tri_rule

C0 = 299792458.0
FORMS = {'L': 'EFIE', 'nK': 'MFIE', 'L|nK': 'CFIE'}
FORMAT = 1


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
        return en.solve(Z, V), 0
    from scipy.sparse.linalg import gmres
    it = [0]
    kw = dict(restart=restart, maxiter=max(1, 2000//restart), callback_type='pr_norm',
              callback=lambda r: it.__setitem__(0, it[0] + 1))
    with en.dense():
        try:
            x, info = gmres(Z, V, rtol=tol, **kw)
        except TypeError:                          # SciPy < 1.12 names it tol
            x, info = gmres(Z, V, tol=tol, atol=0, **kw)
    if info:
        raise np.linalg.LinAlgError(f'gmres no convergence after {it[0]} iterations')
    return x, it[0]


# ---- One run

def build(a, level, p, form):
    """Model of the PEC sphere (radius a.radius) in the medium a.eps."""
    P, T = icosphere(level)
    m = mo.Model((2*np.pi*a.freq/C0 if a.freq else a.ka/a.radius), [(complex(a.eps), 1)])
    m.add(en.flat(a.radius*P, T, p), mo.Face('PEC', 0, -1, FORMS[form], a.alpha))
    m.build()
    return m


def current_error(m, x, ka, R):
    """Relative L2 error of J on the facets against the Mie current at x/|x| (tangential part); R: Mie frame."""
    S, J, _ = m.currents(x, 0)
    y, f, _, n, W, _ = m._at(np.arange(S.nt), *tri_rule(6))
    J = np.einsum('ta,taqc->tqc', J.reshape(S.nt, S.nbf), f)
    r = np.linalg.norm(y, axis=2, keepdims=True)
    Jm = mie.surface_current(ka, (y/r).reshape(-1, 3) @ R.T, m.eta[0]).reshape(J.shape) @ R
    Jm -= n*np.sum(n*Jm, 2, keepdims=True)
    return np.sqrt(np.sum(W*np.sum(np.abs(J - Jm)**2, 2))/np.sum(W*np.sum(np.abs(Jm)**2, 2)))


def run(a, level, p, form):
    """One run with the options a: keys of the result file, rows of the far field, model and its currents x."""
    t = [time.perf_counter()]
    m = build(a, level, p, form)
    nt, ka = m.S.nt, m.k[0]*a.radius
    d, e = mo.frame(*a.dir, a.pol)
    t.append(time.perf_counter())
    Z = m.fill(a.order, a.threads)
    pairs, assembly = m.sec
    t.append(time.perf_counter())
    entry = ''
    if a.truth >= 0:                                     # entry error against order a.truth (0: frozen); not timed
        entry = max_ratio(Z, m.fill(a.truth, max(a.threads, 4)))
        dt = time.perf_counter() - t[-1]
        t = [s + dt for s in t]
    b = m.rhs([mo.PlaneWave(d, e)], a.order, a.threads)
    t.append(time.perf_counter())
    x, its = solve(Z, b, a.solver, a.tol, a.restart)
    del Z
    t.append(time.perf_counter())
    R = np.stack([e, np.cross(d, e), d])                 # rows x', y', z' of the Mie frame
    rhat, uhat = mie.cuts(R)
    F = np.einsum('dc,dc->d', uhat, m.far(x, rhat, 0, a.order, a.threads))
    Fm = np.concatenate(mie.far_field(ka, mie.TH, a.radius))
    db = 20*np.log10(np.abs(F)/np.abs(Fm))
    cur = current_error(m, x, ka, R)
    t.append(time.perf_counter())
    s = cli.times(t)
    keys = dict(format=FORMAT, code='PEAKMOM', version='.'.join(map(str, en.pm.version())),
                library=os.path.basename(en.pm.dll_path), time='exp(-iwt)',
                cpu=platform.processor() or platform.machine(), level=level, triangles=nt, radius=a.radius, p=p,
                unknowns=m.N, form=form, alpha=a.alpha if form == 'L|nK' else '', ka=m.k0*a.radius,
                eps_r=complex(a.eps), k=complex(m.k[0]), dir_deg=tuple(a.dir), pol_deg=a.pol, order=a.order,
                solver=a.solver, tol=a.tol if a.solver == 'gmres' else '', iterations=its,
                threads=en.threads(a.threads), fill_s=s['fill'], pairs_s=pairs, assembly_s=assembly, entry_err=entry,
                excitation_s=s['rhs'], solve_s=s['solve'], us_per_pair=1e6*pairs/nt**2,
                rcs_rms_db=np.sqrt(np.mean(db**2)), far_l2=np.linalg.norm(F - Fm)/np.linalg.norm(Fm), current_l2=cur)
    rows = np.column_stack([np.repeat([0, 1], mie.TH.size), np.tile(np.degrees(mie.TH), 2), F.real, F.imag, Fm.real,
                            Fm.imag])
    return dict(keys=keys, rows=rows, model=m, x=x, times=s, level=level, p=p, form=form, N=m.N, far=keys['far_l2'],
                rcs_db=keys['rcs_rms_db'], current=cur, iterations=its, entry=entry if a.truth >= 0 else None)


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
    """Text file: keys {name: value} as `# name = value`; rows (n, 6): plane, theta (deg), Re and Im of F, of F Mie."""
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
    print('| file | code | unknowns | fill s | solve s | RMS dB vs Mie | RMS dB vs first |\n'
          '|---|---|---|---|---|---|---|')
    for p, (k, r) in zip(paths, res):
        F, Fm = r[:, 2] + 1j*r[:, 3], r[:, 4] + 1j*r[:, 5]
        rms = lambda A, B: np.sqrt(np.mean((20*np.log10(np.abs(A)/np.abs(B)))**2))
        print(f"| {os.path.basename(p)} | {k.get('code')} | {k.get('unknowns')} | {k.get('fill_s')} | "
              f"{k.get('solve_s')} | {rms(F, Fm):.4f} | {rms(F, F0):.4f} |")


def document(R, runs):
    """Report of the runs; mesh and current of the last one."""
    r = runs[-1]
    k = r['keys']
    name = lambda q: f"L{q['level']} p{q['p']} {q['form']}"
    for lab, v in (('RMS error of the RCS', f"{r['rcs_db']:.3f} dB"), ('far error', f"{r['far']:.1e}"),
                   ('current error', f"{r['current']:.1e}"), ('unknowns', r['N'])):
        R.key(lab, v)
    R.section('Geometry and mesh')
    R.surface(r['model'], r['x'], f'Mesh and electric current of the last run ({name(r)})', elev=-20)  # default wave
    R.values({'radius': f"{k['radius']:g} m", '$k_0 a$': f"{k['ka']:.4g}", 'wave direction, polarisation [deg]':
              f"{k['dir_deg']}, {k['pol_deg']:g}"}, 'Problem')
    R.model(r['model'])
    R.section('Results')
    R.table(('run', 'N', 'RCS RMS [dB]', 'far L2', 'current L2'),
            [(name(q), q['N'], f"{q['rcs_db']:.4f}", f"{q['far']:.2e}", f"{q['current']:.2e}") for q in runs],
            "Errors against the Mie series; L: EFIE, nK: MFIE, L|nK: CFIE")
    fig = R.canvas(7, 5)
    axs = fig.subplots(2, 2, sharex=True, sharey='row')
    for j, plane in enumerate('EH'):
        for i, q in enumerate(runs):
            v = q['rows'][q['rows'][:, 0] == j]
            F, Fm = (np.abs(v[:, c] + 1j*v[:, c + 1])**2 for c in (2, 4))
            if i == 0:
                axs[0, j].plot(v[:, 1], 10*np.log10(4*np.pi*Fm), 'k-', lw=1, label='Mie')
            axs[0, j].plot(v[:, 1], 10*np.log10(4*np.pi*F), color=f'C{i % 8}', ls=('--', ':')[i//8 % 2], label=name(q))
            axs[1, j].plot(v[:, 1], 10*np.log10(F/Fm), color=f'C{i % 8}', ls=('-', ':')[i//8 % 2])
        axs[0, j].set_title(f'{plane}-plane')
        axs[1, j].set_xlabel(r'$\theta$ [deg]')
        for a in axs[:, j]:
            a.grid(alpha=0.3)
    axs[0, 0].set_ylabel('bistatic RCS [dBsm]')
    axs[1, 0].set_ylabel('MoM / Mie [dB]')
    axs[0, 1].legend(fontsize=7, loc='upper left', bbox_to_anchor=(1, 1))      # beside the curves
    R.figure(fig, 'Bistatic RCS and its difference from the Mie series')
    lu = k['solver'] == 'lu'
    R.runtime([(name(q) + ('' if lu else f", {q['iterations']} iterations"), q['N'],
                {s if lu or s != 'solve' else 'gmres': v for s, v in q['times'].items()}) for q in runs])


def parser():
    ap = cli.parser(__doc__, 'icosphere')
    ap.set_defaults(threads=1)                           # us per pair of one core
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
    ap.add_argument('--truth', type=int, default=-1, help='>= 0: also report the entry error against that order')
    ap.add_argument('--solver', choices=('lu', 'gmres'), default='lu')
    ap.add_argument('--tol', type=float, default=1e-6, help='GMRES relative residual')
    ap.add_argument('--restart', type=int, default=100, help='GMRES restart')
    ap.add_argument('--lib', help='peakmom library to test (else PEAKMOM_DLL, else lib/)')
    ap.add_argument('--out', help='result file; with lists: one file per run, suffix _L<level>_p<p>_<form>')
    ap.add_argument('--compare', nargs='+', metavar='FILE', help='compare result files and exit')
    return ap


def main(argv=None):
    a = parser().parse_args(argv)
    if a.lib and os.path.abspath(a.lib) != os.environ.get('PEAKMOM_DLL'):        # the library loads at the import
        return subprocess.call([sys.executable, os.path.abspath(__file__), *(sys.argv[1:] if argv is None else argv)],
                               env={**os.environ, 'PEAKMOM_DLL': os.path.abspath(a.lib)})
    if a.compare:
        compare(a.compare)
        return 0
    R = cli.start(a, argv, 'icosphere', 'PEC sphere against the Mie series')
    cases = [(lv, p, fm) for lv in map(int, a.level.split(',')) for p in map(int, a.p.split(','))
             for fm in a.form.split(',')]
    ka = 2*np.pi*a.freq/C0*a.radius if a.freq else a.ka
    print(f'k0 a {ka:g}, PEC, eps {a.eps}; errors against the Mie series; baseline: handbook tab:benchbase')
    cli.header(('level', 'p', 'form', 'N', 'threads', 'fill s', 'us/pair', 'solve s', 'its', 'RMS dB', 'far L2',
                'current L2', 'entry'))
    runs = []
    for lv, p, fm in cases:
        r = run(a, lv, p, fm)
        k = r['keys']
        if runs:
            del runs[-1]['model']                        # only the last model is read (report)
        runs.append(r)
        cli.row((lv, p, fm, r['N'], k['threads'], f"{k['fill_s']:.2f}", f"{k['us_per_pair']:.2f}",
                 f"{k['solve_s']:.2f}", r['iterations'], f"{r['rcs_db']:.4f}", f"{r['far']:.2e}",
                 f"{r['current']:.2e}", _fmt(k['entry_err'])))
        if a.out:
            base, ext = os.path.splitext(a.out)
            write_result(a.out if len(cases) == 1 else f"{base}_L{lv}_p{p}_{fm.replace('|', '')}{ext}", k, r['rows'])
    if R:
        document(R, runs)
        R.write()
    return cli.finish(a, 'icosphere', argv, runs, ('level', 'p', 'form', 'N', 'far', 'rcs_db', 'current', 'iterations',
                                                   'entry', 'times'))


if __name__ == '__main__':
    sys.exit(main())
