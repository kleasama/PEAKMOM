"""3-element Yagi-Uda antenna from STL: reflector, driven element, director as PEC strips (sheets, EFIE), a delta
gap (Feed) on the driven element and one on the reflector (port 2: lumped load or 2-port network).  Optional
lossless radome: a box shell, wall 0.05 (PEN, PMCHWT).  STL -> gmsh -> mesh_core -> mom_core -> C engine.
Lengths in wavelengths (k = 2 pi); e^{-iwt}.

    python3 yagi/yagi.py                           n 160, p 1: Z_in, S11, gain, F/B, checks, times
    python3 yagi/yagi.py --load 0-20j --radome 2   reflector load (ohm), radome eps
    python3 yagi/yagi.py --png yagi.png            mesh and gain cuts (needs matplotlib)
    python3 yagi/yagi.py --report                  PDF report (mom_core/report.py)

Checks: P_rad/P_in = 1 (lossless), Y21 = Y12 (reciprocity), and without radome the thin-wire reference
(wire.py, radius w/4): mutual Z21, input resistance, endfire gain, F/B.
"""
import functools
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE] + [os.path.join(HERE, os.pardir, d) for d in ('mom_core', 'mesh_core')]
import cli
import engine as en
import model as mo
import wire as wi

K = 2*np.pi
LENGTH = (0.49, 0.47, 0.44)        # reflector, driven, director
POS = (-0.2, 0.0, 0.2)             # x of the element axes (endfire +x)
WIDTH = 0.01                       # strip width (equivalent wire radius WIDTH/4)
MARGIN, SHELL = 0.1, 0.05          # radome: inner box margin around the elements, wall thickness
NEAR = 61                          # points per axis of the near maps of a report


def rect(x0, x1, z0, z1):
    """Rectangle in the plane y = 0 as two triangles (normal +y)."""
    a, b, c, d = (np.array(v, float) for v in ((x0, 0, z0), (x1, 0, z0), (x1, 0, z1), (x0, 0, z1)))
    return np.array([[a, c, b], [a, d, c]])


def box(lo, hi):
    """Closed box [lo, hi] as 12 triangles, normals outward."""
    lo, hi = np.asarray(lo, float), np.asarray(hi, float)
    v = np.array([[(hi if (i >> j) & 1 else lo)[j] for j in range(3)] for i in range(8)])
    quads = ((0, 2, 3, 1), (4, 5, 7, 6), (0, 1, 5, 4), (2, 6, 7, 3), (0, 4, 6, 2), (1, 3, 7, 5))
    return np.array([v[[q[0], q[1], q[2]]] for q in quads] + [v[[q[0], q[2], q[3]]] for q in quads])


def solids(radome=None):
    """STL solids {name: (nt, 3, 3)}: elements split at z = 0 where a port sits; radome shell (outer, inner box)."""
    s = {}
    for name, L, x in zip(('refl', 'drive', 'dir'), LENGTH, POS):
        x0, x1 = x - WIDTH/2, x + WIDTH/2
        if name == 'dir':
            s[name] = rect(x0, x1, -L/2, L/2)
        else:
            s[name + '_lo'], s[name + '_hi'] = rect(x0, x1, -L/2, 0), rect(x0, x1, 0, L/2)
    if radome:
        for name, m in (('outer', MARGIN + SHELL), ('inner', MARGIN)):
            s[name] = box((POS[0] - m, -m, -max(LENGTH)/2 - m), (POS[-1] + m, m, max(LENGTH)/2 + m))
    return s


def case(n=160, p=1, radome=None, nr=10, k=K):
    """mesh_core case: PEC strips at h = 1/n (region 2 inside the radome), radome walls (region 1) at nr
    elements per wavelength in the wall; ports drive and refl (Feeds)."""
    import mesh as me
    inner = 2 if radome else 0
    faces = {nm: dict(type='PEC', plus=inner, minus=inner, h=1/n) for nm in solids()}
    regions = [dict(name='air', eps=1)]
    if radome:
        h = 1/(nr*abs(complex(radome))**0.5)                                 # nr per wavelength in the wall
        faces.update(outer=dict(type='PEN', plus=0, minus=1, h=h), inner=dict(type='PEN', plus=1, minus=2, h=h))
        regions += [dict(name='wall', eps=repr(complex(radome))), dict(name='in', eps=1)]
    ports = [dict(name=e, faces=[e + '_lo', e + '_hi'], nu=[0, 0, 1]) for e in ('drive', 'refl')]
    return me.solids(solids(radome), dict(k0=k, p=p, n=n, regions=regions, faces=faces, ports=ports))


def cut(theta, phi):
    th, ph = np.radians(theta), np.radians(phi)
    return np.stack([np.sin(th)*np.cos(ph), np.sin(th)*np.sin(ph), np.cos(th)*np.ones_like(ph)], -1)


def loaded(Y, load=None):
    """Reflector under its load [ohm] (None: shorted), 1 V at the driven port: reflector gap voltage v2, Z_in
    (Eq. yagiload) from the port admittance Y."""
    zl = complex(load) if load else 0
    v2 = -zl*Y[1, 0]/(1 + zl*Y[1, 1])
    return v2, 1/(Y[0, 0] + v2*Y[0, 1])


def run(n=160, p=1, load=None, radome=None, order=0, threads=0, ref=True, nr=10, k=K, gain=True):
    """Results dict: Y (2 x 2), Z_in, S11, gains, F/B, checks, times, solution x; wire reference if no radome.
    k: wavenumber (geometry fixed; k = 2 pi: design frequency).  gain False: port data only, no far field."""
    en.threads(threads)
    t = [time.perf_counter()]
    c = case(n, p, radome, nr, k)
    m, (fd, fr) = c.model()
    t.append(time.perf_counter())
    Z = m.fill(order, threads)
    t.append(time.perf_counter())
    (b1, c1), (b2, c2) = m.port(fd, order, threads), m.port(fr, order, threads)
    t.append(time.perf_counter())
    X = en.solve(Z, np.column_stack([b1, b2]))         # LU in place: peak Z
    t.append(time.perf_counter())
    C = np.stack([c1, c2])
    Y = C @ X                                          # Y[q, p]: I_q for 1 V at port p
    v2, zin = loaded(Y, load)
    x = X[:, 0] + v2*X[:, 1]
    r = dict(n=n, p=p, N=m.N, triangles=len(c.T), load=load, radome=radome, Y=Y, zin=zin,
             s11=20*np.log10(abs((zin - 50)/(zin + 50))), recip=abs(Y[0, 1] - Y[1, 0])/abs(Y[0, 1]),
             z21=np.linalg.inv(Y)[1, 0], case=c, model=m, x=x)
    if gain:
        pin = 0.5*np.real(1/zin)
        rhat, w = mo.directions(24)
        U = lambda d: (np.abs(m.far(x, d, 0, order, threads))**2).sum(1)/(2*mo.ETA0)
        prad = w @ U(rhat) + 0.5*abs(Y[1, 0] + v2*Y[1, 1])**2*complex(load or 0).real
        phi = np.linspace(-180, 180, 361)
        g = dict(H=4*np.pi*U(cut(90, phi))/pin, E=4*np.pi*U(cut(90 - phi, 0))/pin)      # angle from +x (endfire)
        r.update(phi=phi, gain=g, g_end=10*np.log10(g['H'][180]), fb=10*np.log10(g['H'][180]/g['H'][0]),
                 power=prad/pin)
    t.append(time.perf_counter())
    r['times'] = cli.times(t)
    if ref and not radome:
        r['wire'] = reference(load, k=k)
    return r


@functools.lru_cache
def reference(load=None, nseg=50, k=K):
    """Thin-wire values of run (kept: do not change them): z21, Z_in, endfire gain (dBi), F/B (dB); wires W, node
    currents I, P_in."""
    W = wi.Wires(LENGTH, POS, WIDTH/4, nseg)
    Y, X = W.solve([1, 0], k=k)                        # ports: driven, reflector
    v2, zin = loaded(Y, load)
    I, pin = X[:, 0] + v2*X[:, 1], 0.5*np.real(1/zin)
    g = W.gain(I, [[1, 0, 0], [-1, 0, 0]], pin, k)
    return dict(z21=np.linalg.inv(Y)[1, 0], zin=zin, g_end=10*np.log10(g[0]), fb=10*np.log10(g[0]/g[1]),
                wires=W, I=I, pin=pin)


def checks(r):
    """Rows (name, value, limit) of --check for run r; the wire rows without radome."""
    rows = [('P_rad/P_in - 1', abs(r['power'] - 1), 1e-3 if r['radome'] else 1e-9),
            ('|Y21 - Y12|/|Y12|', r['recip'], 1e-10)]
    if 'wire' in r:
        w = r['wire']
        rows += [('Z21 vs wire', abs(r['z21']/w['z21'] - 1), 3e-2),
                 ('R_in vs wire', abs(r['zin'].real/w['zin'].real - 1), 5e-2),
                 ('gain vs wire [dB]', abs(r['g_end'] - w['g_end']), 0.2),
                 ('F/B vs wire [dB]', abs(r['fb'] - w['fb']), 1.0)]
    return rows


def document(R, res, crit):
    """Report of the runs res; figures of the last one."""
    import plots
    r = res[-1]
    for k, v in (('Z_in [ohm]', f"{r['zin']:.1f}"), ('gain', f"{r['g_end']:.2f} dBi"), ('F/B', f"{r['fb']:.1f} dB"),
                 ('unknowns', r['N'])):
        R.key(k, v)
    R.section('Geometry and mesh')
    R.figure(plots.fig_mesh(r, r if r['radome'] else None), 'Mesh of the last run; lengths in wavelengths')
    R.model(r['model'])
    R.section('Results')
    head = ['n', 'N', 'Z_in [ohm]', 'S11 [dB]', 'gain [dBi]', 'F/B [dB]', 'P_rad/P_in']
    rows = [(f"{q['n']:g}", q['N'], f"{q['zin']:.2f}", f"{q['s11']:.2f}", f"{q['g_end']:.2f}", f"{q['fb']:.2f}",
             f"{q['power']:.6f}") for q in res]
    if 'wire' in r:
        w = r['wire']
        rows.append(('wire', '-', f"{w['zin']:.2f}", '-', f"{w['g_end']:.2f}", f"{w['fb']:.2f}", '-'))
    R.table(head, rows, f"Antenna data; reflector load {r['load'] or 'none (shorted)'}, radome "
            + (f"eps {r['radome']:g}" if r['radome'] else 'none') + ', time convention $e^{-i\\omega t}$')
    R.table(('check', 'value', 'limit', 'result'), [(n, f'{v:.1e}', f'{lim:g}', 'pass' if v <= lim else 'FAIL')
                                                    for n, v, lim in crit], 'Checks of the last run')
    R.figure(plots.fig_pattern(r, width=8), 'Gain cuts', 0.9)
    R.figure(plots.fig_surface(r, R.phase), f'Surface current of the last run, $\\omega t = {R.phase:g}^\\circ$; '
             'z to the right, x up, strip width times 8 (arrows: true direction)', 0.85)
    R.figure(plots.fig_current(r, 9), 'Current along each element')
    R.figure(plots.fig_near(((r, 'last run'),), NEAR, 11), 'Near electric field; dB of the maximum in the plane')
    R.runtime([(f"n {q['n']:g}", q['N'], q['times']) for q in res])


def main(argv=None):
    ap = cli.parser(__doc__, 'yagi', 'write mesh and gain cuts to this file')
    ap.add_argument('--n', default='160', help='elements per wavelength, comma list (default 160)')
    ap.add_argument('--p', type=int, default=1, help='basis degree (default 1)')
    ap.add_argument('--load', help='reflector load [ohm], e.g. 0-20j (default: shorted)')
    ap.add_argument('--radome', type=float, help='radome wall eps_r (box shell, wall 0.05, margin 0.1)')
    ap.add_argument('--check', action='store_true', help='exit 1 if a check fails')
    a = ap.parse_args(argv)
    R = cli.start(a, argv, 'yagi', 'Yagi-Uda antenna from STL')
    cli.header(('n', 'N', 'Z_in [ohm]', 'S11 [dB]', 'gain [dBi]', 'F/B [dB]', 'P_rad/P_in', 'recip.', 'mesh s',
                'fill s', 'solve s', 'post s'))
    res = []
    for n in cli.numbers(a.n):
        r = run(n, a.p, a.load, a.radome, a.order, a.threads)
        res.append(r)
        cli.row((f'{n:g}', r['N'], f"{r['zin'].real:.2f}{r['zin'].imag:+.2f}j", f"{r['s11']:.2f}",
                 f"{r['g_end']:.2f}", f"{r['fb']:.2f}", f"{r['power']:.6f}", f"{r['recip']:.1e}",
                 *(f"{r['times'][s]:.2f}" for s in ('mesh', 'fill', 'solve', 'post'))))
    r = res[-1]
    if 'wire' in r:
        w = r['wire']
        print(f"\nwire (a = w/4): Z21 {w['z21']:.2f}, Z_in {w['zin']:.2f}, gain {w['g_end']:.2f} dBi, "
              f"F/B {w['fb']:.2f} dB")
    rows = checks(r)
    print()
    cli.header(('check', 'value', 'limit'))
    for name, v, lim in rows:
        cli.row((name, f'{v:.2e}', f'{lim:g}'))
    if a.png:
        import plots
        plots.fig_overview(res).savefig(a.png, dpi=120)
    if R:
        document(R, res, rows)
        R.write()
    names, limits = [k for k, *_ in rows], {k: lim for k, _, lim in rows}
    return cli.finish(a, 'yagi', argv, [dict(q, **{k: v for k, v, _ in checks(q)}) for q in res],
                      ('n', 'p', 'N', 'triangles', 'load', 'radome', 's11', 'g_end', 'fb', 'power', 'recip', 'times',
                       'zin', *names), limits if a.check else {})


if __name__ == '__main__':
    sys.exit(main())
