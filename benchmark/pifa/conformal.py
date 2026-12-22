"""Conformal PIFA on a cylinder (geometry of benchmark/curved/pifa.py): PEC sheet, EFIE, 1 V delta-gap feed.
C engine (mom_core) fill and far field, NumPy solve, Matplotlib plots.  Flat and curved triangles.
Lengths in wavelengths (k = 2 pi); e^{-iwt}.

    python3 pifa/conformal.py                        flat and curved, size 0.06, p 1
    python3 pifa/conformal.py --p 1,2 --png pifa.png also mesh and gain cuts (needs matplotlib)
    python3 pifa/conformal.py --mesher gmsh          gmsh mesh by mesh_core, h = size, graded to the edges (needs gmsh)
    python3 pifa/conformal.py --report               PDF report (mom_core/report.py)
"""
import argparse
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, os.pardir, d) for d in ('mom_core', 'curved', 'mesh_core')]
import engine as en                # noqa: E402
import model as mo                 # noqa: E402
import pifa as geo                 # noqa: E402
import report as rp                # noqa: E402
import view                        # noqa: E402

K = 2*np.pi


def build(size, p=1, curved=True):
    """Engine surface, masks (nt,) of vertical (wall, strip) and raised triangles, mask (np,) of the feed line."""
    tri, feed = geo.sheets(size)
    P, T, mid, on = geo.weld(tri, feed)
    S = en.curved(P, T, p, mid=mid) if curved else en.flat(P, T, p)
    return S, np.ptp(tri[:, :, 2], axis=1) > 0, tri[:, :, 2].max(1) > 0, np.isin(np.arange(len(P)), list(on))


def gmsh_case(size, p=1, curved=True, stl=0.1, edge=None):
    """Case by mesh_core: STL solids ground, plate, wall, strip (sheets at stl wavelengths); ground and plate
    snapped to their cylinders; port between ground and strip (a Feed); h = size, size/2 on the raised faces, edge at
    their edges (rim, bends, feed line; default size/12, 0: no grading)."""
    import mesh as me
    edge = size/12 if edge is None else edge or None
    tri, _ = geo.sheets(stl)
    a0 = -geo.GROUND[0]/2 + geo.WALL
    flat = np.ptp(tri[:, :, 2], axis=1) == 0
    part = dict(ground=flat & (tri[:, 0, 2] == 0), plate=flat & (tri[:, 0, 2] > 0),
                wall=~flat & np.isclose(tri[:, 0, 0], a0), strip=~flat & np.isclose(tri[:, 0, 0], a0 + geo.FEED[0]))
    cyl = lambda r: dict(cylinder=[0, 0, -geo.RC, 0, 1, 0, r])
    faces = {k: dict(type='PEC', plus=0, minus=0, **({} if k == 'ground' else dict(h=size/2, edge=edge)),
                     snap=cyl(geo.RC) if k == 'ground' else cyl(geo.RC + geo.HEIGHT) if k == 'plate' else None)
             for k in part}
    return me.solids({k: geo.to_space(tri[s]) for k, s in part.items()},
                     dict(k0=K, p=p, curved=curved, n=1/size, regions=[dict(name='air', eps=1)], faces=faces,
                          ports=[dict(name='feed', faces=['ground', 'strip'])]))


def cut(phi, n=181):
    """Directions in the plane phi, theta from -180 to 180 deg."""
    th = np.radians(np.linspace(-180, 180, n))
    return np.degrees(th), np.stack([np.sin(th)*np.cos(phi), np.sin(th)*np.sin(phi), np.cos(th)], 1)


def run(size=0.06, p=1, curved=True, order=0, threads=0, mesher='grid', edge=None):
    """Input impedance (ohm), power check, gain cuts (dBi) and times; mesher 'grid' or 'gmsh' (edge: gmsh_case)."""
    en.threads(threads)                                  # engine and solve
    t0 = time.time()
    if mesher == 'gmsh':
        c = gmsh_case(size, p, curved, edge=edge)
        m, (fd,) = c.model()
        S, up = m.parts[0][0], c.label != [F['name'] for F in c.faces].index('ground')
    else:
        S, strip, up, on = build(size, p, curved)
        m = mo.Model(K, [(1, 1)])
        m.add(S, mo.Face('PEC', 0, 0))
        fd = mo.Feed(on, ~strip, strip)                      # current from the ground into the strip
    t1 = time.time()
    Z = m.fill(order, threads)
    t2 = time.time()
    x = en.solve(Z, m.rhs([fd]))                         # LU in place
    t3 = time.time()
    zin = fd.V/m.current(x, fd)
    pin = 0.5*np.real(1/zin)
    rhat, w = mo.directions(16)
    prad = w @ (np.abs(m.far(x, rhat, 0, order, threads))**2).sum(1)/(2*mo.ETA0)
    gain = {}
    for name, phi in (('xz', 0.0), ('yz', np.pi/2)):
        th, d = cut(phi)
        U = (np.abs(m.far(x, d, 0, order, threads))**2).sum(1)/(2*mo.ETA0)
        gain[name] = 10*np.log10(np.maximum(4*np.pi*U/pin, 1e-30))
    return dict(size=size, p=p, curved=curved, mesher=mesher, triangles=S.nt, N=S.N, junction_rows=len(S.extra[0]),
                zin=zin, power_ratio=float(prad/pin), theta=th, gain=gain, surface=S, raised=up, model=m, x=x,
                mesh_s=t1 - t0, fill_s=t2 - t1, solve_s=t3 - t2, total_s=time.time() - t0)


def parts(r):
    """Coloured parts of run r for mom_core/view.py."""
    return [(r['surface'], 'ground', ~r['raised']), (r['surface'], 'plate, wall, strip', r['raised'])]


def plot(fig, res, mesh=True):
    """Mesh of the last run (mesh False: left out), gain cuts and, for several runs, gain change against the
    last run."""
    r = res[-1]
    nc = 1 + mesh + (len(res) > 1)
    if mesh:
        ax = fig.add_subplot(1, nc, 1, projection='3d')
        view.draw(ax, parts(r))
        ax.set_title(f"mesh, size {r['size']:g} wavelength")
        ax.view_init(elev=40, azim=-70)
    g = fig.add_subplot(1, nc, 1 + mesh)
    d = fig.add_subplot(1, nc, nc) if len(res) > 1 else None
    for i, q in enumerate(res):
        lab = f"{'curved' if q['curved'] else 'flat'} p{q['p']}: Zin {q['zin'].real:.2f}{q['zin'].imag:+.2f}j"
        for name, ls in (('xz', '-'), ('yz', '--')):
            g.plot(q['theta'], q['gain'][name], ls, color=f'C{i}', label=lab if ls == '-' else None)
            if q is not r:
                d.semilogy(q['theta'], np.abs(q['gain'][name] - r['gain'][name]) + 1e-6, ls, color=f'C{i}')
    g.set(xlabel='theta [deg]', ylabel='gain [dBi]', title='gain: cut xz (solid), yz (dashed)', ylim=(-30, None))
    g.grid(alpha=0.3)
    g.legend(fontsize=8)
    if d:
        d.set(xlabel='theta [deg]', ylabel='|gain change| [dB]', title='against the last run')
        d.grid(alpha=0.3)


def document(R, res):
    """Report of the runs res; mesh and current of the last one."""
    r = res[-1]
    name = lambda q: f"{'curved' if q['curved'] else 'flat'} p{q['p']}"
    for k, v in (('Z_in [ohm]', f"{r['zin']:.2f}"), ('max gain', f"{max(g.max() for g in r['gain'].values()):.2f} dBi"),
                 ('P_rad/P_in', f"{r['power_ratio']:.6f}"), ('unknowns', r['N'])):
        R.key(k, v)
    R.section('Geometry and mesh')
    R.surface(r['model'], r['x'],
              f"Mesh (size {r['size']:g} wavelength) and surface current of the last run ({name(r)}), 1 V feed", parts(r), 40, -70)
    R.model(r['model'])
    R.section('Results')
    R.table(('run', 'triangles', 'N', 'Z_in [ohm]', 'P_rad/P_in'),
            [(name(q), q['triangles'], q['N'], f"{q['zin']:.4f}", f"{q['power_ratio']:.6f}") for q in res],
            'Input impedance and power balance, time convention $e^{-i\\omega t}$')
    fig = R.canvas(7, 3)
    plot(fig, res, mesh=False)
    R.figure(fig, 'Gain cuts')
    R.runtime([(name(q), q['N'], dict(mesh=q['mesh_s'], fill=q['fill_s'], solve=q['solve_s'],
                                      post=q['total_s'] - q['mesh_s'] - q['fill_s'] - q['solve_s'])) for q in res])


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--size', type=float, default=0.06, help='mesh size in wavelengths (default 0.06)')
    ap.add_argument('--p', default='1', help='basis degrees, comma list (default 1)')
    ap.add_argument('--geo', default='flat,curved', help='flat, curved or both (default)')
    ap.add_argument('--order', type=int, default=0, help='0 frozen orders, -1 fast preset')
    ap.add_argument('--threads', type=int, default=0, help='engine and solve threads (0: all)')
    ap.add_argument('--mesher', default='grid', choices=('grid', 'gmsh'), help='grid (default) or gmsh (needs gmsh)')
    ap.add_argument('--edge', type=float, help='gmsh: element size at the edges of the raised faces (default size/12, '
                                               '0: no grading)')
    ap.add_argument('--png', help='write mesh and gain cuts to this file')
    ap.add_argument('--json', help='write results to this file')
    rp.option(ap, 'conformal', phase=True)
    a = ap.parse_args(argv)
    R = rp.start(a.report, 'conformal', 'Conformal PIFA on a cylinder', argv, a.threads, phase=a.phase)
    print(en.thread_note(a.threads))
    res = [run(a.size, int(p), g == 'curved', a.order, a.threads, a.mesher, a.edge)
           for g in a.geo.split(',') for p in a.p.split(',')]
    print('| geo | p | triangles | N | Zin [ohm] | P_rad/P_in | fill s | solve s |\n|---|---|---|---|---|---|---|---|')
    for r in res:
        print(f"| {'curved' if r['curved'] else 'flat'} | {r['p']} | {r['triangles']} | {r['N']} | "
              f"{r['zin'].real:.4f}{r['zin'].imag:+.4f}j | {r['power_ratio']:.6f} | {r['fill_s']:.2f} | "
              f"{r['solve_s']:.2f} |", flush=True)
    if a.json:
        keep = ('size', 'p', 'curved', 'triangles', 'N', 'power_ratio', 'fill_s', 'solve_s')
        with open(a.json, 'w') as f:
            json.dump([dict({k: r[k] for k in keep}, zin=[r['zin'].real, r['zin'].imag],
                            gain={c: g.tolist() for c, g in r['gain'].items()}) for r in res], f)
    if a.png:
        from matplotlib.figure import Figure
        fig = Figure(figsize=(14 if len(res) > 1 else 9.5, 4.2), layout='constrained')
        plot(fig, res)
        fig.savefig(a.png, dpi=110)
    if R:
        document(R, res)
        R.write()
    return res


if __name__ == '__main__':
    main()
