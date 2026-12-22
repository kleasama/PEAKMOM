"""Sphere benchmark wizard: build a layered sphere, run MoM and the exact series, plot RCS and near fields.
Units: GHz and mm; e^{-iwt} (loss: Im eps > 0).  Needs tkinter and matplotlib (the computation does not).

python3 wizard.py                         the window
python3 wizard.py --spec s.json --png r.png   no window: run the spec, save the plots
"""
import argparse
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import layered as la                    # noqa: E402
import view as mv                      # noqa: E402

C0 = 299792458.0
FORMS, GEOS, MATERIALS = ('EFIE', 'MFIE', 'CFIE'), ('flat', 'curved'), ('dielectric', 'pec', 'pmc', 'ibc')
DEFAULT = dict(freq=9.5, background=['1', '1'],
               layers=[dict(r=10.0, material='dielectric', eps='2.5', mu='1', level=2),
                       dict(r=6.0, material='pec', eps='1', mu='1', level=2)],
               form='CFIE', alpha=0.5, geo='flat', p=1, order=0, threads=0, grid=41, plane='xz',
               plane_wave=dict(on=True, theta=0.0, phi=0.0, pol=0.0),
               dipoles=[dict(kind='e', rho=8.0, phi=90.0, z=0.0, p='0,0,1', amp='1')])


def k0_of(freq_ghz):
    """Free-space wavenumber per mm."""
    return 2*np.pi*freq_ghz*1e9/C0/1e3


def sheet(text):
    """GIBC sheet on a layer surface: 'R' (ohm, resistive) or layers 'eps, mu, sigma [S/m], t [mm]; ...',
    first layer outside."""
    rows = [[complex(v) for v in q.split(',')] for q in str(text).split(';') if q.strip()]
    if len(rows) == 1 and len(rows[0]) == 1:
        return rows[0][0]
    if not all(len(q) == 4 for q in rows):
        raise ValueError('sheet: R, or eps, mu, sigma, t per layer')
    return dict(layers=[[e, m, s.real*1e-3, t.real] for e, m, s, t in rows], back=None)   # sigma in S/mm


def to_layered(g):
    """Wizard spec (GHz, mm, text values) to the layered.py spec."""
    layers = []
    for a in g['layers']:
        x = dict(r=float(a['r']), level=int(a['level']))
        if a['material'] == 'dielectric':
            x.update(eps=complex(a['eps']), mu=complex(a['mu']))
        else:
            x['material'] = a['material']
        if a['material'] == 'ibc':
            if not str(a.get('z', '')).strip():
                raise ValueError('IBC core: give Zs')
            x['z'] = complex(a['z'])
        if str(a.get('sheet', '')).strip():
            if a['material'] != 'dielectric':
                raise ValueError('sheet: dielectric layers only')
            x['sheet'] = sheet(a['sheet'])
        layers.append(x)
    src = []
    if g['plane_wave']['on']:
        pw = g['plane_wave']
        src.append(dict(type='plane', theta=float(pw['theta']), phi=float(pw['phi']), pol=float(pw['pol'])))
    for d in g['dipoles']:
        src.append(dict(type='dipole', kind=d['kind'], rho=float(d['rho']), phi=float(d['phi']), z=float(d['z']),
                        p=[complex(v) for v in str(d['p']).split(',')], amp=complex(d['amp'])))
    return dict(k0=k0_of(float(g['freq'])), background=[complex(v) for v in g['background']], layers=layers,
                form=g['form'], alpha=float(g['alpha']), geo=g['geo'], p=int(g['p']), order=int(g['order']),
                sources=src)


def plane_points(R, n, plane):
    """n x n grid over [-R, R]^2 in plane 'xz' or 'xy' (1e-6 R off it: no point at the centre):
    (u, v, points (n*n, 3))."""
    u = np.linspace(-R, R, n)
    U, V = np.meshgrid(u, u, indexing='xy')
    z = np.full_like(U, 1e-6*R)
    pts = np.stack([U, z, V] if plane == 'xz' else [U, V, z], -1).reshape(-1, 3)
    return u, u, pts


def compute(g, progress=print):
    """Runs MoM and series; returns plot data and errors."""
    t0 = time.perf_counter()
    ls = la.LayeredSphere(to_layered(g))
    progress('MoM fill and solve')
    m, x, times = ls.solve(int(g['threads']))
    out = dict(views(ls, m, x, g['grid'], g['plane'], int(g['threads']), progress), times=times, unit='mm')
    out['rcs'] = bool(g['plane_wave']['on']) and not g['dipoles']
    out['total_s'] = time.perf_counter() - t0
    progress('done')
    return out


def views(ls, m, x, grid=41, plane='xz', threads=0, progress=lambda text: None):
    """Plot data of the solved LayeredSphere ls (model m, solution x) against the series: far-field cuts, |E| on a
    grid x grid plane (nan: near a dipole, series not converged), errors."""
    progress('series')
    ref = ls.reference()
    th = np.radians(np.linspace(0.0, 180.0, 181))
    out = dict(theta=np.degrees(th), N=m.N, model=m, rcs=False, unit=None)
    for name, ph in (('phi0', 0.0), ('phi90', np.pi/2)):
        rh = np.stack([np.sin(th)*np.cos(ph), np.sin(th)*np.sin(ph), np.cos(th)], 1)
        out[name] = (m.far(x, rh, 0, ls.spec['order'], threads), ref.far(rh))
    d, w = la.mo.directions()
    F, Fr = m.far(x, d, 0, ls.spec['order'], threads), ref.far(d)
    out['far_err'] = la.se.far_error(F, Fr, w)
    progress('near fields')
    R = 1.5*ls.radii[0]
    u, v, pts = plane_points(R, int(grid), plane)
    E = ls.fields(m, x, pts, threads)
    mask = ref.tail(pts) > la.se.TAIL                      # a source in a thin layer: no converged series there
    Er = np.full((len(pts), 3), np.nan, complex)
    Er[~mask] = ref.fields(pts[~mask])[0]
    for s in ls.sources:
        if hasattr(s, 'r0'):
            mask |= np.linalg.norm(pts - s.r0, axis=1) < 2*(u[1] - u[0])
    n = len(u)
    out.update(u=u, v=v, plane=plane, radii=ls.radii, core=ls.core,
               E=np.where(mask, np.nan, np.linalg.norm(E, axis=1)).reshape(n, n),
               Er=np.where(mask, np.nan, np.linalg.norm(Er, axis=1)).reshape(n, n))
    sc = np.nanmax(out['Er'])
    for r, a in zip(ls.radii, ls.spec['layers']):                # error away from the facets: one cell
        mask |= np.abs(np.linalg.norm(pts, axis=1) - r) < 1.1*r/2**a.get('level', 2)
    out['near_err'] = float(np.nanmax(np.abs(np.linalg.norm(E - Er, axis=1)[~mask]))/sc)
    return out


def db(x, floor=1e-30):
    return 10*np.log10(np.maximum(x, floor))


def plot(fig, res, view):
    """Draws view 'far', 'line', 'map' or 'mesh' of res on a matplotlib figure."""
    fig.clear()
    unit = f" [{res['unit']}]" if res['unit'] else ''
    if view == 'mesh':
        ax = fig.add_subplot(111, projection='3d')
        mv.draw(ax, res['model'], cut=(0, -1, 0))
        ax.view_init(elev=20, azim=-80)
        ax.set_title(f"mesh, -y half cut away: {res['N']} unknowns")
    elif view == 'far':
        ax = fig.add_subplot(111)
        for name, lab, col in (('phi0', r'$\phi=0$', 'C0'), ('phi90', r'$\phi=90°$', 'C1')):
            F, Fr = res[name]
            f2, fr2 = np.sum(abs(F)**2, 1), np.sum(abs(Fr)**2, 1)
            if res['rcs']:
                f2, fr2 = 4*np.pi*f2*1e-6, 4*np.pi*fr2*1e-6          # mm^2 -> m^2
            ax.plot(res['theta'], db(fr2), '-', color=col, label=lab + ' series')
            ax.plot(res['theta'], db(f2), 'o', color=col, ms=3, markevery=4, label=lab + ' MoM')
        ax.set_xlabel(r'$\theta$ [deg]')
        ax.set_ylabel('bistatic RCS [dBsm]' if res['rcs'] else r'$|F|^2$ [dB V$^2$], sphere currents')
        ax.set_title(f"far field, relative L2 error {res['far_err']:.2e}")
        ax.legend(fontsize=8)
        ax.grid(alpha=0.3)
    elif view == 'line':
        ax = fig.add_subplot(111)
        i = len(res['v'])//2
        ax.plot(res['u'], res['Er'][i], '-', label='series')
        ax.plot(res['u'], res['E'][i], 'o', ms=3, label='MoM')
        for r in res['radii']:
            for sg in (-1, 1):
                ax.axvline(sg*r, color='0.7', lw=0.8)
        ax.set_xlabel('x' + unit)
        ax.set_ylabel('|E|' + (f" [V/{res['unit']}]" if res['unit'] else ''))
        ax.set_title(f"|E| on the x axis ({res['plane']} plane), near error {res['near_err']:.2e}")
        ax.legend(fontsize=8)
        ax.grid(alpha=0.3)
    else:
        ext = [res['u'][0], res['u'][-1], res['v'][0], res['v'][-1]]
        lo, hi = np.nanpercentile(res['Er'], [2, 98])
        for i, (Z, t) in enumerate(((res['Er'], '|E| series'), (res['E'], '|E| MoM'),
                                    (np.log10(np.abs(res['E'] - res['Er'])/hi + 1e-16), r'$\log_{10}$ error'))):
            ax = fig.add_subplot(1, 3, i + 1)
            im = ax.imshow(Z, origin='lower', extent=ext, vmin=-5 if i == 2 else lo, vmax=0 if i == 2 else hi)
            for r in res['radii']:
                ax.add_patch(_circle(r))
            ax.set_title(t, fontsize=9)
            ax.set_xlabel('x' + unit)
            ax.set_ylabel(('z' if res['plane'] == 'xz' else 'y') + unit)
            fig.colorbar(im, ax=ax, shrink=0.6)


def _circle(r):
    from matplotlib.patches import Circle
    return Circle((0, 0), r, fill=False, color='w', lw=0.6)


# ---- window (wizard_window.py: needs tkinter and matplotlib)

def window(spec=None, loop=True):
    """The wizard window on spec; loop False: return it without the event loop."""
    from wizard_window import Wizard
    w = Wizard(spec or DEFAULT)
    w.loop = loop
    if not loop:
        return w
    w.mainloop()


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--spec', help='wizard spec (JSON); default: the built-in case')
    ap.add_argument('--png', help='no window: run the spec and save the three plots to this file')
    a = ap.parse_args(argv)
    g = dict(DEFAULT)
    if a.spec:
        with open(a.spec) as f:
            g.update(json.load(f))
    if not a.png:
        window(g)
        return 0
    import matplotlib
    matplotlib.use('Agg')
    from matplotlib.figure import Figure
    res = compute(g, lambda m: None)
    fig = Figure(figsize=(12, 10), layout='constrained')
    sub = fig.subfigures(3, 1)
    for sf, v in zip(sub, ('far', 'line', 'map')):
        plot(sf, res, v)
    fig.savefig(a.png, dpi=110)
    print(f"N {res['N']}, far error {res['far_err']:.2e}, near error {res['near_err']:.2e}, {res['total_s']:.1f} s")
    return 0


if __name__ == '__main__':
    sys.exit(main())
