"""Plot data and plots of a solved layered sphere against the exact series: far-field cuts, |E| on a line and on a
plane, mesh.  Used by layered.py (report) and wizard.py.  plot draws on a matplotlib figure.
"""
import numpy as np

import model as mo
import series as se
import view as mesh_view


def plane_points(R, n, plane):
    """n x n grid over [-R, R]^2 in plane 'xz' or 'xy' (1e-6 R off it: no point at the centre):
    (u, v, points (n*n, 3))."""
    u = np.linspace(-R, R, n)
    U, V = np.meshgrid(u, u, indexing='xy')
    z = np.full_like(U, 1e-6*R)
    pts = np.stack([U, z, V] if plane == 'xz' else [U, V, z], -1).reshape(-1, 3)
    return u, u, pts


def views(ls, m, x, grid=41, plane='xz', threads=0, progress=lambda text: None):
    """Plot data of the solved LayeredSphere ls (model m, solution x) against the series: far-field cuts, |E| on a
    grid x grid plane (nan: near a dipole, series not converged), errors."""
    progress('series')
    ref = ls.reference()
    th = np.linspace(0.0, 180.0, 181)
    out = dict(theta=th, N=m.N, model=m, rcs=False, unit=None)
    for name, ph in (('phi0', 0), ('phi90', 90)):
        rh = mo.polar(th, ph)
        out[name] = (m.far(x, rh, 0, ls.spec['order'], threads), ref.far(rh))
    d, w = mo.directions()
    F, Fr = m.far(x, d, 0, ls.spec['order'], threads), ref.far(d)
    out['far_err'] = se.far_error(F, Fr, w)
    progress('near fields')
    R = 1.5*ls.radii[0]
    u, v, pts = plane_points(R, int(grid), plane)
    E = ls.fields(m, x, pts, threads)
    mask = ref.tail(pts) > se.TAIL                      # a source in a thin layer: no converged series there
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
        mesh_view.draw(ax, res['model'], cut=(0, -1, 0))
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
