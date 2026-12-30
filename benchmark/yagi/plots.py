"""Figures of yagi.py (needs matplotlib): mesh, gain cuts and element currents against the thin-wire MoM,
Z_in against frequency and mesh, near-field maps.  PNG files in OUT (default reports/yagi_plots).

    python3 yagi/plots.py [OUT] [--fast]     --fast: coarse grids and sweeps (test)
"""
import argparse
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import yagi as ya  # first: it adds mom_core to the path
import engine as en
from rt import RT, physical

NAMES = ('reflector', 'driven', 'director')


def strip_current(r, nz=81):
    """Current I(z) (A) through the cut z = const of each element: int J_z dx over the triangles the cut
    crosses (5-point Gauss on each piece; exact for the RT flux)."""
    m, x = r['model'], r['x']
    Sr, J, _ = m.currents(x, 2 if r['radome'] else 0)              # region of the strips
    J = J.reshape(-1, m.nbf)
    V = Sr.x[:, :9].reshape(-1, 3, 3)
    g, wg = np.polynomial.legendre.leggauss(5)
    g, wg = (g + 1)/2, wg/2
    rt = RT(m.p)
    out = []
    for L, x0 in zip(ya.LENGTH, ya.POS):
        zs = np.linspace(-L/2, L/2, nz + 2)[1:-1]
        on = np.flatnonzero((np.abs(V[:, :, 0].mean(1) - x0) < ya.WIDTH) & (np.abs(V[:, :, 1]).max(1) < 1e-9))
        I = np.zeros(nz, complex)
        for i, z0 in enumerate(zs + 1e-9):
            for t in on[(V[on, :, 2].min(1) < z0) & (V[on, :, 2].max(1) > z0)]:
                P = [V[t, a] + (z0 - V[t, a, 2])/(V[t, b, 2] - V[t, a, 2])*(V[t, b] - V[t, a])
                     for a, b in ((0, 1), (1, 2), (2, 0)) if (V[t, a, 2] - z0)*(V[t, b, 2] - z0) < 0]
                q = P[0] + np.outer(g, P[1] - P[0])                   # points on the cut (5, 3)
                A = np.stack([V[t, 1] - V[t, 0], V[t, 2] - V[t, 0]], 1)
                u = np.linalg.lstsq(A, (q - V[t, 0]).T, rcond=None)[0].T
                val, jac = rt.eval(u)
                f = physical(V[t:t + 1], val, jac, m.nbf, m.p)[0][0]      # (nbf, 5, 3)
                I[i] += (wg*(J[t] @ f[..., 2])).sum()*abs(P[1][0] - P[0][0])
        out.append((zs, I))
    return out


def fig_mesh(r, rr=None):
    """Strips, driven gap and, with a radome run rr, its back half."""
    from matplotlib.figure import Figure
    import view
    c = r['case']
    nc = 3 if rr else 2
    fig = Figure(figsize=(4.33*nc, 5))
    ax = fig.add_subplot(1, nc, 1)
    names = [F['name'] for F in c.faces]
    for f, nm in enumerate(names):
        if nm in ('outer', 'inner'):                                # radome: the 3D view
            continue
        T = c.T[c.label == f]
        ax.triplot(c.P[:, 0], c.P[:, 2], T, lw=0.3, color=f'C{f//2 if nm != "dir" else 2}')
    ax.set(xlabel='x [wavelength] (not to scale)', ylabel='z', xlim=(-0.3, 0.3), ylim=(-0.27, 0.27),
           title=f"strips in the xz plane: n {r['n']:g}, N {r['N']}")
    b = fig.add_subplot(1, nc, 2)
    for f, nm in enumerate(names):
        if nm.startswith('drive'):
            b.triplot(c.P[:, 0], c.P[:, 2], c.T[c.label == f], lw=0.6, color='C0' if nm.endswith('lo') else 'C1')
    q = c.ports[0]['verts']
    b.plot(c.P[q, 0], c.P[q, 2], 'r.-', ms=8, label='port drive (gap edges)')
    b.set(xlim=(-0.008, 0.008), ylim=(-0.03, 0.03), aspect='equal', xlabel='x', ylabel='z', xticks=(-0.005, 0.005),
          title='driven gap: lower (blue), upper (orange)')
    b.legend(fontsize=8, loc='upper right')
    if rr:
        ax3 = fig.add_subplot(1, 3, 3, projection='3d')
        view.draw(ax3, rr['model'], cut=(0, -1, 0), legend=dict(loc='upper center', bbox_to_anchor=(0.5, 0.06), ncol=2))
        ax3.set_title(f"radome eps {rr['radome']:g}: back half, N {rr['N']}")
        ax3.view_init(elev=20, azim=-60)
    fig.tight_layout()
    return fig


def fig_overview(res):
    """Mesh of the last run (radome: back half) and the gain cuts of all runs."""
    from matplotlib.figure import Figure
    import view
    r = res[-1]
    fig = Figure(figsize=(12, 4.5))
    ax = fig.add_subplot(1, 3, 1, projection='3d')
    view.draw(ax, r['model'], cut=(0, -1, 0) if r['radome'] else None)
    ax.set_title(f"mesh, n {r['n']:g}, N {r['N']}")
    for i, cut in enumerate(('H', 'E')):
        g = fig.add_subplot(1, 3, 2 + i, projection='polar')
        for q in res:
            g.plot(np.radians(q['phi']), np.maximum(10*np.log10(q['gain'][cut]), -30), label=f"n {q['n']:g}")
        g.set_rlim(-30, None)
        g.set_title(f"gain [dBi], {cut}-plane ({'xy' if cut == 'H' else 'xz'}), 0 deg: +x")
        g.legend(fontsize=7)
    fig.tight_layout()
    return fig


def fig_pattern(r, rr=None, width=11):
    """Gain cuts of r (with the wire reference if it has one) and of a radome run rr."""
    from matplotlib.figure import Figure
    w = r.get('wire')
    phi = np.radians(r['phi'])
    dirs = dict(H=np.stack([np.cos(phi), np.sin(phi), 0*phi], 1), E=np.stack([np.cos(phi), 0*phi, np.sin(phi)], 1))
    fig = Figure(figsize=(width, 5*width/11))
    axs = fig.subplots(1, 2, subplot_kw=dict(projection='polar'))
    for a, cut in zip(axs, ('H', 'E')):
        a.plot(phi, np.maximum(10*np.log10(r['gain'][cut]), -30), 'C0', lw=2, label=f"MoM strips, n {r['n']:g}")
        if w:
            gw = w['wires'].gain(w['I'], dirs[cut], w['pin'])
            a.plot(phi, 10*np.log10(np.maximum(gw, 1e-3)), 'k--', lw=1, label='thin-wire MoM')
        if rr:
            a.plot(phi, np.maximum(10*np.log10(rr['gain'][cut]), -30), 'C3', lw=1, label='strips + radome eps 3')
        a.set_rlim(-30, 12)
        a.set_title(f"gain [dBi], {cut}-plane ({'xy' if cut == 'H' else 'xz'}); 0 deg: +x (director)", fontsize=10)
    axs[0].legend(fontsize=8, loc='lower left', bbox_to_anchor=(-0.1, -0.15))
    fig.tight_layout()
    return fig


def fig_current(r, width=13):
    """|I(z)| on each element, with the wire reference if r has one."""
    from matplotlib.figure import Figure
    w = r.get('wire')
    wire = w['wires'].current(w['I']) if w else [None]*3
    fig = Figure(figsize=(width, 4*width/13))
    axs = fig.subplots(1, 3, sharey=True)
    for a, (z, I), wi, nm in zip(axs, strip_current(r), wire, NAMES):
        a.plot(z, 1e3*np.abs(I), 'C0', lw=2, label='strips: current through the cut')
        if wi:
            a.plot(wi[0], 1e3*np.abs(wi[1]), 'k--', label='thin wire')
        a.set(title=f'{nm}, L = {ya.LENGTH[NAMES.index(nm)]}', xlabel='z [wavelength]')
        a.grid(alpha=0.3)
    axs[0].set_ylabel('|I(z)| [mA], 1 V at the driven gap')
    axs[0].legend(fontsize=8)
    fig.tight_layout()
    return fig


def fig_surface(r, phase=0, stretch=8):
    """Surface current at wt = phase [deg] on the strips, z to the right, x up; strip width times
    stretch, arrows in the true direction."""
    from matplotlib.figure import Figure
    import view
    P, c, J = view.sample(r['model'], r['x'], 2 if r['radome'] else 0)
    x0 = np.array(ya.POS)[np.argmin(np.abs(c[:, :1] - ya.POS), 1)]
    on = (np.abs(P[:, :, 1]).max(1) < 1e-9) & (np.abs(c[:, 0] - x0) < ya.WIDTH/2)       # not the radome
    on = np.flatnonzero(on)[np.argsort(np.abs(c[on, 0] - x0[on]), kind='stable')]        # arrows from the centre line
    P, c, J, x0 = P[on], c[on], J[on], x0[on]
    lay = lambda q, o: np.stack([q[..., 2], 0*q[..., 1], o + stretch*(q[..., 0] - o)], -1)
    fig = Figure(figsize=(6, 4.2), layout='constrained')
    ax = fig.add_subplot(projection='3d')
    im = view.current(ax, (lay(P, x0[:, None]), lay(c, x0), J[:, [2, 1, 0]]), phase, 0, -90, 45)
    for nm, x, L in zip(NAMES, ya.POS, ya.LENGTH):
        ax.text(-L/2, 0, x + (stretch*ya.WIDTH/2 + 0.01), nm, fontsize=9)
    ax.set_box_aspect((1, 1, 1), zoom=1.55)
    fig.colorbar(im, ax=ax, shrink=0.7, extend='max', label='|J(t)| / maximum')
    return fig


def fig_zin(ns, fs, r):
    """Z_in against the mesh n at f0 and against f/f0 at n 160, with the wire reference; r: a finished run."""
    from matplotlib.figure import Figure
    done = {(r['n'], 1.0): r}

    def run(n, f=1.0):
        if (n, f) not in done:
            done[n, f] = ya.run(n, k=ya.K*f, ref=False, gain=False)
        return done[n, f]
    rows = [run(n) for n in ns]
    sw = [(f, run(160, f)['zin'], ya.reference(k=ya.K*f)['zin']) for f in fs]
    ref = ya.reference()['zin']
    fig = Figure(figsize=(12, 4.5))
    axs = fig.subplots(1, 2)
    a = axs[0]
    z = np.array([q['zin'] for q in rows])
    a.plot(ns, z.real, 'o-C0', label='R_in strips')
    a.plot(ns, -z.imag, 's-C1', label='X_in strips (e^{+jwt} sign)')
    a.axhline(ref.real, color='C0', ls='--', lw=1, label='wire R_in')
    a.axhline(-ref.imag, color='C1', ls='--', lw=1, label='wire X_in')
    for q in rows:
        a.annotate(f"N {q['N']}", (q['n'], q['zin'].real), textcoords='offset points', xytext=(0, 6), fontsize=7)
    a.set(xlabel='n (elements per wavelength)', ylabel='[ohm]', title='Z_in against mesh, f0')
    a.legend(fontsize=8)
    a.grid(alpha=0.3)
    b = axs[1]
    f, zs, zw = (np.array(v) for v in zip(*sw))
    b.plot(f, zs.real, 'o-C0', label='R_in strips, n 160')
    b.plot(f, -zs.imag, 's-C1', label='X_in strips')
    b.plot(f, zw.real, '--C0', label='R_in wire')
    b.plot(f, -zw.imag, '--C1', label='X_in wire')
    s11 = 20*np.log10(np.abs((zs - 50)/(zs + 50)))
    b2 = b.twinx()
    b2.plot(f, s11, ':k', label='S11 (50 ohm)')
    b2.set_ylabel('S11 [dB]')
    b.set(xlabel='f/f0', ylabel='[ohm]', title='Z_in against frequency')
    b.legend(fontsize=8, loc='upper left')
    b.grid(alpha=0.3)
    fig.tight_layout()
    return fig


def near_map(r, plane, n):
    """E (n, n, 3) on a grid: plane 'xy' (z = 0) or 'xz' (y = 0.03), NaN at the strips; regions of the model."""
    m, x = r['model'], r['x']
    a = np.linspace(-1.0, 1.0, n) + 0.0037                          # shift: no point on a wall
    b = np.linspace(-0.8, 0.8, n) + 0.0037
    A, B = np.meshgrid(a, b)
    pts = (np.stack([A, B, 0*A], -1) if plane == 'xy' else np.stack([A, 0.03 + 0*A, B], -1)).reshape(-1, 3)
    near = np.zeros(len(pts), bool)
    if plane == 'xy':
        for x0 in ya.POS:
            near |= np.hypot(pts[:, 0] - x0, pts[:, 1]) < 0.02
    reg = np.full(len(pts), -1)
    reg[~near] = m.region(pts[~near])
    E = np.full((len(pts), 3), np.nan, complex)
    for g in set(reg[reg >= 0]):
        s = reg == g
        E[s] = m.fields(x, pts[s], g)[0]
    return A, B, E.reshape(A.shape + (3,))


def fig_near(runs, n, width=17):
    """|E| in the xy and xz planes and Re E_z (field at time 0) in the xy plane, one row per
    (run, label), n x n points."""
    from matplotlib.figure import Figure
    fig = Figure(figsize=(width, 4.5*len(runs)*width/17))
    axs = fig.subplots(len(runs), 3, squeeze=False)
    for i, (q, tag) in enumerate(runs):
        maps = {plane: near_map(q, plane, n) for plane in ('xy', 'xz')}
        for j, (plane, kind) in enumerate((('xy', 'abs'), ('xz', 'abs'), ('xy', 're'))):
            A, B, E = maps[plane]
            a = axs[i, j]
            if kind == 'abs':
                e = np.linalg.norm(E, axis=2)
                im = a.pcolormesh(A, B, 20*np.log10(e/np.nanmax(e)), vmin=-40, vmax=0, cmap='magma', shading='auto',
                                  rasterized=True)
                what = '|E| [dB]'
            else:
                e = E[..., 2].real
                v = np.nanpercentile(np.abs(e), 98)
                im = a.pcolormesh(A, B, e, vmin=-v, vmax=v, cmap='RdBu_r', shading='auto', rasterized=True)
                what = 'Re E_z, t = 0'
            for x0, L in zip(ya.POS, ya.LENGTH):
                if plane == 'xy':
                    a.plot([x0], [0], 'k|' if kind == 're' else 'w|', ms=8)
                else:
                    a.plot([x0, x0], [-L/2, L/2], 'w-', lw=1)
            if q['radome']:
                for mg in (ya.MARGIN, ya.MARGIN + ya.SHELL):
                    x0, x1 = ya.POS[0] - mg, ya.POS[-1] + mg
                    y1 = mg if plane == 'xy' else max(ya.LENGTH)/2 + mg
                    a.plot([x0, x1, x1, x0, x0], [-y1, -y1, y1, y1, -y1], 'c-', lw=0.8)
            a.set(aspect='equal', xlabel='x', ylabel='y' if plane == 'xy' else 'z',
                  title=f"{what}, {tag}, {'xy plane z = 0' if plane == 'xy' else 'xz plane y = 0.03'}")
            fig.colorbar(im, ax=a, shrink=0.8)
    fig.tight_layout()
    return fig


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('out', nargs='?', default=os.path.join(HERE, os.pardir, os.pardir, 'reports', 'yagi_plots'),
                    help='folder for the PNG files; default reports/yagi_plots')
    ap.add_argument('--fast', action='store_true', help='coarse grids and sweeps')
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    en.threads(0)
    n = 80 if a.fast else 160
    r = ya.run(n)
    rr = ya.run(n, radome=3, nr=5 if a.fast else 10, ref=False)
    figs = dict(mesh=fig_mesh(r, rr), gain=fig_pattern(r, rr), current=fig_current(r),
                zin=fig_zin((40, 80) if a.fast else (40, 80, 120, 160, 200, 240),
                            (0.95, 1.05) if a.fast else np.round(np.arange(0.90, 1.101, 0.02), 2), r),
                near=fig_near(((r, 'strips'), (rr, 'radome eps 3')), 21 if a.fast else 161))
    for name, fig in figs.items():
        fig.savefig(os.path.join(a.out, name + '.png'), dpi=130)
    print('\n'.join(sorted(f for f in os.listdir(a.out) if f.endswith('.png'))))
    return 0


if __name__ == '__main__':
    sys.exit(main())
