"""Figures of yagi.py (needs matplotlib): mesh, gain cuts and element currents against the thin-wire MoM,
Z_in against frequency and mesh, near-field maps.  PNG files in OUT.

    python3 yagi/plots.py OUT [--fast]     --fast: coarse grids and sweeps (test)
"""
import argparse
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import yagi as ya                  # noqa: E402
from yagi import en, K             # noqa: E402
from rt import RT, physical        # noqa: E402

NAMES = ('reflector', 'driven', 'director')


def strip_current(r, nz=81):
    """Current I(z) (A) through the cut z = const of each element: int J_z dx over the triangles the cut
    crosses (5-point Gauss on each piece; exact for the RT flux)."""
    m, x = r['model'], r['x']
    Sr, J, _ = m.currents(x, 0)
    J = J.reshape(-1, m.nbf)
    V = Sr.x[:, :9].reshape(-1, 3, 3)
    g, wg = np.polynomial.legendre.leggauss(5)
    g, wg = (g + 1)/2, wg/2
    rt = RT(m.p)
    out = []
    for L, x0 in zip(ya.LENGTH, ya.POS):
        zs = np.linspace(-L/2, L/2, nz + 2)[1:-1]
        on = np.flatnonzero(np.abs(V[:, :, 0].mean(1) - x0) < ya.WIDTH)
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


def fig_mesh(out, r, rr):
    import matplotlib.pyplot as plt
    import view
    c = r['case']
    fig = plt.figure(figsize=(13, 5))
    ax = fig.add_subplot(1, 3, 1)
    names = [F['name'] for F in c.faces]
    for f, nm in enumerate(names):
        T = c.T[c.label == f]
        ax.triplot(c.P[:, 0], c.P[:, 2], T, lw=0.3, color=f'C{f//2 if nm != "dir" else 2}')
    ax.set(xlabel='x [wavelength] (not to scale)', ylabel='z', xlim=(-0.3, 0.3), ylim=(-0.27, 0.27),
           title=f"strips in the xz plane: n {r['n']:g}, N {r['N']}")
    b = fig.add_subplot(1, 3, 2)
    for f, nm in enumerate(names):
        if nm.startswith('drive'):
            b.triplot(c.P[:, 0], c.P[:, 2], c.T[c.label == f], lw=0.6, color='C0' if nm.endswith('lo') else 'C1')
    q = c.ports[0]['verts']
    b.plot(c.P[q, 0], c.P[q, 2], 'r.-', ms=8, label='port drive (gap edges)')
    b.set(xlim=(-0.008, 0.008), ylim=(-0.03, 0.03), aspect='equal', xlabel='x', ylabel='z', xticks=(-0.005, 0.005),
          title='driven gap: lower (blue), upper (orange)')
    b.legend(fontsize=8, loc='upper right')
    ax3 = fig.add_subplot(1, 3, 3, projection='3d')
    view.draw(ax3, rr['model'], cut=(0, -1, 0))
    ax3.set_title(f"radome eps 3: back half, N {rr['N']}")
    ax3.view_init(elev=20, azim=-60)
    fig.tight_layout()
    fig.savefig(os.path.join(out, 'mesh.png'), dpi=130)
    plt.close(fig)


def fig_pattern(out, r, rr):
    import matplotlib.pyplot as plt
    w = r['wire']
    phi = np.radians(r['phi'])
    dirs = dict(H=np.stack([np.cos(phi), np.sin(phi), 0*phi], 1), E=np.stack([np.cos(phi), 0*phi, np.sin(phi)], 1))
    fig, axs = plt.subplots(1, 2, subplot_kw=dict(projection='polar'), figsize=(11, 5))
    for a, cut in zip(axs, ('H', 'E')):
        gw = w['wires'].gain(w['I'], dirs[cut], w['pin'])
        a.plot(phi, np.maximum(10*np.log10(r['gain'][cut]), -30), 'C0', lw=2, label=f"MoM strips, n {r['n']:g}")
        a.plot(phi, 10*np.log10(np.maximum(gw, 1e-3)), 'k--', lw=1, label='thin-wire MoM')
        a.plot(phi, np.maximum(10*np.log10(rr['gain'][cut]), -30), 'C3', lw=1, label='strips + radome eps 3')
        a.set_rlim(-30, 12)
        a.set_title(f"gain [dBi], {cut}-plane ({'xy' if cut == 'H' else 'xz'}); 0 deg: +x (director)", fontsize=10)
    axs[0].legend(fontsize=8, loc='lower left', bbox_to_anchor=(-0.1, -0.15))
    fig.tight_layout()
    fig.savefig(os.path.join(out, 'gain.png'), dpi=130)
    plt.close(fig)


def fig_current(out, r):
    import matplotlib.pyplot as plt
    w = r['wire']
    fig, axs = plt.subplots(1, 3, figsize=(13, 4), sharey=True)
    for a, (z, I), (zw, Iw), nm in zip(axs, strip_current(r), w['wires'].current(w['I']), NAMES):
        a.plot(z, 1e3*np.abs(I), 'C0', lw=2, label='strips: current through the cut')
        a.plot(zw, 1e3*np.abs(Iw), 'k--', label='thin wire')
        a.set(title=f'{nm}, L = {ya.LENGTH[NAMES.index(nm)]}', xlabel='z [wavelength]')
        a.grid(alpha=0.3)
    axs[0].set_ylabel('|I(z)| [mA], 1 V at the driven gap')
    axs[0].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(out, 'current.png'), dpi=130)
    plt.close(fig)


def fig_zin(out, ns, fs):
    import matplotlib.pyplot as plt
    rows = [ya.run(n, ref=False) for n in ns]
    sw = [(f, ya.run(160, k=K*f, ref=False)['zin'], ya.reference(k=K*f)['zin']) for f in fs]
    ref = ya.reference()['zin']
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.5))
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
    fig.savefig(os.path.join(out, 'zin.png'), dpi=130)
    plt.close(fig)
    return rows, sw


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


def fig_near(out, r, rr, n):
    """|E| in the xy and xz planes and Re E_z (field at time 0) in the xy plane, without and with radome."""
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(2, 3, figsize=(17, 9))
    for i, (q, tag) in enumerate(((r, 'strips'), (rr, 'radome eps 3'))):
        maps = {plane: near_map(q, plane, n) for plane in ('xy', 'xz')}
        for j, (plane, kind) in enumerate((('xy', 'abs'), ('xz', 'abs'), ('xy', 're'))):
            A, B, E = maps[plane]
            a = axs[i, j]
            if kind == 'abs':
                e = np.linalg.norm(E, axis=2)
                im = a.pcolormesh(A, B, 20*np.log10(e/np.nanmax(e)), vmin=-40, vmax=0, cmap='magma', shading='auto')
                what = '|E| [dB]'
            else:
                e = E[..., 2].real
                v = np.nanpercentile(np.abs(e), 98)
                im = a.pcolormesh(A, B, e, vmin=-v, vmax=v, cmap='RdBu_r', shading='auto')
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
    fig.savefig(os.path.join(out, 'near.png'), dpi=130)
    plt.close(fig)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('out', help='folder for the PNG files')
    ap.add_argument('--fast', action='store_true', help='coarse grids and sweeps')
    a = ap.parse_args(argv)
    import matplotlib
    matplotlib.use('Agg')
    os.makedirs(a.out, exist_ok=True)
    en.threads(0)
    n = 80 if a.fast else 160
    r = ya.run(n)
    rr = ya.run(n, radome=3, nr=5 if a.fast else 10, ref=False)
    fig_mesh(a.out, r, rr)
    fig_pattern(a.out, r, rr)
    fig_current(a.out, r)
    fig_zin(a.out, (40, 80) if a.fast else (40, 80, 120, 160, 200, 240),
            (0.95, 1.05) if a.fast else np.round(np.arange(0.90, 1.101, 0.02), 2))
    fig_near(a.out, r, rr, 21 if a.fast else 161)
    print('\n'.join(sorted(f for f in os.listdir(a.out) if f.endswith('.png'))))
    return 0


if __name__ == '__main__':
    sys.exit(main())
