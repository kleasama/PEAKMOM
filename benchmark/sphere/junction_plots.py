"""PMCHWT, PS and CPS on the cut coated sphere (junction.py) against the exact series (needs matplotlib).

Cases: uncut (no junction edge: PS, CPS use their own rows), cut (all PEN faces touch non-plain junction edges:
PS, CPS use the PMCHWT rows, Eq. psmix) and cut with one-region rows (OneRegion: PS, CPS keep their own rows;
measured only, not a mode of the code).  PNG files and table.json in OUT
(default reports/junction_plots).

    python3 sphere/junction_plots.py [OUT] [--core pec|ibc] [--fast] [--report]    --fast: coarse meshes, grids (test)
"""
import argparse
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import junction as ju  # first: it adds mom_core to the path
import engine as en
import model as mo
import report as rp
from series import far_error, rcs

IES = ('PMCHWT', 'PS', 'CPS')
COLOUR = dict(PMCHWT='#257de0', PS='#f47230', CPS='#00b894')
MARK = dict(PMCHWT='o', PS='s', CPS='^')
CASES = ('uncut', 'cut', 'cut, one-region rows')
SHOW = (('PMCHWT, uncut', ('uncut', 'PMCHWT')), ('PMCHWT = PS = CPS, cut', ('cut', 'PMCHWT')),       # near-field maps
        ('PS one-region rows, cut', (CASES[2], 'PS')), ('CPS one-region rows, cut', (CASES[2], 'CPS')))
W = mo.directions()[1]
RC = 0.6                                         # core radius: the default of junction.run


class OneRegion(mo.Model):
    """PS and CPS keep the one-region rows on each face; a junction function takes the field row alone."""
    def _psmix(self, halves):
        pass


def own(case, ie):
    """True if (case, ie) is a system of its own: on the cut PS and CPS are the PMCHWT system (Eq. psmix)."""
    return case != 'cut' or ie == 'PMCHWT'


def solve(case, ie, **kw):
    return ju.run(ie=ie, cut=case != 'uncut', model=OneRegion if case == CASES[2] else mo.Model, **kw)


def table(meshes, core):
    """{(case, ie, mesh): result}; mesh (curved, p, level).  PMCHWT has no one-region rows."""
    out = {}
    for c, p, level in meshes:
        for case in CASES:
            for ie in IES[case == CASES[2]:]:
                if own(case, ie):
                    r = solve(case, ie, level=level, p=p, curved=c, core=core)
                    r['junc'] = far_error(r['F'], out['uncut', ie, (c, p, level)]['F'], W) if case != 'uncut' else 0.0
                out[case, ie, (c, p, level)] = r                         # not own: the PMCHWT run before it
                print('%-21s %-6s %-6s p %d level %d N %5d far %.3e junction term %.2e rec %.1e' % (
                    case, ie, 'curved' if c else 'flat', p, level, r['N'], r['far'], r['junc'], r['rec']), flush=True)
    return out


def sweep(k0s, core, level=2):
    """Far error and 2-norm condition number of the equilibrated Z against k0 (flat p = 1)."""
    out = {}
    d = mo.directions()[0]
    for k0 in k0s:
        ref = ju.reference(k0, core).far(d)
        for case in CASES:
            for ie in IES[case == CASES[2]:]:
                if not own(case, ie):
                    out.setdefault((case, ie), []).append(out[case, 'PMCHWT'][-1])
                    continue
                m = ju.build(k0, level, core=core, ie=ie, cut=case != 'uncut',
                             model=OneRegion if case == CASES[2] else mo.Model)
                Z, b = m.fill(), m.rhs([ju.PW])
                s = 1/np.linalg.norm(Z, axis=1)
                Z, b = Z*s[:, None], b*s
                q = 1/np.linalg.norm(Z, axis=0)
                Z = Z*q
                with en.dense():
                    sv = np.linalg.svd(Z, compute_uv=False)
                F = m.far(q*en.solve(Z, b), d)
                out.setdefault((case, ie), []).append((k0, far_error(F, ref, W), sv[0]/sv[-1]))
    return {k: np.array(v) for k, v in out.items()}


def fig_mesh(r, rc, width=14):
    from matplotlib.figure import Figure
    import view
    fig = Figure(figsize=(width, 4.8*width/14))
    a = fig.add_subplot(1, 3, 1)
    t = np.linspace(0, 2*np.pi, 200)
    a.fill(np.cos(t), np.sin(t), color='#dce9f8')
    a.fill(rc*np.cos(t), rc*np.sin(t), color='#9c9c9c')
    for s in (1, -1):
        a.plot([s*rc, s], [0, 0], color='#191919', lw=2)
        a.plot([s], [0], 'o', color='#d03b3b', ms=8)
        a.plot([s*rc], [0], 'D', color='#6a4ce2', ms=7)
    for x, y, s in ((0, 1.12, '0: free space'), (0, 0.78, '1: shell'), (0, -0.84, '2: shell'), (0, 0, 'core')):
        a.text(x, y, s, ha='center')
    a.annotate('regions 0, 1, 2 meet', (1, 0), (0.62, -1.18), arrowprops=dict(arrowstyle='-', color='#666666'))
    a.annotate('core halves meet\nthe cut', (-rc, 0), (-1.3, -1.25), arrowprops=dict(arrowstyle='-', color='#666666'))
    a.set(aspect='equal', xlim=(-1.35, 1.6), ylim=(-1.3, 1.3), title='xz section: fictitious cut at z = 0')
    a.axis('off')
    parts, names = r['model'].parts, ('outer, z > 0', 'core, z > 0', 'outer, z < 0', 'core, z < 0', 'cut annulus')
    views = (((0, 1, 2, 3, 4), (0, -1, 0), 'back half'), ((1, 3, 4), None, 'core and cut'))
    for i, (sel, cut, ttl) in enumerate(views):
        b = fig.add_subplot(1, 3, 2 + i, projection='3d')
        view.draw(b, [(parts[j][0], names[j]) for j in sel], cut=cut,
                  legend=dict(loc='upper center', bbox_to_anchor=(0.5, 0.06), ncol=2))
        b.view_init(elev=20, azim=-90 if cut else -60)
        b.set_title(f"mesh, {ttl}: N {r['N']}")
    fig.tight_layout()
    return fig


def cuts(n=181):
    """E plane (xz) and H plane (yz) directions."""
    t = np.linspace(-np.pi, np.pi, n)
    z = 0*t
    return np.degrees(t), dict(E=np.stack([np.sin(t), z, np.cos(t)], 1), H=np.stack([z, np.sin(t), np.cos(t)], 1))


def rcs_data(runs, ref):
    """{plane: (series F, {(case, ie): F})} in the directions of cuts, each system once."""
    return {pl: (ref.far(d), {k: r['model'].far(r['x'], d) for k, r in runs.items() if own(*k)})
            for pl, d in cuts()[1].items()}


def fig_rcs(data, width=18):
    """Bistatic RCS of the series and the cut MoM; error |F - F_series|/max|F_series| of each form and case; data:
    rcs_data."""
    from matplotlib.figure import Figure
    ang, _ = cuts()
    db = lambda F: 10*np.log10(rcs(F))
    fig = Figure(figsize=(width, 7.5*width/18))
    axs = fig.subplots(2, 4, sharex=True)
    for i, (pl, (R, F)) in enumerate(data.items()):
        a = axs[i, 0]
        a.plot(ang, db(R), color='#191919', lw=3, alpha=0.35, label='series')
        for ie, ls in zip(IES, ('-', '--', ':')):
            a.plot(ang, db(F['cut', 'PMCHWT']), ls, color=COLOUR[ie], lw=1.8, label=f'{ie}, cut')
        a.set(ylabel=f"{pl}-plane ({'xz' if pl == 'E' else 'yz'}): RCS [dBsm]", title='bistatic RCS')
        a.legend(fontsize=8)
        for j, case in enumerate(CASES):
            a = axs[i, 1 + j]
            for ie, lw, ls in zip(IES, (4, 2.2, 1.4), ('-', '-', '--')):
                key = (case, ie if own(case, ie) else 'PMCHWT')
                if key in F:
                    e = np.linalg.norm(F[key] - R, axis=1)/np.linalg.norm(R, axis=1).max()
                    a.semilogy(ang, np.maximum(e, 1e-7), ls, color=COLOUR[ie], lw=lw, label=ie)
            a.set(title=f'error to the series: {case}', ylim=(1e-5, 3e-2))
            a.legend(fontsize=8)
    for a in axs.ravel():
        a.grid(alpha=0.25)
        a.set_xticks(range(-180, 181, 90))
    for a in axs[1]:
        a.set_xlabel('angle from +z [deg]')
    fig.tight_layout()
    return fig


def fig_convergence(res, width=None):
    """Far error against the series and junction term (cut against uncut, same rows) by level."""
    from matplotlib.figure import Figure
    kinds = sorted({k[2][:2] for k in res})
    width = width or 7*len(kinds) + 2
    fig = Figure(figsize=(width, 4.6*width/(7*len(kinds) + 2)))
    axs = fig.subplots(1, 2*len(kinds), squeeze=False)
    style = dict(zip(CASES, (':', '-', '--')))
    for j, (c, p) in enumerate(kinds):
        levels = sorted({k[2][2] for k in res if k[2][:2] == (c, p)})
        for i, key in enumerate(('far', 'junc')):
            a = axs[0, 2*j + i]
            for case in CASES[i:]:
                for ie, ms in zip(IES, (11, 7, 4)):
                    if (case, ie, (c, p, levels[0])) in res:
                        a.semilogy(levels, [res[case, ie, (c, p, l)][key] for l in levels], style[case],
                                   marker=MARK[ie], ms=ms, color=COLOUR[ie], lw=2, label=f'{ie}, {case}')
            a.set(xticks=levels, xlabel='mesh level', ylabel='relative L2, far field',
                  title=('error to the series' if i == 0 else 'junction term: cut to uncut')
                  + f"\n{'curved' if c else 'flat'}, p = {p}")
            a.grid(alpha=0.25, which='both')
    fig.legend(*axs[0, 0].get_legend_handles_labels(), loc='lower center', ncol=4, fontsize=8)
    fig.tight_layout(rect=(0, 0.12, 1, 1))
    return fig


def near(r, pts, ok):
    """E of the run r at the points ok, else nan."""
    m, R = r['model'], np.linalg.norm(pts, axis=1)
    E = np.full(pts.shape, np.nan, complex)
    reg = np.where(R > 1, 0, np.where(pts[:, 2] > 0, 1, 2) if len(m.k) > 2 else 1)
    for g in np.unique(reg[ok]):
        s = ok & (reg == g)
        E[s] = m.fields(r['x'], pts[s], g, (ju.PW,) if g == 0 else ())[0]
    return E


def near_data(runs, ref, n):
    """Axis (n,) and per plane (title, y label, E of the series, E of the runs SHOW) on n x n points, nan inside the
    core, closer than gap to a sphere and closer than cut to the cut.
    Planes y = 0.01 and z = 0.03 (just above the cut)."""
    gap, cut = 0.02, 0.015
    a = np.linspace(-1.4, 1.4, n)
    A, B = np.meshgrid(a, a)
    out = []
    for nm, yl, x in (('xz plane, y = 0.01', 'z', (A, 0.01 + 0*A, B)),
                      ('z = 0.03, above the cut', 'y', (A, B, 0.03 + 0*A))):
        pts = np.stack(x, -1).reshape(-1, 3)
        R = np.linalg.norm(pts, axis=1)
        ok = (R > RC + gap) & (np.abs(R - 1) > gap) & ((R > 1) | (np.abs(pts[:, 2]) > cut))
        S = np.full(pts.shape, np.nan, complex)
        S[ok] = ref.fields(pts[ok])[0]
        out.append((nm, yl, S, [near(runs[key], pts, ok) for _, key in SHOW]))
    return a, out


def fig_near(data, width=22):
    """|E| of the series and the error of the forms in two planes; data: near_data."""
    from matplotlib.figure import Figure
    a, planes = data
    A, B = np.meshgrid(a, a)
    fig = Figure(figsize=(width, 8.4*width/22))
    axs = fig.subplots(2, 5)
    t = np.linspace(0, 2*np.pi, 200)
    for i, (nm, yl, S, forms) in enumerate(planes):
        s = np.linalg.norm(S, axis=1)
        for j, ((ttl, _), E) in enumerate(zip(SHOW, forms)):
            if j == 0:
                im = axs[i, 0].pcolormesh(A, B, s.reshape(A.shape), cmap='Blues', shading='auto', rasterized=True)
                axs[i, 0].set_title(f'|E| series, {nm}')
                fig.colorbar(im, ax=axs[i, 0], shrink=0.8)
            e = np.linalg.norm(E - S, axis=1)/np.nanmax(s)
            im = axs[i, 1 + j].pcolormesh(A, B, np.log10(np.maximum(e, 1e-9)).reshape(A.shape), vmin=-5, vmax=-1,
                                          cmap='Oranges', shading='auto', rasterized=True)
            axs[i, 1 + j].set_title(f'log10 error, {ttl}', fontsize=10)
            fig.colorbar(im, ax=axs[i, 1 + j], shrink=0.8)
        for j, b in enumerate(axs[i]):
            for R in (1, RC):
                b.plot(R*np.cos(t), R*np.sin(t), color='#191919', lw=0.8)
            if i == 0 and j > 1:                                 # the cut
                b.plot([-1, -RC, np.nan, RC, 1], [0]*5, color='#191919', lw=0.8)
            b.set(aspect='equal', xlabel='x', ylabel=yl)
    fig.tight_layout()
    return fig


def fig_sweep(sw, width=15):
    from matplotlib.figure import Figure
    fig = Figure(figsize=(width, width/2))
    axs = fig.subplots(2, 3, sharex=True, sharey='row')
    for j, case in enumerate(CASES):
        for ie, lw, ls in zip(IES, (4, 2.2, 1.4), ('-', '-', '--')):
            if (case, ie) in sw:
                v = sw[case, ie]
                for i in (0, 1):
                    axs[i, j].semilogy(v[:, 0], v[:, 1 + i], ls, color=COLOUR[ie], lw=lw, label=ie)
        axs[0, j].set_title(case)
        axs[1, j].set_xlabel('k0 (outer radius 1)')
        for i in (0, 1):
            axs[i, j].grid(alpha=0.25, which='both')
            axs[i, j].legend(fontsize=8)
    axs[0, 0].set_ylabel('far error to the series')
    axs[1, 0].set_ylabel('condition number (scaled Z)')
    fig.tight_layout()
    return fig


def document(R, res, runs, sw, far, maps, level):
    """Report: the table res, runs of the finest curved mesh, sweep sw on level, rcs_data far, near_data maps."""
    r, plain = runs['cut', 'PMCHWT'], runs['uncut', 'PMCHWT']
    for k, v in (('far error, cut', f"{r['far']:.1e}"), ('far error, uncut', f"{plain['far']:.1e}"),
                 ('junction term', f"{r['junc']:.1e}"), ('unknowns, cut', r['N'])):
        R.key(k, v)
    R.section('Geometry and mesh')
    R.figure(fig_mesh(r, RC, 10), 'Section, mesh back half, core and cut annulus')
    R.surface(r['model'], r['x'], 'Mesh, -y half cut away, and electric current on the outer surface', cut=(0, -1, 0))
    R.model(r['model'])
    R.section('Results')
    R.table(('case', 'rows', 'triangles', 'p', 'level', 'N', 'far error', 'junction term', 'reciprocity'),
            [(c, ie, 'curved' if m[0] else 'flat', m[1], m[2], q['N'], f"{q['far']:.2e}",
              f"{q['junc']:.1e}" if c != 'uncut' else '-',
              f"{q['rec']:.1e}") for (c, ie, m), q in res.items()],
            'Far error: to the series; junction term: cut to uncut with the same rows (relative L2)')
    R.figure(fig_convergence(res, 13), 'Convergence with the mesh level')
    R.figure(fig_rcs(far, 13), 'Bistatic RCS and error of each form')
    R.figure(fig_near(maps, 16), 'Near electric field of the series and error of each form')
    R.figure(fig_sweep(sw, 10), f'Wavenumber sweep, flat p = 1, level {level}')
    R.runtime([(f'{ie}, {c}', q['N'], q['times']) for (c, ie), q in runs.items() if own(c, ie)])


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('out', nargs='?', default=os.path.join(HERE, os.pardir, os.pardir, 'reports', 'junction_plots'),
                    help='folder for the PNG files and table.json; default reports/junction_plots')
    ap.add_argument('--core', default='pec', choices=('pec', 'ibc'))
    ap.add_argument('--fast', action='store_true', help='coarse meshes and grids')
    rp.option(ap, 'junction_plots', phase=True)
    a = ap.parse_args(argv)
    R = rp.start(a.report, 'junction_plots', 'PMCHWT, PS and CPS on the cut coated sphere', argv, phase=a.phase)
    os.makedirs(a.out, exist_ok=True)
    en.threads(0)
    top = 1 if a.fast else 2
    res = table([(0, 1, l) for l in range(1, top + 2)] + [(1, 2, l) for l in range(1, top + 1)], a.core)
    runs = {k[:2]: r for k, r in res.items() if k[2] == (1, 2, top)}
    ref = ju.reference(core=a.core)
    sw = sweep((2.7, 2.8) if a.fast else np.round(np.arange(2.0, 3.301, 0.05), 3), a.core, top)
    far, maps = rcs_data(runs, ref), near_data(runs, ref, 21 if a.fast else 141)
    for name, fig in dict(mesh=fig_mesh(runs['cut', 'PMCHWT'], RC), rcs=fig_rcs(far),
                          convergence=fig_convergence(res), near=fig_near(maps), sweep=fig_sweep(sw)).items():
        fig.savefig(os.path.join(a.out, name + '.png'), dpi=130)
    with open(os.path.join(a.out, 'table.json'), 'w') as f:
        json.dump([dict(case=c, ie=ie, curved=bool(m[0]), p=m[1], level=m[2], N=r['N'], far=r['far'],
                        junction_term=r['junc'], reciprocity=r['rec']) for (c, ie, m), r in res.items()]
                  + [dict(case=c, ie=ie, k0=v[0], far=v[1], cond=v[2]) for (c, ie), s in sw.items()
                     for v in s.tolist()],
                  f, indent=0)
    if R:
        document(R, res, runs, sw, far, maps, top)
        R.write()
    print('\n'.join(sorted(f for f in os.listdir(a.out) if f.endswith('.png'))))
    return 0


if __name__ == '__main__':
    sys.exit(main())
