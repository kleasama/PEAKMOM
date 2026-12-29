"""Layered sphere benchmark: concentric layers, dielectric, PEC, PMC or IBC core, plane wave and dipoles, MoM on
the mom_core region model against the exact series.  e^{-iwt}; lengths in units of 1/k0.

Spec (JSON-like dict; the GUI writes the same):
    k0                    free-space wavenumber
    background            (eps, mu) of the exterior
    layers                outer to inner: {r, eps, mu, level, sheet}; the innermost may be {r, material:
                          'pec'|'pmc'|'ibc', z, level}; z (IBC Zs) and sheet (GIBC 2 x 2 Z) as the law of a case face
    form, alpha           core equation: EFIE, MFIE or CFIE (alpha EFIE + eta (1 - alpha) MFIE; dual for PMC)
    geo, p, order         'flat' | 'curved', RT degree, 0 frozen | -1 fast
    mesher, n             'icosphere' (level per layer) | 'gmsh' (mesh_core, n elements per wavelength, snapped)
    sources               {type: 'plane', theta, phi, pol (deg)} | {type: 'dipole', kind: 'e'|'m', rho, phi (deg),
                          z, p: [px, py, pz], amp}
python3 layered.py                        default case, flat
python3 layered.py --geo curved --p 2     options: --help
python3 layered.py --mesh mesh.png        mesh view only (needs matplotlib)
python3 layered.py --mesher gmsh --n 10   gmsh mesh (needs gmsh)
python3 layered.py --report               PDF report (mom_core/report.py)
"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, os.pardir, 'mom_core'), os.path.join(HERE, os.pardir, 'mesh_core')]
import cli
import engine as en
import model as mo
import layered_plots as lp
import series as se
import view
from case import law_in, law_out
from geometry import icosphere

DEFAULT = dict(k0=2.0, background=(1, 1),
               layers=[dict(r=1.0, eps=2.5, mu=1.0, level=2), dict(r=0.6, material='pec', level=2)],
               form='CFIE', alpha=0.5, geo='flat', p=1, order=0, mesher='icosphere', n=10,
               sources=[dict(type='plane', theta=0, phi=0, pol=0),
                        dict(type='dipole', kind='e', rho=0.8, phi=90, z=0.0, p=[0, 0, 1], amp=1.0)])


class LayeredSphere:
    """Checked spec with its model, exact series and errors.  Attributes:

    spec, k0         full spec (DEFAULT filled in) and free-space wavenumber
    radii, media     outer to inner radii; (eps, mu) of region 0 (outside), 1, ...
    core             material of the innermost layer, None if dielectric
    z, zs, sheets    face laws per layer; Zs of an IBC core; GIBC sheet per interface for the series
    sources          PlaneWave and Dipole objects
    """
    def __init__(self, spec):
        s = {**DEFAULT, **spec}
        self.spec, self.k0 = s, s['k0']
        L = s['layers']
        if not all(a['r'] > b['r'] for a, b in zip(L, L[1:])):
            raise ValueError('radii must decrease')
        if not all('material' not in a for a in L[:-1]):
            raise ValueError('only the innermost layer may be PEC or PMC')
        self.core = L[-1].get('material')
        if 'sheet' in L[-1] and self.core:
            raise ValueError('sheet: dielectric layers only')
        z = {i: law_in(a[q]) for i, a in enumerate(L) for q in ('z', 'sheet') if q in a}
        self.z = z                                       # face impedance per layer: number, 2 x 2 or Stack
        self.zs = z.get(len(L) - 1, 0) if self.core == 'ibc' else 0
        self.zs = self.zs.zs(self.k0) if isinstance(self.zs, mo.Stack) else self.zs
        self.radii = [a['r'] for a in L]
        self.media = [tuple(complex(v) for v in s['background'])] + [
            (complex(a['eps']), complex(a.get('mu', 1.0))) for a in L if 'material' not in a]
        self.sheets = {i + 1: v.z(self.k0, self.media[i + 1]) if isinstance(v, mo.Stack) else np.asarray(v)
                       for i, v in z.items() if 'sheet' in L[i]}   # Stack de-embedded by the inner medium
        self.sources = []
        for q in s['sources']:
            if q['type'] == 'plane':
                self.sources.append(mo.PlaneWave(*mo.frame(q['theta'], q['phi'], q['pol'])))
            else:
                f = np.radians(q['phi'])
                r0 = np.array([q['rho']*np.cos(f), q['rho']*np.sin(f), q.get('z', 0.0)])
                self.sources.append(mo.Dipole(r0, [complex(v) for v in q['p']], q['kind'], complex(q.get('amp', 1.0)),
                                              self.region(r0)))
        if not all(src.region < len(self.media) for src in self.sources):
            raise ValueError('a dipole sits in the conducting core')

    def region(self, x):
        return int(np.sum(np.linalg.norm(x) < np.array(self.radii)))

    def surface(self, r, level):
        P, T = icosphere(level)
        s = self.spec
        if s['geo'] == 'flat':
            return en.flat(r*P, T, s['p'])
        return en.curved(r*P, T, s['p'], lambda m: r*m/np.linalg.norm(m, axis=1)[:, None])

    def model(self):
        s = self.spec
        if s['mesher'] == 'gmsh':
            return self.gmsh_case().model()[0]
        m = mo.Model(self.k0, self.media)
        for i, a in enumerate(s['layers']):
            S = self.surface(a['r'], a['level'])
            m.add(S, self.face(i))
        return m

    def face(self, i):
        """Face of layer i: core PEC, PMC or GIBC (opaque Zs), GIBC sheet (two-port), else PEN."""
        a, s = self.spec['layers'][i], self.spec
        if 'material' in a:
            return mo.Face(a['material'].upper().replace('IBC', 'GIBC'), i, -1, s['form'], s['alpha'], self.z.get(i))
        if 'sheet' not in a:
            return mo.Face('PEN', i, i + 1)
        z = self.z[i]
        return mo.Face('GIBC', i, i + 1, law=z if isinstance(z, mo.Stack) else z*np.ones((2, 2)))   # R: resistive

    def gmsh_case(self):
        """Case by mesh_core: one STL solid per layer (icosphere level 3), snapped to its sphere."""
        import mesh as me
        s = self.spec
        P, T = icosphere(3)
        L = s['layers']
        faces = {}
        for i, a in enumerate(L):
            F = self.face(i)
            faces['L%d' % i] = dict(type=F.type, plus=F.plus, minus=F.minus, ie=F.ie, alpha=F.alpha,
                                    law=law_out(F.law), snap=dict(sphere=[0, 0, 0, a['r']]))
        regions = [dict(name='r%d' % r, eps=repr(complex(e)), mu=repr(complex(u)))
                   for r, (e, u) in enumerate(self.media)]
        return me.solids({'L%d' % i: a['r']*P[T] for i, a in enumerate(L)},
                         dict(k0=self.k0, p=s['p'], curved=s['geo'] == 'curved', n=s['n'],
                              regions=regions, faces=faces))

    def solve(self, threads=0):
        """MoM solution; returns (model, x, times)."""
        en.threads(threads)                              # engine and solve
        t = [time.perf_counter()]
        m = self.model()
        t.append(time.perf_counter())
        Z = m.fill(self.spec['order'], threads)
        t.append(time.perf_counter())
        b = m.rhs(self.sources, self.spec['order'], threads)
        t.append(time.perf_counter())
        x = en.solve(Z, b)                           # LU in place: peak Z
        t.append(time.perf_counter())
        return m, x, cli.times(t)

    def fields(self, m, x, pts, threads=0):
        """MoM E (P, 3) at pts by region; zero in a conducting core."""
        reg = np.array([self.region(p) for p in pts])
        E = np.zeros((len(pts), 3), complex)
        for r in np.unique(reg):
            if r < len(self.media):
                sel = reg == r
                E[sel] = m.fields(x, pts[sel], r, self.sources, self.spec['order'], threads)[0]
        return E

    def reference(self):
        return se.Layered(self.k0, self.radii, self.media, self.core, self.sources, zs=self.zs, sheets=self.sheets)

    def probes(self, n=6):
        """Points mid-way in each region (exterior: 1.5 r_1), n directions, away from the dipoles."""
        rng = np.random.default_rng(7)
        u = rng.normal(size=(n, 3))
        u /= np.linalg.norm(u, axis=1)[:, None]
        r = [1.5*self.radii[0]] + [0.5*(a + b) for a, b in zip(self.radii, self.radii[1:])]
        if not self.core:
            r.append(0.5*self.radii[-1])
        pts = np.concatenate([u*x for x in r])
        far = [np.linalg.norm(pts - s.r0, axis=1) > 0.1*self.radii[-1] for s in self.sources if hasattr(s, 'r0')]
        return pts[np.all(far, 0)] if far else pts

    def exact(self):
        """Series values of run: far field on mo.directions(), probes where the series is converged, E there.  They do
        not depend on the mesh, p or the equation."""
        ref, pts = self.reference(), self.probes()
        pts = pts[ref.tail(pts) <= se.TAIL]              # a source in a thin layer: no converged series there
        return ref.far(mo.directions()[0]), pts, ref.fields(pts)[0]

    def run(self, threads=0, exact=None):
        """Errors of the far field (relative L2 over the sphere) and of E at the probes (max over max); exact: result
        of exact() for equal layers, media and sources (None: computed here; not in the times)."""
        Fr, pts, Er = exact or self.exact()
        m, x, t = self.last = self.solve(threads)            # kept for a report
        t0 = time.perf_counter()
        d, w = mo.directions()
        far = se.far_error(m.far(x, d, 0, self.spec['order'], threads), Fr, w)
        E = self.fields(m, x, pts, threads)
        near = np.abs(E - Er).max()/np.abs(Er).max() if len(pts) else np.nan
        return dict(geo=self.spec['geo'], p=self.spec['p'], core=self.core or '-',
                    form=self.spec['form'] if self.core else '-', N=m.N, far=far, near=float(near),
                    times=dict(t, post=time.perf_counter() - t0))


def mesh(spec, png):
    """Mesh view of the spec's model, the -y half cut away, to png."""
    from matplotlib.figure import Figure
    fig = Figure(figsize=(6, 6), layout='constrained')
    ax = fig.add_subplot(projection='3d')
    view.draw(ax, LayeredSphere(spec).model(), cut=(0, -1, 0))
    ax.view_init(elev=20, azim=-80)
    fig.savefig(png, dpi=110)


def document(R, ls, res):
    """Report of the runs res; figures of the last one, ls."""
    m, x, _ = ls.last
    r, v = res[-1], lp.views(ls, m, x, 61, threads=R.threads)
    for k, val in (('far-field error', f"{r['far']:.1e}"), ('near-field error', f"{r['near']:.1e}"),
                   ('$k_0 r_1$', f'{ls.k0*ls.radii[0]:.3g}'), ('unknowns', r['N'])):
        R.key(k, val)
    R.section('Geometry and mesh')
    R.surface(m, x, 'Mesh of the last run, -y half cut away, and electric current on the outer surface', cut=(0, -1, 0),
              face=True)
    R.model(m)
    R.section('Results')
    R.table(('geometry', 'p', 'core', 'equation', 'N', 'far error', 'near error'),
            [(q['geo'], q['p'], q['core'], q['form'], q['N'], f"{q['far']:.2e}", f"{q['near']:.2e}") for q in res],
            'Errors against the exact series: far field (relative L2), near E (maximum at the probes)')
    for name, h, cap in (('far', 3, 'Far field in two cuts, MoM against the series'),
                         ('map', 2.6, '|E| in the xz plane: series, MoM, difference relative to the maximum'),
                         ('line', 2.6, '|E| on the x axis; vertical lines: layer radii; no MoM points '
                          'within 3 % of a radius')):
        fig = R.canvas(7, h)
        if name == 'line':
            v['E'][:, np.any([abs(abs(v['u']) - q) < 0.03*q for q in ls.radii], 0)] = np.nan
        lp.plot(fig, v, name)
        R.figure(fig, cap)
    R.runtime([(f"{q['geo']} p{q['p']} {q['form']}, N {q['N']}", q['N'], q['times']) for q in res])


def main(argv=None):
    ap = cli.parser(__doc__, 'layered')
    ap.set_defaults(order=None)                          # None: order of the spec
    ap.add_argument('--spec', help='JSON file with the spec (default: the built-in case)')
    ap.add_argument('--geo', help='flat, curved or both: flat,curved')
    ap.add_argument('--p', help='RT degree(s), e.g. 1,2')
    ap.add_argument('--levels', help='icosphere level of every layer, e.g. 1,2')
    ap.add_argument('--mesher', choices=('icosphere', 'gmsh'), help='mesh: icosphere levels or gmsh (needs gmsh)')
    ap.add_argument('--n', type=float, help='gmsh: elements per wavelength')
    ap.add_argument('--form', help='core equation(s): EFIE,MFIE,CFIE')
    ap.add_argument('--core', help='innermost layer: pec, pmc or a dielectric eps (e.g. 4)')
    ap.add_argument('--mesh', help='write the mesh view of the first case to this PNG and stop')
    a = ap.parse_args(argv)
    spec = dict(DEFAULT)
    if a.spec:
        with open(a.spec) as f:
            spec.update(json.load(f))
    if a.core:
        inner = dict(spec['layers'][-1])
        inner.pop('material', None)
        inner.update(dict(material=a.core) if a.core in ('pec', 'pmc') else dict(eps=complex(a.core).real, mu=1.0))
        spec['layers'] = spec['layers'][:-1] + [inner]
    if a.order is not None:
        spec['order'] = a.order
    spec.update({k: v for k, v in (('mesher', a.mesher), ('n', a.n)) if v is not None})
    if a.mesh:
        lv = a.levels.split(',')[0] if a.levels else None
        mesh(dict(spec, geo=(a.geo or spec['geo']).split(',')[0], p=int((a.p or str(spec['p'])).split(',')[0]),
                  layers=[dict(x, level=int(lv)) if lv else x for x in spec['layers']]), a.mesh)
        return 0
    R = cli.start(a, argv, 'layered', 'Layered sphere against the exact series')
    res, exact = [], None
    cli.header(('geo', 'p', 'core', 'form', 'N', 'far err', 'near err', 'fill s', 'rhs s', 'solve s'))
    for g in (a.geo or spec['geo']).split(','):
        for p in map(int, (a.p or str(spec['p'])).split(',')):
            for lv in (a.levels.split(',') if a.levels else [None]):
                for form in (a.form or spec['form']).split(','):
                    s = dict(spec, geo=g, p=p, form=form)
                    if lv is not None:
                        s['layers'] = [dict(x, level=int(lv)) for x in spec['layers']]
                    ls = LayeredSphere(s)
                    exact = exact or ls.exact()              # one series for all runs
                    r = ls.run(a.threads, exact)
                    res.append(r)
                    cli.row((g, p, r['core'], r['form'], r['N'], f"{r['far']:.2e}", f"{r['near']:.2e}",
                             *(f"{r['times'][s]:.2f}" for s in ('fill', 'rhs', 'solve'))))
    if R:
        document(R, ls, res)
        R.write()
    return cli.finish(a, 'layered', argv, res, ('geo', 'p', 'core', 'form', 'N', 'far', 'near', 'times'))


if __name__ == '__main__':
    sys.exit(main())
