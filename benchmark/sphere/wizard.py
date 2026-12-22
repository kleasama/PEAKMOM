"""Sphere benchmark wizard: build a layered sphere, run MoM and the exact series, plot RCS and near fields.
Units: GHz and mm; e^{-iwt} (loss: Im eps > 0).  Needs tkinter and matplotlib (the computation does not).

python3 wizard.py                         the window
python3 wizard.py --spec s.json --png r.png   no window: run the spec, save the plots
"""
import argparse
import json
import os
import queue
import sys
import threading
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
    out['far_err'] = float(np.sqrt(w @ np.sum(abs(F - Fr)**2, 1)/(w @ np.sum(abs(Fr)**2, 1))))
    progress('near fields')
    R = 1.5*ls.radii[0]
    u, v, pts = plane_points(R, int(grid), plane)
    reg = np.array([ls.region(p) for p in pts])
    E = np.zeros((len(pts), 3), complex)
    for r in np.unique(reg):
        if r < len(ls.media):
            sel = reg == r
            E[sel] = m.fields(x, pts[sel], r, ls.sources, ls.spec['order'], threads)[0]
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


# ---- window

def window(spec=None, loop=True):
    import tkinter as tk
    from tkinter import filedialog, messagebox, ttk
    from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
    from matplotlib.figure import Figure

    class Wizard(tk.Tk):
        def __init__(self, g):
            super().__init__()
            self.title('PEAKMOM sphere benchmark wizard')
            self.g, self.res = json.loads(json.dumps(g)), None
            nb = ttk.Notebook(self)
            nb.pack(fill='both', expand=True)
            self.nb = nb
            self.tab_problem(nb)
            self.tab_sources(nb)
            self.tab_advanced(nb)
            self.tab_results(nb)
            bar = ttk.Frame(self)
            bar.pack(fill='x')
            for t, c in (('Run', self.run), ('Load spec', self.load), ('Save spec', self.save)):
                ttk.Button(bar, text=t, command=c).pack(side='left', padx=3, pady=3)
            self.status = tk.StringVar(value='Set the problem, then Run.')
            ttk.Label(bar, textvariable=self.status).pack(side='left', padx=8)
            self.refresh()

        # -- helpers
        def field(self, parent, label, var, row, col=0, width=10, values=None):
            ttk.Label(parent, text=label).grid(row=row, column=col, sticky='w', padx=3, pady=2)
            w = (ttk.Combobox(parent, textvariable=var, values=values, width=width - 2, state='readonly') if values
                 else ttk.Entry(parent, textvariable=var, width=width))
            w.grid(row=row, column=col + 1, sticky='w', padx=3, pady=2)
            return w

        def table(self, parent, cols, height, pick):
            """Row table with headings; selecting a row calls pick."""
            t = ttk.Treeview(parent, columns=cols, show='headings', height=height)
            for c in cols:
                t.heading(c, text=c)
                t.column(c, width=80)
            t.bind('<<TreeviewSelect>>', pick)
            return t

        def buttons(self, parent, row, items, label):
            """Row of Add, Update selected, Remove selected buttons for one kind of item."""
            f = ttk.Frame(parent)
            f.grid(row=row, column=0, columnspan=4, sticky='w')
            for t, c in zip(('Add ' + label, 'Update selected', 'Remove selected'), items):
                ttk.Button(f, text=t, command=c).pack(side='left', padx=2)

        def tab_problem(self, nb):
            f = ttk.Frame(nb)
            nb.add(f, text='Problem')
            left = ttk.Frame(f)
            left.pack(side='left', fill='both', expand=True, padx=6, pady=6)
            self.freq = tk.StringVar(value=str(self.g['freq']))
            self.bg = [tk.StringVar(value=v) for v in self.g['background']]
            self.field(left, 'frequency [GHz]', self.freq, 0)
            self.field(left, 'background eps_r', self.bg[0], 1)
            self.field(left, 'background mu_r', self.bg[1], 2)
            cols = ('r [mm]', 'material', 'eps_r', 'mu_r', 'Zs [ohm]', 'sheet', 'level')
            self.tree = self.table(left, cols, 6, self.pick_layer)
            self.tree.grid(row=3, column=0, columnspan=4, pady=6)
            self.lv = {k: tk.StringVar(value=v) for k, v in (('r', '5'), ('material', 'dielectric'), ('eps', '2'),
                                                              ('mu', '1'), ('z', ''), ('sheet', ''), ('level', '2'))}
            self.field(left, 'radius [mm]', self.lv['r'], 4)
            self.field(left, 'material', self.lv['material'], 5, values=MATERIALS)
            self.field(left, 'eps_r (loss: Im > 0)', self.lv['eps'], 6)
            self.field(left, 'mu_r', self.lv['mu'], 7)
            self.field(left, 'IBC core Zs [ohm]', self.lv['z'], 8)
            self.field(left, 'sheet: R or eps,mu,S/m,mm;..', self.lv['sheet'], 9, width=24)
            self.field(left, 'icosphere level', self.lv['level'], 10, values=('0', '1', '2', '3', '4'))
            self.buttons(left, 11, (self.add_layer, self.update_layer, self.remove_layer), 'layer')
            self.form = tk.StringVar(value=self.g['form'])
            self.field(left, 'PEC/PMC/IBC core equation', self.form, 12, values=FORMS)
            ttk.Label(left, text='Layers run outer to inner; only the innermost may be PEC, PMC or IBC. Sheet: GIBC '
                      'on the layer surface.').grid(row=13, column=0, columnspan=4, sticky='w')
            self.canvas = tk.Canvas(f, width=300, height=300, bg='white')
            self.canvas.pack(side='right', padx=6, pady=6)

        def tab_sources(self, nb):
            f = ttk.Frame(nb)
            nb.add(f, text='Sources')
            pw = self.g['plane_wave']
            self.pw_on = tk.BooleanVar(value=pw['on'])
            ttk.Checkbutton(f, text='plane wave', variable=self.pw_on, command=self.refresh).grid(
                row=0, column=0, sticky='w', padx=3)
            self.pw = {k: tk.StringVar(value=str(pw[k])) for k in ('theta', 'phi', 'pol')}
            for i, (k, t) in enumerate((('theta', 'direction theta [deg]'), ('phi', 'direction phi [deg]'),
                                        ('pol', 'polarisation from theta-hat [deg]'))):
                self.field(f, t, self.pw[k], i + 1).bind('<FocusOut>', lambda e: self.sketch())
            cols = ('kind', 'rho [mm]', 'phi [deg]', 'z [mm]', 'p (x,y,z)', 'amp')
            self.dtree = self.table(f, cols, 5, self.pick_dipole)
            self.dtree.grid(row=4, column=0, columnspan=4, pady=6, padx=3)
            self.dv = {k: tk.StringVar(value=v) for k, v in (('kind', 'e'), ('rho', '8'), ('phi', '0'), ('z', '0'),
                                                              ('p', '0,0,1'), ('amp', '1'))}
            for i, (k, t) in enumerate((('kind', 'kind (e electric, m magnetic)'), ('rho', 'rho [mm]'),
                                        ('phi', 'azimuth phi [deg]'), ('z', 'z [mm] (0: equator)'),
                                        ('p', 'moment p (complex: 1,1j,0)'), ('amp', 'amplitude [A mm or V mm]'))):
                self.field(f, t, self.dv[k], 5 + i, values=('e', 'm') if k == 'kind' else None)
            self.buttons(f, 11, (self.add_dipole, self.update_dipole, self.remove_dipole), 'dipole')

        def tab_advanced(self, nb):
            f = ttk.Frame(nb)
            nb.add(f, text='Advanced')
            self.adv = {k: tk.StringVar(value=str(self.g[k])) for k in ('geo', 'p', 'order', 'alpha', 'threads',
                                                                         'grid', 'plane')}
            for i, (k, t, vals) in enumerate((('geo', 'triangles', GEOS), ('p', 'basis degree p', ('1', '2', '3')),
                                              ('order', 'quadrature (0 frozen, -1 fast)', ('0', '-1')),
                                              ('alpha', 'CFIE alpha', None), ('threads', 'engine and solve threads (0: all)', None),
                                              ('grid', 'near-field grid points per side', None),
                                              ('plane', 'near-field plane', ('xz', 'xy')))):
                self.field(f, t, self.adv[k], i, values=vals)

        def tab_results(self, nb):
            f = ttk.Frame(nb)
            nb.add(f, text='Results')
            top = ttk.Frame(f)
            top.pack(fill='x')
            self.view = tk.StringVar(value='far')
            for v, t in (('far', 'bistatic RCS / far field'), ('line', 'near field, line'), ('map', 'near field, map'),
                         ('mesh', 'mesh')):
                ttk.Radiobutton(top, text=t, value=v, variable=self.view, command=self.draw).pack(side='left', padx=4)
            self.info = tk.StringVar(value='')
            ttk.Label(f, textvariable=self.info).pack(fill='x', padx=4)
            import matplotlib
            matplotlib.rcParams['font.size'] = 8
            self.fig = Figure(figsize=(9, 4.5), layout='constrained')
            self.figcanvas = FigureCanvasTkAgg(self.fig, master=f)
            self.figcanvas.get_tk_widget().pack(fill='both', expand=True)

        # -- layers and dipoles
        def layer_row(self, a):
            return (a['r'], a['material'], a['eps'], a['mu'], a.get('z', ''), a.get('sheet', ''), a['level'])

        def pick(self, tree, key, forms):
            """Copy the selected row of g[key] into the entry variables forms."""
            sel = tree.selection()
            if sel:
                a = self.g[key][tree.index(sel[0])]
                for k in forms:
                    forms[k].set(str(a.get(k, '')))

        def store(self, tree, key, row):
            """Append row to g[key], or replace the selected one (tree given); layers stay outer to inner."""
            if tree is None:
                self.g[key].append(row)
            else:
                sel = tree.selection()
                if not sel:
                    return
                self.g[key][tree.index(sel[0])] = row
            if key == 'layers':
                self.g[key].sort(key=lambda a: -a['r'])
            self.refresh()

        def remove(self, tree, key):
            for s in tree.selection()[::-1]:
                del self.g[key][tree.index(s)]
            self.refresh()

        def pick_layer(self, _=None):
            self.pick(self.tree, 'layers', self.lv)

        def layer_form(self):
            return {k: (float(v.get()) if k == 'r' else int(v.get()) if k == 'level' else v.get())
                    for k, v in self.lv.items()}

        def add_layer(self):
            self.store(None, 'layers', self.layer_form())

        def update_layer(self):
            self.store(self.tree, 'layers', self.layer_form())

        def remove_layer(self):
            self.remove(self.tree, 'layers')

        def pick_dipole(self, _=None):
            self.pick(self.dtree, 'dipoles', self.dv)

        def dipole_form(self):
            return {k: (float(v.get()) if k in ('rho', 'phi', 'z') else v.get()) for k, v in self.dv.items()}

        def add_dipole(self):
            self.store(None, 'dipoles', self.dipole_form())

        def update_dipole(self):
            self.store(self.dtree, 'dipoles', self.dipole_form())

        def remove_dipole(self):
            self.remove(self.dtree, 'dipoles')

        # -- state
        def collect(self):
            g = self.g
            g['freq'], g['background'], g['form'] = float(self.freq.get()), [v.get() for v in self.bg], self.form.get()
            g['plane_wave'] = dict(on=self.pw_on.get(), **{k: float(v.get()) for k, v in self.pw.items()})
            for k, v in self.adv.items():
                g[k] = v.get() if k in ('geo', 'plane') else float(v.get()) if k == 'alpha' else int(v.get())
            return g

        def refresh(self):
            for t, rows in ((self.tree, [self.layer_row(a) for a in self.g['layers']]),
                            (self.dtree, [tuple(d[k] for k in ('kind', 'rho', 'phi', 'z', 'p', 'amp'))
                                          for d in self.g['dipoles']])):
                t.delete(*t.get_children())
                for r in rows:
                    t.insert('', 'end', values=r)
            self.sketch()

        def sketch(self):
            """Cross-section (xz plane): layers, dipoles (dots at their x, z), plane-wave arrow."""
            c, W = self.canvas, 300
            c.delete('all')
            L = self.g['layers']
            if not L:
                return
            s = 0.4*W/max(a['r'] for a in L)
            for a in L:
                r = a['r']*s
                col = dict(pec='#9a9a9a', pmc='#e8a33d', ibc='#b87333').get(a['material'])
                if col is None:
                    e = abs(complex(a['eps']))
                    col = '#%02x%02xff' % (max(60, 235 - int(25*e)), max(90, 245 - int(20*e)))
                sh = bool(str(a.get('sheet', '')).strip())
                c.create_oval(W/2 - r, W/2 - r, W/2 + r, W/2 + r, fill=col, outline='#c03030' if sh else 'black',
                              width=3 if sh else 1)
                c.create_text(W/2 + r*0.71, W/2 - r*0.71, text=f"{a['r']:g}", anchor='sw', font=('TkDefaultFont', 8))
            for d in self.g['dipoles']:
                f = np.radians(float(d['phi']))
                x, z = float(d['rho'])*np.cos(f)*s, float(d['z'])*s
                c.create_oval(W/2 + x - 4, W/2 - z - 4, W/2 + x + 4, W/2 - z + 4,
                              fill='red' if d['kind'] == 'e' else 'green')
            if self.pw_on.get():
                t, f = np.radians([float(self.pw['theta'].get()), float(self.pw['phi'].get())])
                dx, dz = np.sin(t)*np.cos(f), np.cos(t)                 # direction in the xz section
                c.create_line(W/2 - 0.48*W*dx, W/2 + 0.48*W*dz, W/2 - 0.36*W*dx, W/2 + 0.36*W*dz, arrow='last',
                              width=2)
                c.create_text(6, 6, text='arrow: plane wave', anchor='nw', font=('TkDefaultFont', 8))
            c.create_text(6, W - 6, text='xz section; red e, green m dipoles', anchor='sw', font=('TkDefaultFont', 8))

        def run(self):
            try:
                g = self.collect()
                la.LayeredSphere(to_layered(g))                    # checks the spec now
            except (ValueError, KeyError) as e:
                messagebox.showerror('spec', str(e) or 'invalid spec')
                return
            self.status.set('running ...')
            q = queue.Queue()                                     # Tk is not thread-safe: the worker only queues

            def work():
                try:
                    q.put(('done', compute(g, lambda m: q.put(('status', m)))))
                except Exception as e:                            # shown, not raised, in the window
                    q.put(('status', f'failed: {e}'))

            def poll():
                while not q.empty():
                    kind, v = q.get()
                    if kind == 'done':
                        return self.done(v)
                    self.status.set(v)
                    if v.startswith('failed'):
                        return
                self.after(100, poll)
            threading.Thread(target=work, daemon=True).start()
            self.after(100, poll)

        def done(self, res):
            self.res = res
            t = res['times']
            self.info.set(f"N {res['N']}; far error {res['far_err']:.2e}; near error {res['near_err']:.2e}; "
                          f"fill {t['fill']:.1f} s, solve {t['solve']:.1f} s, total {res['total_s']:.1f} s")
            self.status.set('done')
            self.nb.select(3)
            self.draw()

        def draw(self):
            if self.res is not None:
                plot(self.fig, self.res, self.view.get())
                self.figcanvas.draw()

        def load(self):
            p = filedialog.askopenfilename(filetypes=[('spec', '*.json')])
            if p:
                with open(p) as f:
                    self.g = {**DEFAULT, **json.load(f)}
                return self.destroy_and_reopen()

        def destroy_and_reopen(self):
            g = self.g
            self.destroy()
            return window(g, self.loop)

        def save(self):
            p = filedialog.asksaveasfilename(defaultextension='.json')
            if p:
                with open(p, 'w') as f:
                    json.dump(self.collect(), f, indent=1)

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
