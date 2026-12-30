"""Window of the sphere benchmark wizard (wizard.py): problem, sources, advanced and results tabs."""
import copy
import json
import queue
import threading
import tkinter as tk
from tkinter import filedialog, messagebox, ttk

import matplotlib
import numpy as np
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from matplotlib.figure import Figure

import layered as la
import layered_plots as lp
import wizard as wz
from wizard import DEFAULT, FORMS, GEOS, MATERIALS


class Wizard(tk.Tk):
    """Main window on the wizard spec g (wizard.DEFAULT); res: result of the last run, None before it."""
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
            b = ttk.Button(bar, text=t, command=c)
            b.pack(side='left', padx=3, pady=3)
            if t == 'Run':
                self.start = b                                # disabled during a run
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
                                          ('alpha', 'CFIE alpha', None),
                                          ('threads', 'engine and solve threads (0: default)', None),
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
            g = copy.deepcopy(self.collect())                 # the run keeps its spec when the window changes
            la.LayeredSphere(wz.to_layered(g))                    # checks the spec now
        except (ValueError, KeyError) as e:
            messagebox.showerror('spec', str(e) or 'invalid spec')
            return
        self.status.set('running ...')
        self.start.state(['disabled'])
        q = queue.Queue()                                     # Tk is not thread-safe: the worker only queues

        def work():
            try:
                q.put(('done', wz.compute(g, lambda m: q.put(('status', m)))))
            except Exception as e:                            # shown, not raised, in the window
                q.put(('failed', e))

        def poll():
            while not q.empty():
                kind, v = q.get()
                if kind != 'status':
                    self.start.state(['!disabled'])
                    return self.done(v) if kind == 'done' else self.status.set(f'failed: {v}')
                self.status.set(v)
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
            lp.plot(self.fig, self.res, self.view.get())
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
        return wz.window(g, self.loop)

    def save(self):
        p = filedialog.asksaveasfilename(defaultextension='.json')
        if p:
            with open(p, 'w') as f:
                json.dump(self.collect(), f, indent=1)
