"""Optional PDF report of a benchmark run (option --report): geometry and mesh, results, run times, machine, commit,
date.  Matplotlib figures, LaTeX text.  Without LaTeX the source folder stays, ready to compile.

    R = report.start(a.report, 'yagi', 'Yagi-Uda antenna', argv)     None without the option
    R.key('gain', '9.1 dBi'); R.section('Results'); R.figure(R.canvas(6, 3), 'caption'); R.table(head, rows)
    R.model(m); R.runtime([('n 160', N, dict(fill=1.2, solve=0.3))]); R.write()
"""
import ctypes
import datetime
import os
import platform
import re
import shlex
import shutil
import subprocess
import sys
import time

import numpy as np

import engine as en

ROOT = os.path.realpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, os.pardir))
ENGINES = ('pdflatex', 'tectonic', 'lualatex', 'xelatex')
# colour-blind safe order (adjacent pairs); stages keep their colour in every report
CYCLE = ('#257de0', '#f47230', '#00b894', '#f2a600', '#ee7fac', '#008a17', '#6a4ce2', '#ec4647')
STAGES = ('fill', 'solve', 'post', 'mesh', 'rhs')
ROWS = 45                             # table rows per page
STYLE = {'font.size': 9, 'axes.titlesize': 9, 'axes.spines.top': False, 'axes.spines.right': False,
         'axes.edgecolor': '#666666', 'grid.color': '#dddddd', 'legend.frameon': False}

HEAD = r"""\documentclass[10pt,a4paper]{article}
\usepackage[margin=18mm]{geometry}
\usepackage[T1]{fontenc}
\IfFileExists{lmodern.sty}{\usepackage{lmodern}}{}
\usepackage{graphicx,booktabs,xcolor,float,amsmath}
\usepackage[hidelinks]{hyperref}
\definecolor{pm}{HTML}{1B4F8F}
\setlength{\parindent}{0pt}
\setlength{\belowcaptionskip}{4pt}
\renewcommand{\familydefault}{\sfdefault}
\newcommand{\key}[2]{\begin{minipage}[t]{0.23\linewidth}\centering{\Large\color{pm}#1}\\[1mm]{\small\color{gray}#2}
\end{minipage}}
\begin{document}
"""


def option(ap, name, phase=False):
    """Adds --report [PDF] to an argparse parser; phase: also --phase of the surface-current view."""
    ap.add_argument('--report', nargs='?', const='', metavar='PDF',
                    help=f'write a PDF report (needs matplotlib, LaTeX); default reports/{name}_<date>_<commit>.pdf')
    if phase:
        ap.add_argument('--phase', type=float, default=0, metavar='DEG',
                        help='report: surface current at the time wt = DEG (default 0)')


def start(path, name, title, argv=None, threads=0, phase=0):
    """Report, or None if path is None (option not given).  Fails before the run without matplotlib."""
    return None if path is None else Report(path, name, title, sys.argv[1:] if argv is None else argv, threads,
                                         phase)


def esc(s):
    """Text for LaTeX: special characters escaped, characters outside Latin-1 as '?'."""
    s = str(s).encode('latin-1', 'replace').decode('latin-1')
    sub = {'\\': r'\textbackslash{}', '~': r'\textasciitilde{}', '^': r'\textasciicircum{}', '<': r'\textless{}',
           '>': r'\textgreater{}', '|': r'\textbar{}', '"': r'\textquotedbl{}', '-': '{-}'}
    return re.sub(r'[\\~^<>|"#$%&_{}-]', lambda m: sub.get(m[0], '\\' + m[0]), s)


def num(v):
    """Number with 4 digits, real if the imaginary part is 0."""
    return f'{complex(v):.4g}' if np.imag(v) else f'{np.real(v):.4g}'


def tex(s):
    """esc, but parts between $ signs stay maths; Z_in gets a subscript; a number alone (real or complex): minus
    sign, power of ten."""
    s = str(s)
    if re.fullmatch(r'[-+]?[\d.]+(e[-+]\d+)?([-+][\d.]+j)?', s):
        s = re.sub(r'e([-+]\d+)', lambda m: rf'$\cdot10^{{{int(m[1])}}}$', s)
        return ''.join(q if i % 2 else q.replace('-', r'\textminus{}') for i, q in enumerate(re.split(r'(\$.*\$)', s)))
    s = re.sub(r'\b([A-Z])_([a-z]+)\b', r'\1$_{\\mathrm{\2}}$', s)
    return ''.join(q if i % 2 else esc(q) for i, q in enumerate(re.split(r'(\$[^$]*\$)', s)))


# ---- machine and commit

def _out(*cmd):
    """Output of a command, '' if it fails or is missing."""
    try:
        return subprocess.run(cmd, capture_output=True, text=True, timeout=20, check=True).stdout.strip()
    except (OSError, subprocess.SubprocessError):
        return ''


def _read(path):
    try:
        with open(path) as f:
            return f.read()
    except OSError:
        return ''


def cpu():
    """CPU name."""
    if sys.platform == 'win32':                                      # pragma: no cover
        import winreg
        with winreg.OpenKey(winreg.HKEY_LOCAL_MACHINE, r'HARDWARE\DESCRIPTION\System\CentralProcessor\0') as k:
            return winreg.QueryValueEx(k, 'ProcessorNameString')[0].strip()
    if sys.platform == 'darwin':                                     # pragma: no cover
        return _out('sysctl', '-n', 'machdep.cpu.brand_string') or platform.machine()
    m = re.search(r'model name\s*:\s*(.+)', _read('/proc/cpuinfo'))
    return m[1] if m else platform.machine()


def memory():
    """(installed memory, peak memory of this process) in GB; nan if unknown."""
    if sys.platform == 'win32':                                      # pragma: no cover
        two = lambda b: [('n', ctypes.c_ulong), (b, ctypes.c_ulong)]

        class Status(ctypes.Structure):
            _fields_ = two('load') + [(f'v{i}', ctypes.c_ulonglong) for i in range(7)]

        class Counters(ctypes.Structure):
            _fields_ = two('faults') + [(f'v{i}', ctypes.c_size_t) for i in range(8)]
        s, c = Status(n=ctypes.sizeof(Status)), Counters(n=ctypes.sizeof(Counters))
        k = ctypes.WinDLL('kernel32')
        k.GetCurrentProcess.restype = ctypes.c_void_p
        k.GlobalMemoryStatusEx(ctypes.byref(s))
        k.K32GetProcessMemoryInfo(ctypes.c_void_p(k.GetCurrentProcess()), ctypes.byref(c), c.n)
        return s.v0/2**30, c.v0/2**30
    import resource
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    if sys.platform == 'darwin':                                     # pragma: no cover
        return float(_out('sysctl', '-n', 'hw.memsize') or 'nan')/2**30, peak/2**30
    m = re.search(r'MemTotal:\s*(\d+)', _read('/proc/meminfo'))
    return int(m[1])/2**20 if m else np.nan, peak/2**20


def commit():
    """(short sha or 'unknown', branch, True if tracked files differ from the commit)."""
    git = ('git', '-C', ROOT)
    sha = _out(*git, 'rev-parse', '--short=10', 'HEAD')
    changed = bool(sha and _out(*git, 'status', '--porcelain', '-uno'))
    return sha or 'unknown', _out(*git, 'branch', '--show-current'), changed


def machine():
    """Machine and software of the run: {name: text}."""
    lib = en.pm.dll_path
    built = f'{datetime.datetime.fromtimestamp(os.path.getmtime(lib)):%Y-%m-%d %H:%M}' if os.path.exists(lib) else '?'
    blas = ', '.join(f'{k} OpenBLAS, {v} threads' for k, v in en.blas().items()) or 'unknown'
    return {'CPU': cpu(), 'logical cores': os.cpu_count(), 'memory': f'{memory()[0]:.1f} GB',
            'system': platform.platform(), 'PEAKMOM library': f"{'.'.join(map(str, en.pm.version()))}, file of {built}",
            'BLAS': blas, 'Python, NumPy': f'{platform.python_version()}, {np.__version__}'}


# ---- report

class Report:
    """One PDF report of a run: collects tables and figures in <pdf>_tex, then LaTeX makes the file `pdf`."""
    def __init__(self, path, name, title, argv=(), threads=0, phase=0):
        try:
            import matplotlib
        except ImportError:
            sys.exit('--report needs matplotlib: pip install matplotlib')
        self.date, self.t0, self.commit = datetime.datetime.now().astimezone(), time.perf_counter(), commit()
        self.pdf = os.path.abspath(path or os.path.join(
            ROOT, 'reports', f'{name}_{self.date:%Y%m%d-%H%M%S}_{self.commit[0]}.pdf'))
        if not self.pdf.lower().endswith('.pdf'):
            self.pdf += '.pdf'
        self.dir = self.pdf[:-4] + '_tex'
        os.makedirs(self.dir, exist_ok=True)
        self.title, self.command = title, shlex.join([f'{name}.py', *map(str, argv)])
        self.threads, self.phase = en.threads(threads), phase
        self.keys, self.body, self.nfig = [], [], 0
        self.latex = next(filter(shutil.which, ENGINES), None)
        if not self.latex:
            print(f"--report: no LaTeX ({', '.join(ENGINES)}); the source stays in {self.dir}", file=sys.stderr)
        matplotlib.rcParams.update(STYLE)
        matplotlib.rcParams['axes.prop_cycle'] = matplotlib.cycler(color=CYCLE)

    def canvas(self, w=6.8, h=3.0):
        """Empty figure, w x h inch; pass it to figure."""
        from matplotlib.figure import Figure
        return Figure(figsize=(w, h), layout='constrained')

    def key(self, label, value):
        """Headline number under the title."""
        self.keys.append(rf'\key{{{tex(value)}}}{{{tex(label)}}}')

    def section(self, name):
        self.body.append(rf'\section*{{\color{{pm}}{tex(name)}}}')

    def figure(self, fig, caption, width=1.0):
        """Matplotlib figure at width (fraction of the text width)."""
        self.nfig += 1
        name = f'fig{self.nfig:02d}.pdf'
        fig.savefig(os.path.join(self.dir, name), dpi=220)
        self.body.append('\\begin{figure}[H]\\centering\n\\includegraphics[width=%g\\linewidth]{%s}\n\\caption{%s}\n'
                         '\\end{figure}' % (width, name, tex(caption)))

    def surface(self, m, x, caption, parts=None, elev=20, azim=-80, cut=None, r=0, legend=True,
                face=False):
        """Mesh (parts: input of view.draw, default the Model m) beside the current in region r of the solution x
        (x None: m is the output of view.sample) at the phase of the report; face: the current from its strongest
        side, not from azim."""
        import view
        fig = self.canvas(7, 3.4)
        grid = fig.add_gridspec(1, 2, width_ratios=(1, 1.6))
        a, b = (fig.add_subplot(g, projection='3d') for g in grid)
        data = m if x is None else view.sample(m, x, r)
        view.draw(a, parts or m, cut=cut,                # legend above the mesh, not on it
                  legend=legend and {'loc': 'lower center', 'bbox_to_anchor': (0.5, 1), 'ncol': 2})
        a.view_init(elev=elev, azim=azim)
        fig.colorbar(view.current(b, data, self.phase, elev, None if face else azim), ax=b, shrink=0.7, extend='max',
                     label='|J(t)| / maximum')
        for ax, zoom in ((a, 1.4), (b, 1.25)):
            ax.set_box_aspect((1, 1, 1), zoom=zoom)
        self.figure(fig, f'{caption}; $\\omega t = {self.phase:g}^\\circ$')

    def table(self, head, rows, caption=''):
        """Table; a wide one shrinks to the text width, a long one splits every ROWS rows."""
        rows = list(rows)
        if len(rows) > ROWS:
            for i in range(0, len(rows), ROWS):
                self.table(head, rows[i:i + ROWS], caption + (' (continued)' if i else ''))
            return
        line = lambda r: ' & '.join(map(tex, r)) + r'\\'
        t = '\n'.join([r'\begin{tabular}{@{}l%s@{}}' % ('r'*(len(head) - 1)), r'\toprule', line(head), r'\midrule',
                       *map(line, rows), r'\bottomrule', r'\end{tabular}'])
        cap = rf'\caption{{{tex(caption)}}}' if caption else ''
        self.body.append('\\begin{table}[H]\\centering\\small%s\n\\sbox0{%%\n%s}\n\\ifdim\\wd0>\\linewidth\\resizebox'
                         '{\\linewidth}{!}{\\usebox0}\\else\\usebox0\\fi\n\\end{table}' % (cap, t))

    def values(self, pairs, caption=''):
        """Two-column list of names and values."""
        rows = '\n'.join(rf'{tex(k)} & {esc(v)}\\' for k, v in dict(pairs).items())
        cap = rf'\caption{{{tex(caption)}}}' if caption else ''
        self.body.append('\\begin{table}[H]\\centering\\small%s\n\\begin{tabular}{@{}lp{115mm}@{}}\n\\toprule\n%s\n'
                         '\\bottomrule\n\\end{tabular}\n\\end{table}' % (cap, rows))

    def model(self, m):
        """Tables of the faces (type, regions, equation, mesh) and media of a Model; edge lengths in wavelengths
        of the denser side."""
        rows = []
        for S, faces, lab in m.parts:
            V = S.x.reshape(S.nt, -1, 3)[:, :3]
            h = np.linalg.norm(V - np.roll(V, 1, 1), axis=2)
            for j, F in enumerate(faces):
                on = np.ones(S.nt, bool) if lab is None else lab == j
                if on.any():
                    lam = 2*np.pi/max(abs(m.k[r]) for r in (F.plus, F.minus) if r >= 0)
                    rows.append((len(rows), F.type, F.ie, F.plus, F.minus if F.minus >= 0 else '-', on.sum(),
                                 f'{h[on].mean()/lam:.3f}', f'{h[on].max()/lam:.3f}'))
        S = m.parts[0][0]
        self.table(('face', 'type', 'equation', '+ region', '- region', 'triangles', r'mean edge/$\lambda$',
                    r'max edge/$\lambda$'), rows,
                   f"Faces of the last run: {'curved (6-node)' if S.curved else 'flat'} triangles, degree p = {S.p}")
        self.table(('region', r'$\varepsilon_r$', r'$\mu_r$'),
                   [(i, num(e), num(u)) for i, (e, u) in enumerate(m.media)], 'Media')

    def runtime(self, runs):
        """Section with stacked bars and a table; runs: [(label, N, {stage: seconds})]; the LU rate needs
        a stage 'solve'."""
        self.section('Run times')
        stages = list(dict.fromkeys(s for *_, t in runs for s in t))
        col = dict(zip([*STAGES, *(s for s in stages if s not in STAGES)], CYCLE))
        h = min(0.32*len(runs), 7.5)                                 # one page at most
        fig, size = self.canvas(6.8, 0.9 + h), min(9, 50*h/len(runs))
        ax = fig.add_subplot()
        left = np.zeros(len(runs))
        for s in stages:
            w = np.array([t.get(s, 0.0) for *_, t in runs])
            ax.barh(range(len(runs)), w, 0.6, left, color=col[s], label=s, edgecolor='w', lw=1)
            left += w
        for i, v in enumerate(left):
            ax.text(v, i, f' {v:.2f} s', va='center', fontsize=size)
        ax.set_yticks(range(len(runs)), [r[0] for r in runs], fontsize=size)
        ax.invert_yaxis()
        ax.margins(x=0.1)
        ax.set_xlabel('wall time [s]')
        ax.legend(loc='lower center', bbox_to_anchor=(0.5, 1), ncol=len(stages))
        self.figure(fig, 'Wall time by stage')
        rate = lambda v, s: f'{v/s:.3g}' if s else '-'
        self.table(['run', 'N', *(f'{s} [s]' for s in stages), 'total [s]', 'fill [M entries/s]', 'solve [Gflop/s]'],
                   [(lab, N, *(f'{t[s]:.2f}' if s in t else '-' for s in stages), f'{sum(t.values()):.2f}',
                     rate(N*N/1e6, t.get('fill')), rate(8/3*N**3/1e9, t.get('solve'))) for lab, N, t in runs],
                   'Wall times; solve rate: complex LU, 8/3 $N^3$ flops')

    def source(self):
        """LaTeX text of the report."""
        sha, branch, dirty = self.commit
        run = {'date': f'{self.date:%Y-%m-%d %H:%M:%S %Z}', 'commit': sha + (f' ({branch})' if branch else '')
               + (', with local changes' if dirty else ''), 'command': self.command,
               'engine threads': self.threads,
               'wall time, report included': f'{time.perf_counter() - self.t0:.1f} s',
               'peak memory': f'{memory()[1]:.2f} GB'}
        body = list(self.body)
        self.body = []
        self.section('Run and machine')
        self.values({**run, **machine()})
        end, self.body = self.body, body
        keys = '\n'.join(k + (r'\\[4mm]' if i % 4 == 3 else r'\hfill') for i, k in enumerate(self.keys))
        return '\n'.join([HEAD, rf'{{\LARGE\bfseries\color{{pm}}{tex(self.title)}}}\\[1mm]',
                          rf"{{\color{{gray}}PEAKMOM benchmark report \quad {esc(run['date'])} \quad "
                          rf"commit {esc(sha + (' with local changes' if dirty else ''))}}}"
                          r'\\[2mm]\textcolor{pm}{\rule{\linewidth}{1pt}}\\[4mm]', keys, *body, *end,
                          r'\end{document}', ''])

    def write(self):
        """Compiles the report; returns the PDF path, or the source path if LaTeX is missing or fails."""
        src = os.path.join(self.dir, 'report.tex')
        with open(src, 'w', encoding='utf-8') as f:
            f.write(self.source())
        out = src
        if os.path.exists(self.pdf):                                 # no old report after a failure
            os.remove(self.pdf)
        if self.latex:
            opt = [] if self.latex == 'tectonic' else ['-interaction=nonstopmode', '-halt-on-error', '-no-shell-escape']
            r = subprocess.run([self.latex, *opt, 'report.tex'], cwd=self.dir, capture_output=True, text=True,
                               errors='replace', stdin=subprocess.DEVNULL)
            if r.returncode == 0:
                out = shutil.move(os.path.join(self.dir, 'report.pdf'), self.pdf)
            else:
                print(f'--report: {self.latex} failed\n' + '\n'.join((r.stdout + r.stderr).splitlines()[-15:]),
                      file=sys.stderr)
        print(f'report: {out}', file=sys.stderr)                     # stdout stays the benchmark's
        return out
