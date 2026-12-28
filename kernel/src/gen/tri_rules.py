"""Fully symmetric positive interior triangle rules of even degree 18 to 40, as tabled in data/tri_rules.f90.

    python tri_rules.py make D [seed ...]   node elimination from the product rule of degree D: rule_D.npz
    python tri_rules.py refine D [D ...]    Newton to machine precision and the Fortran table: orb_D.npz, orbits.inc
    python tri_rules.py check [D ...]       the table of data/tri_rules.f90 in 50 digits (mpmath); exit 1 on a bad rule

make removes orbits from the symmetrized collapsed Gauss product rule one at a time, re-solving the S3-invariant
moments by damped Gauss-Newton (minimum-norm steps in the orthonormal Koornwinder basis, scaled by the weight and
by the distance to the boundary), snapping near-median orbits onto medians; several seeds try several starts.
refine then solves the same moments exactly: residuals r_n = (sum_p w_p phi_n(p) - int phi_n)/||phi_n|| in high
precision, steps from the double Jacobian, so that the tabled doubles are the best ones.  check reports the
largest r_n of the table (the largest quadrature error of a unit-norm function), the monomial exactness, the
smallest weight and the smallest barycentric coordinate.
"""
import os
import re
import sys
import time

import numpy as np

KEEP = 1e3
DEGREES = list(range(18, 41, 2))
SRC = 'tri_rules.f90'


def dubiner(D, x, y):
    """Koornwinder polynomials of total degree <= D at (x, y), lambda = (1 - x - y, x, y); (N, n)."""
    t, z, one = 1 - y, 2*y - 1, 1 + 0*(x + y)
    S = [one, 2*x - t]
    for i in range(1, D):
        S.append(((2*i + 1)*(2*x - t)*S[i] - i*t*t*S[i - 1])/(i + 1))
    cols = []
    for i in range(D + 1):
        al = 2*i + 1
        P = [one, ((al + 2)*z + al)/2]
        for n in range(1, D - i):
            P.append(((2*n + al + 1)*((2*n + al + 2)*(2*n + al)*z + al*al)*P[n]
                      - 2*n*(n + al)*(2*n + al + 2)*P[n - 1])/(2*(n + 1)*(n + al + 1)*(2*n + al)))
        cols += [S[i]*P[j] for j in range(D - i + 1)]
    return np.stack(cols, 1) if hasattr(x, 'shape') else cols


def inv_norms(D):
    """1/||phi_n|| in the column order of dubiner."""
    return np.array([np.sqrt(2.0*(2*i + 1)*(i + j + 1)) for i in range(D + 1) for j in range(D - i + 1)])


def product_rule(deg):
    """Collapsed Gauss-Legendre rule of the degree on the unit triangle (area 1/2): x, y, w."""
    n = deg//2 + 2
    g, wg = np.polynomial.legendre.leggauss(n)
    g, wg = (g + 1)/2, wg/2
    u, v = np.meshgrid(g, g, indexing='ij')
    return u.ravel(), (v*(1 - u)).ravel(), (np.outer(wg*(1 - g), wg)).ravel()


def orbit_lam(mult, a, b, half=0.5):
    """The barycentric triples of an orbit of 1, 3 or 6 points."""
    if mult == 1:
        return [(2*half/3, 2*half/3, 2*half/3)]
    if mult == 3:
        c = (1 - a)*half
        return [(a, c, c), (c, a, c), (c, c, a)]
    c = 1 - a - b
    return [(c, a, b), (c, b, a), (a, c, b), (b, c, a), (a, b, c), (b, a, c)]


class Basis:
    """Orthonormal basis of the S3-invariant polynomials of degree <= D: values and gradients at points."""

    def __init__(self, D):
        self.D = D
        x, y, w = product_rule(2*D + 2)
        F = dubiner(D, x, y)*inv_norms(D)
        lam = np.stack([1 - x - y, x, y])
        S = np.zeros((F.shape[1],)*2)
        for p in ((0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)):
            S += F.T @ (w[:, None]*dubiner(D, lam[p[1]], lam[p[2]])*inv_norms(D))/6
        ev, vec = np.linalg.eigh((S + S.T)/2)
        self.C = vec[:, ev > 0.5]
        self.m = self.C.shape[1]
        self.I = w @ (F @ self.C)

    def eval(self, x, y):
        h = 1e-30
        f = dubiner(self.D, x, y)*inv_norms(self.D) @ self.C
        fx = (dubiner(self.D, x + 1j*h, y).imag/h)*inv_norms(self.D) @ self.C
        fy = (dubiner(self.D, x, y + 1j*h).imag/h)*inv_norms(self.D) @ self.C
        return f, fx, fy


class Rule:
    """Orbits: kind 0 centroid [w], kind 1 [w, a] at lambda (1 - 2a, a, a), kind 2 [w, a, b]."""

    def __init__(self, kind, w, a, b):
        self.kind, self.w, self.a, self.b = [np.array(v, float) for v in (kind, w, a, b)]
        self.kind = self.kind.astype(int)

    def copy(self):
        return Rule(self.kind, self.w, self.a, self.b)

    def xy(self):
        third = np.full(len(self.w), 1/3)
        x = np.where(self.kind == 0, third, self.a)
        y = np.where(self.kind == 0, third, np.where(self.kind == 1, self.a, self.b))
        return x, y

    mult = property(lambda s: np.array([1, 3, 6])[s.kind])
    npts = property(lambda s: int(s.mult.sum()))
    nunk = property(lambda s: int((s.kind + 1).sum()))

    def feasible(self, margin=1e-6):
        x, y = self.xy()
        return bool(np.all(self.w > 0) and np.all(np.minimum(np.minimum(x, y), 1 - x - y) > margin))


def solve(basis, rule, tol=2e-15, itmax=60):
    """Damped Gauss-Newton (minimum-norm steps) on the invariant moments; (rule, residual) or (None, residual)."""
    r = None
    for _ in range(itmax):
        x, y = rule.xy()
        f, fx, fy = basis.eval(x, y)
        r = rule.mult*rule.w @ f - basis.I
        if np.abs(r).max() < tol:
            return rule, np.abs(r).max()
        mw = rule.mult*rule.w
        room = np.minimum(0.05, 0.5*np.minimum(np.minimum(x, y), 1 - x - y))
        cols, idx, size = [], [], []
        for o, k in enumerate(rule.kind):
            cols.append(rule.mult[o]*f[o]); idx.append((o, 'w')); size.append(rule.w[o])
            if k == 1:
                cols.append(mw[o]*(fx[o] + fy[o])); idx.append((o, 'a')); size.append(room[o])
            elif k == 2:
                cols.append(mw[o]*fx[o]); idx.append((o, 'a')); size.append(room[o])
                cols.append(mw[o]*fy[o]); idx.append((o, 'b')); size.append(room[o])
        J, size = np.stack(cols, 1), np.array(size)
        step = size*np.linalg.lstsq(J*size, -r, rcond=1e-13)[0]
        alpha = 1.0
        while alpha > 1e-4:
            new = rule.copy()
            for (o, name), d in zip(idx, step):
                getattr(new, name)[o] += alpha*d
            if new.feasible():
                rule = new
                break
            alpha /= 2
        else:
            return None, np.abs(r).max()
    return None, np.abs(r).max()


def significance(basis, rule):
    """Weight times the basis energy of each orbit; median and centroid orbits are kept by preference."""
    x, y = rule.xy()
    f = basis.eval(x, y)[0]
    return rule.mult*rule.w*(f**2).sum(1)*np.where(rule.kind == 2, 1.0, KEEP)


def eliminate(basis, rule, log):
    """Removes orbits while the moments can be restored; least significant first, several at once while easy."""
    while True:
        order = np.argsort(significance(basis, rule))
        done = False
        batch = max(1, (rule.nunk - 2*basis.m)//12)
        for start in ([order[:batch]] if batch > 1 else []) + [order[i:i + 1] for i in range(len(order))]:
            keep = np.setdiff1d(np.arange(len(rule.w)), start)
            if rule.nunk - int((rule.kind[start] + 1).sum()) < basis.m - 3:
                continue
            trial, _ = solve(basis, Rule(rule.kind[keep], rule.w[keep], rule.a[keep], rule.b[keep]))
            if trial is not None:
                rule, done = trial, True
                log(f'  {rule.npts:4d} points, {rule.nunk:4d} unknowns / {basis.m} moments (removed {len(start)})')
                break
        if not done:
            return rule


def snap_medians(basis, rule, log, tries=16):
    """Turns general orbits close to a median into median orbits (half the points) when the moments allow it."""
    changed = True
    while changed:
        changed = False
        x, y = rule.xy()
        lam = np.stack([1 - x - y, x, y])
        gap = np.where(rule.kind == 2, np.minimum(np.minimum(abs(lam[0] - lam[1]), abs(lam[1] - lam[2])),
                                                  abs(lam[0] - lam[2])), np.inf)
        for o in np.argsort(gap)[:tries]:
            if not np.isfinite(gap[o]):
                break
            l = np.sort(lam[:, o])
            pairval = (l[0] + l[1])/2 if l[1] - l[0] < l[2] - l[1] else (l[1] + l[2])/2
            trial = rule.copy()
            trial.kind[o], trial.a[o], trial.w[o] = 1, pairval, 2*rule.w[o]
            got, _ = solve(basis, trial)
            if got is not None:
                rule, changed = got, True
                log(f'  {rule.npts:4d} points, orbit {o} snapped to a median')
                break
    return rule


def add_centroid(basis, rule):
    """A centroid orbit, when the moments allow it and it is not there yet."""
    if 0 in rule.kind:
        return rule
    trial = Rule(np.r_[rule.kind, 0], np.r_[rule.w, 0.1*rule.w.mean()], np.r_[rule.a, 0], np.r_[rule.b, 0])
    got, _ = solve(basis, trial)
    return got if got is not None else rule


def make(D, seeds, log):
    """Node elimination from the product rule; writes rule_D.npz."""
    basis = Basis(D)
    best = None
    for seed in seeds:
        rng = np.random.default_rng(seed)
        x, y, w = product_rule(D)
        g = (np.polynomial.legendre.leggauss(D//2 + 3)[0] + 1)/4
        g = g[abs(g - 1/3) > 0.02]
        jit = 1 + 0.05*rng.standard_normal(len(w))
        rule = Rule(np.r_[np.full(len(w), 2), np.ones(len(g)), 0],
                    np.r_[w*jit/6, np.full(len(g), 0.1*w.mean()), 0.1*w.mean()],
                    np.r_[x*jit, g, 0], np.r_[y*jit, np.zeros(len(g) + 1)])
        rule, res = solve(basis, rule)
        if rule is None:
            log(f'seed {seed}: no start ({res:.1e})')
            continue
        rule = add_centroid(basis, snap_medians(basis, eliminate(basis, rule, log), log))
        rule = eliminate(basis, rule, log)
        log(f'seed {seed}: {rule.npts} points {np.bincount(rule.kind, minlength=3)}, '
            f'{rule.nunk} unknowns / {basis.m} moments')
        if best is None or rule.npts < best.npts:
            best = rule
            np.savez(f'rule_{D}.npz', kind=rule.kind, w=rule.w, a=rule.a, b=rule.b, D=D)
    if best is None:
        sys.exit('no rule')
    log(f'FINAL degree {D}: {best.npts} points, product rule {((D + 3)//2)*((D + 2)//2)}')


def mp_dubiner(D, x, y, mp):
    """dubiner at one point in high precision, same order."""
    t, z, one = 1 - y, 2*y - 1, mp.mpf(1)
    S = [one, 2*x - t]
    for i in range(1, D):
        S.append(((2*i + 1)*(2*x - t)*S[i] - i*t*t*S[i - 1])/(i + 1))
    out = []
    for i in range(D + 1):
        al = 2*i + 1
        P = [one, ((al + 2)*z + al)/2]
        for n in range(1, D - i):
            P.append(((2*n + al + 1)*((2*n + al + 2)*(2*n + al)*z + al*al)*P[n]
                      - 2*n*(n + al)*(2*n + al + 2)*P[n - 1])/(2*(n + 1)*(n + al + 1)*(2*n + al)))
        out += [S[i]*P[j] for j in range(D - i + 1)]
    return out


def resid(D, mult, w, a, b, mp, half=None):
    """Orthonormal moment residuals in high precision; half = 1/2 in the arithmetic of the caller."""
    nrm = inv_norms(D)
    s = [mp.mpf(0)]*len(nrm)
    for m, wi, ai, bi in zip(mult, w, a, b):
        for lam in orbit_lam(m, ai, bi, mp.mpf(1)/2 if half is None else half):
            f = mp_dubiner(D, mp.mpf(lam[1]), mp.mpf(lam[2]), mp)
            s = [u + mp.mpf(wi)*v for u, v in zip(s, f)]
    s[0] -= mp.mpf(1)/2
    return [u*mp.mpf(float(v)) for u, v in zip(s, nrm)]


def refine(D, log):
    """Newton on the exact moments from rule_D.npz; writes orb_D.npz (w, a, b of the table) and returns them."""
    from mpmath import mp
    mp.dps = 60
    z = np.load(f'rule_{D}.npz')
    kind = z['kind'].astype(int)
    mult = np.array([1, 3, 6])[kind]
    w = [mp.mpf(float(v)) for v in z['w']]
    a = [mp.mpf(1)/3 if k == 0 else (1 - 2*mp.mpf(float(v))) if k == 1 else mp.mpf(float(v))
         for k, v in zip(kind, z['a'])]
    b = [mp.mpf(1)/3 if k == 0 else mp.mpf(0) if k == 1 else mp.mpf(float(v))
         for k, v in zip(kind, z['b'])]
    idx = [(o, u) for o, k in enumerate(kind) for u in range(1 if k == 0 else 2 if k == 1 else 3)]
    nrm, h = inv_norms(D), 1e-30
    for it in range(10):
        r = resid(D, mult, w, a, b, mp)
        big = max(abs(v) for v in r)
        if it == 0:
            start = float(big)
        if big < mp.mpf(10)**-45:
            break
        cols = []
        for o, m in enumerate(mult):
            pts = orbit_lam(m, float(a[o]), float(b[o]))
            px = np.array([float(p[1]) for p in pts])
            py = np.array([float(p[2]) for p in pts])
            f = dubiner(D, px, py)*nrm
            fx = dubiner(D, px + 1j*h, py).imag/h*nrm
            fy = dubiner(D, px, py + 1j*h).imag/h*nrm
            cols.append(f.sum(0))
            if m == 3:
                d = np.array([[-0.5, -0.5], [1.0, -0.5], [-0.5, 1.0]])
            elif m == 6:
                d = np.array([[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [-1.0, 1.0], [0.0, -1.0], [1.0, -1.0]])
                e = np.array([[0.0, 1.0], [1.0, 0.0], [-1.0, 1.0], [-1.0, 0.0], [1.0, -1.0], [0.0, -1.0]])
            if m > 1:
                cols.append(float(w[o])*(fx*d[:, 0:1] + fy*d[:, 1:2]).sum(0))
            if m == 6:
                cols.append(float(w[o])*(fx*e[:, 0:1] + fy*e[:, 1:2]).sum(0))
        J = np.stack(cols, 1)
        scale = np.float64([float(w[o]) if u == 0 else 1.0 for o, u in idx])
        step = scale*np.linalg.lstsq(J*scale, -np.float64([float(v) for v in r]), rcond=1e-13)[0]
        for (o, u), d in zip(idx, step):
            [w, a, b][u][o] += mp.mpf(float(d))
    wd = np.array([np.float64(float(v)) for v in w])
    ad = np.array([np.float64(1.0)/3 if k == 0 else np.float64(float(v)) for k, v in zip(kind, a)])
    bd = np.array([np.float64(0.0) if k != 2 else np.float64(float(v)) for k, v in zip(kind, b)])
    stored = float(max(abs(v) for v in resid(D, mult, wd, ad, bd, mp, half=np.float64(0.5))))
    np.savez(f'orb_{D}.npz', w=2*wd, a=ad, b=bd, mult=mult, D=D)
    log(f'{D:3d} {int(mult.sum()):5d} points  start {start:.2e}  newton {float(big):.2e}  tabled {stored:.2e}')
    return mult, 2*wd, ad, bd


def emit(rules, path='orbits.inc'):
    """The Fortran table of the refined rules."""
    def num(v):
        return '0.0_dp' if v == 0 else f'{v:.16e}_dp'.replace('e-0', 'e-').replace('e+0', 'e+')

    def ints(name, v, per):
        out = [f'  integer, parameter :: {name}({len(v)}) = [ &']
        for i in range(0, len(v), per):
            out.append('       ' + ', '.join(map(str, v[i:i + per])) + (', &' if i + per < len(v) else ']'))
        return out

    first, npts, rows, mult = [1], [], [], []
    for m, w, a, b in rules:
        rows += list(zip(w, a, b))
        mult += [int(v) for v in m]
        first.append(len(rows) + 1)
        npts.append(int(m.sum()))
    out = ['! Fully symmetric interior rules of the even degrees 18 to 40 by node elimination',
           '! (kernel/src/gen/tri_rules.py): the orbits of degree 18 + 2(i - 1) are orbit_first(i) to',
           '! orbit_first(i + 1) - 1 and their points, orbit_npts(i) weighing 1 in all.  Orbit j has',
           '! orbit_mult(j) points and the weight orbit_tab(1, j): the centroid, the 3 permutations',
           '! of (a, (1 - a)/2, (1 - a)/2) or the 6 of (1 - a - b, a, b), a = orbit_tab(2, j) and',
           '! b = orbit_tab(3, j).']
    out += ints('orbit_first', first, 7) + ints('orbit_npts', npts, 8) + ints('orbit_mult', mult, 26)
    cut = [0, 138, 276, len(rows)]
    for c in range(3):
        lo, hi = cut[c], cut[c + 1]
        out.append(f'  real(dp), parameter :: orbit_t{c + 1}(3, {hi - lo}) = reshape([ &')
        for i in range(lo, hi):
            out.append('       ' + ', '.join(num(v) for v in rows[i]) + ('], &' if i == hi - 1 else ', &'))
        out.append(f'       [3, {hi - lo}])')
    out.append(f'  real(dp), parameter :: orbit_tab(3, {len(rows)}) = &')
    out.append(f'       reshape([orbit_t1, orbit_t2, orbit_t3], [3, {len(rows)}])')
    open(path, 'w').write('\n'.join(out) + '\n')
    print(f'{path}: {len(rows)} orbits, {sum(npts)} points, longest line {max(len(v) for v in out)}')


def table(path):
    """orbit_first, orbit_npts, orbit_mult and orbit_tab of the Fortran source."""
    src = open(path).read()

    def ints(name):
        m = re.search(r'%s\(\d+\) = \[(.*?)\]' % name, src, re.S)
        return [int(v) for v in re.findall(r'-?\d+', m.group(1).replace('&', ''))]

    val = []
    for c in (1, 2, 3):
        m = re.search(r'orbit_t%d\(3, \d+\) = reshape\(\[(.*?)\], &' % c, src, re.S)
        val += [float(v.replace('_dp', '')) for v in re.findall(r'-?\d+\.\d+e?[-+]?\d*_dp', m.group(1))]
    return ints('orbit_first'), ints('orbit_npts'), ints('orbit_mult'), np.array(val).reshape(-1, 3)


def check(degrees, path):
    """The tabled rules in high precision: orthonormal residual, monomial exactness, positivity, interiority."""
    from mpmath import factorial, mp, mpf
    mp.dps = 50
    first, npts, mult, tab = table(path)
    print('  D  points   residual  monomials  w min      lam min')
    bad = []
    for D in degrees:
        i = (D - DEGREES[0])//2
        m = mult[first[i] - 1:first[i + 1] - 1]
        w, a, b = (tab[first[i] - 1:first[i + 1] - 1, j] for j in range(3))
        assert sum(m) == npts[i], (D, sum(m), npts[i])
        r = max(abs(v) for v in resid(D, m, w/2, a, b, mp, half=np.float64(0.5)))
        pts, wts, worst = [], [], mpf(0)
        for mi, wi, ai, bi in zip(m, w, a, b):
            for lam in orbit_lam(mi, ai, bi, np.float64(0.5)):
                pts.append((mpf(lam[1]), mpf(lam[2])))
                wts.append(mpf(float(wi)))
        for ii in range(D + 1):
            for jj in range(D + 1 - ii):
                s = sum(u*x**ii*y**jj for (x, y), u in zip(pts, wts))
                exact = 2*factorial(ii)*factorial(jj)/factorial(ii + jj + 2)
                worst = max(worst, abs(s - exact)/exact)
        inside = min(min(x, y, 1 - x - y) for x, y in pts)
        print(f'{D:3d} {len(wts):6d}  {float(r):.2e}   {float(worst):.2e}  {float(min(wts)):.3e}  '
              f'{float(inside):.3e}')
        if max(r, worst) > 2e-15 or min(min(wts), inside) <= 0:
            bad.append(D)
    return bad


if __name__ == '__main__':
    cmd, args = sys.argv[1], [int(v) for v in sys.argv[2:]]
    t0 = time.time()
    if cmd == 'make':
        make(args[0], args[1:] or [0], lambda s: print(f'[{args[0]} {time.time() - t0:6.0f}s] {s}', flush=True))
    elif cmd == 'refine':
        emit([refine(D, lambda s: print(s, flush=True)) for D in (args or DEGREES)])
    elif cmd == 'check':
        bad = check(args or DEGREES, os.path.join(os.path.dirname(os.path.abspath(__file__)), SRC))
        sys.exit(f'bad rules: {bad}' if bad else 0)
    else:
        sys.exit(__doc__)
