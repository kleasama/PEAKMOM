"""Region model: fill against per-surface engine blocks, face orientation, thread bits, cavity shielding,
cores against the series, interfaces with PEC or PMC faces; mesh view.  ctest model; exit 77 (skip) without
SciPy or mpmath."""
import importlib.util
import itertools
import os
import sys
import unittest

import numpy as np

try:
    import mpmath  # noqa: F401
    import scipy  # noqa: F401
except ImportError:
    sys.exit(77)

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, os.pardir, 'sphere')]
import engine as en                 # noqa: E402
import model as mo                  # noqa: E402
import series as se                 # noqa: E402
import view                         # noqa: E402
from geometry import icosphere      # noqa: E402

P, T = icosphere(1)
UNIT = (lambda m: m/np.linalg.norm(m, axis=1)[:, None])
RH = UNIT(np.random.default_rng(0).normal(size=(60, 3)))
PW = mo.PlaneWave([0, 0, 1], [1, 0, 0])


def octasphere(level):
    """Unit sphere from the octahedron (edges on z = 0), level midpoint subdivisions."""
    P = [tuple(v) for v in np.vstack([np.eye(3), -np.eye(3)])]
    T = [(0, 1, 2), (1, 3, 2), (3, 4, 2), (4, 0, 2), (1, 0, 5), (3, 1, 5), (4, 3, 5), (0, 4, 5)]
    for _ in range(level):
        ids, new = {v: i for i, v in enumerate(P)}, []
        def mid(i, j):
            v = tuple(np.round(UNIT(np.add(P[i], P[j])[None])[0], 15))
            if v not in ids:
                ids[v] = len(P)
                P.append(v)
            return ids[v]
        for a, b, c in T:
            ab, bc, ca = mid(a, b), mid(b, c), mid(c, a)
            new += [(a, ab, ca), (ab, b, bc), (ca, bc, c), (ab, bc, ca)]
        T = new
    return np.array(P), np.array(T)


def solve(m, src, dirs=RH, Z=None):
    """(x, far field) of a model; Z: its fill, when the caller has it."""
    x = np.linalg.solve(m.fill() if Z is None else Z, m.rhs(src))
    return x, m.far(x, dirs)


def theorems(m, k0):
    """(optical-theorem error, reciprocity error) of a model, one fill: x wave along z; oblique pair a, b."""
    d, w = mo.directions()
    Z = m.fill()
    far = lambda k, e, dirs: solve(m, [mo.PlaneWave(k, e)], dirs, Z)[1]
    F = far([0, 0, 1], [1, 0, 0], np.vstack([d, [[0, 0, 1]]]))
    sca = w @ np.sum(abs(F[:-1])**2, 1)
    ka, pa, kb, pb = np.array([.6, 0, .8]), np.array([0, 1., 0]), np.array([-.8, .6, 0]), np.array([0, 0, 1.])
    A, B = far(ka, pa, kb[None])[0] @ pb, far(-kb, pb, -ka[None])[0] @ pa
    return abs(4*np.pi/k0*F[-1, 0].imag - sca)/sca, abs(A - B)/abs(A)


def rel(a, b):
    return np.linalg.norm(a - b)/np.linalg.norm(b)


class Fill(unittest.TestCase):
    def test_pmchwt_equals_blocks(self):
        """Two interfaces, the outer at level 2 (several row chunks): the region fill equals the PMCHWT assembled
        from engine.block calls; 1 and 3 threads bitwise."""
        k0, med = 1.1, [(1, 1), (2.0 + 0.1j, 1.2), (3.0, 1)]
        Sa, Sb = en.flat(*icosphere(2), 1), en.flat(0.6*P, T, 1)
        m = mo.Model(k0, med)
        m.add(Sa, mo.Face('PEN', 0, 1))
        m.add(Sb, mo.Face('PEN', 1, 2))
        m.build()
        Z = [np.zeros((m.N, m.N), complex, order='F') for _ in range(2)]
        for z, n in zip(Z, (1, 3)):
            en.fill(z, m.S, m.k, m.slots, m.coef, 0, n)
        self.assertTrue(np.array_equal(*Z))
        Z = Z[0]
        e = [x/mo.ETA0 for x in m.eta]
        na, nb = Sa.N, Sb.N
        W = np.zeros_like(Z)
        o = [0, na, 2*na, 2*na + nb, 2*na + 2*nb]

        def T_(r, A, B, ra, ca, sg):
            """sg [ eta L, K; -K, L/eta ] of region r between surfaces A (rows ra) and B (cols ca)."""
            for (i, j), c in {(0, 0): dict(L=e[r]), (0, 1): dict(K=1), (1, 0): dict(K=-1), (1, 1): dict(L=1/e[r])}.items():
                c = {key: sg*v for key, v in c.items()}
                blk = np.zeros((A.N, B.N), complex, order='F')
                en.block(blk, A, B, m.k[r], **c)
                W[o[ra + i]:o[ra + i + 1], o[ca + j]:o[ca + j + 1]] += blk
        T_(0, Sa, Sa, 0, 0, 1)
        T_(1, Sa, Sa, 0, 0, 1)
        T_(1, Sa, Sb, 0, 2, -1)
        T_(1, Sb, Sa, 2, 0, -1)
        T_(1, Sb, Sb, 2, 2, 1)
        T_(2, Sb, Sb, 2, 2, 1)
        self.assertLess(np.abs(Z - W).max(), 1e-13*np.abs(W).max())

    def test_errors(self):
        m = mo.Model(1.0, [(1, 1)])
        m.add(en.flat(P, T, 1), mo.Face('PEC'))
        with self.assertRaises(ValueError):
            m.add(en.flat(P, T, 2), mo.Face('PEC'))
        with self.assertRaises(ValueError):
            mo.Face('PEN', 0, -1)
        m.build()
        with self.assertRaises(ValueError):
            en.fill(np.zeros((2, 2), complex), m.S, m.k, m.slots, m.coef)


class Faces(unittest.TestCase):
    def test_flipped_normals(self):
        """Inward normals with the regions swapped give the same far field (tau = -1 rows)."""
        k0, Tf = 1.5, T[:, ::-1]
        for kind, form, med, back in (('PEC', 'EFIE', [(1, 1)], -1), ('PEC', 'MFIE', [(1, 1)], -1),
                                      ('PMC', 'CFIE', [(1, 1)], -1), ('PEN', None, [(1, 1), (2.2, 1.3)], 1)):
            F = []
            for TT, face in ((T, mo.Face(kind, 0, back, form)), (Tf, mo.Face(kind, back, 0, form))):
                m = mo.Model(k0, med)
                m.add(en.flat(P, TT, 1), face)
                F.append(solve(m, [PW])[1])
            self.assertLess(rel(F[1], F[0]), 1e-10, (kind, form))

    def test_cavity_shields(self):
        """2-face PEC shell: dipole inside, plane wave outside.  Outside sees only the plane-wave scattering
        of the PEC sphere; the inner face carries the cavity current."""
        k0 = 1.2
        dip = mo.Dipole([0.2, 0.1, 0], [0, 0, 1], 'e', 1/mo.ETA0, region=1)
        m = mo.Model(k0, [(1, 1), (1.5, 1)])
        m.add(en.flat(P, T, 1), mo.Face('PEC', 0, 1, 'EFIE'))
        x, F = solve(m, [PW, dip])
        n = m.sets[0].N
        ref = mo.Model(k0, [(1, 1)])
        ref.add(en.flat(P, T, 1), mo.Face('PEC', 0, -1, 'EFIE'))
        xr, Fr = solve(ref, [PW])
        self.assertLess(rel(F, Fr), 1e-12)
        self.assertLess(rel(x[:n], xr), 1e-12)
        self.assertGreater(np.abs(x[n:]).max(), 1e-3*np.abs(xr).max())
        E, _ = m.fields(x, [[1.6, 0, 0.3]], 0, [PW, dip])
        Er, _ = ref.fields(xr, [[1.6, 0, 0.3]], 0, [PW])
        self.assertLess(np.abs(E - Er).max(), 1e-12*np.abs(Er).max())


class Cores(unittest.TestCase):
    """Sphere on curved p = 2 against the series: every core form, a dipole of each kind."""

    def test_cores(self):
        k0 = 1.3
        S = en.curved(P, T, 2, UNIT)
        src = [PW, mo.Dipole([0, 1.6, 0], [1, 0, 1], 'e', 1/mo.ETA0, region=0),
               mo.Dipole([1.5, 0, 0.5], [0, 1, 0], 'm', 1.0, region=0)]
        for kind, form in (('PEC', 'EFIE'), ('PEC', 'MFIE'), ('PEC', 'CFIE'), ('PMC', 'EFIE'), ('PMC', 'MFIE'),
                           ('PMC', 'CFIE')):
            m = mo.Model(k0, [(1, 1)])
            m.add(S, mo.Face(kind, 0, -1, form, 0.3))
            F = solve(m, src)[1]
            Fr = se.Layered(k0, [1.0], [(1, 1)], kind.lower(), src).far(RH)
            self.assertLess(rel(F, Fr), 3e-3, (kind, form))


def quad_rhs(m, src, nq=40):
    """Right-hand side of a one-region model by Gauss-Legendre quadrature (nq per axis) of the source field."""
    s, w = np.polynomial.legendre.leggauss(nq)
    s, w = (s + 1)/2, w/2
    a, b = np.meshgrid(s, s, indexing='ij')
    u, wq = np.stack([a.ravel(), (b*(1 - a)).ravel()], 1), np.outer(w*(1 - s), w).ravel()
    if m.curved:
        from basis import RT
        from geometry import monomials
        c, yu, yv = mo._curved_frame(m.S.x, u)
        x, n = np.einsum('qm,tmc->tqc', monomials(u, 2), c), np.cross(yu, yv)
        val = RT(m.p).eval(u)[0]
        f, W = val[None, ..., :1]*yu[:, None] + val[None, ..., 1:]*yv[:, None], wq[None]
        n = n/np.linalg.norm(n, axis=2)[..., None]
    else:
        from rt import RT, physical
        V = m.S.x.reshape(-1, 3, 3)
        f, _, _, n, D = physical(V, *RT(m.p).eval(u), m.nbf, m.p)
        x = V[:, None, 0] + np.einsum('qi,tic->tqc', u, V[:, 1:] - V[:, None, 0])
        n, W = np.broadcast_to(n[:, None], x.shape), wq[None]*D[:, None]
    E, H = (F.reshape(x.shape) for F in src.field(m.k[0], m.eta[0], x.reshape(-1, 3)))
    V4 = np.array([np.einsum('tq,taqc,tqc->ta', W, g, F) for g in (f, np.cross(n[:, None], f)) for F in (E/mo.ETA0, H)])
    tri, cls, dof = m.slots[0]
    rows, out = np.einsum('sq,qsa->sa', m.wrhs[0][cls], V4[:, tri]), np.zeros(m.N, complex)
    on = dof.ravel() != 0
    np.add.at(out, np.abs(dof.ravel()[on]) - 1, (np.sign(dof)*rows).ravel()[on])
    return out


class DipoleNx(unittest.TestCase):
    def test_dipole_nx(self):
        """Dipole on n x rows (MFIE, CFIE): the edge charge of n x f (Eq. edgeq).  Right-hand side against
        quadrature of the dipole field, dipoles 0.6 and 0.07 from the surface (measured 3e-10; without the
        edge term 1.1 to 2.9); far field against the series (1.7e-3; without 3.3e-2)."""
        for S, tol in ((en.flat(P, T, 1), 1e-7), (en.flat(P, T, 2), 1e-7), (en.curved(P, T, 2, UNIT), 1e-7)):
            for kind, face in (('m', 'PEC'), ('e', 'PMC')):
                for r0 in ([0.9, 1.1, 0.8], [0.7, 0.6, 0.55]):
                    m = mo.Model(1.3, [(1.5, 1.2)])
                    m.add(S, mo.Face(face, 0, -1, 'CFIE', 0.3))
                    src = mo.Dipole(r0, [1, 0, 1], kind, 1.0, region=0)
                    self.assertLess(rel(m.rhs([src]), quad_rhs(m, src, 80)), tol, (S.curved, S.p, kind, r0))
        src = [mo.Dipole([0.9, 1.1, 0.8], [1, 0, 1], 'm', 1.0, region=0)]
        m = mo.Model(1.3, [(1, 1)])
        m.add(en.curved(P, T, 2, UNIT), mo.Face('PEC', 0, -1, 'MFIE'))
        self.assertLess(rel(solve(m, src)[1], se.Layered(1.3, [1.0], [(1, 1)], 'pec', src).far(RH)), 3e-3)


class PS(unittest.TestCase):
    """PEN face with PS rows (E in the plus region, H in the minus region) and CPS (combined plus row)."""

    def test_pen(self):
        """Dielectric sphere, curved p = 2: PS = PMCHWT (1.1e-5; without the extinction sign 0.98), CPS and
        PMCHWT on the series (3.8e-3)."""
        k0, med, S = 1.3, [(1, 1), (4, 1)], en.curved(P, T, 2, UNIT)
        Fr = se.Layered(k0, [1.0], med, None, [PW]).far(RH)
        F = {}
        for ie in ('PMCHWT', 'PS', 'CPS'):
            m = mo.Model(k0, med)
            m.add(S, mo.Face('PEN', 0, 1, ie, 0.5))
            F[ie] = solve(m, [PW])[1]
        self.assertLess(rel(F['PS'], F['PMCHWT']), 3e-5)
        for ie in ('PMCHWT', 'CPS'):
            self.assertLess(rel(F[ie], Fr), 5e-3, ie)

    def test_resonance(self):
        """First PEC cavity value k0 a = 2.744 (air wavenumber): smallest singular value of PS drops below a
        tenth of CPS's (1.1e-3 vs 2.7e-2)."""
        S, smin = en.curved(P, T, 2, UNIT), []
        for ie in ('PS', 'CPS'):
            m = mo.Model(2.745, [(1, 1), (4, 1)])
            m.add(S, mo.Face('PEN', 0, 1, ie, 0.5))
            smin.append(np.linalg.svd(m.fill(), compute_uv=False)[-1])
        self.assertLess(smin[0], 0.1*smin[1])

    def test_rim(self):
        """PEC cap on an eps 2.5 sphere in one interface, icosphere 2, flat p = 1.  A metal rim is not a plain
        edge (_psmix): PS and CPS sets take half the PMCHWT rows, so the far field of the 4 x 4 form (PMCHWT)
        to 1e-10 beside PEC, PMC, IBC, a shielding film and a mean + sheet film.  Control: one-region rows
        (no _psmix) give PEC 6.1e-2, PMC 6.3e-2 (rim, O(h)); own rows per half (no seam sets) 0.57."""
        Pb, Tb = icosphere(2)
        cap = (Pb[Tb].mean(1)[:, 2] > 0.3).astype(int)
        S = en.flat(Pb, Tb, 1)
        PEC, PMC = mo.Face('PEC', 0, 1), mo.Face('PMC', 0, 1)

        def run(ie, other=PEC):
            m = mo.Model(1.3, [(1, 1), (2.5, 1)])
            m.add(S, [mo.Face('PEN', 0, 1, ie), other], cap)
            return m, solve(m, [PW], RH)[1]
        for other in (PEC, PMC, mo.Face('GIBC', 0, 1, law=5j),
                      mo.Face('GIBC', 0, 1, law=30*np.array([[2j, 1j], [1j, 3j]])),
                      mo.Face('GIBC', 0, 1, law=mo.Stack([(4, 1, 0, 0.02)]))):
            F0 = run('PMCHWT', other)[1]
            for ie in ('PS', 'CPS'):
                m, F = run(ie, other)
                if other.lawkind is None or other.opaque:
                    self.assertEqual({s.mix for s in m.sets if s.face.ie == ie and s.base is None}, {(0, 1)})
                self.assertLess(rel(F, F0), 1e-10, (ie, other.type))
        F0, P0 = run('PMCHWT')[1], run('PMCHWT', PMC)[1]
        keep = mo.Model._psmix
        try:                                                    # one-region rows at the rim
            mo.Model._psmix = lambda self, halves: None
            e, f = rel(run('PS')[1], F0), rel(run('PS', PMC)[1], P0)
        finally:
            mo.Model._psmix = keep
        self.assertTrue(e > 3e-2 and f > 3e-2, (e, f))
        keep = mo.Model._psmix, mo.Model._seam
        try:                                                    # naive: each half tested by its own row
            mo.Model._psmix, mo.Model._seam = (lambda self, halves: None), (lambda self, c, w: c)
            g = rel(run('PS')[1], F0)
        finally:
            mo.Model._psmix, mo.Model._seam = keep
        self.assertGreater(g, 0.3)
        for law in (5j, np.diag([2j, 3j])):                     # labelled GIBC ie PS: refused, not EFIE
            m = mo.Model(1.3, [(1, 1), (2.5, 1)])
            m.add(S, [mo.Face('PEN', 0, 1), mo.Face('GIBC', 0, 1, 'PS', law=law)], cap)
            with self.assertRaisesRegex(ValueError, 'EFIE rows'):
                m.build()


class View(unittest.TestCase):
    def test_polygons(self):
        F, C = en.flat(P, T, 1), en.curved(P, T, 1, UNIT)
        np.testing.assert_array_equal(view.polygons(F), P[T])
        Q = view.polygons(C, 4)                                       # (nt, 12, 3): 4 points per edge
        np.testing.assert_allclose(Q[:, ::4], P[T], atol=1e-15)       # edge starts: the vertices
        X = C.x.reshape(C.nt, 6, 3)
        np.testing.assert_allclose(Q[:, 2::4], X[:, [5, 3, 4]], atol=1e-15)   # t = 1/2: the mid nodes
        r = np.linalg.norm(Q, axis=2)
        self.assertLess(np.abs(r - 1).max(), 2e-3)                    # quadratic edges near the sphere
        self.assertGreater(np.abs(np.linalg.norm(view.polygons(en.flat(P, T, 1)).mean(1), axis=1) - 1).max(), 0.05)

    @unittest.skipUnless(importlib.util.find_spec('matplotlib'), 'no matplotlib')
    def test_draw(self):
        from matplotlib.figure import Figure
        m = mo.Model(1.0, [(1, 1), (2, 1)])
        m.add(en.flat(P, T, 1), mo.Face('PEN', 0, 1))
        m.add(en.flat(0.5*P, T, 1), mo.Face('PEC', 1, -1))
        ax = Figure().add_subplot(projection='3d')
        self.assertEqual(view.draw(ax, m), [len(T)]*2)
        half = view.draw(ax, m, cut=(0, -1, 0), legend=False)
        self.assertTrue(all(0 < h < len(T) for h in half))
        S = en.flat(P, T, 1)
        up = P[T].mean(1)[:, 2] > 0
        self.assertEqual(view.draw(ax, [(S, 'top', up), (S, 'rest', ~up)]), [up.sum(), (~up).sum()])
        m = mo.Model(1.0, [(1, 1), (2, 1)])
        m.add(S, [mo.Face('PEN', 0, 1), mo.Face('PEC', 0, 1)], up.astype(int))
        self.assertEqual(view.draw(ax, m), [(~up).sum(), up.sum()])


class Interface(unittest.TestCase):
    """One surface, several faces between the same two regions (Model.add with labels)."""

    GEO = (('flat', 1), ('curved', 1), ('flat', 2), ('curved', 2), ('flat', 3), ('curved', 3))
    CASES = [('PEC', g, p) for g, p in GEO] + [('PMC', g, p) for g, p in GEO if (g, p) not in (('curved', 2), ('curved', 3))]

    def surf(self, geo, p, t=T):
        return en.flat(P, t, p) if geo == 'flat' else en.curved(P, t, p, UNIT)

    def test_uniform_labels(self):
        """All triangles one type (PEN, PEC or PMC), media differ: the labelled fill equals the plain-face fill
        (bitwise); metal: two side sets, no mean set.  Flat and curved, p = 1..3 (PEN: flat p = 1; PMC: not curved
        p = 2, 3)."""
        for kind, geo, p in [('PEN', 'flat', 1)] + self.CASES:
            Z = []
            for lab in (None, np.zeros(len(T), int)):
                m = mo.Model(1.1, [(1, 1), (2.0 + 0.1j, 1.2)])
                m.add(self.surf(geo, p), [mo.Face(kind, 0, 1)] if lab is not None else mo.Face(kind, 0, 1), lab)
                Z.append(m.fill())
            self.assertEqual(len(m.sets), 2)
            self.assertTrue(np.array_equal(*Z), (kind, geo, p))

    def test_sheet(self):
        """Equal media: the box is transparent; the sum of the side currents of a PEC (PMC) cap equals the
        current of the same cap as a sheet in free space.  Side unknowns lie on the inner edges of the cap, mean
        unknowns on the inner edges of the PEN triangles; the rim (12 edges) has p junction functions per edge;
        the two sides do not couple.  Flat and curved, p = 1..3 (PMC: not curved p = 2, 3)."""
        cap = P[T].mean(1)[:, 2] > 0.3
        count = {1: (78, 30), 2: (268, 108), 3: (570, 234)}
        for kind, geo, p in self.CASES:
            m = mo.Model(1.2, [(1, 1), (1, 1)])
            m.add(self.surf(geo, p), [mo.Face('PEN', 0, 1), mo.Face(kind, 0, 1)], cap.astype(int))
            Z = m.fill()
            x = np.linalg.solve(Z, m.rhs([PW]))
            ref = mo.Model(1.2, [(1, 1)])
            ref.add(self.surf(geo, p, T[cap]), mo.Face(kind, 0, 0))
            xr = np.linalg.solve(ref.fill(), ref.rhs([PW]))
            s1, s2 = m.sets[2:]
            k, (nd, ns) = 'JM'[kind == 'PMC'], count[p]
            self.assertEqual(([s.kind for s in m.sets], [s.N for s in m.sets], len(xr), m.N),
                             (['J', 'M', k, k], [nd, nd, ns, ns], ns, 2*nd + 2*ns + 12*p))
            self.assertFalse(Z[s1.off:s1.off + ns, s2.off:s2.off + ns].any())
            x1, x2 = x[s1.off:s1.off + ns], x[s2.off:s2.off + ns]
            self.assertLess(rel(x1 + x2, xr), 1e-10, (geo, p, kind))
        with self.assertRaises(ValueError):
            m.add(en.flat(P, T, 1), [mo.Face('PEC', 0, 0)], np.zeros(len(T), int))
            m.build()

    def test_impedance(self):
        """IBC (RT M per side, Eq. ifimp) or GIBC metal (form by Eq. select) in an interface.  Lossless cap on a
        lossless PEN sphere: IBC Z = 1j optical-theorem error over the PEC cap < 3e-3 (measured 1.6e-3); GIBC 1j:
        shielding form, the same bound (2.1e-3); GIBC 2000j: mean + sheet, optical theorem < 1e-4 (2.9e-5).
        Closed GIBC interface by labels = the plain GIBC face (bitwise).  Zero Z row (Z = diag(0, 50j),
        shielding: no Gram coupling in that row) = diag(1e-9, 50j).  Rim rows stay Gram rows beside an
        RT-projected face.  A PEN part beside a GIBC face part = one interface (1e-10)."""
        cap, d = (P[T].mean(1)[:, 2] > 0.5).astype(int), mo.directions()
        D = np.vstack([d[0], [[0, 0, 1]]])

        def run(faces, label=cap, S=en.flat(P, T, 1)):
            m = mo.Model(1.0, [(1, 1), (2.5, 1)])
            m.add(S, faces, label)
            Z = m.fill()
            return Z, m.far(np.linalg.solve(Z, m.rhs([PW])), D)

        err = (lambda F: (4*np.pi*F[-1, 0].imag - d[1] @ np.sum(abs(F[:-1])**2, 1))/(d[1] @ np.sum(abs(F[:-1])**2, 1)))
        e0 = err(run([mo.Face('PEN', 0, 1), mo.Face('PEC', 0, 1)])[1])
        for z in (1j, 1j*np.array([[1, 0.3], [0.3, 1]])):                    # IBC; GIBC shielding form
            self.assertLess(abs(err(run([mo.Face('PEN', 0, 1), mo.Face('GIBC', 0, 1, law=z)])[1]) - e0), 3e-3)
        F = run([mo.Face('PEN', 0, 1), mo.Face('GIBC', 0, 1, law=2000j*np.array([[1, 0.3], [0.3, 1]]))])[1]
        self.assertLess(abs(err(F)), 1e-4)                                    # mean + sheet: symmetric form
        z, Z = mo.Stack([(1, 1, 100, 0.01)]).z(1.3), []
        for faces, label in (([mo.Face('GIBC', 0, 1, law=z)], np.zeros(len(T), int)), (mo.Face('GIBC', 0, 1, law=z), None)):
            m = mo.Model(1.3, [(1, 1), (2.5, 1)])
            m.add(en.flat(P, T, 1), faces, label)                             # interface: no de-embedding
            Z.append(m.fill())
        self.assertTrue(np.array_equal(*Z))
        Fz = [run([mo.Face('PEN', 0, 1), mo.Face('GIBC', 0, 1, law=np.diag([e, 50j]))])[1] for e in (0, 1e-9)]
        self.assertLess(rel(*Fz), 1e-8)                                       # zero Z row
        m = mo.Model(1.0, [(1, 1), (2.5, 1)])                                 # RT projection elsewhere: rim
        m.add(en.flat(P, T, 1), [mo.Face('PEN', 0, 1), mo.Face('GIBC', 0, 1, law=100 - 50j)], cap)   # rows stay Gram
        m.add(en.flat(0.3*P + [1.5, 0, 0], T, 1), mo.Face('GIBC', 0, -1, 'CFIE', law=100.0))
        Z = m.fill()
        W = np.array(Z)
        m._bcrows(W)
        self.assertTrue(np.array_equal(Z, W))
        m = mo.Model(1.0, [(1, 1), (2.5, 1)])                                 # PEN part + GIBC face part
        m.add(en.flat(P, T[cap == 0], 1), mo.Face('PEN', 0, 1))
        m.add(en.flat(P, T[cap == 1], 1), mo.Face('GIBC', 0, 1, law=np.full((2, 2), 100j)))
        F2 = m.far(np.linalg.solve(m.fill(), m.rhs([PW])), D)
        self.assertLess(rel(F2, run([mo.Face('PEN', 0, 1), mo.Face('GIBC', 0, 1, law=np.full((2, 2), 100j))])[1]), 1e-10)

    def test_film_rim(self):
        """GIBC film cap in an interface of equal media (Eq. msheet) = the open sheet: near E at r 1.6, octasphere
        level 2, flat p = 2, film eps 2 + 0.2i, t 0.02: < 1e-3 (measured 4.9e-4; side currents with m mapped:
        0.66)."""
        Pa, Ta = octasphere(2)
        up = Pa[Ta].mean(1)[:, 2] > 0
        used = np.unique(Ta[up])
        mp = np.full(len(Pa), -1)
        mp[used] = np.arange(len(used))
        pts = 1.6*UNIT(np.random.default_rng(1).normal(size=(24, 3)))
        z, E = mo.Stack([(2 + 0.2j, 1, 0, 0.02)]).z(1.0, (1, 1)), []
        for media, S, faces, label in (([(1, 1)], en.flat(Pa[used], mp[Ta[up]], 2), mo.Face('GIBC', 0, 0, law=z), None),
                                       ([(1, 1)]*2, en.flat(Pa, Ta, 2),
                                        [mo.Face('PEN', 0, 1), mo.Face('GIBC', 0, 1, law=z)],
                                        up.astype(int))):
            m = mo.Model(1.0, media)
            m.add(S, faces, label)
            E.append(m.fields(np.linalg.solve(m.fill(), m.rhs([PW])), pts, 0)[0])
        self.assertLess(rel(*E), 1e-3)

    def test_forms(self):
        """Selection (Model._sheetform) on a rim (cap on an eps 2.2 sphere), flat p = 1: penetrable Z = 1e-8j
        [1, .5; .5, 1] takes the shielding form and equals PEC < 1e-6 (measured 1e-8; mean + sheet: 3.6e-2,
        O(h)).  Against the 3D PMCHWT cap (rim.py, level 1, flat p = 2, near E): dielectric film (eps 2 + 0.2i,
        t 0.02) mean + sheet < 3.6e-3 (2.4e-3; shielding 0.11); conducting film (1 + 2000i, t 0.01) shielding
        < 0.13 (8.6e-2; mean + sheet 0.14).  Each time the rule picks the better form."""
        import rim                                                            # rim imports this module
        F = []
        for face in (mo.Face('PEC', 0, 1), mo.Face('GIBC', 0, 1, law=1e-8j*np.array([[1, 0.5], [0.5, 1]]))):
            m = mo.Model(1.0, [(1, 1), (2.2, 1)])
            m.add(en.flat(P, T, 1), [mo.Face('PEN', 0, 1), face], (P[T].mean(1)[:, 2] > 0).astype(int))
            F.append(m.far(np.linalg.solve(m.fill(), m.rhs([PW])), RH))
        self.assertLess(rel(F[1], F[0]), 1e-6)
        for (eps, t), good, other, bound in (((2 + 0.2j, 0.02), 0.0, np.inf, 3.6e-3),
                                             ((1 + 2000j, 0.01), np.inf, 0.0, 0.13)):
            E3 = rim.shell(1, 2, eps, t, 2.2)[0]
            e = {cs: rel(rim.film(1, 2, eps, t, 2.2, cs)[0], E3) for cs in (0.0, np.inf, None)}
            self.assertEqual(e[None], e[good])                                # the rule picks this form
            self.assertLess(e[good], bound)
            self.assertLess(1.5*e[good], e[other])

    def test_mixed(self):
        """One face type per face, several types in one interface (icosphere level 2, eps 2.5 core): PEN, PEC,
        GIBC shielding (5j), GIBC film (2000j), PMC.  Labelled = per-face parts (measured 1e-15); lossless
        optical theorem < 2e-2 (1.2e-2, rim O(h)); GIBC 1e-8j beside PEC = PEC (4e-11).  Film beside PEC: free
        sheet edge (no J_s, M_s junction halves), optical theorem < 1e-3 (1.0e-4; J_s into the PEC: 7e-2)."""
        Pb, Tb = icosphere(2)
        c, z = Pb[Tb].mean(1), np.array([[1, .3], [.3, 1]])
        ang, d, w = np.arctan2(c[:, 1], c[:, 0]), *mo.directions()
        lab = np.zeros(len(Tb), int)
        lab[(c[:, 2] > 0.3) & (ang > 0)], lab[(c[:, 2] > 0.3) & (ang <= 0)] = 1, 2
        lab[(c[:, 2] < -0.3) & (ang > 0)], lab[(c[:, 2] < -0.3) & (ang <= 0)] = 3, 4
        F = [mo.Face('PEN', 0, 1), mo.Face('PEC', 0, 1), mo.Face('GIBC', 0, 1, law=5j*z), mo.Face('GIBC', 0, 1, law=2000j*z),
             mo.Face('PMC', 0, 1)]

        def run(parts):
            m = mo.Model(1.0, [(1, 1), (2.5, 1)])
            for S, f, lb in parts:
                m.add(S, f, lb)
            Fr = m.far(np.linalg.solve(m.fill(), m.rhs([PW])), np.vstack([d, [[0, 0, 1]]]))
            s = w @ np.sum(abs(Fr[:-1])**2, 1)
            return m, Fr, abs(4*np.pi*Fr[-1, 0].imag - s)/s
        m, F1, e = run([(en.flat(Pb, Tb, 1), F, lab)])
        self.assertLess(rel(run([(en.flat(Pb, Tb[lab == k], 1), F[k], None) for k in range(5)])[1], F1), 1e-12)
        self.assertLess(e, 2e-2)
        self.assertFalse([st for st in m.sets if st.ms and st.jdof])
        F0, Fp = list(F), list(F)
        F0[2], Fp[2] = mo.Face('GIBC', 0, 1, law=1e-8j*z), mo.Face('PEC', 0, 1)
        self.assertLess(rel(run([(en.flat(Pb, Tb, 1), F0, lab)])[1], run([(en.flat(Pb, Tb, 1), Fp, lab)])[1]), 1e-9)
        half = (c[:, 2] > 0).astype(int)
        self.assertLess(run([(en.flat(Pb, Tb, 1), [F[1], F[3]], half)])[2], 1e-3)

    def test_numpy_only(self):
        """Impedance rows without scipy (dense fallback) equal the sparse route (1e-14)."""
        import builtins
        from unittest import mock
        cap, real = (P[T].mean(1)[:, 2] > 0.5).astype(int), builtins.__import__

        def fill():
            m = mo.Model(1.0, [(1, 1), (2.5, 1)])
            m.add(en.flat(P, T, 1), [mo.Face('PEN', 0, 1), mo.Face('GIBC', 0, 1, law=mo.Stack([(2 + 0.2j, 1, 0, 0.05)]))],
                  cap)
            return m.fill()

        def no_scipy(name, *a, **k):
            if name.startswith('scipy'):
                raise ImportError(name)
            return real(name, *a, **k)
        Z = fill()
        with mock.patch('builtins.__import__', no_scipy):
            W = fill()
        self.assertLess(np.abs(Z - W).max(), 1e-14*np.abs(Z).max())


class Impedance(unittest.TestCase):
    """IBC and GIBC faces (EFIE: RT M, Eq. ifimp; CFIE, MFIE: m by RT projection) against the impedance
    series; Stack physics; zero impedance = PEC bitwise.  Curved p = 2, level 1."""
    k0, S = 1.3, en.curved(P, T, 2, UNIT)

    def far(self, m, src=(PW,), Z=None):
        return solve(m, list(src), RH, Z)

    def test_stack(self):
        k0, sg = self.k0, 1e6
        lz = (1 - 1j)*np.sqrt(k0*mo.ETA0/(2*sg))                       # Leontovich, e^{-iwt}
        d = np.sqrt(2/(k0*mo.ETA0*sg))                                  # skin depth
        bare = mo.Stack([], (sg, 1)).zs(k0)
        self.assertLess(abs(bare/lz - 1), 1e-8)           # displacement current: 2e-9
        self.assertLess(abs(mo.Stack([(1, 1, sg, 12*d)], 'PEC').zs(k0)/bare - 1), 1e-9)     # thick layer
        lay = (2.2, 1.1, 30.0, 0.05)
        self.assertLess(abs(mo.Stack([lay], (sg, 1)).zs(k0)/mo.Stack([lay, (1, 1, sg, 12*d)], 'PEC').zs(k0) - 1),
                        1e-9)
        t = 1e-3*d                                                      # thin sheet: Z = 1/(sigma t)
        np.testing.assert_allclose(mo.Stack([(1, 1, sg, t)]).z(k0)*sg*t, np.ones((2, 2)), rtol=1e-6)
        a, b = (1, 1, 50.0, 0.02), (4.0, 2.0, 0.0, 0.03)
        Z = mo.Stack([a, b]).z(k0)
        np.testing.assert_allclose(Z, Z.T, rtol=1e-12)                 # reciprocal
        np.testing.assert_allclose(mo.Stack([b, a]).z(k0), Z[::-1, ::-1], rtol=1e-12)
        np.testing.assert_allclose(mo.Stack([a[:3] + (0.01,), a[:3] + (0.01,), b]).z(k0), Z, rtol=1e-12)
        self.assertGreater(abs(Z[0, 0] - Z[1, 1]), 0.1*abs(Z[0, 0]))
        st, back = mo.Stack([a, b]), (2.5, 1.5)                        # de-embedding (Eq. stack)
        Zd = st.z(k0, back)
        np.testing.assert_allclose(Zd, Zd.T, rtol=1e-12)
        np.testing.assert_allclose(Zd, mo.Stack([a, b, (*back, 0, -0.05)]).z(k0), rtol=1e-12)
        m = mo.Model(k0, [(1, 1), back])
        np.testing.assert_allclose(m._zmat(mo.Face('GIBC', 0, 1, law=st))*mo.ETA0, Zd, rtol=1e-12)
        np.testing.assert_allclose(m._zmat(mo.Face('GIBC', 0, 1, law=st), False)*mo.ETA0, Z, rtol=1e-12)

    def test_ibc(self):
        zs = 150 - 150j
        m = mo.Model(self.k0, [(1, 1)])
        m.add(self.S, mo.Face('GIBC', 0, -1, law=zs))
        x, F = self.far(m)
        L = se.Layered(self.k0, [1.0], [(1, 1)], 'ibc', [PW], zs=zs)
        self.assertLess(rel(F, L.far(RH)), 3e-3)
        pts = 1.4*RH[:6]
        E, H = m.fields(x, pts, 0, [PW])
        Er, Hr = L.fields(pts)
        self.assertLess(max(rel(E, Er), rel(H, Hr)), 3e-3)
        ref = se.Layered(self.k0, [1.0], [(1, 1)], 'pec', [PW]).far(RH)
        self.assertGreater(rel(F, ref), 0.3)                            # not the PEC answer

    def test_opaque_placements(self):
        """Opaque law Zs on a wall (two regions; source outside): the far field of the one-side face (measured
        4e-15), sets J, J, M, M.  On a closed sheet (one region): each side sees Zs, Z = diag(Zs, Zs) (bitwise);
        against the impedance-sphere series < 3e-3 (1.6e-3)."""
        zs, F = 150 - 150j, []
        for face, media in ((mo.Face('GIBC', 0, -1, law=zs), [(1, 1)]), (mo.Face('GIBC', 0, 1, law=zs), [(1, 1), (3, 1)]),
                            (mo.Face('GIBC', 0, 0, law=zs), [(1, 1)]), (mo.Face('GIBC', 0, 0, law=np.diag([zs, zs])), [(1, 1)])):
            m = mo.Model(self.k0, media)
            m.add(self.S, face)
            F.append(self.far(m)[1])
            self.assertEqual((face.place, face.lawkind), [('side', 'opaque'), ('wall', 'opaque'), ('sheet', 'opaque'),
                                                          ('sheet', 'twoport')][len(F) - 1])
        self.assertEqual([s.kind for s in m.sets], ['J', 'M'])
        self.assertLess(rel(F[1], F[0]), 1e-12)
        self.assertTrue(np.array_equal(F[2], F[3]))
        self.assertLess(rel(F[2], se.Layered(self.k0, [1.0], [(1, 1)], 'ibc', [PW], zs=zs).far(RH)), 3e-3)

    def test_stripes(self):
        """fill in stripes of 100 kB against one stripe: Z to 1e-12 (rounding; measured 2e-15) for the projected m
        (CFIE two-port wall; row stripes), for the sheet mean fields beside a projected m (closed Stack sheet,
        CFIE opaque core; row stripes) and for the sheet alone (column stripes).  Python peak memory beside Z in
        a warm fill: < 0.3 Z in stripes (measured 0.05 to 0.16), > 1 Z in one stripe (the second matrix)."""
        import tracemalloc
        P2, T2 = icosphere(2)
        S2, sheet = en.flat(P2, T2, 1), mo.Face('GIBC', 0, 0, law=mo.Stack([(2, 1, 0, 0.02)]))
        core = (en.flat(0.6*P, T, 1), mo.Face('GIBC', 0, -1, 'CFIE', law=150 - 150j))
        cases = ([(S2, mo.Face('GIBC', 0, 1, 'CFIE', 0.3, law=mo.Stack([(6, 2, 0, 0.08), (1, 1, 300, 0.004)])))],
                 [(S2, sheet), core], [(S2, sheet)])
        keep = mo.STRIPE
        try:
            for parts in cases:
                Z, extra = [], []
                for mo.STRIPE in (1 << 40, 100000):
                    m = mo.Model(1.3, [(1, 1), (2, 1)])
                    for S, face in parts:
                        m.add(S, face)
                    m.fill()                                              # Gram tables and LU cached
                    tracemalloc.start()
                    Z.append(m.fill())
                    extra.append(tracemalloc.get_traced_memory()[1]/Z[-1].nbytes - 1)
                    tracemalloc.stop()
                self.assertGreater(len(list(m._stripes(0))), 20)
                self.assertLess(np.abs(Z[1] - Z[0]).max(), 1e-12*np.abs(Z[0]).max())
                self.assertTrue(extra[0] > 1 and extra[1] < 0.3, extra)
        finally:
            mo.STRIPE = keep

    def test_registry(self):
        """FORMS holds every (type, law, placement, ie) of the model and no other; a new entry is used by build."""
        ie3 = ('EFIE', 'MFIE', 'CFIE')
        keys = ({('PEN', None, 'wall', i) for i in ('PMCHWT', 'PS', 'CPS')} | {('GIBC', 'twoport', 'wall', 'PS')}
                | {(t, None, q, i) for t in ('PEC', 'PMC') for q in ('side', 'wall') for i in ie3}
                | {(t, None, 'sheet', 'EFIE') for t in ('PEC', 'PMC')}
                | {('GIBC', 'opaque', q, 'EFIE') for q in ('side', 'wall', 'sheet')}
                | {('GIBC', 'twoport', q, 'EFIE') for q in ('wall', 'sheet')}
                | {('GIBC', 'opaque', 'side', i) for i in ie3[1:]} | {('GIBC', 'twoport', 'wall', i) for i in ie3[1:]})
        self.assertEqual(set(mo.FORMS), keys)
        key, Z = ('GIBC', 'opaque', 'wall', 'CFIE'), []
        try:
            mo.FORMS[key] = lambda model, S, face, t0: model._sets(S, face, t0, [('J', [(face.plus, 1, 1)]),
                                                                                 ('J', [(face.minus, 1, -1)])])
            for face in (mo.Face('GIBC', 0, 1, 'CFIE', law=5.0), mo.Face('PEC', 0, 1, 'CFIE')):
                m = mo.Model(self.k0, [(1, 1), (2, 1)])
                m.add(en.flat(P, T, 1), face)
                Z.append(m.fill())
        finally:
            del mo.FORMS[key]
        self.assertTrue(np.array_equal(*Z) and Z[0].shape == (2*m.sets[0].N,)*2)
        self.assertNotIn(key, mo.FORMS)

    def test_ibc_stack(self):
        """Coating on PEC as one input Zs; a Stack and its Zs give the same matrix but the normal-polarisation
        terms (Eq. npol: M rows only)."""
        st = mo.Stack([(2.0, 1.0, 0.5, 0.05)], 'PEC')
        Z = []
        for z in (st, st.zs(self.k0)):
            m = mo.Model(self.k0, [(1, 1)])
            m.add(self.S, mo.Face('GIBC', 0, -1, law=z))
            Z.append(m.fill())
        J, M = m.sets
        self.assertTrue(np.array_equal(Z[0][:J.N], Z[1][:J.N]) and not np.array_equal(*Z))
        F = self.far(m, Z=Z[1])[1]
        self.assertLess(rel(F, se.Layered(self.k0, [1.0], [(1, 1)], 'ibc', [PW], zs=st.zs(self.k0)).far(RH)), 3e-3)

    def test_gibc(self):
        """Lossy shell (c 4.8e-3: shielding form), EFIE and CFIE on both sides, against the sheet series: far
        field < 2e-3 (measured 1.2e-3), inner fields < 2e-3 (9.9e-4).  EFIE: sets J1 J2 M1 M2 (2 x 2 law: the
        series has no normal polarisation, test_npol_shield); CFIE: projected."""
        st = mo.Stack([(1, 1, 100.0, 0.01)])
        L = se.Layered(self.k0, [1.0], [(1, 1), (1, 1)], None, [PW], sheets={1: st.z(self.k0, (1, 1))})
        Er, Hr = L.fields(0.5*RH[:6])
        for form in ('EFIE', 'CFIE'):
            m = mo.Model(self.k0, [(1, 1), (1, 1)])
            m.add(self.S, mo.Face('GIBC', 0, 1, form, 0.3, law=st.z(self.k0, (1, 1)) if form == 'EFIE' else st))
            x, F = self.far(m)
            self.assertLess(rel(F, L.far(RH)), 2e-3, form)
            E, H = m.fields(x, 0.5*RH[:6], 1)
            self.assertLess(max(rel(E, Er), rel(H, Hr)), 2e-3, form)
        self.assertEqual([S.proj for S in m.sets], [True, True])
        m = mo.Model(self.k0, [(1, 1), (1, 1)])
        m.add(self.S, mo.Face('GIBC', 0, 1, law=st))
        m.build()
        self.assertEqual([[s for _, s, _ in S.sides] for S in m.sets], [[1, 0], [1, 0], [1], [1]])   # J1 J2 M1 M2

    def test_npol_shield(self):
        """Normal polarisation of lossy Stack films (Eq. npol, energy form).  Film sigma 3, t 0.03 against the
        exact shell: inner fields of a plane wave and far field of an inner dipole < 3e-3 (measured 4.3e-4,
        3.6e-4; 2 x 2 law, no term: 3.7e-2, 3.6e-2).  Reciprocity through the film, dipole A outside, B inside:
        sigma 100, t 0.01 and a two-layer film (conductor on a magnetic dielectric) < 1e-3 (1.0e-4, 1.6e-4;
        with the side-b part in the side-a row: 10)."""
        k0, pin = self.k0, 0.5*RH[:6]
        st, dip = mo.Stack([(1, 1, 3.0, 0.03)]), mo.Dipole([0.2, 0.1, 0.3], [1, 0, 1], 'e', 1/mo.ETA0, region=1)
        shell = lambda src: se.Layered(k0, [1.0, 0.97], [(1, 1), (1 + 3j*mo.ETA0/k0, 1), (1, 1)], None, src)
        m = mo.Model(k0, [(1, 1), (1, 1)])
        m.add(self.S, mo.Face('GIBC', 0, 1, law=st))
        Z = m.fill()
        x, _ = self.far(m, [PW], Z)
        self.assertLess(rel(m.fields(x, pin, 1)[0], shell([PW]).fields(pin)[0]), 3e-3)
        self.assertLess(rel(self.far(m, [dip], Z)[1], shell([dip]).far(RH)), 3e-3)
        rA, pA, rB, pB = np.array([1.2, 0.9, 1.0]), np.array([1., 0, 1]), np.array([0.2, 0.1, 0.3]), np.array([0, 1., 1])
        for st, med in ((mo.Stack([(1, 1, 100.0, 0.01)]), (1, 1)),
                        (mo.Stack([(1, 1, 50.0, 0.02), (4.0, 2.0, 0.0, 0.03)]), (2, 1))):
            m = mo.Model(k0, [(1, 1), med])
            m.add(self.S, mo.Face('GIBC', 0, 1, law=st))
            Z = m.fill()
            xA = np.linalg.solve(Z, m.rhs([mo.Dipole(rA, pA, 'e', 1.0, region=0)]))
            xB = np.linalg.solve(Z, m.rhs([mo.Dipole(rB, pB, 'e', 1.0, region=1)]))
            EA, EB = m.fields(xA, [rB], 1)[0][0] @ pB, m.fields(xB, [rA], 0)[0][0] @ pA
            self.assertLess(abs(EA - EB)/abs(EA), 1e-3, st.layers)

    def test_ps_film(self):
        """Two-port film, PS (J_a, M_a; side b by x_b = -Gamma x_a, Gamma = ABCD, _f_ps), inside eps 2, against
        the sheet series: far field, fields of region b.  Film eps 3, mu 3, t 0.03: 2.0e-3, 7.0e-4 (sign of B:
        0.31, of C: 0.08); lossy film sigma 10, t 0.01: 1.2e-3, 1.8e-3 (sign of B, C: fields 0.16, 2.3).  2 N
        unknowns, n x parts projected.  Stack and its 2 x 2 Z: one Gamma (1e-12)."""
        med = [(1, 1), (2, 1)]
        for lay, bf, bi in (((3, 3, 0, 0.03), 3e-3, 1.1e-3), ((1, 1, 10.0, 0.01), 1.8e-3, 2.7e-3)):
            st = mo.Stack([lay])
            L = se.Layered(self.k0, [1.0], [(1, 1), med[1]], None, [PW], sheets={1: st.z(self.k0, med[1])})
            m = mo.Model(self.k0, med)
            m.add(self.S, mo.Face('GIBC', 0, 1, 'PS', law=st))
            x, F = self.far(m)
            self.assertLess(rel(F, L.far(RH)), bf, lay)
            E, H = m.fields(x, 0.5*RH[:6], 1)
            Er, Hr = L.fields(0.5*RH[:6])
            self.assertLess(max(rel(E, Er), rel(H, Hr)), bi, lay)
        self.assertEqual(([S.kind for S in m.sets], m.N), (['J', 'M'], 2*self.S.N))
        G = [m._gamma(mo.Face('GIBC', 0, 1, 'PS', law=z)) for z in (st.z(self.k0, med[1]), st)]
        self.assertLess(rel(*G), 1e-12)

    def test_ps_no_film(self):
        """PS film with no layers (Gamma = I) = the PEN PS face (bitwise); an opaque law has no PS form."""
        S, Z = en.curved(P, T, 1, UNIT), []
        for f in (mo.Face('PEN', 0, 1, 'PS'), mo.Face('GIBC', 0, 1, 'PS', law=mo.Stack([]))):
            m = mo.Model(self.k0, [(1, 1), (2, 1.5)])
            m.add(S, f)
            Z.append(m.fill())
        self.assertTrue(np.array_equal(*Z))
        with self.assertRaises(ValueError):
            mo.Face('GIBC', 0, -1, 'PS', law=100.0).form

    def test_zero_law(self):
        """Zero impedance = the PEC face of the same placement: one side EFIE and CFIE, wall, interface rim
        (bitwise); closed sheet (currents 1e-12: J of the PEC sheet, M = 0)."""
        cap, Z2 = (P[T].mean(1)[:, 2] > 0.5).astype(int), np.zeros((2, 2))
        for S, media, args, law, label in ((self.S, [(1, 1)], (0, -1, 'EFIE'), 0, None),
                                           (self.S, [(1, 1)], (0, -1, 'CFIE', 0.3), 0, None),
                                           (self.S, [(1, 1), (1, 1)], (0, 1), Z2, None),
                                           (en.flat(P, T, 1), [(1, 1), (2.5, 1)], (0, 1), 0, cap),
                                           (self.S, [(1, 1)], (0, 0), 0, None)):
            Z, X = [], []
            for f in (mo.Face('GIBC', *args, law=law), mo.Face('PEC', *args)):
                m = mo.Model(self.k0, media)
                m.add(S, f if label is None else [mo.Face('PEN', 0, 1), f], label)
                Z.append(m.fill())
                if args == (0, 0):
                    X.append(np.linalg.solve(Z[-1], m.rhs([PW])))
            if X:
                self.assertLess(rel(*X), 1e-12)
            else:
                self.assertTrue(np.array_equal(*Z), args)

    def test_npol_faces(self):
        """EFIE Stack faces against the exact shell (Eq. npol): closed coat mu 4 or eps 2 + 0.2i, t 0.05 (GIBC face,
        de-embedded) < 1.2e-2 (3.4e-3, 6.9e-3; TL sheet without the terms 0.11, 0.20); coat eps 2 + 0.2i on PEC (IBC face) < 5e-3 (3.4e-3); the IBC face with the field on its minus
        side = the plus-side face (1e-10).  Impedance metal with a rim: no correction."""
        t = 0.05
        for lay in ((1, 4, 0, t), (2 + 0.2j, 1, 0, t)):
            m = mo.Model(self.k0, [(1, 1), (1, 1)])
            m.add(self.S, mo.Face('GIBC', 0, 1, law=mo.Stack([lay])))
            ex = se.Layered(self.k0, [1.0, 1 - t], [(1, 1), lay[:2], (1, 1)], None, [PW]).far(RH)
            self.assertLess(rel(self.far(m)[1], ex), 1.2e-2, lay)
        st, F = mo.Stack([(2 + 0.2j, 1, 0, t)], 'PEC'), []
        for S, face in ((self.S, mo.Face('GIBC', 0, -1, law=st)),
                        (en.curved(P, T[:, ::-1], 2, UNIT), mo.Face('GIBC', -1, 0, law=st))):
            m = mo.Model(self.k0, [(1, 1)])
            m.add(S, face)
            F.append(self.far(m)[1])
        ex = se.Layered(self.k0, [1.0, 1 - t], [(1, 1), (2 + 0.2j, 1)], 'pec', [PW]).far(RH)
        self.assertLess(rel(F[0], ex), 5e-3)
        self.assertLess(rel(F[1], F[0]), 1e-10)
        m = mo.Model(self.k0, [(1, 1), (1, 1)])                       # metal with a rim: no correction
        m.add(self.S, [mo.Face('PEN', 0, 1), mo.Face('GIBC', 0, 1, law=mo.Stack([(1, 4, 0, t)]))],
              (P[T].mean(1)[:, 2] > 0).astype(int))
        m.build()
        self.assertFalse(any(st.npe or st.nps is not None for st in m.sets))
        self.assertTrue(any(st.ms for st in m.sets))

    def test_sheet(self):
        """Open sheet (same region on both sides): total J and M (Eq. gstc).  Closed sheet against the series:
        Z = R (resistive), Z matrix of an asymmetric lossy stack (one-J model off by 0.35), bounds 1.5 times the
        measured 1.26e-3, 1.25e-3.  Closed Stack sheet, Eq. (npsheet): the stack against the exact shell 7.1e-4
        (TL 4.5e-2); films t 0.01 eps 2 + 0.2i, mu 4: 9.5e-3, 5.1e-3 (mesh-limited; TL 0.22, 0.13); lossless film: optical
        theorem 4.3e-4 (sca of second order in the film); e-dipole at r 1.6: 2.2e-2 (TL 0.15).  Open lossless asymmetric cap (rim: no correction):
        optical theorem and reciprocity (measured 1e-15); beside a lossless EFIE IBC sphere (r 0.4; RT M) 1.2e-6,
        1.2e-5 = the sphere alone.  Beside a CFIE IBC core (r 0.6, 150 - 150i): = the EFIE core < 1.2e-3 (5.5e-4;
        core alone 5.6e-4).  Junction edge and gap refused."""
        st = mo.Stack([(6, 2, 0, 0.08), (1, 1, 300, 0.004)])
        for z in (200.0, st.z(self.k0, (1, 1))):
            m = mo.Model(self.k0, [(1, 1)])
            m.add(self.S, mo.Face('GIBC', 0, 0, law=z*np.ones((2, 2))))
            ref = se.Layered(self.k0, [1.0], [(1, 1), (1, 1)], None, [PW], sheets={1: z*np.ones((2, 2))}).far(RH)
            self.assertLess(rel(self.far(m)[1], ref), 1.9e-3)
            self.assertEqual([s.kind for s in m.sets], ['J'] if np.ndim(z) == 0 else ['J', 'M'])
        ex = se.Layered(self.k0, [1.0, .92, .916], [(1, 1), (6, 2), (1 + 300j*mo.ETA0/self.k0, 1), (1, 1)], None, [PW])
        m = mo.Model(self.k0, [(1, 1)])
        m.add(self.S, mo.Face('GIBC', 0, 0, law=st))
        self.assertLess(rel(self.far(m)[1], ex.far(RH)), 2e-3)
        t = 0.01                                                    # films: Eq. (npsheet)
        for lay in ((2 + 0.2j, 1, 0, t), (1, 4, 0, t)):
            ex = se.Layered(self.k0, [1.0, 1 - t], [(1, 1), lay[:2], (1, 1)], None, [PW]).far(RH)
            m = mo.Model(self.k0, [(1, 1)])
            m.add(self.S, mo.Face('GIBC', 0, 0, law=mo.Stack([lay])))
            self.assertLess(rel(self.far(m)[1], ex), 1e-2)
            Zm = mo.Stack([lay]).z(self.k0, (1, 1))
            self.assertGreater(rel(se.Layered(self.k0, [1.0], [(1, 1)]*2, None, [PW], sheets={1: Zm}).far(RH), ex), 0.1)
        m = mo.Model(self.k0, [(1, 1)])
        m.add(self.S, mo.Face('GIBC', 0, 0, law=mo.Stack([(2, 1, 0, 0.02)])))
        self.assertLess(theorems(m, self.k0)[0], 1.5e-3)
        F = []                                                      # CFIE core: mean fields by a second pass
        for form in ('EFIE', 'CFIE'):
            m = mo.Model(self.k0, [(1, 1)])
            m.add(self.S, mo.Face('GIBC', 0, 0, law=mo.Stack([(2, 1, 0, 0.02)])))
            m.add(en.curved(0.6*P, T, 2, lambda q: 0.6*UNIT(q)), mo.Face('GIBC', 0, -1, form, law=150 - 150j))
            F.append(self.far(m)[1])
        self.assertLess(rel(*F), 1.2e-3)
        dp, lay = mo.Dipole([0, 1.6, 0], [1, 0, 1], 'e', 1/mo.ETA0, region=0), (1, 4, 0, 0.01)   # near source
        ex = se.Layered(self.k0, [1.0, 0.99], [(1, 1), (1, 4), (1, 1)], None, [mo.Dipole(dp.r0, dp.p, 'e', dp.amp)])
        m = mo.Model(self.k0, [(1, 1)])
        m.add(self.S, mo.Face('GIBC', 0, 0, law=mo.Stack([lay])))
        self.assertLess(rel(self.far(m, [dp])[1], ex.far(RH)), 3e-2)
        cap = P[T].mean(1)[:, 2] > 0
        z = mo.Stack([(6, 2, 0, 0.3), (1.5, 1, 0, 0.2)])
        m = mo.Model(self.k0, [(1, 1)])
        m.add(en.curved(P, T[cap], 2, UNIT), mo.Face('GIBC', 0, 0, law=z))
        m.build()
        self.assertIsNone(m.sets[0].nps)                            # rim: no correction
        self.assertGreater(abs(z.z(self.k0)[0, 0] - z.z(self.k0)[1, 1]), 10)

        for body in (False, True):
            m = mo.Model(self.k0, [(1, 1)])
            m.add(en.curved(P, T[cap], 2, UNIT), mo.Face('GIBC', 0, 0, law=z))
            if body:
                m.add(en.curved(0.4*P, T, 2, lambda q: 0.4*UNIT(q)), mo.Face('GIBC', 0, -1, law=100j))
            opt, rec = theorems(m, self.k0)
            self.assertLess(opt, 1e-5 if body else 1e-10)
            self.assertLess(rec, 5e-5 if body else 1e-10, body)
        m = mo.Model(self.k0, [(1, 1)])
        m.add(en.flat(P, T[cap], 1), mo.Face('GIBC', 0, 0, law=z))
        m.add(en.flat(P, T[~cap], 1), mo.Face('PEC', 0, 0))
        with self.assertRaises(ValueError):
            m.build()
        m = mo.Model(self.k0, [(1, 1)])
        m.add(en.flat(P, T[cap], 1), mo.Face('GIBC', 0, 0, law=z))
        with self.assertRaises(ValueError):                                   # a gap needs an interface
            m.rhs([mo.Gap((1, 0, 0), (0, 1, 0), (0, 0, 1))])

    def test_errors(self):
        """Face refuses: GIBC without law; two-port law with one side in field; law on PEC; PEN off an interface;
        an ie of another type; no region.  build refuses a key that FORMS lacks: MFIE open sheet, CFIE opaque wall.
        rhs refuses a source that is not a Source."""
        for args, kw in ((('GIBC', 0, -1), {}), (('GIBC', 0, -1), dict(law=np.ones((2, 2)))),
                         (('PEC', 0, -1), dict(law=1)), (('PEN', 0, -1), {}), (('PEN', 0, 0), {}),
                         (('PEN', 0, 1, 'EFIE'), {}), (('PEC', 0, -1, 'PMCHWT'), {}), (('PEC', -1, -1), {})):
            with self.assertRaises(ValueError, msg=args):
                mo.Face(*args, **kw)
        for face in (mo.Face('GIBC', 0, 0, 'MFIE', law=1), mo.Face('GIBC', 0, 1, 'CFIE', law=1)):
            m = mo.Model(self.k0, [(1, 1), (1, 1)])
            m.add(self.S, face)
            with self.assertRaisesRegex(ValueError, 'no formulation'):
                m.build()
        m = mo.Model(self.k0, [(1, 1)])
        m.add(self.S, mo.Face('PEC', 0, -1, 'EFIE'))
        with self.assertRaisesRegex(TypeError, 'not tuple'):                # unknown source: refused
            m.rhs([(0, 0, 1)])

    def test_cfie(self):
        """CFIE and MFIE rows: m = -Zs G^-1 X j (RT projection); flat and curved, p = 1..3, against the series
        (bounds: 1.5 times the measured error); flat p = 1 converges (level 1 -> 2)."""
        zs = 150 - 150j
        ref = se.Layered(self.k0, [1.0], [(1, 1)], 'ibc', [PW], zs=zs).far(RH)
        bound = {('flat', 1): 0.17, ('flat', 2): 0.11, ('flat', 3): 0.11, ('curved', 1): 0.09,
                 ('curved', 2): 2.3e-3, ('curved', 3): 1.8e-3}
        for (geo, p), b in bound.items():
            S = en.flat(P, T, p) if geo == 'flat' else en.curved(P, T, p, UNIT)
            for form in ('CFIE', 'MFIE'):
                m = mo.Model(self.k0, [(1, 1)])
                m.add(S, mo.Face('GIBC', 0, -1, form, 0.3, law=zs))
                e = rel(self.far(m)[1], ref)
                self.assertLess(e, b, (geo, p, form))
                if (geo, p, form) == ('flat', 1, 'CFIE'):
                    e1 = e
        m = mo.Model(self.k0, [(1, 1)])
        m.add(en.flat(*icosphere(2), 1), mo.Face('GIBC', 0, -1, 'CFIE', 0.3, law=zs))
        self.assertGreater(e1/rel(self.far(m)[1], ref), 3)

    def test_gram(self):
        """Gram and mixed Gram by quadrature equal the kernel identity terms on strongly curved and on flat
        triangles (1e-13); div-div Gram: symmetric, positive semi-definite, rank p (p + 1)/2 (div RT(p) =
        P_{p-1})."""
        for p, curved in itertools.product((1, 2, 3), (True, False)):
            S = (en.curved(0.7*P + 0.1, T, p, lambda x: 0.1 + 0.7*UNIT((x - 0.1)/0.7)) if curved
                 else en.flat(0.7*P + 0.1, T, p))
            m = mo.Model(self.k0, [(1, 1)])
            m.add(S, mo.Face('PEC'))
            m.build()
            tri = np.arange(0, S.nt, 9)
            G, X, D = m._gram_tri(tri)
            for d in D:
                ev = np.linalg.eigvalsh(d)
                self.assertTrue(np.allclose(d, d.T) and ev.min() > -1e-12*ev.max())
                self.assertEqual(int(np.sum(ev > 1e-10*ev.max())), p*(p + 1)//2)
            ident = np.arange(1, m.nbf + 1, dtype=np.int32)[None]
            for i, t in enumerate(tri):
                St = en.Surface(S.x[t:t + 1], S.tab if curved else S.tab[t:t + 1], ident, m.nbf, p, curved, S.fam)
                for R, kw in ((G[i], dict(nK=0, inK=1)), (X[i], dict(K=0, iK=1))):
                    z = np.zeros((m.nbf, m.nbf), complex, order='F')
                    en.block(z, St, St, 1.0, **kw)
                    np.testing.assert_allclose(z.real, R, atol=1e-13*np.abs(R).max())

    def test_triplets(self):
        """_gmat (array triplets) equals a loop over the slot-row pairs on one triangle (1e-15) for all set
        pairs and q: film disc at a 3-region edge (sets share part of their triangles), plus a copy of one set
        with a second slot row on two triangles (a junction row, _jslot)."""
        import copy
        import octants as oc
        Ps, Ts = oc.octasphere(1)
        up = Ps[Ts].mean(1)[:, 2] > 0
        m = mo.Model(2.0, [(1, 1), (2.5, 1), (4, 1)])
        for t, r in ((Ts[up], 1), (Ts[~up], 2)):
            m.add(en.flat(Ps, t, 1), mo.Face('PEN', 0, r))
        for su, sv in itertools.product((1, -1), (1, -1)):
            m.add(en.flat(*oc.quarter(2, 1, su, sv), 1), mo.Face('GIBC', 1, 2, law=mo.Stack([(6, 1, 0, 0.02)])))
        m.build()
        sets = [A for A in m.sets if A.tri is not None]
        B = copy.copy(sets[-1])
        r = np.flatnonzero((B.dof != 0).any(1))[[0, -1]]
        B.tri, B.dof = np.r_[B.tri, B.tri[r]], np.vstack([B.dof, -B.dof[r[::-1]]])
        sets.append(B)
        self.assertTrue(len(np.unique(B.tri)) < len(B.tri))
        for A, C, q in itertools.product(sets, sets, range(3)):
            M, ca, cc = m._gmat(A, C, q)
            (_, ia, sa), (_, ic, sc) = m._space(A), m._space(C)
            ref = np.zeros((len(ca), len(cc)))
            tab = m._tables(A.tri)[q]
            for i, j in itertools.product(range(len(A.tri)), range(len(C.tri))):
                if A.tri[i] == C.tri[j]:
                    for a, b in itertools.product(range(m.nbf), range(m.nbf)):
                        if ia[i, a] >= 0 and ic[j, b] >= 0:
                            ref[ia[i, a], ic[j, b]] += sa[i, a]*sc[j, b]*tab[A.tri[i], a, b]
            np.testing.assert_allclose(mo._dense(M).real, ref, atol=1e-15*max(1, np.abs(ref).max()))


def cap_gap(S, curved_cut=False):
    """(model, gap): PEC cap (z > 0.3) on an eps 2.5 sphere S at k0 2; gap on the first edge inside the cap,
    straight or as a curved cut (on: the edge ends)."""
    cap, E = P[T].mean(1)[:, 2] > 0.3, {}
    for t, tri in enumerate(T):
        for l in range(3):
            E.setdefault(tuple(sorted((tri[(l + 1) % 3], tri[(l + 2) % 3]))), []).append(t)
    a, b = P[list(next(e for e, ts in sorted(E.items()) if cap[ts].all()))]
    on = lambda Q: (np.linalg.norm(Q - a, axis=1) < 1e-9) | (np.linalg.norm(Q - b, axis=1) < 1e-9)
    m = mo.Model(2.0, [(1, 1), (2.5, 1)])
    m.add(S, [mo.Face('PEN', 0, 1), mo.Face('PEC', 0, 1)], cap.astype(int))
    return m, mo.Gap(a, b, np.cross(a + b, b - a)/np.linalg.norm(np.cross(a + b, b - a)), on=on if curved_cut else None)


class CurvedGap(unittest.TestCase):
    """Gap on a curved interface: icosphere level 1, cut on one inner cap edge (a curved cut on the sphere)."""

    def yin(self, p, c=None):
        """Y_in: flat (c None) or curved with mid nodes at fraction c from the chord to the sphere."""
        if c is None:
            S = en.flat(P, T, p)
        else:
            fm = np.stack([(P[T[:, (l + 1) % 3]] + P[T[:, (l + 2) % 3]])/2 for l in range(3)], 1)
            S = en.curved(P, T, p, mid=fm + c*(UNIT(fm.reshape(-1, 3)).reshape(fm.shape) - fm))
        m, g = cap_gap(S, True)
        x = np.linalg.solve(m.fill(), m.rhs([g]))
        return m.current(x, g)/g.V

    def test_flat_limit(self):
        """Mid nodes on the chords: the curved route equals the flat one (p = 1..3); curvature c -> 0: Y_in
        tends to the flat value linearly (p = 1); the sphere (c = 1) differs."""
        for p in (1, 2, 3):
            self.assertLess(abs(self.yin(p, 0.0)/self.yin(p) - 1), 1e-7, p)
        y0, y1, y2, ys = self.yin(1), self.yin(1, 0.2), self.yin(1, 0.1), self.yin(1, 1.0)
        self.assertLess(abs(abs(y1 - y0)/abs(y2 - y0) - 2), 0.2)
        self.assertGreater(abs(ys/y0 - 1), 0.1)

    def test_self_pot(self):
        """Own-point potentials (curved, p = 2): A and Phi converged in the rule (1e-8) near a corner, on an
        edge, at a vertex and inside.  Only the tangential curl along the cut is used (finite)."""
        S = en.curved(P, T, 2, UNIT)
        u0 = np.array([[0.01, 0.0], [0.5, 0.0], [0.0, 0.0], [0.3, 0.6]])
        r16, r30 = mo._self_pot(S.x[0], 2, 2.0, u0, 16), mo._self_pot(S.x[0], 2, 2.0, u0, 30)
        for a, b in ((r16[0], r30[0]), (r16[1], r30[1])):
            self.assertLess(np.abs(a - b).max(), 1e-8*np.abs(b).max())

    def test_flat_side(self):
        """Flat cut off a coordinate plane (round-off off the plane): the curl on the cut triangles is the
        principal value, so flat and curved routes agree (above, 1e-7); here the line current alone."""
        m, g = cap_gap(en.flat(P, T, 1))
        m._bind(g)
        self.assertEqual((len(g.w), len(g.own)), (12, 2))
        np.testing.assert_allclose(np.linalg.norm(g.Mt, axis=1), 1)


class Port(unittest.TestCase):
    """Frames, scattering matrix, ports and loads, gap line fields."""

    def test_frame(self):
        """Unit d and e, d . e = 0; theta-hat at 90/0/0 is -z, phi-hat at pol 90 is +y."""
        d, e = mo.frame(90, 0, 0)
        np.testing.assert_allclose((d, e), ([1, 0, 0], [0, 0, -1]), atol=1e-15)
        np.testing.assert_allclose(mo.frame(90, 0, 90)[1], [0, 1, 0], atol=1e-15)
        d, e = mo.frame(37, 123, 41)
        self.assertAlmostEqual(np.linalg.norm(e), 1)
        self.assertAlmostEqual(d @ e, 0)

    def test_sparams(self):
        """Matched Y = 1/z0 gives S = 0, open Y = 0 gives S = 1; a reciprocal Y gives a symmetric S."""
        np.testing.assert_allclose(mo.sparams(np.eye(2)/50), 0, atol=1e-15)
        np.testing.assert_allclose(mo.sparams(np.zeros((2, 2))), np.eye(2))
        Y = np.array([[0.02 + 0.01j, -0.005j], [-0.005j, 0.03]])
        S = mo.sparams(Y)
        np.testing.assert_allclose(S, S.T, atol=1e-15)

    def test_network(self):
        """One gap port: Y equals V/I of the direct solve (Z_in = V/I); series loads Y_L = (E + Y Z_L)^-1 Y equal
        the solve of Z + Z_L b c^T; network adds no matrix of the size of Z (Z factored in place).  Gap line
        fields enter through the sources."""
        import tracemalloc
        m, g = cap_gap(en.flat(P, T, 1))
        Z = m.fill()
        x = np.linalg.solve(Z, m.rhs([g]))
        y = m.current(x, g)/g.V
        self.assertGreater(y.real, 0)                                        # radiating port: G > 0
        b, c = m.port(g)
        zl = 20.0 - 5j
        ref = c @ np.linalg.solve(Z + zl*np.outer(b, c), b)
        Y = m.network([g], Z.copy(order='F'))[0, 0]
        self.assertLess(abs(Y/y - 1), 1e-10)
        self.assertLess(abs(m.network([g], Z.copy(order='F'), [zl])[0, 0]/ref - 1), 1e-12)
        self.assertLess(abs(m.network([g], Z.copy(order='F'), [None])[0, 0] - Y), 1e-15*abs(Y))
        W = Z.copy(order='F')
        m.port = lambda *a: (b, c)                                           # port memory out of the peak
        try:
            tracemalloc.start()
            m.network([g], W, [zl])
            peak = tracemalloc.get_traced_memory()[1]
            tracemalloc.stop()
        finally:
            del m.port
        self.assertLess(peak, 0.2*Z.nbytes)
        self.assertFalse(np.array_equal(W, Z))                               # LU in place
        with self.assertRaisesRegex(TypeError, 'Gap or Feed'):
            m.port(PW)
        E, H = m.fields(x, 2.0*UNIT(RH[:5]), 1)
        Eg, Hg = m.fields(x, 2.0*UNIT(RH[:5]), 1, [g])
        self.assertGreater(np.abs(Eg - E).max(), 1e-6*np.abs(E).max())
        self.assertGreater(np.abs(Hg - H).max(), 1e-6*np.abs(H).max())
        E0, H0 = m.fields(x, 2.0*UNIT(RH[:5]), 0, [g])
        self.assertGreater(np.abs(E0 - m.fields(x, 2.0*UNIT(RH[:5]), 0)[0]).max(), 1e-6)
        self.assertGreater(np.abs(m.far(x, RH[:5], 0, sources=[g]) - m.far(x, RH[:5], 0)).max(), 1e-6)


class Sources(unittest.TestCase):
    """Impressed sources: element sets (Dipole) and fields (Field); regions of points."""

    def model(self, curved, p, level=1):
        Pl, Tl = icosphere(level)
        S = en.curved(Pl, Tl, p, UNIT) if curved else en.flat(Pl, Tl, p)
        m = mo.Model(2.0, [(1, 1), (2.5, 1)])
        m.add(S, mo.Face('PEN', 0, 1))
        return m

    def test_field(self):
        """Field (quadrature of a smooth field) equals the point and plane-wave entries: plane wave to 3e-14
        (round-off; ifx 1.2e-14), field of an element set inside to 2e-9 (n = p + 14); flat and curved, p = 1..3."""
        for curved, p in itertools.product((False, True), (1, 2, 3)):
            m = self.model(curved, p)
            pw = mo.PlaneWave([0, 0.6, 0.8], [1, 0, 0])
            b0 = m.rhs([pw])
            b1 = m.rhs([mo.Field(lambda x: pw.field(m.k[0], m.eta[0], x))])
            self.assertLess(np.abs(b1 - b0).max(), 3e-14*np.abs(b0).max(), (curved, p))
            dp = mo.Dipole([[0.1, 0.2, 0.3], [-0.2, 0.1, 0.0]], [[0, 1, 1j], [1, 0, 0]], 'm', 0.7)
            c0 = m.rhs([dp])
            c1 = m.rhs([mo.Field(lambda x: dp.field(m.k[1], m.eta[1], x), 1, p + 14)])
            self.assertLess(np.abs(c1 - c0).max(), 2e-9*np.abs(c0).max(), (curved, p))
        E, H = mo.Field(lambda x: pw.field(2.0, 1.0, x)).field(2.0, 1.0, RH[:3])
        np.testing.assert_array_equal(E, pw.field(2.0, 1.0, RH[:3])[0])

    def test_set(self):
        """An element set equals the sum of its single dipoles (rhs and field); its region comes from the
        points; points in two regions, a region off the model or a wrong kind or shape are refused."""
        m = self.model(False, 1)
        r0, p = [[0.1, 0.2, 0.3], [-0.2, 0.1, 0.0]], [[0, 1, 1j], [1, 0, 0]]
        one = [mo.Dipole(r, q, 'e', 0.7) for r, q in zip(r0, p)]
        dp = mo.Dipole(r0, p, 'e', 0.7)
        b = m.rhs([dp])
        self.assertLess(np.abs(b - m.rhs(one)).max(), 1e-15*np.abs(b).max())
        self.assertEqual(m._where(dp), 1)
        pts = 2.0*UNIT(RH[:4])
        E, H = m.fields(np.zeros(m.N), pts, 0, [dp])
        np.testing.assert_array_equal(E, 0)                                  # region 1 source: not in region 0
        E, H = m.fields(np.zeros(m.N), 0.3*UNIT(RH[:4]), 1, [dp])
        E1 = sum(d.field(m.k[1], m.eta[1], 0.3*UNIT(RH[:4]))[0] for d in one)
        self.assertLess(np.abs(E - E1).max(), 1e-14*np.abs(E1).max())
        for bad in (mo.Dipole([[0, 0, 0], [0, 0, 3.0]], [[1, 0, 0], [1, 0, 0]]), mo.Dipole([0, 0, 0], [1, 0, 0], region=2)):
            with self.assertRaisesRegex(ValueError, 'region'):
                m.rhs([bad])
        with self.assertRaisesRegex(ValueError, 'regions'):                   # no region, no points
            m.rhs([mo.PlaneWave([0, 0, 1], [1, 0, 0], None)])
        with self.assertRaises(NotImplementedError):                         # the protocol has no default rows
            m.rhs([mo.Source()])
        with self.assertRaises(NotImplementedError):
            mo.Port()._c(m)
        x = np.ones(m.N)
        np.testing.assert_array_equal(m.far(x, RH[:3], 0, sources=[PW]), m.far(x, RH[:3], 0))   # incident: not in far
        with self.assertRaisesRegex(ValueError, 'kind'):
            mo.Dipole([0, 0, 0], [1, 0, 0], 'x')
        with self.assertRaisesRegex(ValueError, 'shape|r0, p'):
            mo.Dipole([[0, 0, 0]], [1, 0, 0])

    def test_region(self):
        """Regions of points: winding numbers of the region boundaries.  Two-region sphere (flat, curved);
        PEC sphere: inside -1; a sheet cancels (region 0 everywhere); on a surface: refused."""
        pts = np.array([[0, 0, 0], [0, 0, 2.0], [0.5, 0.5, 0.5], [3, -2, 1], [0, 0.9, 0]])
        for curved in (False, True):
            m = self.model(curved, 2 if curved else 1, 2)
            np.testing.assert_array_equal(m.region(pts), [1, 0, 1, 0, 1])
            mid = m.S.x[0, 15:18] if curved else (m.S.x[0, :3] + m.S.x[0, 3:6])/2
            for x in (m.S.x[0, :3], mid):                                    # vertex, edge mid point
                with self.assertRaisesRegex(ValueError, 'on a surface'):
                    m.region([[0, 0, 0], x])
        m = mo.Model(2.0, [(1, 1)])
        m.add(en.flat(P, T, 1), mo.Face('PEC', 0, -1))
        np.testing.assert_array_equal(m.region(pts), [-1, 0, -1, 0, -1])
        m = mo.Model(2.0, [(1, 1)])
        m.add(en.flat(P, T[P[T].mean(1)[:, 2] > 0], 1), mo.Face('PEC', 0, 0))
        np.testing.assert_array_equal(m.region(pts), 0)


class Junction(unittest.TestCase):
    """Edges of two parts: junction functions from the no-line-charge rule."""

    def test_rule(self):
        """Fluxes of the halves at one edge; rows: per region, sum of sigma s = 0.  Three dielectric faces
        (0|1, 0|2, 1|2): one function; four (0|1, 1|2, 2|3, 3|0): one; three metal sheets in one region: two;
        dielectric dome (0|1) on a PEC disc (J per side in 1 and 0): one J, no M."""
        self.assertEqual(mo._nullspace([[1, 1, 0], [-1, 0, 1], [0, -1, -1]], 3), [[1, -1, 1]])
        self.assertEqual(mo._nullspace([[1, 0, 0, -1], [-1, 1, 0, 0], [0, -1, 1, 0], [0, 0, -1, 1]], 4), [[1, 1, 1, 1]])
        self.assertEqual(len(mo._nullspace([[1, 1, 1]], 3)), 2)
        J = mo._nullspace([[1, 0, 1], [-1, 1, 0]], 3)                  # rows region 0, 1; halves dome, disc1, disc0
        self.assertEqual(J, [[-1, -1, 1]])
        self.assertEqual(mo._nullspace([[1], [-1]], 1), [])            # M of the dome alone

    def test_split(self):
        """Sphere as two parts with the same physics (PEC EFIE with alpha 0.5 and 0.6; PEN, PS, CPS twice; PEC CFIE;
        IBC EFIE): the far field of the one-part model to 1e-12; flat p = 1, curved p = 2; curved p = 3 for the
        PEC EFIE pair.  The cut of a PS face is a plain edge: the one-region rows stay (_psmix).  PS beside CPS
        is not plain: the PMCHWT far field.  IBC CFIE rows at a junction edge are refused."""
        up = P[T].mean(1)[:, 2] > 0
        pw = mo.PlaneWave([0.3, 0, 0.95], [0, 1, 0])
        pw.region = 0
        for F1, F2, media in ((mo.Face('PEC', 0, -1, 'EFIE', 0.5), mo.Face('PEC', 0, -1, 'EFIE', 0.6), [(1, 1)]),
                              (mo.Face('PEN', 0, 1), mo.Face('PEN', 0, 1), [(1, 1), (2.5, 1)]),
                              (mo.Face('PEN', 0, 1, 'PS'), mo.Face('PEN', 0, 1, 'PS'), [(1, 1), (2.5, 1)]),
                              (mo.Face('PEN', 0, 1, 'CPS'), mo.Face('PEN', 0, 1, 'CPS'), [(1, 1), (2.5, 1)]),
                              (mo.Face('PEC', 0, -1, 'CFIE'), mo.Face('PEC', 0, -1, 'CFIE'), [(1, 1)]),
                              (mo.Face('GIBC', 0, -1, law=150 - 150j), mo.Face('GIBC', 0, -1, law=150 - 150j), [(1, 1)])):
            for mk in (lambda t: en.flat(P, t, 1), lambda t: en.curved(P, t, 2, UNIT), lambda t: en.curved(P, t, 3, UNIT))[
                    :3 if F1.type == 'PEC' and F1.ie == 'EFIE' else 2]:
                F = []
                for parts in ([(T, F1)], [(T[up], F1), (T[~up], F2)]):
                    m = mo.Model(2.0, media)
                    for t, f in parts:
                        m.add(mk(t), f)
                    F.append(m.far(np.linalg.solve(m.fill(), m.rhs([pw])), RH))
                self.assertLess(rel(F[1], F[0]), 1e-12, F1.type)
        F = []
        for ies in (('PMCHWT', 'PMCHWT'), ('PS', 'CPS')):
            m = mo.Model(2.0, [(1, 1), (2.5, 1)])
            for t, ie in zip((T[up], T[~up]), ies):
                m.add(en.flat(P, t, 1), mo.Face('PEN', 0, 1, ie))
            F.append(m.far(np.linalg.solve(m.fill(), m.rhs([pw])), RH))
        self.assertLess(rel(F[1], F[0]), 1e-10)
        m = mo.Model(1.0, [(1, 1)])
        for t in (T[up], T[~up]):
            m.add(en.flat(P, t, 1), mo.Face('GIBC', 0, -1, 'CFIE', law=10.0))
        with self.assertRaisesRegex(ValueError, 'junction edge'):
            m.build()

    def test_octants(self):
        """Sphere cut into 8 octant regions (sphere/octants.py: 3 regions on the great circles, 4 on the axes),
        level 2, flat p = 1: one J and one M per junction edge (72 edges).  Equal media (eps 2.5): the far field
        of the uncut sphere, PMCHWT 2.3e-3.  No edge is plain, so PS and CPS take half the PMCHWT rows on all
        faces (_psmix; no seam set): the PMCHWT far field to 1e-10, also with eight media.  One-region rows
        with role weights (PR 233): 8.2e-3; level 3: 1.3e-3 against 2.0e-4.  PMCHWT reciprocal to 1e-10."""
        import octants as oc
        pw = mo.PlaneWave([0.3, 0.2, 0.93], [1, 0, -0.3/0.93])
        far = lambda m: m.far(np.linalg.solve(m.fill(), m.rhs([pw])), RH)
        eps = [2, 3, 4, 5, 2.5, 3.5, 4.5, 6]
        F0 = far(oc.build(2.0, 2.5, 2, cut=False))
        F = {e: far(oc.build(2.0, [2.5, eps][e], 2)) for e in (0, 1)}
        self.assertLess(rel(F[0], F0), 3e-3)
        for ie, e in (('PS', 0), ('CPS', 0), ('PS', 1)):
            m = oc.build(2.0, [2.5, eps][e], 2, ie=ie)
            m.build()
            self.assertEqual(m.N - m.nset, 144)
            self.assertTrue(all(st.mix == (st.face.plus, st.face.minus) and st.base is None for st in m.sets))
            self.assertLess(rel(far(m), F[e]), 1e-10, (ie, e))
        self.assertLess(theorems(oc.build(2.0, eps, 2), 2.0)[1], 1e-10)

    def test_octants_curved(self):
        """Curved octants, level 1, p = 2: disc and sphere vertices differ by 5.6e-16, so the kernel saw no
        shared vertex and refused the pairs (near route, status 2); Model.build now writes one coordinate per
        merged vertex.  Equal media against the uncut sphere: PMCHWT 6.7e-4; PS: the PMCHWT far field."""
        import octants as oc
        pw = mo.PlaneWave([0.3, 0.2, 0.93], [1, 0, -0.3/0.93])
        far = lambda m: m.far(np.linalg.solve(m.fill(), m.rhs([pw])), RH)
        F0, F = far(oc.build(2.0, 2.5, 1, 2, True, cut=False)), far(oc.build(2.0, 2.5, 1, 2, True))
        self.assertLess(rel(F, F0), 1e-3)
        self.assertLess(rel(far(oc.build(2.0, 2.5, 1, 2, True, 'PS')), F), 1e-10)

    def test_mix(self):
        """Hemispheres 0|1, 0|2 (caps) and the equator disc 1|2, eps 1, 2.5, 4, level 2, flat p = 1.  PS or CPS
        caps beside each disc type give the far field of PMCHWT caps to 1e-10: the equator is not a plain edge
        (_psmix), and a function whose halves differ in a region takes the full field rows (_jrows).
        One-region rows on the caps (_psmix off), far field against PMCHWT caps: PEC disc 1.7e-2, PMC disc
        7.0e-2 (reciprocity 0.21), PS disc 6.9e-3: a PEC (PMC) disc leaves no M (J) function at the equator, so
        region 0 has no test function across it; three regions: the field is singular at the edge."""
        import octants as oc
        Ps, Ts = oc.octasphere(2)
        up = Ps[Ts].mean(1)[:, 2] > 0
        discs = dict(PEN=lambda: mo.Face('PEN', 1, 2), PS=lambda: mo.Face('PEN', 1, 2, 'PS'),
                     PEC=lambda: mo.Face('PEC', 1, 2), PECC=lambda: mo.Face('PEC', 1, 2, 'CFIE'),
                     PMC=lambda: mo.Face('PMC', 1, 2), IBC=lambda: mo.Face('GIBC', 1, 2, law=10j),
                     film=lambda: mo.Face('GIBC', 1, 2, law=mo.Stack([(6, 1, 0, 0.02)])))

        def far(ie, disc):
            m = mo.Model(2.0, [(1, 1), (2.5, 1), (4, 1)])
            for t, r in ((Ts[up], 1), (Ts[~up], 2)):
                m.add(en.flat(Ps, t, 1), mo.Face('PEN', 0, r, ie))
            for su, sv in itertools.product((1, -1), (1, -1)):
                m.add(en.flat(*oc.quarter(4, 2, su, sv), 1), discs[disc]())
            return solve(m, [mo.PlaneWave([0.3, 0.2, 0.93], [1, 0, -0.3/0.93])])[1]
        F0 = {disc: far('PMCHWT', disc) for disc in discs}
        self.assertLess(rel(F0['PS'], F0['PEN']), 1e-10)               # PS disc beside PMCHWT caps
        for ie, disc in itertools.product(('PS', 'CPS'), discs):
            self.assertLess(rel(far(ie, disc), F0[disc]), 1e-10, (ie, disc))
        keep = mo.Model._psmix
        try:
            mo.Model._psmix = lambda self, halves: None
            for disc, lo in (('PEC', 5e-3), ('PMC', 3e-2), ('PS', 2e-3)):
                self.assertGreater(rel(far('PS', disc), F0[disc]), lo, disc)
        finally:
            mo.Model._psmix = keep

    def test_rim(self):
        """Interface (eps 2.5 inside) with PEC triangles at the equator next to PEN triangles, as one part and as
        two parts cut at the equator: the same far field to 1e-12 (rim and equator junctions together); flat
        p = 1, curved p = 2."""
        P2, T2 = octasphere(1)
        cz, on = P2[T2].mean(1)[:, 2], np.abs(P2[:, 2]) < 1e-12
        up = cz > 0
        lab = np.zeros(len(T2), int)                                  # 0 PEC, 1 PEN
        eq = np.flatnonzero(up & (on[T2].sum(1) == 2))[0]
        lab[[u for u in np.flatnonzero(up) if len(set(T2[u]) & set(T2[eq])) == 2 and on[T2[u]].sum() < 2]] = 1
        lab[cz > 0.7] = 1
        faces, pw = [mo.Face('PEC', 0, 1), mo.Face('PEN', 0, 1)], mo.PlaneWave([0.3, 0, 0.95], [0, 1, 0])
        pw.region = 0
        for mk in (lambda t: en.flat(P2, t, 1), lambda t: en.curved(P2, t, 2, UNIT)):
            F = []
            for parts in ([(T2, lab)], [(T2[up], lab[up]), (T2[~up], lab[~up])]):
                m = mo.Model(2.0, [(1, 1), (2.5, 1)])
                for t, lb in parts:
                    m.add(mk(t), faces, lb)
                F.append(m.far(np.linalg.solve(m.fill(), m.rhs([pw])), RH))
            self.assertLess(rel(F[1], F[0]), 1e-12)

    def test_gibc_rim(self):
        """Rim of an opaque GIBC face (Zs 50 + 50i ohm, lower half) beside a PEN face (eps 2.5), level 2, flat
        p = 1.  The rim M function has the Gram row alone (_bcrows): the L2 projection of both side laws.
        The law as diag(Zs, Zs) gives the same sets (bitwise).  The mean + sheet form of that law (other
        unknowns, symmetric rows) gives the same far field: 2.4e-2.  The current along the rim has an edge
        layer of width |Zs|/(k0 ETA0) = 0.09; rows are not symmetric, so the reciprocity error shows it:
        4.1e-2 on the uniform mesh, 5.6e-3 on a mesh graded to the rim (z -> z^3, same N)."""
        P2, T2 = octasphere(2)
        up, zs = P2[T2].mean(1)[:, 2] > 0, 50 + 50j
        ka, pa, kb, pb = np.array([.6, 0, .8]), np.array([0, 1., 0]), np.array([-.8, .6, 0]), np.array([0, 0, 1.])

        def run(law, csheet, gamma=1):
            Q = P2*np.array([1, 1, 0]) + np.sign(P2)*np.abs(P2)**gamma*np.array([0, 0, 1])
            Q[:, :2] *= np.sqrt((1 - Q[:, 2]**2)/np.maximum((Q[:, :2]**2).sum(1), 1e-300))[:, None]
            keep, mo.CSHEET = mo.CSHEET, csheet
            try:
                m = mo.Model(2.0, [(1, 1), (2.5, 1)])
                m.add(en.flat(Q, T2, 1), [mo.Face('PEN', 0, 1), mo.Face('GIBC', 0, 1, law=law)], (~up).astype(int))
                Z = m.fill()
            finally:
                mo.CSHEET = keep
            far = lambda k, e, d: solve(m, [mo.PlaneWave(k, e)], d, Z)[1]
            A, B = far(ka, pa, kb[None])[0] @ pb, far(-kb, pb, -ka[None])[0] @ pa
            return abs(A - B)/abs(A), far([0.3, 0.2, 0.93], [1, 0, -0.3/0.93], RH)
        two = np.diag([zs, zs])
        (r1, F1), (_, F2), (rs, Fs) = run(zs, 1.0), run(two, np.inf), run(two, 0.0)
        np.testing.assert_array_equal(F1, F2)
        self.assertLess(rel(F1, Fs), 4e-2)
        self.assertLess(rs, 1e-9)
        r3 = run(zs, 1.0, 3)[0]
        self.assertTrue(2e-2 < r1 < 8e-2 and r3 < r1/4, (r1, r3))

    def test_disc(self):
        """Hemispheres (0|1, 0|2) and the equator disc (1|2): one J and one M per equator edge and per Gauss
        point; lossless eps 2.5 above, 4 below: optical theorem (measured 7.4e-4 flat p = 1, 1.0e-6 curved p = 2)
        and reciprocity."""
        P, T = octasphere(2)
        on = np.flatnonzero(np.abs(P[:, 2]) < 1e-12)
        ring = on[np.argsort(np.arctan2(P[on, 1], P[on, 0]))]
        n, c = len(ring), len(P)                                        # disc: ring, inner ring r 0.5, centre
        a = np.arctan2(P[ring[0], 1], P[ring[0], 0]) + 4*np.pi*np.arange(n//2)/n
        Pd = np.vstack([P, [[0, 0, 0]], np.column_stack([np.cos(a)/2, np.sin(a)/2, 0*a])])
        o, i = (lambda k: ring[k % n]), (lambda k: c + 1 + k % (n//2))
        disc = np.array([t for k in range(n//2) for t in ((o(2*k), o(2*k + 1), i(k)), (o(2*k + 1), o(2*k + 2), i(k + 1)),
                                                          (o(2*k + 1), i(k + 1), i(k)), (i(k), i(k + 1), c))])  # normal +z
        up = P[T].mean(1)[:, 2] > 0
        flat = lambda m: m/np.where(np.linalg.norm(m, axis=1) > 0.9, np.linalg.norm(m, axis=1), 1)[:, None]
        for p, mk in ((1, lambda t, pr: en.flat(Pd, t, 1)), (2, lambda t, pr: en.curved(Pd, t, 2, pr))):
            m = mo.Model(2.0, [(1, 1), (2.5, 1), (4.0, 1)])
            m.add(mk(T[up], UNIT), mo.Face('PEN', 0, 1))
            m.add(mk(T[~up], UNIT), mo.Face('PEN', 0, 2))
            m.add(mk(disc, flat), mo.Face('PEN', 1, 2))
            opt, rec = theorems(m, 2.0)
            self.assertEqual(m.N - sum(st.N for st in m.sets), 2*p*len(ring))
            self.assertLess(opt, 1.5e-3)
            self.assertLess(rec, 1e-9)

    def test_three_sheets(self):
        """Sheets x < 0, x > 0 (z = 0) and z > 0 (x = 0) on the edge x = z = 0: as one part (edge_dof, two
        functions) and as two parts (junction rule, two functions) the same far field to 1e-12."""
        g = np.linspace(0, 1, 4)
        sq = lambda f: [f(a, b) for b in g for a in g]
        P3 = np.array(sq(lambda a, b: (-a, b, 0)) + sq(lambda a, b: (a, b, 0)) + sq(lambda a, b: (0, b, a)))
        i = np.array([r*4 + c for r in range(3) for c in range(3)])
        q = np.concatenate([np.stack([i, i + 1, i + 5], 1), np.stack([i, i + 5, i + 4], 1)])
        T3 = np.concatenate([q[:, ::-1], q + 16, q + 32])
        _, inv = np.unique(np.round(P3, 9), axis=0, return_inverse=True)
        T3, P3 = inv.ravel()[T3], np.unique(np.round(P3, 9), axis=0)
        pw = mo.PlaneWave([0.3, 0.2, -0.93], [1, 0, 0.3])
        pw.region = 0
        F, N = [], []
        for parts in ([(T3, 0.5)], [(T3[:36], 0.5), (T3[36:], 0.6)]):
            m = mo.Model(2.0, [(1, 1)])
            for t, a in parts:
                m.add(en.flat(P3, t, 2), mo.Face('PEC', 0, 0, 'EFIE', a))
            F.append(m.far(np.linalg.solve(m.fill(), m.rhs([pw])), RH))
            N.append(m.N)
        self.assertEqual(N[0], N[1])
        self.assertLess(rel(F[1], F[0]), 1e-12)

    def test_seam(self):
        """PEC sphere cut at the equator, the halves with unequal rows (curved p = 2, k0 1.5): the junction
        functions take the EFIE row on both halves (seam sets, no unknowns of their own).  Far field against the
        series < 3e-3: EFIE | CFIE 1.5e-3, EFIE | MFIE 2.1e-3, CFIE 0.5 | CFIE 0.2 1.6e-3 (one part: 1.5e-3; half
        functions tested by their own rows: 0.32).  Equal rows: no seam set.  At the interior resonance k0 2.744
        the CFIE half removes it: cond(Z) < 1e3 (measured 3.7e2; EFIE 1.5e4)."""
        up = P[T].mean(1)[:, 2] > 0
        def model(k0, a, b):
            m = mo.Model(k0, [(1, 1)])
            m.add(en.curved(P, T[up], 2, UNIT), mo.Face('PEC', 0, -1, *a))
            m.add(en.curved(P, T[~up], 2, UNIT), mo.Face('PEC', 0, -1, *b))
            return m
        E, C = ('EFIE',), ('CFIE', 0.5)
        ref = se.Layered(1.5, [1.0], [(1, 1)], 'pec', [PW]).far(RH)
        for a, b, nseam in ((E, C, 1), (E, ('MFIE',), 1), (C, ('CFIE', 0.2), 2), (C, C, 0)):
            m = model(1.5, a, b)
            self.assertLess(rel(solve(m, [PW])[1], ref), 3e-3, (a, b))
            seam = [s for s in m.sets if s.base is not None]
            self.assertEqual((len(seam), sum(s.N for s in seam), m.N), (nseam, 0, 400))
            self.assertTrue(all(s.face.ie == 'EFIE' and len(s.tri) == 12 for s in seam))   # rim triangles
        cond = [np.linalg.cond(model(2.744, E, b).fill()) for b in (E, C)]
        self.assertTrue(cond[0] > 1e4 and cond[1] < 1e3, cond)

if __name__ == '__main__':
    unittest.main()
