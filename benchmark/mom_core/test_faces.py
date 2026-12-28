"""Faces: orientation, shielding, PS and CPS rows, interfaces with PEC, PMC or GIBC faces, registry.
ctest model_faces."""
import unittest

import numpy as np

from testlib import P, PW, RH, T, UNIT, rel, solve     # first: skip, paths
import engine as en
import mie
import model as mo
import series as se
from geometry import icosphere, octasphere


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

    def test_normal(self):
        """CPS with the normal inward (plus: the body), k0 a = 2.7475, eps 4: smallest singular value and far field of
        the normal outward (the combined J row in the inner region: 1/60 of it, far error 1.5e-2 against 9.5e-3)."""
        smin, F = [], []
        for TT, reg in ((T, (0, 1)), (T[:, ::-1], (1, 0))):
            m = mo.Model(2.7475, [(1, 1), (4, 1)])
            m.add(en.curved(P, TT, 2, UNIT), mo.Face('PEN', *reg, 'CPS', 0.5))
            Z = m.fill()
            smin.append(np.linalg.svd(Z, compute_uv=False)[-1])
            F.append(solve(m, [PW], Z=Z)[1])
        self.assertGreater(smin[1], 0.5*smin[0])
        self.assertLess(rel(F[1], F[0]), 1e-4)

    def test_combined_side(self):
        """The combined CPS row is in the region outside the closed surface, for each normal: sphere, core of a coated
        sphere, a face in two parts.  One part with two bodies of opposite normals: refused."""
        half, Ti = P[T].mean(1)[:, 0] > 0, T[:, ::-1]
        S = lambda t, r=1.0: en.flat(r*P, t, 1)
        cps = lambda a, b: mo.Face('PEN', a, b, 'CPS')
        for parts, out in (([(S(T), cps(0, 1))], [0]), ([(S(Ti), cps(1, 0))], [0]),
                           ([(S(T), cps(0, 1)), (S(Ti, 0.6), cps(2, 1))], [0, 1]),
                           ([(S(Ti[half]), cps(1, 0)), (S(Ti[~half]), cps(1, 0))], [0, 0])):
            m = mo.Model(1.3, [(1, 1), (2, 1), (4, 1)])
            for part in parts:
                m.add(*part)
            m.build()
            self.assertEqual([np.flatnonzero(m.wrhs[:, 2*i, 3]).tolist() for i in range(len(out))], [[r] for r in out])
            self.assertFalse(m.wrhs[:, 1::2, 2:].any())                 # M rows: H alone
        m = mo.Model(1.3, [(1, 1), (2, 1)])
        m.add(en.flat(np.vstack([P, P + 3]), np.vstack([T, Ti + len(P)]), 1), cps(0, 1))
        with self.assertRaisesRegex(ValueError, 'CPS: normals'):
            m.build()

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


class Interface(unittest.TestCase):
    """One surface, several faces between the same two regions (Model.add with labels)."""

    GEO = (('flat', 1), ('curved', 1), ('flat', 2), ('curved', 2), ('flat', 3), ('curved', 3))
    CASES = [('PEC', g, p) for g, p in GEO] + [('PMC', g, p) for g, p in GEO if g == 'flat' or p == 1]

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
        for faces, label in (([mo.Face('GIBC', 0, 1, law=z)], np.zeros(len(T), int)),
                             (mo.Face('GIBC', 0, 1, law=z), None)):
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
        F3 = run([mo.Face('PEN', 0, 1), mo.Face('GIBC', 0, 1, law=np.full((2, 2), 100j))])[1]
        self.assertLess(rel(F2, F3), 1e-10)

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
        F = [mo.Face('PEN', 0, 1), mo.Face('PEC', 0, 1),
             mo.Face('GIBC', 0, 1, law=5j*z), mo.Face('GIBC', 0, 1, law=2000j*z),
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

class Registry(unittest.TestCase):
    """FORMS entries; refusals."""
    k0, S = 1.3, en.curved(P, T, 2, UNIT)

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

    def test_gain(self):
        """PEN sphere with gain (eps 2 - 0.1i) and with real eps, mu < 0 against Mie, curved p = 2: < 5e-3 (2.0e-3,
        3.7e-3).  eta of the other root: 5.5, 1.8."""
        th = np.linspace(0.1, 3.0, 9)
        rh = np.concatenate([np.stack([np.sin(th), 0*th, np.cos(th)], 1), np.stack([0*th, np.sin(th), np.cos(th)], 1)])
        for eps, mu in ((2 - 0.1j, 1), (-2, -3)):
            m = mo.Model(self.k0, [(1, 1), (eps, mu)])
            m.add(self.S, mo.Face('PEN', 0, 1))
            F = np.linalg.norm(solve(m, [PW], rh)[1], axis=1)
            Fm = np.concatenate([np.abs(f) for f in mie.far_field(self.k0, th, eps_r=eps, mu_r=mu)])
            self.assertLess(rel(F, Fm), 5e-3, eps)
            L = se.Layered(self.k0, [1.0], [(1, 1), (eps, mu)], None, [PW]).far(rh)
            self.assertLess(rel(np.linalg.norm(L, axis=1), Fm), 1e-10, eps)

    def test_errors(self):
        """Face refuses: GIBC without law; two-port law with one side in field; law on PEC; PEN off an interface;
        an ie of another type; no region.  build refuses a key that FORMS lacks: MFIE open sheet, CFIE opaque wall.
        rhs refuses a source that is not a Source."""
        for args, kw in ((('GIBC', 0, -1), {}), (('GIBC', 0, -1), dict(law=np.ones((2, 2)))),
                         (('PEC', 0, -1), dict(law=1)), (('PEN', 0, -1), {}), (('PEN', 0, 0), {}),
                         (('PEN', 0, 1, 'EFIE'), {}), (('PEC', 0, -1, 'PMCHWT'), {}), (('PEC', -1, -1), {})):
            with self.assertRaises(ValueError, msg=args):
                mo.Face(*args, **kw)
        for args, kw, msg in ((('PEX',), {}, 'PEN, PEC, PMC, GIBC'), (('PEC', 0, -1, 'CFIE', np.nan), {}, 'alpha'),
                              (('PEC', 0, -1, 'CFIE', 0.5 + 0.5j), {}, 'alpha'),
                              (('PEN', 0, 1, 'CPS', 1.2), {}, 'alpha'),
                              (('PEC', 0, -1, 'PS'), {}, 'ie PS, not one of EFIE'),
                              (('GIBC', 0, -1), {}, 'needs a law'), (('PEC', 0, -1), dict(law=1), 'takes no law'),
                              (('GIBC', 0, 1), dict(law=[50.0]), 'number, 2 x 2'),
                              (('GIBC', 0, -1), dict(law=np.nan), 'number, 2 x 2')):
            with self.assertRaisesRegex(ValueError, msg, msg=args):
                mo.Face(*args, **kw)
        with self.assertRaisesRegex(ValueError, 'no part'):
            mo.Model(1.0, [(1, 1)]).fill()
        m = mo.Model(1.0, [(1, 1)])
        m.add(en.flat(P, T, 1), [mo.Face('PEC'), mo.Face('PMC')], (P[T].mean(1)[:, 2] > 0).astype(int))
        with self.assertRaisesRegex(ValueError, 'one region: opaque GIBC'):
            m.build()
        m = mo.Model(1.0, [(1, 1), (2, 1), (3, 1)])
        m.add(en.flat(P, T, 1), [mo.Face('PEN', 0, 1), mo.Face('PEC', 0, 2)], (P[T].mean(1)[:, 2] > 0).astype(int))
        with self.assertRaisesRegex(ValueError, 'same plus and minus regions'):
            m.build()
        for face in (mo.Face('GIBC', 0, 0, 'MFIE', law=1), mo.Face('GIBC', 0, 1, 'CFIE', law=1)):
            m = mo.Model(self.k0, [(1, 1), (1, 1)])
            m.add(self.S, face)
            with self.assertRaisesRegex(ValueError, 'no formulation'):
                m.build()
        m = mo.Model(self.k0, [(1, 1)])
        m.add(self.S, mo.Face('PEC', 0, -1, 'EFIE'))
        with self.assertRaisesRegex(TypeError, 'not tuple'):                # unknown source: refused
            m.rhs([(0, 0, 1)])


if __name__ == '__main__':
    unittest.main()
