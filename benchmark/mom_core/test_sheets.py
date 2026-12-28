"""Impedance faces against the impedance series, normal polarisation, open sheets.  ctest model_sheets."""
import unittest
import unittest.mock
import warnings

import numpy as np

from testlib import P, PW, RH, T, UNIT, graded, rel, solve, theorems     # first: skip, paths
import engine as en
import model as mo
import series as se
from geometry import icosphere, octasphere


class Impedance(unittest.TestCase):
    """IBC and GIBC faces (EFIE: RT M, Eq. ifimp; CFIE, MFIE: m by RT projection) against the impedance
    series; Stack physics; zero impedance = PEC bitwise.  Curved p = 2, level 1."""
    k0, S = 1.3, en.curved(P, T, 2, UNIT)

    def far(self, m, src=(PW,), Z=None):
        return solve(m, list(src), RH, Z)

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
        for face, media in ((mo.Face('GIBC', 0, -1, law=zs), [(1, 1)]),
                            (mo.Face('GIBC', 0, 1, law=zs), [(1, 1), (3, 1)]),
                            (mo.Face('GIBC', 0, 0, law=zs), [(1, 1)]),
                            (mo.Face('GIBC', 0, 0, law=np.diag([zs, zs])), [(1, 1)])):
            m = mo.Model(self.k0, media)
            m.add(self.S, face)
            F.append(self.far(m)[1])
            self.assertEqual((face.place, face.lawkind), [('side', 'opaque'), ('wall', 'opaque'), ('sheet', 'opaque'),
                                                          ('sheet', 'twoport')][len(F) - 1])
        self.assertEqual([s.kind for s in m.sets], ['J', 'M'])
        self.assertLess(rel(F[1], F[0]), 1e-12)
        self.assertTrue(np.array_equal(F[2], F[3]))
        self.assertLess(rel(F[2], se.Layered(self.k0, [1.0], [(1, 1)], 'ibc', [PW], zs=zs).far(RH)), 3e-3)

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
        rA, pA = np.array([1.2, 0.9, 1.0]), np.array([1., 0, 1])
        rB, pB = np.array([0.2, 0.1, 0.3]), np.array([0, 1., 1])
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
        de-embedded) < 1.2e-2 (3.4e-3, 6.9e-3; TL sheet without the terms 0.11, 0.20); coat eps 2 + 0.2i on
        PEC (IBC face) < 5e-3 (3.4e-3); the IBC face with the field on its minus side = the
        plus-side face (1e-10).  Impedance metal with a rim: no correction."""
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

    def test_npol_back(self):
        """Opaque Stack against the exact coat on PEC: foil on a spacer 1.5e-3 (weight sum t/eps: 0.14), thick coat
        1.8e-2 (6.4e-2).  Closed sheet (one region on both sides) = the side face, 1.5e-3 (no term: 1.7e-3, 0.12)."""
        for lay, tol in (([(1, 1, 1e3, 0.001), (1.5, 1, 0, 0.08)], 2.2e-3), ([(12, 1, 0, 0.2)], 2.7e-2)):
            rad = 1 - np.cumsum([0] + [L[3] for L in lay])
            med = [(1, 1)] + [(L[0] + 1j*L[2]*mo.ETA0/self.k0, L[1]) for L in lay]
            ex = se.Layered(self.k0, rad, med, 'pec', [PW]).far(RH)
            for minus in (-1, 0):
                m = mo.Model(self.k0, [(1, 1)])
                m.add(self.S, mo.Face('GIBC', 0, minus, law=mo.Stack(lay, 'PEC')))
                self.assertLess(rel(self.far(m)[1], ex), tol, (lay, minus))

    def test_no_film(self):
        """Film equal to the medium behind it: the PEN face (EFIE, 1e-12; was 1.2 of the PEC far field), no
        scattering as a sheet in one region; CFIE and MFIE refuse it, PS holds it (1.5e-5)."""
        st, med = mo.Stack([(2.5, 1, 0, 0.01)]), [(1, 1), (2.5, 1)]

        def run(media, face):
            m = mo.Model(self.k0, media)
            m.add(self.S, face)
            return self.far(m)[1]
        F0 = run(med, mo.Face('PEN', 0, 1))
        self.assertLess(rel(run(med, mo.Face('GIBC', 0, 1, law=st)), F0), 1e-12)
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            self.assertLess(rel(run(med, mo.Face('GIBC', 0, 1, 'PS', law=st)), F0), 1e-4)
        self.assertLess(np.abs(run([(2.5, 1)], mo.Face('GIBC', 0, 0, law=st))).max(), 1e-12*np.abs(F0).max())
        for ie in ('CFIE', 'MFIE'):
            with self.assertRaisesRegex(ValueError, 'equal to its medium'):
                run(med, mo.Face('GIBC', 0, 1, ie, law=st))

    def test_thick_shield(self):
        """Shell eps 10, mu 4, t 0.1 (shielding form) against the exact shell: far field and inner H < 1.1e-2
        (7.1e-3, 6.3e-3); it needs both weights and Z in the terms of Eq. (npol)."""
        m = mo.Model(self.k0, [(1, 1), (1, 1)])
        m.add(self.S, mo.Face('GIBC', 0, 1, law=mo.Stack([(10, 4, 0, 0.1)])))
        x, F = self.far(m)
        self.assertTrue(any(s.npm for s in m.sets))
        L, pin = se.Layered(self.k0, [1.0, 0.9], [(1, 1), (10, 4), (1, 1)], None, [PW]), 0.5*RH[:6]
        self.assertLess(rel(F, L.far(RH)), 1.1e-2)
        self.assertLess(rel(m.fields(x, pin, 1)[1], L.fields(pin)[1]), 1.1e-2)

    def test_limits(self):
        """PS refuses a film that shields and Z12 = 0; closed Stacks warn in MFIE, CFIE, PS, not in EFIE; a Stack
        with a rim and a number do not warn."""
        def build(face, t=T):
            m = mo.Model(self.k0, [(1, 1), (1, 1)][:1 + max(face.minus, 0)])
            m.add(en.flat(P, t, 1), face)
            m.build()
        for law in (mo.Stack([(1, 1, 1e3, 0.01)]), mo.Stack([(1, 1, 5.8e7, 0.001)]), np.diag([50.0, 50.0])):
            with self.assertRaisesRegex(ValueError, 'PS: the film shields'):
                build(mo.Face('GIBC', 0, 1, 'PS', law=law))
        coat, film = mo.Stack([(4, 1, 0, 0.05)], 'PEC'), mo.Stack([(4, 1, 0, 0.05)])
        for face in (mo.Face('GIBC', 0, -1, 'CFIE', law=coat), mo.Face('GIBC', 0, 1, 'MFIE', law=film),
                     mo.Face('GIBC', 0, 1, 'PS', law=film)):
            with self.assertWarnsRegex(UserWarning, 'normal-polarisation'):
                build(face)
        with warnings.catch_warnings():
            warnings.simplefilter('error')
            build(mo.Face('GIBC', 0, 1, law=film))
            build(mo.Face('GIBC', 0, -1, 'CFIE', law=50.0))
            build(mo.Face('GIBC', 0, -1, 'CFIE', law=coat), T[P[T].mean(1)[:, 2] > 0])

    def test_medium(self):
        """Stack films beside a magnetic medium (1, 4), k0 1, against the exact shell: film between (1, 4) and air
        2.3e-3; closed air film, (1, 4) on both sides, 5.7e-3.  Impedance of the medium inverted in the mean
        fields (Eq. npol, npsheet): 5.3e-2, 2.3e-2."""
        ext = (1, 4)
        for lay, inner, tol in (((2 + 0.2j, 1, 0, 0.05), (1, 1), 3.5e-3), ((1, 1, 0, 0.02), ext, 8e-3)):
            m = mo.Model(1.0, [ext] if inner is ext else [ext, inner])
            m.add(self.S, mo.Face('GIBC', 0, 0 if inner is ext else 1, law=mo.Stack([lay])))
            ex = se.Layered(1.0, [1.0, 1 - lay[3]], [ext, lay[:2], inner], None, [PW]).far(RH)
            self.assertLess(rel(self.far(m)[1], ex), tol, lay)

    def test_divn_tables(self):
        """Sheet right-hand sides: triangle tables (_at) once per build, second source bitwise that of a new model."""
        def model():
            m = mo.Model(1.3, [(1, 1)])
            m.add(en.flat(P, T, 1), mo.Face('GIBC', 0, 0, law=mo.Stack([(3.0, 1.5, 0.1, 0.05)])))
            return m
        m, dp = model(), mo.Dipole([0, 0, 3.0], [1, 0, 1j], region=0)
        m.fill()
        with unittest.mock.patch.object(m, '_at', wraps=m._at) as at:
            m.rhs([PW])
            b = m.rhs([dp])
            self.assertEqual(at.call_count, 1)
        self.assertTrue(np.array_equal(b, model().rhs([dp])))

    def test_near_dipole(self):
        """Normal field of a near dipole on a closed Stack sheet (_divn): 0.5 to 0.01 of an edge above a face and an
        edge.  Flat p = 1, div f constant: int E_n = (i eta/k) loop H.dl, int H_n = loop E.dl/(i k eta) (Stokes,
        QUADPACK) < 1e-7; curved p = 2 against another graded rule < 1e-7 (fixed rule: 1.5e-2 at 0.2, 9 at 0.05)."""
        from scipy.integrate import quad
        Po, To = octasphere(1)
        for curved in (False, True):
            S = en.curved(Po, To, 2, UNIT) if curved else en.flat(Po, To, 1)
            m = mo.Model(1.7, [(1, 1)])
            m.add(S, mo.Face('GIBC', 0, 0, law=mo.Stack([(6, 1, 0, 0.02)])))
            m.build()
            A, k, eta = m.sets[0], m.k[0], m.eta[0]

            def loop(dp, t):
                X, out = S.x[t].reshape(3, 3), np.zeros(2, complex)
                for a, e in zip(X, X[[1, 2, 0]] - X):
                    s0 = np.clip((dp.r0 - a) @ e/(e @ e), 0.01, 0.99)
                    for i, j in ((0, 1), (1, 1), (0, 1j), (1, 1j)):
                        out[i] += j*quad(lambda s: ((dp.field(k, eta, a + s*e)[i][0] @ e)/j).real, 0, 1, points=[s0],
                                         epsabs=1e-12, epsrel=1e-11, limit=200)[0]
                return 1j*eta/k*out[1]/mo.ETA0, out[0]/(1j*k*eta)

            face, edge = [1/3, 1/3], [0.5, 0.0]
            for ub, d, kind in ((face, 0.5, 'e'), (face, 0.2, 'm'), (edge, 0.2, 'e'), (edge, 0.01, 'm'),
                                (face, 0.01, 'e')):
                x0, _, _, n, _, _ = m._at(A.tri[5:6], np.array([ub]), np.ones(1))
                dp = mo.Dipole(x0[0, 0] + 0.7*d*n[0, 0], [0.3, 1, 0.6], kind, region=0)
                loc = np.zeros((2, len(A.tri), m.nbf), complex)
                for i, t in enumerate(A.tri):
                    if curved:
                        x, _, div, n, W, _ = m._at(A.tri[i:i + 1], *graded(m, t, dp.r0))
                        E, H = dp.field(k, eta, x[0])
                        loc[:, i] = [(W*div[0]) @ np.einsum('qc,qc->q', n[0], F) for F in (E/mo.ETA0, H)]
                    else:
                        loc[:, i] = np.outer(loop(dp, t), m._at(A.tri[i:i + 1], np.array([ub]), np.ones(1))[2][0, :, 0])
                for i, got in enumerate(m._divn(A, dp, 0)):
                    ref = np.zeros(m.N, complex)
                    en.scatter(ref, A.dof, loc[i], A.off)
                    self.assertLess(rel(got, ref[m._space(A)[0]]), 1e-7, (curved, ub, d, kind, i))

    def test_sheet(self):
        """Open sheet (same region on both sides): total J and M (Eq. gstc).  Closed sheet against the series:
        Z = R (resistive), Z matrix of an asymmetric lossy stack (one-J model off by 0.35), bounds 1.5 times the
        measured 1.26e-3, 1.25e-3.  Closed Stack sheet, Eq. (npsheet): the stack against the exact shell 2.7e-3
        (TL 4.5e-2); films t 0.01 eps 2 + 0.2i, mu 4: 9.5e-3, 5.1e-3 (mesh-limited; TL 0.22, 0.13); lossless film:
        optical theorem 4.3e-4 (sca of second order in the film); e-dipole at r 1.6: 2.2e-2 (TL 0.15).  Open
        lossless asymmetric cap (rim: no correction): optical theorem and reciprocity (measured 1e-15);
        beside a lossless EFIE IBC sphere (r 0.4; RT M) 1.2e-6,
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
        self.assertLess(rel(self.far(m)[1], ex.far(RH)), 4e-3)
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


if __name__ == '__main__':
    unittest.main()
