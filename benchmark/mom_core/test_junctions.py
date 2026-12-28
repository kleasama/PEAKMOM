"""Junction edges: basis, rows, octants, rims, discs, sheets, seams.  ctest model_junctions."""
import itertools
import unittest
import warnings

import numpy as np

from testlib import P, PW, RH, T, UNIT, rel, solve, theorems     # first: skip, paths
import engine as en
import model as mo
import series as se
import sheets
from geometry import octasphere
from junctions import _nullspace


class Junction(unittest.TestCase):
    """Edges of two parts: junction functions from the no-line-charge rule."""

    def test_rule(self):
        """Fluxes of the halves at one edge; rows: per region, sum of sigma s = 0.  Three dielectric faces
        (0|1, 0|2, 1|2): one function; four (0|1, 1|2, 2|3, 3|0): one; three metal sheets in one region: two;
        dielectric dome (0|1) on a PEC disc (J per side in 1 and 0): one J, no M."""
        self.assertEqual(_nullspace([[1, 1, 0], [-1, 0, 1], [0, -1, -1]], 3), [[1, -1, 1]])
        self.assertEqual(_nullspace([[1, 0, 0, -1], [-1, 1, 0, 0], [0, -1, 1, 0], [0, 0, -1, 1]], 4), [[1, 1, 1, 1]])
        self.assertEqual(len(_nullspace([[1, 1, 1]], 3)), 2)
        J = _nullspace([[1, 0, 1], [-1, 1, 0]], 3)                  # rows region 0, 1; halves dome, disc1, disc0
        self.assertEqual(J, [[-1, -1, 1]])
        self.assertEqual(_nullspace([[1], [-1]], 1), [])            # M of the dome alone

    def test_split(self):
        """Sphere as two parts with the same physics (PEC EFIE with alpha 0.5 and 0.6; PEN, PS, CPS twice; PEC CFIE;
        IBC EFIE): the far field of the one-part model to 1e-12; flat p = 1, curved p = 2; curved p = 3 for the
        PEC EFIE pair.  The cut of a PS face is a plain edge: the one-region rows stay (_psmix).  PS beside CPS
        is not plain: the PMCHWT far field."""
        up = P[T].mean(1)[:, 2] > 0
        pw = mo.PlaneWave([0.3, 0, 0.95], [0, 1, 0])
        pw.region = 0
        for F1, F2, media in ((mo.Face('PEC', 0, -1, 'EFIE', 0.5), mo.Face('PEC', 0, -1, 'EFIE', 0.6), [(1, 1)]),
                              (mo.Face('PEN', 0, 1), mo.Face('PEN', 0, 1), [(1, 1), (2.5, 1)]),
                              (mo.Face('PEN', 0, 1, 'PS'), mo.Face('PEN', 0, 1, 'PS'), [(1, 1), (2.5, 1)]),
                              (mo.Face('PEN', 0, 1, 'CPS'), mo.Face('PEN', 0, 1, 'CPS'), [(1, 1), (2.5, 1)]),
                              (mo.Face('PEC', 0, -1, 'CFIE'), mo.Face('PEC', 0, -1, 'CFIE'), [(1, 1)]),
                              (mo.Face('GIBC', 0, -1, law=150 - 150j), mo.Face('GIBC', 0, -1, law=150 - 150j),
                               [(1, 1)])):
            for mk in (lambda t: en.flat(P, t, 1), lambda t: en.curved(P, t, 2, UNIT),
                       lambda t: en.curved(P, t, 3, UNIT))[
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

    def test_film_parts(self):
        """GIBC faces in parts = one part (1e-14): the cut is no junction, and a closed Stack keeps its normal
        polarisation.  Without the join: coat 4.2e-2, film 0.14, Z 2000i 0.15, closed sheets, CFIE and PS refused.
        2 parts with their own points, 8 octants; flat p = 1, curved p = 2.  The parts of the model stay."""
        Q, Tq = octasphere(1)
        c, z = Q[Tq].mean(1), 2000j*np.array([[1, .3], [.3, 1]])
        two, octant = (c[:, 0] > 0).astype(int), (c > 0) @ [1, 2, 4]
        coat, film = mo.Stack([(4, 1, 0, .06)], 'PEC'), mo.Stack([(6, 1, 0, .02)])
        for curved, law, place, ie in ((0, coat, (0, -1), None), (0, film, (0, 1), None), (0, z, (0, 1), None),
                                       (0, coat, (0, 0), None), (0, film, (0, 0), None), (0, 50.0, (0, -1), 'CFIE'),
                                       (0, film, (0, 1), 'PS'), (1, coat, (0, -1), None), (1, film, (0, 1), None)):
            F = []
            for lab in (0*two, two, octant)[:2 if curved else 3]:
                m = mo.Model(1.7, [(1, 1), (3, 1)][:1 + max(place)])
                for q in range(lab.max() + 1):
                    u, t = np.unique(Tq[lab == q], return_inverse=True)
                    t = t.reshape(-1, 3)
                    m.add(en.curved(Q[u], t, 2, UNIT) if curved else en.flat(Q[u], t, 1),
                          mo.Face('GIBC', *place, ie, law=law))
                with warnings.catch_warnings():
                    warnings.simplefilter('ignore')                     # PS: no normal polarisation
                    F.append(solve(m, [PW])[1])
                self.assertEqual((m.N, len(m.parts)), (m.nset, lab.max() + 1))           # no junction function
            for f in F[1:]:
                self.assertLess(rel(f, F[0]), 1e-12, (law, place, ie))

    def test_film_labels(self):
        """A film cut between two parts with labels: its sheet currents cross the cut (1e-14; free edges there:
        7.5e-2).  Different laws side by side keep their free edges."""
        Q, Tq = octasphere(1)
        c = Q[Tq].mean(1)
        up, x = c[:, 2] > 0, c[:, 0] > 0

        def far(*parts, scale=1):
            m = mo.Model(1.7, [(1, 1), (3, 1)])
            for i, (sel, lab) in enumerate(parts):
                g = mo.Face('GIBC', 0, 1, law=2000j*scale**i*np.array([[1, .3], [.3, 1]]))
                m.add(en.flat(Q, Tq[sel], 1), *(([mo.Face('PEN', 0, 1), g], up[sel].astype(int)) if lab else (g,)))
            return m, solve(m, [PW])[1]
        F0 = far((x | True, 1))[1]
        for parts in (((x, 1), (~x, 1)), ((~up | x, 1), (up & ~x, 0))):
            m, F = far(*parts)
            self.assertLess(rel(F, F0), 1e-12)
            self.assertTrue(any(st.ms and st.jdof for st in m.sets))
        m, F = far((x, 1), (~x, 1), scale=1.1)
        self.assertFalse(any(st.ms and st.jdof for st in m.sets))

    def test_film_turned(self):
        """Parts with opposite normals: refused for a mean + sheet film and for a closed Stack (its normal
        polarisation would be lost); a number stays correct (1e-9)."""
        Q, Tq = octasphere(1)
        x = Q[Tq].mean(1)[:, 0] > 0

        def far(law, a, b, cut=True):
            m = mo.Model(1.7, [(1, 1), (3, 1)])
            m.add(en.flat(Q, Tq[x] if cut else Tq, 1), mo.Face('GIBC', a, b, law=law))
            if cut:
                m.add(en.flat(Q, Tq[~x][:, ::-1], 1), mo.Face('GIBC', b, a, law=law))
            return solve(m, [PW])[1]
        for law, b in ((2000j*np.array([[1, .3], [.3, 1]]), 1), (mo.Stack([(1, 1, 100.0, .01)]), 1),
                       (mo.Stack([(4, 1, 0, .06)], 'PEC'), -1)):
            with self.assertRaisesRegex(ValueError, 'one normal side'):
                far(law, 0, b)
        self.assertLess(rel(far(50.0, 0, -1), far(50.0, 0, -1, False)), 1e-9)

    def test_film_slit(self):
        """A slit inside one part stays open when a second part joins it: the unknowns of the one-part model."""
        Q, Tq = octasphere(1)
        c = Q[Tq].mean(1)
        e = np.flatnonzero((np.abs(Q[:, 1]) < 1e-9) & (Q[:, 0] > 1e-9))          # points on y = 0, x > 0
        Qs, Ts = np.vstack([Q, Q[e]]), Tq.copy()
        for i, v in enumerate(e):
            Ts[(Ts == v) & (c[:, 1] < 0)[:, None]] = len(Q) + i
        N = []
        for sel in ([c[:, 0] > -2], [c[:, 0] > 0, c[:, 0] < 0]):
            m = mo.Model(1.7, [(1, 1)])
            for s in sel:
                m.add(en.flat(Qs, Ts[s], 1), mo.Face('GIBC', 0, 0, law=np.full((2, 2), 100.0)))
            m.build()
            N.append(m.N)
        self.assertEqual(N[0], N[1])
        self.assertLess(N[0], en.flat(Q, Tq, 1).N)

    def test_merge(self):
        """Parts with rim points 1e-12 apart are joined: far field of the one-part PEC sphere (1e-15; rims left
        open: other unknowns and field)."""
        up, F = P[T].mean(1)[:, 2] > 0, []
        for parts in ([(T, 0)], [(T[up], 0), (T[~up], 1e-12)]):
            m = mo.Model(1.0, [(1, 1)])
            for t, shift in parts:
                m.add(en.flat(P + shift, t, 1), mo.Face('PEC', 0, -1))
            F.append(solve(m, [PW])[1])
        self.assertLess(rel(F[1], F[0]), 1e-10)

    def test_octants(self):
        """Sphere cut into 8 octant regions (sphere/octants.py: 3 regions on the great circles, 4 on the axes),
        level 2, flat p = 1: one J and one M per junction edge (72 edges).  Equal media (eps 2.5): the far field
        of the uncut sphere, PMCHWT 2.3e-3.  No edge is plain, so PS and CPS take half the PMCHWT rows on all
        faces (_psmix; no seam set): the PMCHWT far field to 1e-10, also with eight media.  One-region rows
        with role weights: 8.2e-3; level 3: 1.3e-3 against 2.0e-4.  PMCHWT, eight media:
        reciprocal to 1e-10, optical theorem 1.4e-3 (junction diagonal of Z x 1.1: 9.0e-3)."""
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
        opt, rec = theorems(oc.build(2.0, eps, 2), 2.0)
        self.assertLess(opt, 2e-3)
        self.assertLess(rec, 1e-10)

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
        Ps, Ts = octasphere(2)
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
            keep, sheets.CSHEET = sheets.CSHEET, csheet
            try:
                m = mo.Model(2.0, [(1, 1), (2.5, 1)])
                m.add(en.flat(Q, T2, 1), [mo.Face('PEN', 0, 1), mo.Face('GIBC', 0, 1, law=law)], (~up).astype(int))
                Z = m.fill()
            finally:
                sheets.CSHEET = keep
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
        disc = np.array([t for k in range(n//2) for t in ((o(2*k), o(2*k + 1), i(k)),
                                                          (o(2*k + 1), o(2*k + 2), i(k + 1)),
                                                          (o(2*k + 1), i(k + 1), i(k)), (i(k), i(k + 1), c))])   # +z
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
        pw = mo.PlaneWave([0.3, 0.2, -0.93], [1, 0, 0.3/0.93])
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


class Refused(unittest.TestCase):
    def test_reason(self):
        """A face that cannot meet another at a junction edge is refused by its name."""
        up, film = P[T].mean(1)[:, 2] > 0, mo.Stack([(4, 1, 0, 0.02)])
        for face, msg in ((mo.Face('GIBC', 0, 1, 'CFIE', law=film), 'GIBC CFIE at a junction edge'),
                          (mo.Face('GIBC', 0, 1, 'PS', law=film), 'GIBC PS at a junction edge'),
                          (mo.Face('GIBC', 0, 0, law=50.0), 'open GIBC sheet at a junction edge')):
            m = mo.Model(1.3, [(1, 1), (2, 1)])
            m.add(en.flat(P, T[up], 1), face)
            m.add(en.flat(P, T[~up], 1), mo.Face('PEC', 0, face.minus))
            with self.assertRaisesRegex(ValueError, msg):
                m.build()


if __name__ == '__main__':
    unittest.main()
