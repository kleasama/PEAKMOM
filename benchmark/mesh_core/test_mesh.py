"""STL to case: layered sphere from STL against its exact series (flat, curved), orientation from the STL, size
from lambda, port on an interface, checks, CLI.  ctest mesh_gmsh; exit 77 (skip) without gmsh or SciPy."""
import json
import os
import sys
import tempfile
import unittest
from unittest import mock

import numpy as np

try:
    import gmsh  # noqa: F401
    import scipy  # noqa: F401
except (ImportError, OSError):
    sys.exit(77)

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE] + [os.path.join(HERE, os.pardir, d) for d in ('sphere', 'pifa', 'patch')]
import case as ca
import conformal as cf
import inset
import layered
import mesh as me
import model as mo
import series as se
import smooth as sm
from geometry import icosphere

SP = layered.LayeredSphere({})       # coat r 1 (eps 2.5), PEC core r 0.6 (CFIE), plane wave and dipole
D, W = mo.directions()
FR = SP.reference().far(D)


def error(F, Fr):
    """Relative L2 difference of two far fields at the directions D."""
    return np.sqrt(W @ np.sum(abs(F - Fr)**2, 1)/(W @ np.sum(abs(Fr)**2, 1)))


def far_error(c):
    m, _ = c.model()
    return error(m.far(np.linalg.solve(m.fill(), m.rhs(SP.sources)), D), FR)


def fatal(rows):
    return {k: v for k, v, f in rows if f and v}


def box():
    """Unit cube, outward faces -x, +x, -y, +y, -z, +z; each a conforming 2 x 2 grid (8 triangles)."""
    out = []
    for ax in range(3):
        u, v = (ax + 1) % 3, (ax + 2) % 3
        for side in (0, 1):
            tri = []
            for a in (0, .5):
                for b in (0, .5):
                    q = np.zeros((4, 3))
                    q[:, ax] = side
                    q[:, u], q[:, v] = [a, a + .5, a + .5, a], [b, b, b + .5, b + .5]
                    q = q if side else q[::-1]
                    tri += [q[[0, 1, 2]], q[[0, 2, 3]]]
            out.append(np.array(tri))
    return out


def folder(test):
    """Folder that goes at the end of the test."""
    d = tempfile.TemporaryDirectory()
    test.addCleanup(d.cleanup)
    return d.name


class Sphere(unittest.TestCase):
    def test_series(self):
        """Demo spec (STL level 3, snapped), curved: far-field error against the series as for layered.py meshes
        of equal size (p 1 8.3e-3; flat: Layered.test_gmsh); no fatal check; nodes and mids on the spheres.  p 2: the
        same mesh and the result from the command line of layered.py (flags reach the spec)."""
        run, args = layered.LayeredSphere.run, '--mesher gmsh --n 6 --geo curved --p 2 --max far=3e-3'
        with mock.patch.object(layered.LayeredSphere, 'run', autospec=True, side_effect=run) as f:
            self.assertEqual(layered.main(args.split()), 0)
        m, x, _ = f.call_args.args[0].last
        q = ca.Case.from_model(m)
        for p, n, tol in ((1, 10, 1.2e-2), (2, 6, 2.5e-3)):
            d = folder(self)
            s = dict(me.demo(d), curved=True, p=p, n=n)
            c, rows = me.mesh(s, d)
            self.assertEqual(fatal(rows), {})
            if p == 2:
                self.assertTrue(np.array_equal(c.P[c.T], q.P[q.T]) and np.array_equal(c.mid, q.mid))
            self.assertLess(far_error(c) if p == 1 else error(m.far(x, D), FR), tol)
            r = np.linalg.norm(c.P, axis=1)
            self.assertTrue(np.allclose(np.sort(np.unique(np.round(r, 12))), [0.6, 1.0]))
            self.assertTrue(np.allclose(np.linalg.norm(c.mid, axis=2), np.where(c.label == 0, 1, .6)[:, None]))

    def test_orientation(self):
        """Core STL reversed with plus and minus swapped: the same case; plus side follows the STL normal."""
        d = folder(self)
        s = me.demo(d)
        c0, _ = me.mesh(s, d)
        P, T = icosphere(3)
        me.write_stl(os.path.join(d, 'sphere.stl'), dict(coat=P[T], core=0.6*P[T][:, ::-1]))
        s['faces']['core'].update(plus=-1, minus='coat')
        c1, rows = me.mesh(s, d)
        self.assertEqual(fatal(rows), {})
        V0, V1 = c0.P[c0.T], c1.P[c1.T]
        n0, n1 = (np.cross(V[:, 1] - V[:, 0], V[:, 2] - V[:, 0]) for V in (V0, V1))
        out = np.einsum('ij,ij->i', n0, V0.mean(1)) > 0
        self.assertTrue(out.all())
        self.assertTrue((np.einsum('ij,ij->i', n1, V1.mean(1)) > 0)[c1.label == 0].all())
        self.assertTrue((np.einsum('ij,ij->i', n1, V1.mean(1)) < 0)[c1.label == 1].all())

    def test_size(self):
        """Edges follow lambda/n of the denser side; n doubled: about four times the triangles."""
        d = folder(self)
        s = dict(me.demo(d), curved=False)
        c5, r5 = me.mesh(dict(s, n=5), d)
        c10, r10 = me.mesh(dict(s, n=10), d)
        self.assertLess(dict((k, v) for k, v, _ in r10)['max edge / (lambda/n)'], 1.6)
        self.assertGreater(len(c10.T)/len(c5.T), 3)
        self.assertLess(len(c10.T)/len(c5.T), 5)

    def test_onto(self):
        """Curved without snap, mid 'stl': mid nodes on the STL facets (radius between facet and sphere)."""
        d = folder(self)
        s = me.demo(d)
        for F in s['faces'].values():
            F.pop('snap')
        c, rows = me.mesh(dict(s, mid='stl'), d)
        self.assertEqual(fatal(rows), {})
        R = np.where(c.label == 0, 1, .6)[:, None]
        r = np.linalg.norm(c.mid, axis=2)/R
        self.assertTrue((r <= 1 + 1e-12).all() and (r > 0.99).all())

    def test_closest(self):
        """Point beyond the long side of a triangle: its closest point is on that side."""
        y, i = sm._closest(np.array([[1., 1, .5]]), np.array([[[0., 0, 0], [1, 0, 0], [0, 1, 0]]]), np.array([[0]]))
        np.testing.assert_allclose(y, [[.5, .5, 0]], rtol=0, atol=1e-15)
        self.assertEqual(i[0], 0)

    def test_hermite(self):
        """Curved from a coarse STL (icosphere level 2), no snap: nodes and Hermite mids on the smooth surface
        (radius 1 to 2e-3), far error below the snapped mesh (Table tab:hermite).  A cube stays exact; a fold
        on both triangles of an edge is made straight by safe."""
        d = folder(self)
        P, T = icosphere(2)
        me.write_stl(os.path.join(d, 's.stl'), dict(s=P[T]))
        c, rows = me.mesh(dict(stl='s.stl', k0=2.0, n=6, p=2, curved=True, faces=dict(s=dict(plus='o', minus='i')),
                               regions=[dict(name='o', eps=1), dict(name='i', eps=2.5)]), d)
        self.assertEqual(fatal(rows), {})
        self.assertLess(abs(np.linalg.norm(np.vstack([c.P, c.mid.reshape(-1, 3)]), axis=1) - 1).max(), 2e-3)
        self.assertLess(error(far(c)[1], mie()), 1.5e-4)
        me.write_stl(os.path.join(d, 'b.stl'), dict(b=np.concatenate(box())))
        c, rows = me.mesh(dict(stl='b.stl', k0=3.0, n=8, p=2, curved=True, faces=dict(b=dict(plus='o', minus='i')),
                               regions=[dict(name='o', eps=1), dict(name='i', eps=2)]), d)
        self.assertEqual(fatal(rows), {})
        X = np.vstack([c.P, c.mid.reshape(-1, 3)])
        self.assertLess(np.minimum(abs(X), abs(X - 1)).min(1).max(), 1e-12)
        mid, V = c.mid.copy(), c.P[c.T[0]]
        e = set(c.T[0, 1:])
        t, l = next((t, l) for t in range(1, len(c.T)) for l in range(3) if set(np.delete(c.T[t], l)) == e)
        mid[0, 0] = mid[t, l] = V[0] + 2*(V[1] + V[2] - 2*V[0])     # folds triangle 0 (common to both)
        mid = sm.safe(c.P, c.T, c.label, mid, np.zeros(1, bool))
        np.testing.assert_allclose(mid[0], (V[[1, 2, 0]] + V[[2, 0, 1]])/2, rtol=1e-14, atol=1e-15)

    def test_cad(self):
        """CAD-style STL: cylinder r 0.5, h 1, 12 sides of one strip (two long facets), fan caps; n 8.  No fatal
        check; caps stay planar (1e-12); side nodes and mids within half the facet sag of the true radius
        (measured 0.44).  hermite: opposite end normals give the chord; the offset is at most 0.1 chord."""
        ph, r, h = np.linspace(0, 2*np.pi, 13), 0.5, 1.0
        Q = lambda i, z: [r*np.cos(ph[i]), r*np.sin(ph[i]), z]
        tri = [t for i in range(12) for t in ([Q(i, 0), Q(i + 1, 0), Q(i + 1, h)], [Q(i, 0), Q(i + 1, h), Q(i, h)],
                                               [[0, 0, 0], Q(i + 1, 0), Q(i, 0)], [[0, 0, h], Q(i, h), Q(i + 1, h)])]
        d = folder(self)
        me.write_stl(os.path.join(d, 'c.stl'), dict(c=np.array(tri, float)))
        c, rows = me.mesh(dict(stl='c.stl', k0=2.0, n=8, p=2, curved=True, faces=dict(c=dict(plus='o', minus='i')),
                               regions=[dict(name='o', eps=1), dict(name='i', eps=2)]), d)
        self.assertEqual(fatal(rows), {})
        X = np.vstack([c.P, c.mid.reshape(-1, 3)])
        self.assertTrue(np.isfinite(X).all())
        cap = np.minimum(abs(X[:, 2]), abs(X[:, 2] - h))
        side = np.hypot(X[:, 0], X[:, 1]) > r*np.cos(np.pi/12) - 1e-9
        self.assertLess(cap[~side].max(), 1e-12)
        self.assertLess(abs(np.hypot(*X[side & (cap > 1e-9), :2].T) - r).max(), 0.5*r*(1 - np.cos(np.pi/12)))
        V = np.array([[[0, 0, 0], [1, 0, 0], [0, 1, 0]]], float)
        for N in ([0, 0, 1], [0, 0, -1], [0, 0, 1]), ([1, 0, 0], [0, 1, 0], [0, 0, 1]):
            m = sm.hermite(V, np.array([N], float))
            off = np.linalg.norm(m - (V[:, [1, 2, 0]] + V[:, [2, 0, 1]])/2, axis=2)
            self.assertTrue(np.isfinite(m).all() and (off <= 0.1*np.linalg.norm(V[:, [2, 0, 1]] - V[:, [1, 2, 0]],
                                                                                    axis=2) + 1e-15).all())


def area(V):
    return np.linalg.norm(np.cross(V[:, 1] - V[:, 0], V[:, 2] - V[:, 0]), axis=1).sum()/2


class Corner(unittest.TestCase):
    """Corners of patch boundaries (feature angle 40 deg)."""
    spec = dict(k0=2*np.pi, regions=[dict(name='o', eps=1)])
    pec = dict(type='PEC', plus=0, minus=0)

    def test_sheets(self):
        """Regular polygons (turn 120 to 45 deg), an L (re-entrant corner) and a strip narrower than h, tilted:
        each corner is a mesh vertex; area of the STL (1e-12)."""
        poly = [np.exp(2j*np.pi*np.arange(m)/m) for m in (3, 4, 6, 8)]
        poly += [np.array([0, 1, 1 + .5j, .5 + .5j, .5 + 1j, 1j]), np.array([0, .05, .05 + 1j, 1j])]
        R = np.linalg.qr(np.array([[1., 2, 3], [0, 1, 4], [5, 6, 0]]))[0]
        for z in poly:
            Q = np.column_stack([z.real, z.imag, 0*z.real]) @ R
            fan = range(len(z)) if len(z) != 6 or abs(z[0]) else [3, 4, 5, 0, 1, 2]       # L: fan from its notch
            V = np.array([[Q[fan[0]], Q[fan[i]], Q[fan[i + 1]]] for i in range(1, len(z) - 1)])
            for n in (4, 13):
                c = me.solids(dict(s=V), dict(self.spec, n=n, faces=dict(s=self.pec)))
                self.assertLess(np.linalg.norm(c.P[:, None] - Q, axis=2).min(0).max(), 1e-12)
                self.assertLess(abs(area(c.P[c.T])/area(V) - 1), 1e-12)

    def test_smooth(self):
        """A square beside a sphere: the square keeps its corners; the seams on the sphere are not cut (the sphere
        has the 242 triangles it has alone; cut seams: 250)."""
        P, T = icosphere(3)
        q = np.array([[2., 0, 0], [3, 0, 0], [3, 1, 0], [2, 1, 0]])
        sq, ball = q[[[0, 1, 2], [0, 2, 3]]], dict(plus=0, minus=1, h=.5)
        s = dict(self.spec, n=5, regions=[dict(name='o', eps=1), dict(name='i', eps=2)])
        one = me.solids(dict(ball=P[T]), dict(s, faces=dict(ball=ball)))
        two = me.solids(dict(ball=P[T], sq=sq), dict(s, faces=dict(ball=ball, sq=dict(self.pec, h=.27))))
        self.assertEqual(np.count_nonzero(two.label == 0), len(one.T))
        self.assertLess(np.linalg.norm(two.P[:, None] - q, axis=2).min(0).max(), 1e-12)
        self.assertLess(abs(area(two.P[two.T[two.label == 1]]) - 1), 1e-12)

    def test_edge(self):
        """edge 0.03, h 0.3 on a tilted square with a square standing on its middle line (edge 0.1, or none): that
        size at the rim and the line where the squares meet, h in between; the seams of a sphere are not edges
        (mesh unchanged)."""
        R = np.linalg.qr(np.array([[1., 2, 3], [0, 1, 4], [5, 6, 0]]))[0]
        q = np.array([[0., 0, 0], [2, 0, 0], [2, 2, 0], [0, 2, 0], [1, .5, 0], [1, 1.5, 0], [1, 1.5, 1], [1, .5, 1]])
        low = [[0, 1, 4], [1, 2, 4], [2, 5, 4], [2, 3, 5], [3, 0, 5], [0, 4, 5]]
        V = dict(low=(q @ R)[low], up=(q @ R)[[[4, 5, 6], [4, 6, 7]]])
        for part, other in (('low', .1), ('up', None)):          # the shared line takes the least size
            f = {k: dict(self.pec, h=.3, edge=.03 if k == part else other) for k in V}
            c = me.solids(V, dict(self.spec, faces=f))
            t = (c.P @ R.T)[c.T[c.label == 0]]
            size = np.linalg.norm(t[:, [1, 2, 0]] - t, axis=2).max(1)
            x, y = t.mean(1)[:, :2].T
            rim = np.minimum(np.minimum(x, 2 - x), np.minimum(y, 2 - y))
            line = np.hypot(x - 1, np.maximum(abs(y - 1) - .5, 0))
            self.assertLess(size[line < .02].max(), .06)
            self.assertGreater(size[(rim > .4) & (line > .35)].max(), .2)
            if part == 'low':
                self.assertLess(size[rim < .02].max(), .06)
            else:
                self.assertGreater(size[rim < .1].min(), .1)
        P, T = icosphere(3)
        s = dict(self.spec, n=5, regions=[dict(name='o', eps=1), dict(name='i', eps=2)])
        a, b = (me.solids(dict(ball=P[T]), dict(s, faces=dict(ball=dict(plus=0, minus=1, h=.5, edge=e))))
                for e in (None, .05))
        self.assertTrue(np.array_equal(a.T, b.T))


class Layered(unittest.TestCase):
    def test_gmsh(self):
        """layered.py --mesher gmsh: far error as Table tab:layeredgmsh (flat n 10: 3.9e-2)."""
        r = layered.LayeredSphere(dict(mesher='gmsh', n=10)).run()
        self.assertLess(r['far'], 4.5e-2)
        self.assertGreater(r['N'], 2000)

    def test_impedance(self):
        """sphere/ibc.json, gibc.json on gmsh: IBC core and GIBC sheet faces reach the case (z kept); far error as
        tab:layeredgmsh (flat n 28: 8.3e-3, 5.2e-3)."""
        for f, kind, tol in (('ibc', 'GIBC', 1.1e-2), ('gibc', 'GIBC', 7e-3)):
            spec = dict(json.load(open(os.path.join(HERE, os.pardir, 'sphere', f + '.json'))), mesher='gmsh', n=28)
            s = layered.LayeredSphere(spec)
            c = s.gmsh_case()
            self.assertEqual([F['type'] for F in c.faces], [kind])
            self.assertIsNotNone(c.faces[0]['law'])
            self.assertLess(s.run()['far'], tol)


class Pifa(unittest.TestCase):
    def test_gmsh(self):
        """conformal.py --mesher gmsh: flat sheet Feed carries the strip width; power balance; cylinder snap; raised
        faces at h/2, size/12 at their edges; Zin at size 0.03 without grading within 3 % of the grid mesh at 0.015
        (1.9 %; cut corners 6 %); graded at 0.06 within 6 % of the curved p 2 reference (5.4 %; no grading 21 %)."""
        c = cf.gmsh_case(0.06, 1, True)
        m, (fd,) = c.model()
        self.assertIsInstance(fd, mo.Feed)
        v = m.port(fd)[1]
        self.assertAlmostEqual(np.abs(v).sum(), np.count_nonzero(v), 12)           # curved: Piola flux 1 per edge
        m, (fd,) = cf.gmsh_case(0.06, 1, False).model()
        self.assertAlmostEqual(np.abs(m.port(fd)[1]).sum(), cf.layout.FEED[1], 12)
        names = [F['name'] for F in c.faces]
        g = np.unique(c.T[c.label == names.index('ground')])
        rad = np.hypot(c.P[g, 0], c.P[g, 2] + cf.layout.RC)
        self.assertTrue(np.allclose(rad, cf.layout.RC))
        self.assertTrue(np.allclose(np.hypot(c.mid[c.label == 0][..., 0], c.mid[c.label == 0][..., 2] + cf.layout.RC),
                                    cf.layout.RC))
        V = c.P[c.T]
        ell = np.linalg.norm(V[:, [1, 2, 0]] - V, axis=2).max(1)
        plate = c.label == names.index('plate')
        self.assertLess(ell[plate].max(), 1.6*0.03)
        self.assertLess(ell[plate & (V[..., 1].max(1) > cf.layout.PLATE[1]/2 - 1e-9)].max(), 2*0.005)       # rim
        r = cf.run(0.06, 1, False, mesher='gmsh')
        self.assertLess(abs(r['zin']/(7.44 + 7.77j) - 1), 0.06)
        r = cf.run(0.03, 1, False, mesher='gmsh', edge=0)
        self.assertLess(abs(r['power_ratio'] - 1), 1e-8)
        self.assertLess(abs(r['zin']/(8.01 + 8.03j) - 1), 0.03)
        nt = [cf.run(0.1, 1, False, mesher='gmsh', edge=e)['triangles'] for e in (0, 0.02)]
        self.assertGreater(nt[1], 1.2*nt[0])


class Patch(unittest.TestCase):
    def test_gmsh(self):
        """inset.py --mesher gmsh, cells 2 mm: one interface; Gap on the wall cut x 0, z 0.6, y 7 to 9; Y_in within
        20 % of the 1 mm reference; radiated + substrate power 0.85 to 1."""
        c = inset.gmsh_case(2.0)
        self.assertEqual(c.parts(), [[0, 1, 2, 3]])
        q = c.P[c.ports[0]['verts']]
        self.assertTrue(np.allclose(q[:, [0, 2]], [0, 0.6]) and q[:, 1].min() == 7 and q[:, 1].max() == 9)
        r = inset.run(2.0, mesher='gmsh')[0]
        self.assertIsInstance(r['model'], mo.Model)
        self.assertLess(abs(r['yin']/inset.REF[1.0] - 1), 0.2)
        self.assertTrue(0.85 < r['rad'] + r['sub'] <= 1)
        self.assertEqual(inset.main(['--mesher', 'gmsh', '--cell', '3', '--no-power']), 0)


class Box(unittest.TestCase):
    def spec(self, d, open_side=False, forms=('EFIE', 'EFIE')):
        """Dielectric cube (eps 2) in air; the top split at x = 0.5 into PEC faces ma, mb; port between them."""
        f = box()
        left = f[5].mean(1)[:, 0] < .5
        side = np.concatenate(f[1:5] if open_side else f[:5])
        me.write_stl(os.path.join(d, 'box.stl'), dict(side=side, ma=f[5][left], mb=f[5][~left]))
        return dict(stl='box.stl', k0=1.0, n=8, regions=[dict(name='air', eps=1), dict(name='in', eps=2)],
                    faces=dict(side=dict(type='PEN', plus='air', minus='in'),
                               ma=dict(type='PEC', plus=0, minus=1, ie=forms[0]),
                               mb=dict(type='PEC', plus=0, minus=1, ie=forms[1])),
                    ports=[dict(name='gap', faces=['ma', 'mb'], nu=[1, 0, 0])])

    def test_port(self):
        """Port vertices: the line x = 0.5, z = 1 from y 0 to 1; rhs equal to a Gap from a to b on the line."""
        d = folder(self)
        c, rows = me.mesh(self.spec(d), d)
        self.assertEqual(fatal(rows), {})
        q = c.P[c.ports[0]['verts']]
        self.assertTrue(np.allclose(q[:, [0, 2]], [.5, 1]))
        self.assertTrue(np.allclose(sorted(c.ports[0]['ab'][:, 1]), [0, 1]))
        m, g = c.model()
        m2, _ = ca.Case(c.P, c.T, c.label, c.k0, c.p, c.regions, c.faces).model()
        b = m.rhs(g)
        self.assertGreater(np.abs(b).max(), 0)
        self.assertTrue(np.allclose(b, m2.rhs([mo.Gap([.5, 0, 1], [.5, 1, 1], [1, 0, 0])]), rtol=0, atol=1e-13))
        x = np.linalg.solve(m.fill(), b)
        self.assertTrue(np.isfinite(m.current(x, g[0])))

    def test_gap_identity(self):
        """Air in the cube (eps 1): the interface Gap is the delta gap of the free sheet ma + mb (same mesh)."""
        d = folder(self)
        s = self.spec(d)
        s.update(k0=3.0, regions=[dict(name='air', eps=1), dict(name='in', eps=1)])
        s['ports'][0]['load'] = 50
        c, _ = me.mesh(s, d)
        self.assertEqual(c.loads(), [50])
        m, g = c.model()
        top = c.label > 0
        faces = [dict(F, minus=0) for F in c.faces[1:]]
        ports = [dict(q, faces=[f - 1 for f in q['faces']]) for q in c.ports]
        m2, f2 = ca.Case(c.P, c.T[top], c.label[top] - 1, c.k0, c.p, c.regions[:1], faces, ports).model()
        self.assertIsInstance(g[0], mo.Gap)
        self.assertIsInstance(f2[0], mo.Feed)
        Z = m.fill()
        y = m.current(np.linalg.solve(Z, m.rhs(g)), g[0])/g[0].V
        Y, Y2 = m.network(g, Z)[0, 0], m2.network(f2)[0, 0]
        self.assertGreater(Y.real, 0)
        self.assertLess(abs(Y - y), 1e-12*abs(Y))
        self.assertLess(abs(Y - Y2), 1e-10*abs(Y2))

    def test_checks(self):
        """Open dielectric boundary is fatal; the edge size is relative to the denser side (eps 2); a junction between
        faces of different rows is reported and solved (CFIE part beside EFIE parts: seam sets)."""
        d = folder(self)
        c, rows = me.mesh(self.spec(d, open_side=True), d)
        self.assertGreater(fatal(rows)['open region boundary edges'], 0)
        self.assertIn('FATAL', me.report(rows))
        V = c.P[c.T]
        size = np.linalg.norm(V[:, [1, 2, 0]] - V, axis=2).max()*8*np.sqrt(2)/(2*np.pi)
        self.assertAlmostEqual({k: v for k, v, _ in rows}['max edge / (lambda/n)'], size, delta=5.1e-3)
        s = self.spec(d)
        s['faces']['side'].update(type='PEC', ie='EFIE')
        s['faces']['mb'].update(plus=0, minus=1, ie='CFIE')
        s['faces']['ma'].update(plus=0, minus=-1, type='PEC')
        s['faces']['side'].update(minus=-1)
        s['faces']['mb'].update(minus=-1)
        s.pop('ports')
        c, rows = me.mesh(s, d)
        self.assertEqual(fatal(rows), {})
        self.assertGreater(dict((k, v) for k, v, _ in rows)['junction edges between parts'], 0)
        m = c.model()[0]
        self.assertLess(np.linalg.cond(m.fill()), 1e6)
        self.assertEqual(sum(st.base is not None for st in m.sets), 1)
        with self.assertRaises(ValueError):
            me.mesh(dict(s, faces={k: v for k, v in s['faces'].items() if k != 'ma'}), d)


def halves(d, keep=('up', 'down', 'disc'), nl=8, nphi=24):
    """STL of the unit sphere: solids up, down (z > 0, z < 0) and the equator disc (normal +z), conforming."""
    th, ph = np.linspace(0, np.pi, nl + 1)[1:-1], np.linspace(0, 2*np.pi, nphi, endpoint=False)
    V = np.vstack([[0, 0, 1], [(np.sin(t)*np.cos(f), np.sin(t)*np.sin(f), np.cos(t)) for t in th for f in ph],
                   [0, 0, -1], [0, 0, 0]])
    at = lambda i, j: 1 + (i - 1)*nphi + j % nphi
    tri = {'up': [], 'down': []}
    for i in range(nl):
        for j in range(nphi):
            q = ([[0, at(1, j), at(1, j + 1)]] if i == 0 else [[at(i, j), len(V) - 2, at(i, j + 1)]] if i == nl - 1
                 else [[at(i, j), at(i + 1, j), at(i + 1, j + 1)], [at(i, j), at(i + 1, j + 1), at(i, j + 1)]])
            tri['up' if i < nl//2 else 'down'] += q
    tri['disc'] = [[len(V) - 1, at(nl//2, j), at(nl//2, j + 1)] for j in range(nphi)]
    me.write_stl(os.path.join(d, 's.stl'), {k: V[np.array(tri[k])] for k in keep})


def mie():
    """Series far field of the sphere eps 2.5, k0 2, plane wave along z."""
    return se.Layered(2.0, [1.0], [(1, 1), (2.5, 1)], None, [mo.PlaneWave([0, 0, 1], [1, 0, 0])]).far(D)


def far(c):
    m = c.model()[0]
    pw = mo.PlaneWave([0, 0, 1], [1, 0, 0])
    pw.region = 0
    return m, m.far(np.linalg.solve(m.fill(), m.rhs([pw])), D)


class Junction(unittest.TestCase):
    """Edges where faces of different parts meet (k0 2)."""
    snap = dict(sphere=[0, 0, 0, 1])

    def sphere(self, e1, e2, n=6, curved=False):
        d = folder(self)
        halves(d)
        c, rows = me.mesh(dict(stl='s.stl', k0=2.0, n=n, curved=curved, regions=[
            dict(name='o', eps=1), dict(name='u', eps=e1), dict(name='l', eps=e2)], faces=dict(
            up=dict(plus='o', minus='u', snap=self.snap), down=dict(plus='o', minus='l', snap=self.snap),
            disc=dict(plus='u', minus='l'))), d)
        self.assertEqual(fatal(rows), {})
        return c

    def test_split_sphere(self):
        """Dielectric sphere cut by a fictitious PEN disc (eps 2.5 on both sides): one J and one M per equator
        edge; far error against Mie (measured flat n 6: 4.1e-2, curved p = 1: 7.3e-4; uncut 3.9e-2, 5.6e-4)."""
        Fr = mie()
        c = self.sphere(2.5, 2.5)
        m, F = far(c)
        self.assertEqual(m.N - sum(st.N for st in m.sets), 2*len(c.junctions()))
        self.assertLess(error(F, Fr), 4.5e-2)
        self.assertLess(error(far(self.sphere(2.5, 2.5, curved=True))[1], Fr), 1.2e-3)

    def test_dome_on_disc(self):
        """Air dome (D, 0|1) on a PEC disc (J per side): one J, no M per rim edge; far field of the bare disc
        sheet to 3e-2 (n 8; 1.5e-2 at n 14)."""
        F = []
        for keep, faces, regions in ((('up', 'disc'), dict(up=dict(plus='o', minus='u', snap=self.snap),
                                                           disc=dict(type='PEC', plus='u', minus='o')), 2),
                                     (('disc',), dict(disc=dict(type='PEC', plus='o', minus='o')), 1)):
            d = folder(self)
            halves(d, keep)
            c, _ = me.mesh(dict(stl='s.stl', k0=2.0, n=8, faces=faces,
                                regions=[dict(name='o', eps=1), dict(name='u', eps=1)][:regions]), d)
            m, f = far(c)
            F.append(f)
            if regions == 2:
                self.assertEqual(m.N - sum(st.N for st in m.sets), len(c.junctions()))
        self.assertLess(error(*F), 3e-2)


class Cli(unittest.TestCase):
    def test_cli(self):
        """Spec file and --out: case files written and read back; no arguments: demo."""
        d = folder(self)
        with open(os.path.join(d, 's.json'), 'w') as f:
            json.dump(dict(me.demo(d), curved=False), f)
        c, rows = me.main([os.path.join(d, 's.json'), '--out', os.path.join(d, 'case')])
        r = ca.read(os.path.join(d, 'case'))
        self.assertTrue(np.array_equal(r.P, c.P) and np.array_equal(r.T, c.T) and r.mid is None)
        c, rows = me.main([])
        self.assertIsNotNone(c.mid)
        self.assertEqual(fatal(rows), {})


if __name__ == '__main__':
    unittest.main()
