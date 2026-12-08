"""Tests of the curved prototype: cd curved && python3 -m unittest -q.  Each test checks a formula against
brute force, a symmetry, or the Mie series."""
import unittest

import numpy as np

import near
import poly
import quad
import solver
import touch
from basis import RT, Space
from geometry import CORNERS, NODES6, Mesh, from_local, monomials, sphere_mesh
from static import StaticMoments

K = 4.5


def duffy_rule(mesh, s, x, n):
    """Independent rule on triangle s for a kernel singular near x: split at the nearest point, sinh maps
    in angle and radius (cancellation only)."""
    u = near.frame(mesh, np.array([s]), x[None], 20).u0          # converged Newton iteration
    P = np.array(u[0])
    e = max(P.sum() - 1, 0)/2
    P = np.clip(P - e, 0, 1)
    P = P/max(P.sum(), 1)                                      # nearest point of the triangle
    d = np.linalg.norm(mesh.y(np.array([s]), P[None])[0, 0] - x)
    J1, J2 = mesh.tangents(np.array([s]), P[None])
    g, w = quad.gauss01(n)
    rr, aa = [a.ravel() for a in np.meshgrid(g, g, indexing='ij')]
    ww = np.outer(w, w).ravel()
    pts, wts = [], []
    for l in range(3):
        a, c = CORNERS[l], CORNERS[(l + 1) % 3]
        pa, ca = a - P, c - a
        det = abs(pa[0]*ca[1] - pa[1]*ca[0])
        if det < 1e-14:
            continue
        hs, s0 = det/(ca @ ca), -(pa @ ca)/(ca @ ca)
        t0, t1 = np.arcsinh(-s0/hs), np.arcsinh((1 - s0)/hs)
        tau = t0 + aa*(t1 - t0)
        dirn = pa + (s0 + hs*np.sinh(tau))[:, None]*ca
        eps = d/np.linalg.norm(dirn[:, :1]*J1 + dirn[:, 1:]*J2, axis=1)
        A = np.arcsinh(1/eps)
        r = eps*np.sinh(rr*A)
        pts.append(P + r[:, None]*dirn)
        wts.append(ww*r*eps*A*np.cosh(rr*A)*hs*np.cosh(tau)*(t1 - t0)*det)
    return np.concatenate(pts), np.concatenate(wts)


def point_above(mesh, s, u, height):
    """Point at `height` along the normal of triangle s at u."""
    J1, J2 = mesh.tangents(np.array([s]), np.array([u]))
    n = np.cross(J1[0], J2[0])
    return mesh.y(np.array([s]), np.array([u]))[0, 0] + height*n/np.linalg.norm(n)


class TestQuad(unittest.TestCase):
    def test_tri_rule_is_exact_for_polynomials(self):
        u, w = quad.tri_rule(4)
        self.assertAlmostEqual(w @ (u[:, 0]**3*u[:, 1]**2), 1/420, places=15)     # 3! 2! / 7!

    def test_touching_rules_cover_the_pair_once(self):
        u, w = quad.tri_rule(6)
        f = lambda x, y: 1 + x[:, 0]**2*x[:, 1]*y[:, 1]**3 - 2*x[:, 0]*y[:, 0]**2*y[:, 1]**2
        X, Y = np.repeat(u, len(u), 0), np.tile(u, (len(u), 1))
        exact = f(X, Y) @ np.outer(w, w).ravel()
        for rule in (quad.rule_self, quad.rule_edge, quad.rule_vertex):
            x, y, ww = rule(5)
            for p in (x, y):
                self.assertTrue(p.min() > -1e-14 and p.sum(1).max() < 1 + 1e-14)
            self.assertAlmostEqual(f(x, y) @ ww, exact, places=14)

    def test_touching_rules_against_closed_form_inner_potential(self):
        """int int 1/R over two flat triangles: rule (frames of the docstrings) against an outer rule of the
        closed-form potential M^-1_00."""
        a = np.array([[0, 0, 0], [1, 0, 0], [0.3, 0.8, 0.0]])
        cases = ((quad.rule_self, a, 3e-6), (quad.rule_edge, np.array([a[0], a[1], [0.4, -0.5, 0.6]]), 3e-6),
                 (quad.rule_vertex, np.array([a[0], [-0.7, 0.2, 0.5], [-0.2, -0.9, 0.3]]), 3e-6))
        uo, wo = quad.tri_rule(40)
        for rule, b, tol in cases:
            x, y, w = rule(8)
            X = a[0] + x[:, :1]*(a[1] - a[0]) + x[:, 1:]*(a[2] - a[0])
            Y = b[0] + y[:, :1]*(b[1] - b[0]) + y[:, 1:]*(b[2] - b[0])
            area2 = lambda t: np.linalg.norm(np.cross(t[1] - t[0], t[2] - t[0]))
            got = area2(a)*area2(b)*(w/np.linalg.norm(X - Y, axis=1)).sum()
            # closed form: plane frame of b, origin at the projection of each outer point
            e1 = (b[1] - b[0])/np.linalg.norm(b[1] - b[0])
            n = np.cross(b[1] - b[0], b[2] - b[0])
            n /= np.linalg.norm(n)
            e2 = np.cross(n, e1)
            Xo = a[0] + uo[:, :1]*(a[1] - a[0]) + uo[:, 1:]*(a[2] - a[0])
            P = np.stack([(b[None] - Xo[:, None]) @ e1, (b[None] - Xo[:, None]) @ e2], 2)
            exact = area2(a)*(wo @ StaticMoments(P, np.abs((Xo - b[0]) @ n)).M(-1, 0, 0))
            self.assertAlmostEqual(got/exact, 1, delta=tol, msg=rule.__name__)


class TestPoly(unittest.TestCase):
    def test_operations_against_direct_evaluation(self):
        rng = np.random.default_rng(0)
        p, q = rng.normal(size=(3, 3, 2)), rng.normal(size=(2, 4, 2))
        r = rng.normal(size=(2, 5, 2))
        ev = poly.evaluate
        np.testing.assert_allclose(ev(poly.mul(p, q), r), ev(p, r)*ev(q, r), rtol=1e-12)
        np.testing.assert_allclose(ev(poly.add(p, q), r), ev(p, r) + ev(q, r), rtol=1e-12)
        np.testing.assert_allclose(ev(poly.powers(p, 3)[3], r), ev(p, r)**3, rtol=1e-12)
        l1, l2 = poly.linear(rng.normal(size=2), rng.normal(size=2), rng.normal(size=2)), q
        inner = np.stack([ev(l1, r), ev(l2, r)], -1)
        np.testing.assert_allclose(ev(poly.compose(p, poly.powers(l1, 2), poly.powers(l2, 2)), r), ev(p, inner),
                                   rtol=1e-11)


class TestGeometry(unittest.TestCase):
    def setUp(self):
        self.mesh = sphere_mesh(1)

    def test_six_nodes_are_on_the_sphere_and_the_rest_is_close(self):
        m = self.mesh
        t = np.arange(m.nt)
        np.testing.assert_allclose(np.linalg.norm(m.y(t, NODES6), axis=2), 1, atol=1e-13)
        r = np.linalg.norm(m.y(t, quad.tri_rule(5)[0]), axis=2)
        self.assertLess(np.abs(r - 1).max(), 3e-3)             # flat triangles: 4e-2
        self.assertGreater(np.abs(np.linalg.norm(sphere_mesh(1, False).y(t, NODES6), axis=2) - 1).max(), 3e-2)

    def test_tangents_and_hessian_are_the_derivatives_of_y(self):
        m, t, u, h = self.mesh, np.array([3]), np.array([[0.2, 0.3]]), 1e-4
        J1, J2 = m.tangents(t, u)
        d = lambda du: (m.y(t, u + du)[0, 0] - m.y(t, u - du)[0, 0])/(2*h)
        np.testing.assert_allclose(J1[0], d(np.array([h, 0])), atol=1e-9)
        np.testing.assert_allclose(J2[0], d(np.array([0, h])), atol=1e-9)
        J1b, _ = m.tangents(t, u + np.array([0, h]))
        np.testing.assert_allclose(m.hessian(t)[0, 1], (J1b - J1)[0]/h, atol=1e-9)
        self.assertEqual(np.abs(sphere_mesh(1, False).hessian(t)).max(), 0)

    def test_shared_frames_give_the_same_points_on_the_shared_edge(self):
        m = self.mesh
        edge = [(t, s) for t in range(m.nt) for s in range(m.nt) if t != s and m.shared(t, s)[0] == 2][:8]
        line = np.stack([np.linspace(0, 1, 5), np.zeros(5)], 1)
        for t, s in edge:
            _, ot, os = m.shared(t, s)
            np.testing.assert_allclose(m.y(np.array([t]), from_local(ot, line)),
                                       m.y(np.array([s]), from_local(os, line)), atol=1e-14)
        self.assertEqual(m.shared(5, 5), (3, (0, 1, 2), (0, 1, 2)))

    def test_flat_projection_inverts_the_flat_map(self):
        m = sphere_mesh(1, False)
        u = np.array([[0.3, 0.1], [0.5, 0.4]])
        t = np.array([2, 7])
        x = m.y(t, u[:, None])[:, 0]
        np.testing.assert_allclose(m.flat_projection(t, x), u, atol=1e-13)


class TestBasis(unittest.TestCase):
    def test_edge_functions_have_unit_flux_at_their_point_only(self):
        rt = RT(3)
        g = (np.polynomial.legendre.leggauss(3)[0] + 1)/2
        x = np.array([[0, 1 - t] for t in g])                   # edge 1: from (0, 1) to (0, 0), outward normal -x
        val, _ = rt.eval(x)
        flux = -val[:, :, 0]
        np.testing.assert_allclose(flux[3:6], np.eye(3), atol=1e-12)
        np.testing.assert_allclose(np.delete(flux, [3, 4, 5], 0), 0, atol=1e-12)

    def test_piola_coefficients_reproduce_J_f_and_the_charge_is_zero(self):
        for p in (1, 2, 3):
            sp = Space(sphere_mesh(0), p)
            u, w = quad.tri_rule(5)
            val, div = RT(p).eval(u)
            W = sp.weights(u, np.ones(len(u)))
            J1, J2 = sp.mesh.tangents(np.full(len(u), 4), u)
            direct = np.einsum('nc,an->nac', J1, val[:, :, 0]) + np.einsum('nc,an->nac', J2, val[:, :, 1])
            np.testing.assert_allclose(W[4, :, :, :3], direct, atol=1e-11)
            np.testing.assert_allclose(W[4, :, :, 3], div.T, atol=1e-11)
            # a global unknown has zero total charge: its two edge fluxes cancel
            charge = sp.P.T @ sp.weights(u, w)[..., 3].sum(1).ravel()
            np.testing.assert_allclose(charge, 0, atol=1e-12)
            self.assertEqual(sp.N, p*30 + p*(p - 1)*20)


class TestStatic(unittest.TestCase):
    def test_moments_against_quadrature(self):
        u, w = quad.tri_rule(40)
        tri = np.array([[0.0, 0], [1.0, 0.1], [0.2, 0.9]])
        # origins: inside, beyond an edge, beyond a vertex (all three forms of the logarithm)
        for origin in ([0.4, 0.3], [0.9, 0.9], [-0.5, -0.4], [1.6, 0.2]):
            P = tri - np.array(origin)
            ht = 0.4
            sm = StaticMoments(P[None], np.array([ht]))
            s = P[0] + u[:, :1]*(P[1] - P[0]) + u[:, 1:]*(P[2] - P[0])
            area2 = abs(np.linalg.det(np.stack([P[1] - P[0], P[2] - P[0]])))
            R = np.sqrt(ht**2 + (s**2).sum(1))
            for d in (-7, -5, -3, -1, 1, 3):
                for a, b in ((0, 0), (1, 0), (0, 1), (2, 1), (0, 3), (4, 2)):
                    exact = area2*(w @ (s[:, 0]**a*s[:, 1]**b*R**d))
                    self.assertAlmostEqual(sm.M(d, a, b)[0], exact, delta=1e-10*max(1, abs(exact)), msg=(origin, d, a, b))


class TestNear(unittest.TestCase):
    def setUp(self):
        self.mesh = sphere_mesh(1)

    def test_distance_expansion_is_exact_about_any_point(self):
        m, s = self.mesh, np.array([0, 9])
        x = np.array([point_above(m, 0, [0.3, 0.2], 0.05), point_above(m, 9, [0.6, 0.5], 0.3)])
        rho = np.random.default_rng(1).uniform(-0.4, 0.6, (2, 6, 2))
        for steps in (0, 1, 4):
            f = near.frame(m, s, x, steps)
            q = rho - f.rho0[:, None]
            R2 = (f.w2[:, None] + f.G[:, :1]*q[..., 0]**2 + 2*f.G[:, 1:2]*q[..., 0]*q[..., 1] + f.G[:, 2:]*q[..., 1]**2
                  + poly.evaluate(f.c3, rho) + poly.evaluate(f.c4, rho))
            direct = ((m.y(s, f.u0[:, None] + rho) - x[:, None])**2).sum(2)
            np.testing.assert_allclose(R2, direct, rtol=1e-12)
        self.assertLess(np.abs(f.rho0).max(), 1e-12)            # converged: u0 is the nearest point
        np.testing.assert_allclose(np.sqrt(f.w2), [0.05, 0.3], rtol=1e-10)

    def test_taylor_terms_of_level_1(self):
        c3, c4 = np.zeros((4, 4, 1)), np.zeros((5, 5, 1))
        c3[3, 0], c4[2, 2] = 2.0, 3.0
        N = near.taylor_terms(c3, c4, K, 1)
        self.assertEqual(sorted(N), [-5, -3, -1, 1])
        self.assertAlmostEqual(N[-3][3, 0, 0], -1.0)            # -c3/2
        self.assertAlmostEqual(N[-3][2, 2, 0], -1.5)            # -c4/2
        self.assertAlmostEqual(N[-5][6, 0, 0], 1.5)             # 3 c3^2 / 8
        self.assertAlmostEqual(N[1][0, 0, 0], -K**2/2)

    def check_potential(self, mesh, s, u, height, Q, n, tol):
        x = point_above(mesh, s, u, height)
        p, w = duffy_rule(mesh, s, x, 40)
        R = np.linalg.norm(mesh.y(np.array([s]), p)[0] - x, axis=1)
        exact = (np.exp(1j*K*R)/(4*np.pi*R)*w) @ monomials(p, 3)
        got = near.potential_moments(mesh, np.array([s]), x[None], K, 3, Q, quad.tri_rule(n))[0]
        err = np.abs(got - exact).max()/np.abs(exact).max()
        self.assertLess(err, tol, (u, height, Q, n))
        return err

    def test_potential_against_cancellation_rule(self):
        edge = np.linalg.norm(self.mesh.V[0, 1] - self.mesh.V[0, 0])
        for u in ([0.3, 0.25], [0.05, 0.9], [-0.12, 0.45]):     # inside, near a vertex, outside
            for h in (0.02, 0.1, 0.3):
                e1 = self.check_potential(self.mesh, 0, u, h*edge, 1, 8, 2e-6)
            self.check_potential(self.mesh, 0, u, 0.02*edge, 3, 12, 5e-9)
            self.assertGreater(e1, 1e-12)

    def test_flat_triangle_has_no_curvature_terms(self):
        flat = sphere_mesh(1, False)
        f = near.frame(flat, np.array([0]), point_above(flat, 0, [0.3, 0.2], 0.01)[None])
        self.assertLess(max(np.abs(f.c3).max(), np.abs(f.c4).max()), 1e-13)
        self.check_potential(flat, 0, [0.3, 0.2], 0.01, 5, 8, 1e-10)

    def test_blocks_are_reciprocal(self):
        sp = Space(self.mesh, 2)
        _, pairs, touching = solver.classify(self.mesh)
        t, s = pairs[~touching][5]
        B = near.near_blocks(sp, K, np.array([[t, s], [s, t]]))
        self.assertLess(np.abs(B[0] - B[1].T).max()/np.abs(B[0]).max(), 1e-7)


class TestTouch(unittest.TestCase):
    def test_blocks_are_reciprocal_and_converge(self):
        mesh = sphere_mesh(1)
        sp = Space(mesh, 2)
        pick = {}
        for t in range(mesh.nt):
            for s in range(mesh.nt):
                pick.setdefault(mesh.shared(t, s)[0], (t, s))
        pairs = np.array([pick[3], pick[2], pick[2][::-1], pick[1], pick[1][::-1]])
        B = touch.touch_blocks(sp, K, pairs, (7, 7, 9))
        scale = np.abs(B).max((1, 2))
        self.assertLess(np.abs(B[0] - B[0].T).max()/scale[0], 1e-8)
        self.assertLess(np.abs(B[1] - B[2].T).max()/scale[1], 1e-6)
        self.assertLess(np.abs(B[3] - B[4].T).max()/scale[3], 1e-6)
        coarse = touch.touch_blocks(sp, K, pairs, (5, 5, 6))
        err = np.abs(coarse - B).max((1, 2))/scale
        self.assertLess(err.max(), 1e-3)
        self.assertGreater(err.max(), 1e-7)


class TestSolver(unittest.TestCase):
    def test_classes_of_the_icosphere(self):
        far, pairs, touching = solver.classify(sphere_mesh(1))
        self.assertEqual((touching.sum(), (~touching).sum()), (980, 840))
        self.assertEqual(far.sum() + len(pairs), 80*80)
        self.assertTrue((far == far.T).all())

    def test_sphere_against_mie(self):
        import run
        orders = dict(n_touch=(5, 5, 6), n_outer=6, n_rem=6)
        curved = run.sphere_error(1, 1, True, **orders)
        flat = run.sphere_error(1, 1, False, **orders)
        self.assertAlmostEqual(curved['rms_db'], 0.659, delta=0.003)
        self.assertAlmostEqual(flat['rms_db'], 1.318, delta=0.003)   # PEAKMOM flat benchmark: 1.3182
        self.assertLess(curved['far_l2'], 0.08)


if __name__ == '__main__':
    unittest.main()
