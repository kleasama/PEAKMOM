"""Tests of the curved prototype: cd curved && python3 -m unittest -q.  Each test checks a formula against
brute force, a symmetry, or the Mie series."""
import os
import sys
import unittest

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, os.pardir, 'mom_core'), os.path.join(HERE, os.pardir, os.pardir, 'kernel')]
import accuracy
import callbacks
import near
import orders
import outer
import peakmom as pm
import pifa  # first: it adds benchmark/pifa to the path
import layout
import poly
import quad
import rotated
import solver
import touch
import figure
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
        c1, c2 = rng.normal(size=(3, 2)), rng.normal(size=(3, 2))
        l1 = poly.linear(*c1)
        inner = np.stack([ev(l1, r), ev(poly.linear(*c2), r)], -1)
        np.testing.assert_allclose(ev(l1, r), inner[..., 0], rtol=1e-12)
        tri = p*(np.add.outer(np.arange(3), np.arange(3)) < 3)[:, :, None]   # a + b < 3
        got = poly.compose(tri, c1, c2)
        np.testing.assert_allclose(ev(got, r), ev(tri, inner), rtol=1e-11)
        self.assertEqual(poly.compose(tri.astype(complex), c1, c2).dtype, complex)


class TestGeometry(unittest.TestCase):
    def setUp(self):
        self.mesh = sphere_mesh(1)

    def test_six_nodes_are_on_the_sphere_and_the_rest_is_close(self):
        m = self.mesh
        t = np.arange(m.nt)
        np.testing.assert_allclose(np.linalg.norm(m.y(t, NODES6), axis=2), 1, rtol=0, atol=1e-13)
        r = np.linalg.norm(m.y(t, quad.tri_rule(5)[0]), axis=2)
        self.assertLess(np.abs(r - 1).max(), 3e-3)             # flat triangles: 4e-2
        self.assertGreater(np.abs(np.linalg.norm(sphere_mesh(1, False).y(t, NODES6), axis=2) - 1).max(), 3e-2)

    def test_tangents_and_hessian_are_the_derivatives_of_y(self):
        m, t, u, h = self.mesh, np.array([3]), np.array([[0.2, 0.3]]), 1e-4
        J1, J2 = m.tangents(t, u)
        d = lambda du: (m.y(t, u + du)[0, 0] - m.y(t, u - du)[0, 0])/(2*h)
        np.testing.assert_allclose(J1[0], d(np.array([h, 0])), rtol=0, atol=1e-9)
        np.testing.assert_allclose(J2[0], d(np.array([0, h])), rtol=0, atol=1e-9)
        J1b, _ = m.tangents(t, u + np.array([0, h]))
        np.testing.assert_allclose(m.hessian(t)[0, 1], (J1b - J1)[0]/h, rtol=0, atol=1e-9)
        self.assertLess(np.abs(sphere_mesh(1, False).hessian(t)).max(), 1e-14)

    def test_shared_frames_give_the_same_points_on_the_shared_edge(self):
        m = self.mesh
        edge = [(t, s) for t in range(m.nt) for s in range(m.nt) if t != s and m.shared(t, s)[0] == 2][:8]
        line = np.stack([np.linspace(0, 1, 5), np.zeros(5)], 1)
        for t, s in edge:
            _, ot, os = m.shared(t, s)
            np.testing.assert_allclose(m.y(np.array([t]), from_local(ot, line)),
                                       m.y(np.array([s]), from_local(os, line)), rtol=0, atol=1e-14)
        self.assertEqual(m.shared(5, 5), (3, (0, 1, 2), (0, 1, 2)))

    def test_flat_projection_inverts_the_flat_map(self):
        m = sphere_mesh(1, False)
        u = np.array([[0.3, 0.1], [0.5, 0.4]])
        t = np.array([2, 7])
        x = m.y(t, u[:, None])[:, 0]
        np.testing.assert_allclose(m.flat_projection(t, x), u, rtol=0, atol=1e-13)


class TestBasis(unittest.TestCase):
    def test_edge_functions_have_unit_flux_at_their_point_only(self):
        rt = RT(3)
        g = (np.polynomial.legendre.leggauss(3)[0] + 1)/2
        x = np.array([[0, 1 - t] for t in g])                   # edge 1: from (0, 1) to (0, 0), outward normal -x
        val, _ = rt.eval(x)
        flux = -val[:, :, 0]
        np.testing.assert_allclose(flux[3:6], np.eye(3), rtol=0, atol=1e-12)
        np.testing.assert_allclose(np.delete(flux, [3, 4, 5], 0), 0, rtol=0, atol=1e-12)

    def test_piola_coefficients_reproduce_J_f_and_the_charge_is_zero(self):
        for p in (1, 2, 3):
            sp = Space(sphere_mesh(0), p)
            u, w = quad.tri_rule(5)
            val, div = RT(p).eval(u)
            W = sp.weights(u, np.ones(len(u)))
            J1, J2 = sp.mesh.tangents(np.full(len(u), 4), u)
            direct = np.einsum('nc,an->nac', J1, val[:, :, 0]) + np.einsum('nc,an->nac', J2, val[:, :, 1])
            np.testing.assert_allclose(W[4, :, :, :3], direct, rtol=0, atol=1e-11)
            np.testing.assert_allclose(W[4, :, :, 3], div.T, rtol=0, atol=1e-11)
            # a global unknown has zero total charge: its two edge fluxes cancel
            charge = sp.gather(sp.weights(u, w)[..., 3].sum(1).ravel())
            np.testing.assert_allclose(charge, 0, rtol=0, atol=1e-12)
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
                    if a + b + d < -3 and a % 2 == 0 and b % 2 == 0:
                        self.assertRaises(ValueError, sm.M, d, a, b)        # would need M^d_00, d < -3
                        continue
                    exact = area2*(w @ (s[:, 0]**a*s[:, 1]**b*R**d))
                    self.assertAlmostEqual(sm.M(d, a, b)[0], exact, delta=1e-10*max(1, abs(exact)),
                                           msg=(origin, d, a, b))

    def test_point_in_the_plane_and_on_the_line_of_an_edge(self):
        g, wg = quad.gauss01(30)
        tri = np.array([[0.0, 0], [1.0, 0], [0.2, 0.9]])
        u, wu = quad.tri_rule(30)
        cells = [(np.array([i, j])/8, 1) for i in range(8) for j in range(8 - i)]
        cells += [(np.array([i + 1, j + 1])/8, -1) for i in range(7) for j in range(7 - i)]
        uu = np.concatenate([c + sg*u/8 for c, sg in cells])                    # 64 cells: fine reference rule
        ww = np.tile(wu/64, len(cells))
        for origin, ht in (([1.4, 0.0], 0.0), ([-0.3, 0.0], 0.0), ([1.4, 1e-9], 1e-7), ([0.9, 0.9], 0.0),
                           ([1.4, 0.0], 0.05)):
            P = tri - np.array(origin)
            sm = StaticMoments(P[None], np.array([ht]))
            s = P[0] + uu[:, :1]*(P[1] - P[0]) + uu[:, 1:]*(P[2] - P[0])
            R = np.sqrt(ht**2 + (s**2).sum(1))
            for d in (-9, -5, -3, -1, 1):
                for a, b in ((0, 0), (1, 0), (2, 1), (4, 2), (6, 2)):
                    if a + b + d < -3 and a % 2 == 0 and b % 2 == 0:
                        continue
                    exact = 0.9*(ww @ (s[:, 0]**a*s[:, 1]**b*R**d))
                    self.assertAlmostEqual(sm.M(d, a, b)[0], exact, delta=1e-9*max(1, abs(exact)),
                                           msg=(origin, ht, d, a, b))
        # edge integral: series and recurrence against a composite rule, r / (near end) from 0 to 1.5
        for ratio in (0.0, 1e-6, 0.1, 0.45, 0.55, 1.5):
            P = np.array([[[0.5, -0.6*ratio*0.5], [1.7, -0.6*ratio*0.5], [1.0, -1.0]]])
            sm = StaticMoments(P, np.array([0.8*ratio*0.5]))
            e = sm.edges[0]
            self.assertEqual((e['sm'][0], e['sp'][0]), (0.5, 1.7))
            cut = np.linspace(0.5, 1.7, 41)
            x = (cut[:-1, None] + np.diff(cut)[:, None]*g).ravel()
            for d in (-3, -7, -13):
                exact = (np.tile(wg, 40)*0.03) @ (e['r2'][0] + x*x)**(d/2)
                self.assertAlmostEqual(sm.J(0, d, 0)[0]/exact, 1.0, delta=2e-11, msg=(ratio, d))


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
        # centred frame: no shift; the linear term left out is zero at the nearest point
        for steps, bound in ((0, 1.0), (3, 1e-9)):
            f = near.frame(m, s, x, steps, centred=True)
            self.assertEqual(np.abs(f.rho0).max(), 0.0)
            np.testing.assert_allclose(f.w2, ((m.y(s, f.u0[:, None])[:, 0] - x)**2).sum(1), rtol=1e-14)
            R2 = (f.w2[:, None] + f.G[:, :1]*rho[..., 0]**2 + 2*f.G[:, 1:2]*rho[..., 0]*rho[..., 1]
                  + f.G[:, 2:]*rho[..., 1]**2 + poly.evaluate(f.c3, rho) + poly.evaluate(f.c4, rho))
            left = np.abs(R2 - ((m.y(s, f.u0[:, None] + rho) - x[:, None])**2).sum(2)).max()
            self.assertLess(left, bound)

    def test_taylor_terms_of_level_1(self):
        c3, c4 = np.zeros((4, 4, 1)), np.zeros((5, 5, 1))
        c3[3, 0], c4[2, 2] = 2.0, 3.0
        N = near.taylor_terms(c3, c4, K, 1)
        self.assertEqual(sorted(N), [-5, -3, -1, 1])
        self.assertAlmostEqual(N[-3][3, 0, 0], -1.0)            # -c3/2
        self.assertAlmostEqual(N[-3][2, 2, 0], -1.5)            # -c4/2
        self.assertAlmostEqual(N[-5][6, 0, 0], 1.5)             # 3 c3^2 / 8
        self.assertAlmostEqual(N[1][0, 0, 0], -K**2/2)

    def check_potential(self, mesh, s, u, height, Q, n, tol, kernel='g', k=K):
        x = point_above(mesh, s, u, height)
        p, w = duffy_rule(mesh, s, x, 40)
        R = np.linalg.norm(mesh.y(np.array([s]), p)[0] - x, axis=1)
        exact = (near.kernel_value(k, R, kernel)/(4*np.pi)*w) @ monomials(p, 3)
        got = near.potential_moments(mesh, np.array([s]), x[None], k, 3, Q, quad.tri_rule(n), kernel=kernel)[0]
        err = np.abs(got - exact).max()/np.abs(exact).max()
        self.assertLess(err, tol, (u, height, Q, n, kernel))
        return err

    def test_potential_against_cancellation_rule(self):
        edge = np.linalg.norm(self.mesh.V[0, 1] - self.mesh.V[0, 0])
        for u in ([0.3, 0.25], [0.05, 0.9], [-0.12, 0.45]):     # inside, near a vertex, outside
            for h in (0.02, 0.1, 0.3):
                e1 = self.check_potential(self.mesh, 0, u, h*edge, 1, 8, 2e-6)
                self.check_potential(self.mesh, 0, u, h*edge, 2, 8, 2e-5, 'dg')
            self.check_potential(self.mesh, 0, u, 0.02*edge, 3, 12, 5e-9)
            self.check_potential(self.mesh, 0, u, 0.02*edge, 4, 12, 2e-7, 'dg')
            self.assertGreater(e1, 1e-12)
        self.check_potential(self.mesh, 0, [0.3, 0.25], 0.05*edge, 2, 8, 1e-6, 'g', 4.5 + 0.8j)   # lossy medium

    def test_potential_of_a_point_on_the_extended_surface(self):
        # height 0 off the triangle: w = 0 in the plane of the image triangle; [1.3, 0]: on the line of an edge
        for u in ([-0.3, 0.4], [1.3, 0.0], [0.7, 0.6], [-0.2, -0.2]):
            for h in (0.0, 1e-9, 1e-4):
                self.check_potential(self.mesh, 0, u, h, 2, 12, 5e-9)
                self.check_potential(self.mesh, 0, u, h, 1, 12, 5e-9, 'dg')

    def test_gradient_kernel_series(self):
        c3, c4 = np.zeros((4, 4, 1)), np.zeros((5, 5, 1))
        c3[3, 0] = 2.0
        N = near.taylor_terms(c3, c4, K, 0, 'dg')
        self.assertAlmostEqual(N[-3][0, 0, 0], -1.0)
        self.assertAlmostEqual(N[-5][3, 0, 0], 3.0)             # -binom(-3/2, 1) c3
        R = np.array([1e-3])                                    # odd part of the kernel: series against the value
        odd = (near.kernel_value(K, R, 'dg') - near.kernel_value(K, -R, 'dg'))/2
        self.assertAlmostEqual((sum(a*R**n for n, a in near.series(K, 'dg').items())/odd)[0], 1, 12)

    def test_flat_triangle_has_no_curvature_terms(self):
        flat = sphere_mesh(1, False)
        f = near.frame(flat, np.array([0]), point_above(flat, 0, [0.3, 0.2], 0.01)[None])
        self.assertLess(max(np.abs(f.c3).max(), np.abs(f.c4).max()), 1e-13)
        self.check_potential(flat, 0, [0.3, 0.2], 0.01, 5, 8, 1e-10)

    def test_gradient_and_curl_against_finite_differences(self):
        sp = Space(self.mesh, 2)
        x = point_above(self.mesh, 3, [0.4, 0.3], 0.06)
        s, h = np.array([3]), 1e-4
        orders = dict(Q=(3, 4), n_rem=(12, 12))
        A, Phi, dPhi, C = near.potentials(sp, s, x[None], K, **orders)
        dA = np.zeros((sp.nbf, 3, 3), complex)                  # dA[a, c, i] = d A_c / d x_i
        for i in range(3):
            e = h*np.eye(3)[i]
            Ap, Pp = near.potentials(sp, s, (x + e)[None], K, grad=False, **orders)
            Am, Pm = near.potentials(sp, s, (x - e)[None], K, grad=False, **orders)
            dA[:, :, i] = (Ap - Am)[0]/(2*h)
            np.testing.assert_allclose(dPhi[0, :, i], (Pp - Pm)[0]/(2*h), rtol=0, atol=2e-6*np.abs(dPhi).max())
        curl = np.stack([dA[:, 2, 1] - dA[:, 1, 2], dA[:, 0, 2] - dA[:, 2, 0], dA[:, 1, 0] - dA[:, 0, 1]], 1)
        np.testing.assert_allclose(C[0], curl, rtol=0, atol=2e-6*np.abs(C).max())

    def test_blocks_against_fine_product_rule(self):
        sp = Space(self.mesh, 2)
        mesh, ops = self.mesh, ('L', 'nL', 'K', 'nK')
        t, s = 0, int(np.argsort(np.linalg.norm(mesh.V.mean(1) - mesh.V[0].mean(0), axis=1))[14])   # no shared vertex
        self.assertEqual(mesh.shared(t, s)[0], 0)
        B = near.near_blocks(sp, K, np.array([[t, s], [s, t]]), ops)
        xo, wo = quad.tri_rule(8)
        xi, wi = quad.tri_rule(40)
        W, Wn, Ws = sp.weights(xo, wo)[t], sp.weights(xo, wo, True)[t], sp.weights(xi, wi)[s]
        D = mesh.y(np.array([s]), xi) - mesh.y(np.array([t]), xo)[0][:, None]
        R = np.linalg.norm(D, axis=2)
        g, kappa = near.kernel_value(K, R, 'g')/(4*np.pi), near.kernel_value(K, R, 'dg')/(4*np.pi)
        A, Phi = np.einsum('xy,ydc->xdc', g, Ws[..., :3]), g @ Ws[..., 3]
        dPhi = -np.einsum('xy,xyc,yd->xdc', kappa, D, Ws[..., 3])
        C = -np.einsum('xy,xydc->xdc', kappa, np.cross(D[:, :, None], Ws[None, ..., :3]))
        ref = dict(L=np.einsum('xac,xdc->ad', W[..., :3], A) - np.einsum('xa,xd->ad', W[..., 3], Phi)/K**2,
                   nL=np.einsum('xac,xdc->ad', Wn, A + dPhi/K**2),
                   K=np.einsum('xac,xdc->ad', W[..., :3], C), nK=np.einsum('xac,xdc->ad', Wn, C))
        for op in ops:
            self.assertLess(np.abs(B[op][0] - ref[op]).max()/np.abs(ref[op]).max(), 1e-9, op)
        for op in ('L', 'K'):                                   # reciprocity
            self.assertLess(np.abs(B[op][0] - B[op][1].T).max()/np.abs(B[op][0]).max(), 1e-9, op)


def polar_rule(P, n):
    """Rule on the reference triangle for a 1/R kernel with its singular point at P (inside or on the edge)."""
    g, w = quad.gauss01(n)
    r, tau = [a.ravel() for a in np.meshgrid(g, g, indexing='ij')]
    ww = np.outer(w, w).ravel()
    pts, wts = [], []
    for l in range(3):
        a, c = CORNERS[l], CORNERS[(l + 1) % 3]
        det = abs((a - P)[0]*(c - a)[1] - (a - P)[1]*(c - a)[0])
        pts.append(P + r[:, None]*((a - P) + tau[:, None]*(c - a)))
        wts.append(ww*r*det)
    return np.concatenate(pts), np.concatenate(wts)


class TestTouch(unittest.TestCase):
    def test_blocks_are_reciprocal_and_converge(self):
        mesh = sphere_mesh(1)
        sp = Space(mesh, 2)
        pick = {}
        for t in range(mesh.nt):
            for s in range(mesh.nt):
                pick.setdefault(mesh.shared(t, s)[0], (t, s))
        pairs = np.array([pick[3], pick[2], pick[2][::-1], pick[1], pick[1][::-1]])
        ops = ('L', 'nL', 'K', 'nK')
        fine = touch.touch_blocks(sp, K, pairs, ops, (7, 7, 9))
        coarse = touch.touch_blocks(sp, K, pairs, ops, (5, 5, 6))
        for op in ops:
            B = fine[op]
            scale = np.abs(B).max((1, 2))
            if op in ('L', 'K'):
                self.assertLess(np.abs(B[0] - B[0].T).max()/scale[0], 1e-12, op)
                self.assertLess(np.abs(B[1] - B[2].T).max()/scale[1], 1e-5, op)
                self.assertLess(np.abs(B[3] - B[4].T).max()/scale[3], 1e-12, op)
            err = np.abs(coarse[op] - B).max((1, 2))/scale.max()
            self.assertLess(err.max(), 2e-3, op)               # measured 2.5e-4
            self.assertGreater(err.max(), 1e-8, op)

    def test_blocks_against_the_kernel(self):
        """Curved self, edge, vertex and far pair of a paraboloid: L, nL (times -ik), K, nK for edge functions times
        the length of the chord, against tested_pair_curved at order 16."""
        P = np.array([[0, 0, 0], [1, 0, 0.1], [0.3, 0.9, 0.05], [1.2, 0.9, -0.2], [-0.7, 0.6, 0.2], [-0.5, -0.6, 0.1],
                      [2.6, 1.1, -0.9], [3.4, 1.9, -1], [2.9, 1.2, -0.1]])
        T = np.array([[0, 1, 2], [1, 3, 2], [0, 4, 5], [6, 7, 8]])
        bend = lambda y: y + (y**2 @ [0.25, 0.175, 0])[..., None]*np.array([0, 0, 1])
        P, k = bend(P), 1.5 + 0.3j
        mesh = Mesh(P, T, surface=bend)
        sp, ell = Space(mesh, 1), np.linalg.norm(P[T[:, [1, 2, 0]]] - P[T[:, [2, 0, 1]]], axis=2)
        for s, cls in enumerate(('self', 'edge', 'vertex', 'far')):
            b = solver.pair_blocks(sp, k, np.array([[0, s]]), cls, ('L', 'nL', 'K', 'nK'), dict(touch=(14,)*3, far=14))
            z = pm.tested_pair_curved(mesh.nodes[0], mesh.nodes[s], k, ops=15, order=16)
            for op, c in (('L', -1j*k), ('nL', -1j*k), ('K', 1), ('nK', 1)):
                err = np.abs(c*b[op][0]*np.outer(ell[0], ell[s]) - z[op]).max()/np.abs(z[op]).max()
                self.assertLess(err, 1e-7, (cls, op))          # measured 6e-9

    def test_flat_self_pair(self):
        """K and nK are zero in a plane.  nL: principal value against the form integrated by parts,
        <n x f, grad Phi> = boundary integral of (n x f . m) Phi, for div (n x f) = 0 (p = 1)."""
        mesh = sphere_mesh(0, False)
        sp = Space(mesh, 1)
        t = np.array([0])
        B = touch.touch_blocks(sp, K, np.array([[0, 0]]), ('nL', 'K', 'nK'), (10, 10, 10))
        self.assertLess(max(np.abs(B['K']).max(), np.abs(B['nK']).max()), 1e-13*np.abs(B['nL']).max())
        Kt = sp.K[0]                                            # (m, nbf, 4)

        def potential(P):                                       # A (nbf, 3), Phi (nbf) at the surface point P
            y, w = polar_rule(P, 14)
            R = np.linalg.norm(mesh.y(t, y)[0] - mesh.y(t, P[None])[0], axis=1)
            F = (np.exp(1j*K*R)/(4*np.pi*R)*w) @ monomials(y, 2)
            return np.einsum('m,mac->ac', F, Kt[..., :3]), F @ Kt[:, :, 3]

        n = mesh.normal(t, np.array([[0.3, 0.3]]))[0]
        xo, wo = quad.tri_rule(24)
        nF = np.cross(n, np.einsum('qm,mac->qac', monomials(xo, 2), Kt[..., :3]))
        ref = sum(w*nF[q] @ potential(x)[0].T for q, (x, w) in enumerate(zip(xo, wo)))
        J1, J2 = mesh.tangents(t, np.array([[0.3, 0.3]]))
        area2 = np.linalg.norm(np.cross(J1[0], J2[0]))
        g, wg = quad.gauss01(60)
        for l in range(3):
            a, c = CORNERS[l], CORNERS[(l + 1) % 3]
            tangent = (c - a)[0]*J1[0] + (c - a)[1]*J2[0]        # edge vector; m dl = tangent x n ds
            for s_, w in zip(g, wg):
                P = a + s_*(c - a)
                f = np.einsum('m,mac->ac', monomials(P[None], 2)[0], Kt[..., :3])/area2   # f = J fh / det
                ref += w*np.outer(np.cross(n, f) @ np.cross(tangent, n), potential(P)[1])/K**2
        self.assertLess(np.abs(B['nL'][0] - ref).max()/np.abs(ref).max(), 2e-4)      # measured 8e-5


def cheap(cls, kd, r, p):
    """Low orders for the solver tests (seconds, not minutes)."""
    return dict(touch=(5, 5, 6), far=6 if r < 1 else 4, Q=(1, 1), outer=6, rem=(6, 6))


class TestOuter(unittest.TestCase):
    def test_distances_against_sampling(self):
        rng = np.random.default_rng(3)
        g = np.linspace(0, 1, 201)
        lam = np.array([(i/60, j/60, 1 - (i + j)/60) for i in range(61) for j in range(61 - i)])
        for _ in range(20):
            T, a, b, c, d = rng.normal(size=(3, 3)), *rng.normal(size=(4, 3))
            seg = a + g[:, None]*(b - a)
            s, t, dist = outer.seg_seg(a, b, c, d)
            brute = np.linalg.norm(seg[:, None] - (c + g[:, None]*(d - c))[None], axis=2).min()
            self.assertAlmostEqual(dist, brute, delta=2e-3)
            self.assertAlmostEqual(np.linalg.norm(a + s*(b - a) - c - t*(d - c)), dist, 12)
            y, dist = outer.pt_tri(a, T)
            self.assertAlmostEqual(dist, np.linalg.norm(lam @ T - a, axis=1).min(), delta=2e-3)  # sampling: 6e-4
            self.assertAlmostEqual(np.linalg.norm(y - a), dist, 12)
            n = np.cross(T[1] - T[0], T[2] - T[0])              # segment on one side of the plane: no piercing
            lift = (1 + max(0, -min((a - T[0]) @ n, (b - T[0]) @ n)/(n @ n)))*n*rng.uniform(0.01, 0.5)
            y, dist = outer.seg_tri(a + lift, b + lift, T)
            brute = np.linalg.norm((lam @ T)[:, None] - (seg + lift)[None], axis=2).min()
            self.assertAlmostEqual(dist, brute, delta=5e-3)     # sampling: 3e-4

    def test_centres(self):
        level = []
        outer.add_centre(level, 0.5, 0.7)                       # not active
        outer.add_centre(level, 0.5, 0.1)
        outer.add_centre(level, 0.55, 0.01)                     # inside the first width, narrower: replaces
        outer.add_centre(level, 0.56, 0.2)                      # inside, wider: dropped
        outer.add_centre(level, 0.9, 0.05)
        self.assertEqual(level, [(0.55, 0.01), (0.9, 0.05)])

    def test_sinh_rule_resolves_a_near_singularity(self):
        c, h = 0.3, 1e-4
        exact = np.arcsinh((1 - c)/h) - np.arcsinh(-c/h)        # int_0^1 dx / sqrt((x - c)^2 + h^2)
        s, w = outer.line_rule([(c, h)], 8, 0, 0.0)
        self.assertAlmostEqual((w/np.sqrt((s - c)**2 + h*h)).sum()/exact, 1, 10)
        s, w = outer.line_rule([], 8, 0, 0.0)
        self.assertGreater(abs((w/np.sqrt((s - c)**2 + h*h)).sum()/exact - 1), 0.1)      # plain Gauss fails
        self.assertEqual(len(outer.line_rule([], 8, 16, 50.0)[0]), 24)                   # phase points

    def test_outer_rule_is_exact_for_polynomials(self):
        T = np.array([[0, 0, 0], [1, 0, 0], [0.3, 0.8, 0.0]])
        for shift in ([0.4, 0.2, 0.03], [1.0, 0.1, 0.05], [0.2, 0.3, -0.2]):
            p, w = outer.outer_rule(T, T + np.array(shift), 10, 3.0)
            self.assertAlmostEqual(w.sum(), 0.5, 12)
            self.assertAlmostEqual((w*p[:, 0]**2*p[:, 1]).sum(), 1/60, 12)

    def test_near_blocks_with_the_frozen_orders(self):
        rng = np.random.default_rng(5)
        mesh, r = accuracy.draw(rng, 'near', 'regular')
        self.assertLess(r, orders.FAR_RATIO)
        ref = accuracy.blocks(mesh, 'near', 1, 3.0, dict(Q=(2, 2), outer=14, rem=(13, 13)))
        got = accuracy.blocks(mesh, 'near', 1, 3.0, orders.frozen('near', 3.0, r, 1))
        self.assertLess(accuracy.error(got, ref), 1e-6)
        low = accuracy.blocks(mesh, 'near', 1, 3.0, dict(Q=(0, 0), outer=4, rem=(4, 4)))
        self.assertGreater(accuracy.error(low, ref), 1e-6)


class TestCallbacks(unittest.TestCase):
    def setUp(self):
        self.sp = Space(sphere_mesh(1), 2)

    def test_point_moments_near_and_far(self):
        sp = self.sp
        s = np.array([0, 0, 0, 5, 7])
        x = sp.mesh.V[s].mean(1)*np.array([1.01, 1.2, 2.5, 1.05, 4.0])[:, None] + 0.02
        got = callbacks.point_moments(sp, s, x, K)
        ref = near.potentials(sp, s, x, K, (4, 4), (16, 16))
        for g, r in zip(got, ref):
            for i in range(len(s)):
                self.assertLess(np.abs(g[i] - r[i]).max()/np.abs(r[i]).max(), 1e-6)
        far = callbacks.rule_potentials(sp, s[2:3], x[2:3], K, 12)
        self.assertLess(np.abs(far[3] - ref[3][2:3]).max()/np.abs(ref[3][2]).max(), 1e-9)

    def test_plane_wave_moments(self):
        self.assertEqual([callbacks.pw_order(kd) for kd in (0.5, 3, 12, 400)], [8, 10, 15, 65])
        d = np.array([[0, 0, 1.0], [0.6, 0, 0.8]])
        P = callbacks.pw_moments(self.sp, K, d)
        xq, wq = quad.tri_rule(24)
        W = self.sp.weights(xq, wq)[..., :3]
        ref = np.einsum('tqac,tqd->tadc', W, np.exp(1j*K*self.sp.mesh.y(np.arange(80), xq) @ d.T))
        self.assertLess(np.abs(P - ref).max()/np.abs(ref).max(), 1e-12)
        Pn = callbacks.pw_moments(self.sp, K, d, rotated=True)
        self.assertLess(np.abs(np.einsum('tadc,tc->tad', Pn[:, :, :, :], self.sp.mesh.V.mean(1))).max(),
                        0.2*np.abs(Pn).max())                   # n x f is tangential: small along the radius


class TestOrders(unittest.TestCase):
    def test_frozen_table(self):
        f = orders.frozen
        self.assertEqual(f('self', 3, 0, 2), dict(touch=(11, 11, 11)))
        self.assertEqual(f('vertex', 3, 0, 1)['touch'][0], 10)
        self.assertEqual(f('vertex', 12, 0, 1)['touch'][0], 14)
        self.assertEqual(f('near', 3, 0.1, 1), dict(Q=(2, 1), outer=12, rem=(12, 12)))
        self.assertEqual(f('near', 12, 0.1, 1)['rem'], (14, 14))
        self.assertEqual([f('far', kd, r, 1)['far'] for kd, r in ((0.5, 0.3), (0.5, 0.4), (3, 0.7), (12, 2), (0.5, 5))],
                         [12, 10, 8, 10, 4])
        self.assertEqual(f('far', 0.5, 5, 3)['far'], 6)

    def test_accuracy_of_the_frozen_orders(self):
        truth = (dict(touch=(14, 14, 14), far=16), dict(touch=(13, 13, 13), far=14))
        worst = accuracy.run(2, [3.0], 1, 1e-6, 1, classes=('self', 'edge', 'vertex', 'far'), truth=truth)
        for (cls, shape), (err, kd, untrusted) in worst.items():
            if shape == 'regular':
                self.assertEqual(untrusted, 0, cls)
                self.assertLess(err, 1e-6, cls)
        text = accuracy.report(worst)
        self.assertEqual(len(text.splitlines()), 6)
        self.assertIn('| far |', text)

    def test_accuracy_of_a_skew_edge_pair(self):
        truth = (dict(touch=(22, 22, 22)), dict(touch=(20, 20, 20)))
        err, _, untrusted = accuracy.run(4, [3.0], 1, 1e-6, 1, classes=('edge',), truth=truth)['edge', 'skew']
        self.assertEqual(untrusted, 0)
        self.assertLess(err, 1e-6)                              # measured 1.7e-7

    def test_accuracy_corpus(self):
        rng = np.random.default_rng(2)
        mesh, r = accuracy.draw(rng, 'edge-small', 'regular')
        self.assertEqual(solver.classify(mesh)[0][0, 1], 2)
        mesh, r = accuracy.draw(rng, 'far', 'skew')
        self.assertAlmostEqual(accuracy.gap(mesh), r, delta=0.1*r)
        self.assertGreaterEqual(r, 0.26)
        self.assertEqual(solver.classify(mesh)[0][0, 1], 0)
        import contextlib
        import io
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            accuracy.main(['--n', '1', '--kd', '3', '--p', '1', '--classes', 'far'])
        self.assertIn('| far |', out.getvalue())


class TestSolver(unittest.TestCase):
    def test_classes_of_the_icosphere(self):
        code, r = solver.classify(sphere_mesh(1))
        self.assertEqual(np.bincount(code.ravel()).tolist(), [5420, 660, 240, 80])      # far, vertex, edge, self
        self.assertTrue((code == code.T).all())
        self.assertGreater(r[code == 0].min(), 0.7)             # no near pair on the icosphere

    def test_sphere_against_mie(self):
        import run
        curved = run.sphere_error(1, 1, True, table=cheap)
        flat = run.sphere_error(1, 1, False, table=cheap)
        self.assertAlmostEqual(curved['rms_db'], 0.659, delta=0.003)                 # off by 3e-4
        self.assertAlmostEqual(flat['rms_db'], 1.318, delta=0.003)   # PEAKMOM flat benchmark: 1.3182
        self.assertLess(curved['far_l2'], 0.08)                      # measured 0.075

    def test_mfie_and_cfie_against_mie(self):
        import run
        for equation, bound in (('MFIE', 0.08), ('CFIE', 0.06)):          # measured 0.064, 0.047; EFIE 0.011
            self.assertLess(run.sphere_error(1, 1, True, 2.0, equation, cheap)['far_l2'], bound, equation)


class TestPifa(unittest.TestCase):
    def test_grid_lines_keep_the_marks_and_the_size(self):
        x = layout.lines([0.0, 0.31, 0.1, 1.0], 0.12)
        self.assertLess(np.diff(x).max(), 0.12 + 1e-12)
        self.assertGreater(np.diff(x).min(), 0)
        for mark in (0.0, 0.1, 0.31, 1.0):
            self.assertLess(np.abs(x - mark).min(), 1e-12)

    def test_mesh_is_on_the_cylinder(self):
        radius = lambda q: np.hypot(q[..., 0], q[..., 2] + layout.RC)
        mesh, on, tri = pifa.build(0.13)
        level = np.ptp(tri[:, :, 2], axis=1) == 0               # ground and plate triangles
        h = tri[:, 0, 2]
        for t in np.flatnonzero(level):
            np.testing.assert_allclose(radius(mesh.V[t]), layout.RC + h[t], rtol=0, atol=1e-12)
            mid = mesh.y(np.array([t]), NODES6[3:])[0]
            np.testing.assert_allclose(radius(mid), layout.RC + h[t], rtol=0, atol=1e-12)
        self.assertEqual(sorted(set(h[level])), [0.0, layout.HEIGHT])
        flat = pifa.build(0.13, curved=False)[0]
        np.testing.assert_allclose(flat.V, mesh.V, rtol=0, atol=0)
        sag = radius(flat.y(np.flatnonzero(level), NODES6[3:])) - (layout.RC + h[level, None])
        self.assertLess(sag.min(), -1e-3)                       # chords cut inside the cylinder
        np.testing.assert_allclose(mesh.V[0][0][1], -layout.GROUND[1]/2, rtol=1e-14)
        self.assertEqual(len(on), 2)                            # one feed edge at this size

    def test_unknowns_on_open_sheets_and_junctions(self):
        mesh, on, tri = pifa.build(0.13)
        count = {}
        for t in mesh.T:
            for l in range(3):
                key = tuple(sorted((t[l], t[(l + 1) % 3])))
                count[key] = count.get(key, 0) + 1
        self.assertEqual(sorted(set(count.values())), [1, 2, 3])                # boundary, inner, junction
        u, w = quad.tri_rule(5)
        for p in (1, 2):
            sp = Space(mesh, p)
            self.assertEqual(sp.N, p*sum(m - 1 for m in count.values()) + p*(p - 1)*mesh.nt)
            charge = sp.gather(sp.weights(u, w)[..., 3].sum(1).ravel())
            np.testing.assert_allclose(charge, 0, rtol=0, atol=1e-12)       # each unknown: flux out = flux in
            self.assertAlmostEqual(sum(sp.flux), sp.N/p - (p - 1)*mesh.nt)      # edge fluxes add to 1 per pair
            v = pifa.feed_vector(sp, on, tri)
            self.assertEqual(np.count_nonzero(v), p)
            self.assertAlmostEqual(v.sum(), 1.0)                # unit current through the gap
            strip = np.ptp(tri[:, :, 2], axis=1) > 0
            for n in np.flatnonzero(v):
                edge, plus, minus = sp.pairs[n]
                self.assertEqual(set(edge), set(on))
                self.assertNotEqual(strip[plus], strip[minus])  # ground triangle and feed-strip triangle

    def test_input_power_equals_radiated_power(self):
        space, I, zin = pifa.solve(0.13, 1, True, cheap)
        self.assertEqual(pifa.classes(space.mesh)['near'], 462)                 # plate over ground
        self.assertAlmostEqual(zin, 10.221 + 8.830j, delta=0.02)                # frozen orders: 10.2209 + 8.8300j
        self.assertAlmostEqual(pifa.radiated_power(space, I, 8)/(0.5*np.real(1/zin)), 1.0, delta=1e-5)
        F = pifa.pattern(space, I, np.array([0.3, 2*np.pi - 0.3]), 0.0)
        G = pifa.pattern(space, I, np.array([0.3]), np.pi)
        np.testing.assert_allclose(F[:, 1], -G[:, 0], rtol=0, atol=1e-12)     # same direction, unit vectors flip

    def test_flat_mesh_moves_the_impedance(self):
        out = pifa.run(0.13, 1, False, cheap)
        self.assertAlmostEqual(complex(*out['zin']), 11.041 + 10.124j, delta=0.02)
        self.assertAlmostEqual(out['power_ratio'], 1.0, delta=1e-4)
        self.assertEqual((out['triangles'], out['N'], out['curved']), (86, 114, False))


class TestFigure(unittest.TestCase):
    def test_projection_is_orthographic(self):
        rng = np.random.default_rng(4)
        x = rng.normal(size=(5, 3))
        xy, depth = figure.project(x, 20.0, 35.0)
        np.testing.assert_allclose((xy**2).sum(1) + depth**2, (x**2).sum(1), rtol=0, atol=1e-12)
        e = np.radians(35.0)
        eye = np.array([np.cos(e)*np.cos(np.radians(20)), np.cos(e)*np.sin(np.radians(20)), np.sin(e)])
        xy, depth = figure.project(np.stack([eye, [0, 0, 1.0]]), 20.0, 35.0)
        np.testing.assert_allclose(xy[0], 0, rtol=0, atol=1e-12)
        self.assertAlmostEqual(depth[0], 1.0)
        self.assertGreater(xy[1, 1], 0)                         # z is up on the screen
        self.assertAlmostEqual(xy[1, 0], 0.0)

    def test_outlines_follow_the_curved_edges(self):
        mesh = sphere_mesh(1)
        xy, mid, order = figure.outlines(mesh)
        self.assertEqual(sorted(order), list(range(mesh.nt)))
        depth = figure.project(mesh.V.mean(1))[1][order]
        self.assertTrue((np.diff(depth) > -0.05).all())         # far triangles first
        front, _, facing = figure.outlines(mesh, cull=True)
        self.assertEqual(len(facing), 40)                       # half of the sphere
        rim = np.linalg.norm(front.reshape(-1, 2), axis=1)
        self.assertLess(rim.max(), 1.001)
        cross = lambda a, b: a[0]*b[1] - a[1]*b[0]
        bend = lambda poly: abs(cross(poly[4] - poly[0], poly[8] - poly[0]))        # mid of edge 0 off its chord
        self.assertGreater(max(bend(q) for q in xy), 1e-2)
        flat = figure.outlines(sphere_mesh(1, False))[0]
        self.assertLess(max(bend(q) for q in flat), 1e-12)

    def test_files_and_command_line(self):
        import pathlib
        import tempfile
        with tempfile.TemporaryDirectory() as d:
            self.assertEqual(figure.main(['sphere', '1', os.path.join(d, 's.svg')]), 80)
            text = pathlib.Path(d, 's.svg').read_text()
            self.assertEqual(text.count('<polygon'), 40)
            self.assertEqual(text.count('<circle'), 120)
            self.assertNotIn('#f6dcc6', text)
            self.assertEqual(figure.main(['pifa', '0.13', os.path.join(d, 'p.tex'), 'flat']), 86)
            text = pathlib.Path(d, 'p.tex').read_text()
            self.assertEqual(text.count('\\filldraw'), 86)
            self.assertEqual(text.count('orange!25'), 26)       # plate, short wall, feed strip
            self.assertTrue(text.startswith('\\begin{tikzpicture}') and text.rstrip().endswith('\\end{tikzpicture}'))
            x = np.arange(5.0)
            figure.plot(os.path.join(d, 'c.tex'), x, [('a', x**2, 'black'), ('b', -x, 'blue,dashed')], 'x', 'y',
                        every=2)
            text = pathlib.Path(d, 'c.tex').read_text()
            self.assertIn('\\addplot[black] coordinates {(0,0.000)(2,4.000)(4,16.000)};', text)
            self.assertIn('\\addplot[blue,dashed] coordinates {(0,-0.000)(2,-2.000)(4,-4.000)};', text)
            self.assertEqual(text.count('\\addlegendentry'), 2)
            self.assertIn('xmin=0,xmax=4,xlabel={x},ylabel={y}', text)
            figure.main(['pifa', '0.13', os.path.join(d, 'p.svg')])
            text = pathlib.Path(d, 'p.svg').read_text()
            self.assertEqual((text.count('#f6dcc6'), text.count('#dfe8f5')), (26, 60))


class TestRotated(unittest.TestCase):
    """n x f as source: exact weights, Taylor weights about the nearest point, potentials."""

    def setUp(self):
        self.mesh = sphere_mesh(1)
        self.s = np.array([0, 3, 7])
        self.u = np.random.default_rng(0).random((3, 5, 2))*0.4 + 0.05

    def test_weights_equal_the_rotated_piola_weights(self):
        for p in (1, 2):
            space = Space(self.mesh, p)
            b = rotated.Rotated(space).exact(self.s, self.u)[0]
            W = np.einsum('bnm,bmac->bnac', monomials(self.u, p + 1), space.K[self.s])[..., :3]
            n = np.stack([self.mesh.normal(self.s, self.u[:, i]) for i in range(5)], 1)
            self.assertLess(abs(b - np.cross(n[:, :, None], W)).max(), 1e-12)

    def test_divergence_equals_the_curl_of_the_covariant_components(self):
        space, mesh, s, u = Space(self.mesh, 2), self.mesh, self.s, self.u

        def covariant(v):
            W = np.einsum('bnm,bmac->bnac', monomials(v, 3), space.K[s])[..., :3]
            c = mesh.c[s][:, None]
            j1 = c[:, :, 1] + 2*c[:, :, 3]*v[..., :1] + c[:, :, 4]*v[..., 1:]
            j2 = c[:, :, 2] + c[:, :, 4]*v[..., :1] + 2*c[:, :, 5]*v[..., 1:]
            jd = np.linalg.norm(np.cross(j1, j2), axis=-1)[..., None]
            return np.einsum('bnac,bnc->bna', W, j1)/jd, np.einsum('bnac,bnc->bna', W, j2)/jd

        h = 1e-5
        e1, e2 = np.array([h, 0]), np.array([0, h])
        fd = -((covariant(u + e1)[1] - covariant(u - e1)[1]) - (covariant(u + e2)[0] - covariant(u - e2)[0]))/(2*h)
        div = rotated.Rotated(space).exact(s, u)[1]
        self.assertLess(abs(div - fd).max(), 1e-8*abs(div).max())

    def test_rotated_test_turns_k_into_nk(self):
        """Test n x f: K equals nK of f, nK equals -K of f (touching, near, near with sinh)."""
        sp = Space(self.mesh, 2)
        pick = {}
        for t in range(self.mesh.nt):
            for s in range(self.mesh.nt):
                pick.setdefault(self.mesh.shared(t, s)[0], (t, s))
        tp, npair = np.array([pick[3], pick[2], pick[1]]), np.array([pick[0]])
        ops = ('K', 'nK')
        for blocks, pairs in ((lambda r: touch.touch_blocks(sp, K, tp, ops, (5, 5, 6), r), tp),
                              (lambda r: near.near_blocks(sp, K, npair, ops, rot=r), npair),
                              (lambda r: near.near_blocks(sp, K, npair, ops, sinh=True, rot=r), npair)):
            f, b = blocks(False), blocks(True)
            scale = np.abs(f['K']).max()
            self.assertLess(np.abs(b['K'] - f['nK']).max(), 1e-12*scale, len(pairs))
            self.assertLess(np.abs(b['nK'] + f['K']).max(), 1e-12*scale, len(pairs))

    def test_series_error_falls_with_the_degree_and_the_distance(self):
        rot = rotated.Rotated(Space(self.mesh, 1))
        u0 = self.u[:, 0]
        err = {}
        for t in (1, 3):
            bs, ds = rot.series(self.s, u0, t)
            for r in (0.1, 0.05):
                rho = np.broadcast_to(np.array([[r, 0.6*r], [-0.5*r, r]]), (3, 2, 2))
                be, de = rot.exact(self.s, u0[:, None] + rho)
                err[t, r] = (abs(rotated._at(bs, rho) - be).max()/abs(be).max(),
                             abs(rotated._at(ds, rho)[..., 0] - de).max()/abs(de).max())
        self.assertLess(err[3, 0.1][0], 0.02*err[1, 0.1][0])
        self.assertLess(err[3, 0.05][0], err[3, 0.1][0]/8)       # order rho^4
        self.assertLess(err[3, 0.05][1], err[3, 0.1][1]/8)

    def test_near_potentials_equal_a_fine_rule(self):
        rot = rotated.Rotated(Space(self.mesh, 1))
        x = self.mesh.y(self.s, self.u[:, :1])[:, 0]*1.06        # gap 0.1 diameter above the sphere
        ref = rot.rule_potentials(self.s, x, 2.0, 96)
        got = rot.near_potentials(self.s, x, 2.0, t=3)
        for g, r in zip(got, ref):
            self.assertLess(abs(g - r).max(), 2e-6*abs(r).max())
        low = rot.near_potentials(self.s, x, 2.0, t=1)[2]
        self.assertGreater(abs(low - ref[2]).max(), 10*abs(got[2] - ref[2]).max())

    def test_flat_triangle_gives_the_rotated_potential(self):
        mesh = sphere_mesh(1, curved=False)
        space = Space(mesh, 1)
        rot = rotated.Rotated(space)
        s = self.s
        n = mesh.normal(s, self.u[:, 0])
        x = mesh.y(s, self.u[:, :1])[:, 0] + 0.06*n
        A, Phi = rot.near_potentials(s, x, 2.0, t=2, grad=False)
        A0 = near.potentials(space, s, x, 2.0, Q=(2, 1), n_rem=(12, 12), grad=False)[0]
        self.assertLess(abs(A - np.cross(n[:, None], A0)).max(), 1e-10*abs(A0).max())
        self.assertLess(abs(Phi).max(), 1e-10*abs(A0).max())     # div (n x RWG) = 0 on a flat triangle


if __name__ == '__main__':
    unittest.main()
