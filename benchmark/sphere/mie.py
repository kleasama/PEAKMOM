"""Mie series for a PEC or a homogeneous penetrable sphere of radius a; incident E = x e^{ikz}, e^{-iwt}.

Far field E^s ~ F e^{ikr}/r with F_theta = (i/k) cos(phi) S2(theta), F_phi = -(i/k) sin(phi) S1(theta)
(Bohren-Huffman S1, S2); sigma = 4 pi |F|^2.  A penetrable sphere has the complex relative eps_r, mu_r
(Im >= 0 for loss with e^{-iwt}); the PEC sphere is the default.
"""
import numpy as np
from scipy.special import hankel1, jve, spherical_jn, spherical_yn

ETA = 376.730313668
TH = np.radians(np.arange(181.0))


def cuts(R=None):
    """Directions r and co-polar units u on the E plane (x'z') and H plane (y'z'), theta TH; rows of R: x', y',
    z' (default x, y, z)."""
    c, s, z = np.cos(TH), np.sin(TH), 0*TH
    r = np.vstack([np.stack([s, z, c], 1), np.stack([z, s, c], 1)])
    u = np.vstack([np.stack([c, z, -s], 1), np.tile([-1.0, 0, 0], (TH.size, 1))])
    return (r, u) if R is None else (r @ R, u @ R)



def n_terms(x):
    x = abs(x)  # complex x: lossy medium
    return int(np.ceil(x + 4.05 * x ** (1.0 / 3.0) + 10.0))


def _bessel(x, nmax):
    """n = 1..N and j_n(x), j_n'(x), h_n(x), h_n'(x) with h = h^(1)."""
    n = np.arange(1, (nmax or n_terms(x)) + 1)
    j, dj = spherical_jn(n, x), spherical_jn(n, x, derivative=True)
    if np.iscomplexobj(x):                              # loss: j + iy cancels
        s = np.sqrt(np.pi / (2 * x))
        h = s * hankel1(n + 0.5, x)
        return n, j, dj, h, s * hankel1(n - 0.5, x) - (n + 1) / x * h
    return n, j, dj, j + 1j * spherical_yn(n, x), dj + 1j * spherical_yn(n, x, derivative=True)


def _pi_tau(n, mu):
    """pi_m(mu), tau_m(mu) for m in n = 1, 2, ..."""
    pi_prev, pi_cur = np.zeros_like(mu), np.ones_like(mu)
    for m in n:
        if m > 1:
            pi_prev, pi_cur = pi_cur, ((2 * m - 1) * mu * pi_cur - m * pi_prev) / (m - 1)
        yield pi_cur, m * mu * pi_cur - (m + 1) * pi_prev


def coefficients(x, nmax=None, eps_r=None, mu_r=None):
    """PEC: a_n = psi_n'/xi_n', b_n = psi_n/xi_n with psi = x j_n, xi = x h_n^(1).  Penetrable (Bohren-Huffman
    4.53 with the medium's mu = 1): m = sqrt(eps_r mu_r), Im m >= 0,
    a_n = [m psi(mx) psi'(x) - mu_r psi(x) psi'(mx)] / [m psi(mx) xi'(x) - mu_r xi(x) psi'(mx)],
    b_n = [(mu_r/m) psi(mx) psi'(x) - psi(x) psi'(mx)] / [(mu_r/m) psi(mx) xi'(x) - xi(x) psi'(mx)]."""
    n, j, dj, h, dh = _bessel(x, nmax)
    psi, dpsi, xi, dxi = x * j, j + x * dj, x * h, h + x * dh
    if eps_r is None:
        return n, dpsi / dxi, psi / xi
    mu_r = 1.0 if mu_r is None else mu_r
    m = np.sqrt(complex(eps_r) * complex(mu_r))
    if m.imag < 0:
        m = -m
    s = np.sqrt(np.pi / (2 * m * x))                    # j, j' over e^{Im mx}: a, b are ratios
    jm = s * jve(n + 0.5, m * x)
    djm = s * jve(n - 0.5, m * x) - (n + 1) / (m * x) * jm
    psim, dpsim = m * x * jm, jm + m * x * djm
    a = (m * psim * dpsi - mu_r * psi * dpsim) / (m * psim * dxi - mu_r * xi * dpsim)
    b = (mu_r / m * psim * dpsi - psi * dpsim) / (mu_r / m * psim * dxi - xi * dpsim)
    return n, a, b


def amplitudes(x, theta, nmax=None, eps_r=None, mu_r=None):
    """S1(theta), S2(theta) for size parameter x = ka."""
    n, a, b = coefficients(x, nmax, eps_r, mu_r)
    mu = np.cos(np.atleast_1d(np.asarray(theta, float)))
    e = (2 * n + 1) / (n * (n + 1))
    s1 = np.zeros(mu.shape, complex)
    s2 = np.zeros(mu.shape, complex)
    for i, (pi_n, tau_n) in enumerate(_pi_tau(n, mu)):
        s1 += e[i] * (a[i] * pi_n + b[i] * tau_n)
        s2 += e[i] * (a[i] * tau_n + b[i] * pi_n)
    return s1, s2


def surface_current(ka, rhat, eta=ETA, nmax=None):
    """J = r x H_total on r = a at unit directions rhat (npts, 3), Cartesian [A/m]:
    J_theta = -(cos phi/eta) sum E_n [i tau_n/(x xi_n') - pi_n/(x xi_n)],
    J_phi   =  (sin phi/eta) sum E_n [i pi_n/(x xi_n') - tau_n/(x xi_n)],  E_n = i^n (2n+1)/(n(n+1))."""
    rhat = np.atleast_2d(rhat)
    x = ka
    n, _, _, h, dh = _bessel(x, nmax)
    xi, dxi = x * h, h + x * dh
    en = 1j ** n * (2 * n + 1) / (n * (n + 1))
    theta = np.arccos(np.clip(rhat[:, 2], -1, 1))
    phi = np.arctan2(rhat[:, 1], rhat[:, 0])
    mu = np.cos(theta)
    jt = np.zeros(mu.shape, complex)
    jp = np.zeros(mu.shape, complex)
    for i, (pi_n, tau_n) in enumerate(_pi_tau(n, mu)):
        jt += en[i] * (1j * tau_n / (x * dxi[i]) - pi_n / (x * xi[i]))
        jp += en[i] * (1j * pi_n / (x * dxi[i]) - tau_n / (x * xi[i]))
    jt *= -np.cos(phi) / eta
    jp *= np.sin(phi) / eta
    et = np.stack([mu * np.cos(phi), mu * np.sin(phi), -np.sin(theta)], 1)
    ep = np.stack([-np.sin(phi), np.cos(phi), np.zeros_like(phi)], 1)
    return jt[:, None] * et + jp[:, None] * ep


def far_field(ka, theta, a=1.0, nmax=None, eps_r=None, mu_r=None):
    """Complex amplitudes (F_theta at phi=0, F_phi at phi=90 deg) [m]."""
    k = ka / a
    s1, s2 = amplitudes(ka, theta, nmax, eps_r, mu_r)
    return 1j * s2 / k, -1j * s1 / k


def rcs(ka, theta, a=1.0, nmax=None, eps_r=None, mu_r=None):
    """Bistatic RCS [m^2]: (sigma_thetatheta E-plane, sigma_phiphi H-plane)."""
    fe, fh = far_field(ka, theta, a, nmax, eps_r, mu_r)
    return 4 * np.pi * np.abs(fe) ** 2, 4 * np.pi * np.abs(fh) ** 2


def sigma_sca(ka, a=1.0, eps_r=None, mu_r=None):
    n, an, bn = coefficients(ka, None, eps_r, mu_r)
    return 2 * np.pi * a * a / ka ** 2 * np.sum((2 * n + 1) * (np.abs(an) ** 2 + np.abs(bn) ** 2))


def sigma_ext(ka, a=1.0, eps_r=None, mu_r=None):
    n, an, bn = coefficients(ka, None, eps_r, mu_r)
    return 2 * np.pi * a * a / ka ** 2 * np.sum((2 * n + 1) * (an + bn).real)


class Gate:
    """Print PASS or FAIL for val <= lim; ok: all passed."""
    ok = True

    def __call__(self, name, val, lim):
        self.ok &= bool(val <= lim)
        print(f"  {'PASS' if val <= lim else 'FAIL'}  {name}: {val:.3e} (limit {lim:.0e})")


def _selftest():
    th = np.radians(np.arange(181.0))
    check = Gate()

    x = 1e-2                                            # Rayleigh: 4x^4 (cos t - 1/2)^2, 4x^4 (1 - cos t / 2)^2
    se, sh = rcs(x, th)
    re, rh = 4 * np.pi * x ** 4 * (np.cos(th) - 0.5) ** 2, 4 * np.pi * x ** 4 * (1 - 0.5 * np.cos(th)) ** 2
    check("Rayleigh ka=0.01 E-plane max|d sigma|/max sigma", np.abs(se - re).max() / re.max(), 10 * x * x)
    check("Rayleigh ka=0.01 H-plane max|d sigma|/max sigma", np.abs(sh - rh).max() / rh.max(), 10 * x * x)
    check("Rayleigh ka=0.01 backscatter vs 9 pi a^2 (ka)^4, rel", abs(se[-1] / (9 * np.pi * x ** 4) - 1), 10 * x * x)
    check("Rayleigh E-plane null at 60 deg, |deg|", abs(np.degrees(th[np.argmin(se)]) - 60.0), 1.0)

    devs = []
    for x in (10.0, 30.0, 100.0, 300.0):                # geometric optics: sigma_back -> pi a^2
        sb = rcs(x, np.pi)[0][0] / np.pi
        devs.append(abs(sb - 1))
        print(f"        ka={x:6.1f}: sigma_back/(pi a^2) = {sb:.6f}")
    check("GO limit |sigma_back/(pi a^2) - 1| at ka=300", devs[-1], 5e-3)
    check("GO limit deviation decreasing (0 = yes)", float(not all(np.diff(devs) < 0)), 0.0)

    for x in (1.0, 2.744, 4.493, 20.0):                 # truncation: N_W vs N_W + 25
        fe, fh = far_field(x, th)
        ge, gh = far_field(x, th, nmax=n_terms(x) + 25)
        err = max(np.abs(fe - ge).max() / np.abs(ge).max(), np.abs(fh - gh).max() / np.abs(gh).max())
        check(f"series convergence ka={x:g} (N={n_terms(x)} vs +25)", err, 1e-12)

    for x in (1.0, 2.744, 4.493):                       # optical theorem and angular integral of |F|^2 (k = x)
        ext = 4 * np.pi / x * far_field(x, 0.0)[0][0].imag
        sca = sigma_sca(x)
        mu, w = np.polynomial.legendre.leggauss(200)
        s1, s2 = amplitudes(x, np.arccos(mu))
        quad = np.pi / x ** 2 * np.sum(w * (np.abs(s1) ** 2 + np.abs(s2) ** 2))
        check(f"optical theorem ka={x:g} |ext/sca - 1|", abs(ext / sca - 1), 1e-12)
        check(f"angular integral ka={x:g} |int|F|^2 / sca - 1|", abs(quad / sca - 1), 1e-12)

    mu, w = np.polynomial.legendre.leggauss(64)         # re-radiate the exact surface current: F = (ik eta/4pi) u.N
    ph = 2 * np.pi * np.arange(128) / 128
    st = np.sqrt(1 - mu ** 2)
    rs = np.stack([np.outer(st, np.cos(ph)), np.outer(st, np.sin(ph)), np.outer(mu, np.ones_like(ph))], 2)
    rs = rs.reshape(-1, 3)
    ws = np.repeat(w, ph.size) * (2 * np.pi / ph.size)
    tt = np.radians(np.arange(0.0, 181.0, 15.0))
    z = np.zeros_like(tt)
    obs = np.vstack([np.stack([np.sin(tt), z, np.cos(tt)], 1), np.stack([z, np.sin(tt), np.cos(tt)], 1)])
    u = np.vstack([np.stack([np.cos(tt), z, -np.sin(tt)], 1), np.tile([-1.0, 0, 0], (tt.size, 1))])
    for x in (1.0, 2.744, 4.493):
        N = (np.exp(-1j * x * obs @ rs.T) * ws) @ surface_current(x, rs)
        F = 1j * x * ETA / (4 * np.pi) * np.einsum("dc,dc->d", u, N)
        Fm = np.concatenate(far_field(x, tt))
        check(f"surface current re-radiated vs far field ka={x:g}, rel", np.abs(F - Fm).max() / np.abs(Fm).max(), 1e-10)
    print(f"  backscatter sigma/(pi a^2) at ka=1: {rcs(1.0, np.pi)[0][0] / np.pi:.6f}")

    # Penetrable spheres: no contrast scatters nothing; Rayleigh backscatter 4 pi x^4 a^2 |(eps-1)/(eps+2)|^2 for a
    # dielectric and with the magnetic dipole |(eps-1)/(eps+2) - (mu-1)/(mu+2)|^2; the optical theorem from the
    # forward amplitude against the series, and absorption >= 0 for a lossy sphere.
    check("no contrast eps_r = mu_r = 1: max |F|",
          np.abs(np.concatenate(far_field(2.0, th, eps_r=1.0, mu_r=1.0))).max(),
          1e-14)
    x = 1e-2
    for eps, mu in ((4.0, 1.0), (2.0, 3.0), (1.0, 5.0)):
        sb = rcs(x, np.pi, eps_r=eps, mu_r=mu)[0][0]
        ray = 4 * np.pi * x ** 4 * abs((eps - 1) / (eps + 2) - (mu - 1) / (mu + 2)) ** 2
        check(f"Rayleigh backscatter eps_r={eps:g} mu_r={mu:g} ka=0.01, rel", abs(sb / ray - 1), 10 * x * x)
    for eps, mu in ((4.0, 1.0), (2.0 + 0.4j, 1.0), (3.0 + 0.3j, 2.0 + 0.2j)):
        x = 2.0
        ext = 4 * np.pi / x * far_field(x, 0.0, eps_r=eps, mu_r=mu)[0][0].imag
        se, ss = sigma_ext(x, eps_r=eps, mu_r=mu), sigma_sca(x, eps_r=eps, mu_r=mu)
        check(f"optical theorem eps_r={eps} mu_r={mu} ka=2 |ext/series - 1|", abs(ext / se - 1), 1e-12)
        check(f"absorption >= 0 eps_r={eps} mu_r={mu} (ext - sca)/ext", -(se - ss) / se, 1e-12)
    return check.ok


if __name__ == "__main__":
    print("mie.py self-test (PEC and penetrable spheres, e^{-iwt})")
    raise SystemExit(0 if _selftest() else 1)
