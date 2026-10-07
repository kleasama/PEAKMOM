"""Far field of an RWG surface current, e^{-iwt}: E_s = (F_theta theta_hat + F_phi phi_hat) e^{ikr}/r.

F = (ik eta/4 pi) N_tangential with N(r_hat) = int J e^{-ik r_hat.r'} dS', integrated to tol by PEAKMOM plane-wave
moments of the linear RWG current; the bistatic RCS of that field is
sigma = 4 pi |F|^2/E0^2 per scattered polarization.
"""
import numpy as np

import peakmom as pm

ETA0 = 376.730313668      # free-space impedance mu0 c [ohm]


def spherical_unit_vectors(theta, phi):
    """r_hat, theta_hat, phi_hat (..., 3) at angles in radians."""
    theta, phi = np.broadcast_arrays(np.asarray(theta, float), np.asarray(phi, float))
    st, ct, sp, cp = np.sin(theta), np.cos(theta), np.sin(phi), np.cos(phi)
    return (np.stack([st*cp, st*sp, ct], -1), np.stack([ct*cp, ct*sp, -st], -1),
            np.stack([-sp, cp, np.zeros_like(sp)], -1))


def rwg_vertex_currents(nodes, elements, t2rwg, coeffs):
    """J at the triangle vertices, (n_tri, 3, 3) as [triangle, vertex, xyz]."""
    J = np.zeros((len(elements), 3, 3), complex)
    for t, tri in enumerate(np.asarray(elements)[:, :3]):
        fk = pm.basis_builtin(pm.RWG, nodes[tri])['fk']
        for a in np.nonzero(t2rwg[t])[0]:
            J[t] += np.sign(t2rwg[t, a]) * coeffs[abs(t2rwg[t, a]) - 1] * fk[:, :, a].T
    return J


def radiation_vector(nodes, elements, t2rwg, coeffs, k, theta, phi, tol=1e-10):
    """N (..., 3) at the directions (theta, phi)."""
    r_hat = spherical_unit_vectors(theta, phi)[0]
    dirs = -r_hat.reshape(-1, 3)
    Jv = rwg_vertex_currents(nodes, elements, t2rwg, coeffs)
    N = np.zeros((len(dirs), 3), complex)
    for t, tri in enumerate(np.asarray(elements)[:, :3]):
        N += Jv[t].T.dot(pm.pw_moments(nodes[tri], k, dirs, tol=tol)['P']).T
    return N.reshape(r_hat.shape)


def scattered_far_field(nodes, elements, t2rwg, coeffs, k, theta, phi, eta=ETA0):
    """F_theta, F_phi at the directions (theta, phi)."""
    _, th, ph = spherical_unit_vectors(theta, phi)
    N = radiation_vector(nodes, elements, t2rwg, coeffs, k, theta, phi)
    c = 1j * k * eta / (4*np.pi)
    return c * np.sum(th*N, -1), c * np.sum(ph*N, -1)


def bistatic_rcs(nodes, elements, t2rwg, coeffs, k, theta, phi, eta=ETA0, E0=1.0):
    """sigma_theta, sigma_phi, sigma_total [m^2] and F_theta, F_phi at angles (theta, phi) [rad]."""
    F_theta, F_phi = scattered_far_field(nodes, elements, t2rwg, coeffs, k, theta, phi, eta)
    s_theta, s_phi = (4*np.pi*np.abs(F)**2 / E0**2 for F in (F_theta, F_phi))
    return dict(sigma_theta=s_theta, sigma_phi=s_phi, sigma_total=s_theta + s_phi,
                F_theta=F_theta, F_phi=F_phi)
