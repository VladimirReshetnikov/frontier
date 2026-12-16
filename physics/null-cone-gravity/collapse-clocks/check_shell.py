#!/usr/bin/env python3
"""Numerical checks for the spherical null-shell timing model.

Requires Python 3, NumPy, and SciPy. Run: python3 check_shell.py
The chirp, joint-measurement, and backflow examples set G = hbar = c = 1.
Quadratures check the formulas; the analytic inequalities are proved in the text.
"""

from math import cos, pi, sin, sqrt

import numpy as np
from numpy.testing import assert_allclose
from scipy.integrate import quad
from scipy.special import roots_legendre


def gaussian_quadrature(left, right, order=64):
    nodes, weights = roots_legendre(order)
    half = (right - left) / 2
    return (right + left) / 2 + half * nodes, half * weights


def cosine_window(offset, half_width):
    """Normalized amplitude and derivative inside its support."""
    angle = pi * offset / (2 * half_width)
    norm = sqrt(half_width)
    return (
        np.cos(angle) / norm,
        -(pi / (2 * half_width)) * np.sin(angle) / norm,
    )


def check_calibration():
    # Use x = (E-E0)/b and u = b(t-t0)/hbar.
    u0 = 100 * pi
    norm = quad(lambda x: cos(pi * x / 2) ** 2, -1, 1)[0]
    overlap = quad(
        lambda x: cos(pi * x / 2) ** 2, -1, 1, weight="cos", wvar=2 * u0
    )[0]
    assert_allclose(norm, 1.0, atol=1e-14)
    assert_allclose(overlap, 0.0, atol=1e-14)

    # Fourier transform of cos(pi x/2), with its removable endpoint value.
    for u in [0.0, 0.1, pi / 2, 2.7, 10.0, 43.0]:
        amplitude = quad(
            lambda x: cos(pi * x / 2), -1, 1, weight="cos", wvar=u
        )[0]
        closed_form = 1.0 if u == pi / 2 else pi * cos(u) / ((pi / 2) ** 2 - u**2)
        assert_allclose(amplitude, closed_form, atol=1e-13)

    # The normalized density is pi cos²(u)/(2[u²-(pi/2)²]²).
    # Split cos² to allow an oscillatory quadrature up to infinity.
    def tail_envelope(u):
        return pi / (4 * (u * u - (pi / 2) ** 2) ** 2)

    steady = quad(tail_envelope, u0, np.inf, epsabs=1e-18)[0]
    oscillatory = quad(
        tail_envelope, u0, np.inf, weight="cos", wvar=2.0, epsabs=1e-18
    )[0]
    tail = steady + oscillatory
    bound = pi / (6 * u0**3 * (1 - (pi / (2 * u0)) ** 2) ** 2)
    assert 0 < tail < bound

    beta = 0.005
    c = (sqrt(1 + beta) + 1) / (sqrt(1 - beta) + 1)
    wrong_sign_bound = (2 * (c * beta + sqrt(bound))) ** 2
    assert_allclose(wrong_sign_bound, 0.00010577992576111667, rtol=1e-13)
    print(f"Window norm {norm:.16f}; early/late overlap modulus {abs(overlap):.3g}")
    print(f"One-sided tail {tail:.12g}; analytic upper bound {bound:.12g}")
    print(f"Mass ordering factor c {c:.12g}; wrong-sign bound {wrong_sign_bound:.15g}")


def check_chirps_and_joint_measurement():
    # Integrate exact formulas on the finite energy and seed intervals.
    E0, b, radius, seed_width = 20.0, 3.0, 25.0, 0.7
    assert E0 - b - seed_width > radius / 2
    x, w = gaussian_quadrature(-b, b)
    E = E0 + x
    amp, damp = cosine_window(x, b)
    energy_var = b**2 * (1 / 3 - 2 / pi**2)
    time_var = (pi / (2 * b)) ** 2
    assert_allclose(w @ (amp * amp), 1.0, atol=1e-13)
    assert_allclose(w @ (x**2 * amp**2), energy_var, atol=1e-13)
    assert_allclose(w @ (damp**2), time_var, atol=1e-13)

    y, wy = gaussian_quadrature(-seed_width, seed_width)
    g, dg = cosine_window(y, seed_width)
    seed_e_var = wy @ (y**2 * g**2)
    seed_t_var = wy @ dg**2
    joint_weights = w[:, None] * wy[None, :]
    e_measured = E[:, None] - y[None, :]

    for sign in (1, -1):
        phase = np.exp(1j * sign * 2 * x**2)
        psi = amp * phase
        dpsi = phase * (damp + 1j * sign * 4 * x * amp)
        t_psi = -1j * dpsi
        h_psi = t_psi + (2 * radius - 4 * E) * psi
        mean_h = 2 * radius - 4 * E0
        assert_allclose(w @ (psi.conj() * t_psi), 0.0, atol=1e-13)
        assert_allclose(w @ (psi.conj() * h_psi), mean_h, atol=1e-13)
        var_t = w @ abs(t_psi) ** 2
        var_h = w @ abs(h_psi - mean_h * psi) ** 2
        assert_allclose(var_t, time_var + 16 * energy_var, atol=2e-12)
        expected_h = time_var + (16 * (sign - 1) ** 2) * energy_var
        assert_allclose(var_h, expected_h, atol=2e-12)
        weak_commutator = 2 * (w @ (t_psi.conj() * (h_psi - mean_h * psi))).imag
        assert_allclose(weak_commutator, 4.0, atol=2e-12)

        # Plancherel in the observed time: multiply the joint time amplitude
        # by t by differentiating psi(E) g(E-e) at fixed measured energy e.
        psi_joint = psi[:, None] * g
        t_joint = -1j * (dpsi[:, None] * g + psi[:, None] * dg)
        h_joint = t_joint + (2 * radius - 4 * e_measured) * psi_joint
        assert np.max(2 * radius - 4 * e_measured) < 0
        assert_allclose(np.sum(joint_weights * abs(psi_joint) ** 2), 1.0, atol=1e-13)
        for first_moment, target in ((t_joint, 0.0), (h_joint, mean_h)):
            measured_mean = np.sum(joint_weights * psi_joint.conj() * first_moment)
            assert_allclose(measured_mean, target, atol=1e-12)
        joint_var_t = np.sum(joint_weights * abs(t_joint) ** 2)
        joint_var_h = np.sum(joint_weights * abs(h_joint - mean_h * psi_joint) ** 2)
        assert_allclose(joint_var_t - var_t, seed_t_var, atol=2e-12)
        assert_allclose(joint_var_h - var_h, seed_t_var + 16 * seed_e_var, atol=2e-12)
        print(
            f"Chirp {sign:+d}: intrinsic variances (shell, horizon) "
            f"({var_t:.9g}, {var_h:.9g}); joint added variances "
            f"({joint_var_t-var_t:.9g}, {joint_var_h-var_h:.9g})"
        )


def check_backflow():
    # Remove the removable one-energy phase of the difference kernel.
    radius = 199.99
    E1, E2 = 100.0, 100.5

    def kernel(E, F):
        mean_advance = 2 * (E + F) - 2 * radius
        argument = (E - F) * mean_advance / 2
        return mean_advance * np.sinc(argument / pi) / (2 * pi)

    points = np.array([E1, E2])
    test_matrix = kernel(points[:, None], points[None, :])
    scaled_det = (2 * pi) ** 2 * np.linalg.det(test_matrix)
    scalar_check = 0.0404 - 1.0404 * (sin(0.255) / 0.255) ** 2
    assert_allclose(scaled_det, scalar_check, atol=1e-12)
    assert scaled_det < 0

    # Real, normalizable, disjoint packets for the dephased kernel.
    width = 0.0005
    offsets, weights = gaussian_quadrature(-width, width)
    amp, _ = cosine_window(offsets, width)
    weighted_amplitude = weights * amp
    compression = np.zeros((2, 2))
    for i, E in enumerate(points):
        for j, F in enumerate(points):
            K = kernel(E + offsets[:, None], F + offsets[None, :])
            compression[i, j] = weighted_amplitude @ K @ weighted_amplitude
    eigenvalues = np.linalg.eigvalsh(compression)
    assert eigenvalues[0] < -1e-5
    print(f"Backflow scaled determinant {scaled_det:.12g}")
    print(f"Two-packet compression minimum eigenvalue {eigenvalues[0]:.12g}")


if __name__ == "__main__":
    check_calibration()
    check_chirps_and_joint_measurement()
    check_backflow()
    print("All shell checks passed.")
