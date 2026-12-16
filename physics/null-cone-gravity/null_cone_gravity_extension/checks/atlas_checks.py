"""Checks for the regulated shell and quantum overlap of the accompanying report."""
from math import fsum, pi, sin, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.linalg import polar


def packet(dimension, t):
    """Dimensionless time is expressed in units of T."""
    return np.exp(-2j * pi * np.arange(dimension) * t) / sqrt(dimension)


def arrival_effect(dimension):
    """Integrate D |t><t| dt on the first half-period, element by element."""
    modes = np.arange(dimension)
    diffs = modes[:, None] - modes[None, :]
    result = np.empty(diffs.shape, dtype=complex)
    diagonal = diffs == 0
    result[diagonal] = 0.5
    k = diffs[~diagonal]
    result[~diagonal] = (1 - (-1.0) ** k) / (2j * pi * k)
    return result


def exact_error(dimension):
    return 0.5 - (2 / pi) * fsum(
        (1 - k / dimension) * sin(pi * k / 2) / k for k in range(1, dimension)
    )


def check_arrivals():
    d = 48
    early, late = packet(d, 0.25), packet(d, 0.75)
    effect = arrival_effect(d)
    spec = np.linalg.eigvalsh(effect)
    assert spec.min() >= -1e-13 and spec.max() <= 1 + 1e-13
    np.testing.assert_allclose(np.vdot(early, late), 0, atol=1e-13)
    err = exact_error(d)
    np.testing.assert_allclose(np.vdot(late, effect @ late), err, atol=1e-13)
    np.testing.assert_allclose(1 - np.vdot(early, effect @ early), err, atol=1e-13)
    direct = quad(lambda t: d * abs(np.vdot(packet(d, t), late)) ** 2, 0, 0.5)[0]
    np.testing.assert_allclose(err, direct, atol=1e-13)
    root_mass = np.sqrt(np.linspace(0.99, 1.01, d))
    mass = root_mass[:, None] * effect * root_mass[None, :]
    alpha = 1 - sqrt(0.99)
    bound = 2 * alpha + alpha**2 + sqrt(err)
    for p, target in [(early, 1), (late, 0)]:
        assert np.linalg.norm(mass @ p - target * p) < bound
    report_error = exact_error(1024)
    rms = 2 * (2 * alpha + alpha**2 + sqrt(report_error))
    print(f'D=1024: wrong-window probability = {report_error:.10f}')
    print(f'X sign error <= {rms**2:.10f}, RMS <= {rms:.10f}')
    print(f'off-diagonal trace norm <= {2 * sqrt(report_error*(1-report_error)):.10f}')


def check_gram_estimate():
    generator = np.random.default_rng(37)
    a = generator.normal(size=(9, 4)) + 1j * generator.normal(size=(9, 4))
    b = a + 0.05 * generator.normal(size=(9, 4))
    c = b + 0.05 * generator.normal(size=(9, 4))
    u, v, w = [polar(m)[0] for m in (a, b, c)]
    t_ba, t_cb, t_ca = v @ u.conj().T, w @ v.conj().T, w @ u.conj().T
    np.testing.assert_allclose(t_cb @ t_ba, t_ca, atol=1e-13)
    ga, gb = [m.conj().T @ m for m in (a, b)]
    smallest = min(np.linalg.eigvalsh(g)[0] for g in (ga, gb))
    assert np.linalg.norm(t_ba @ a - b, ord=2) <= np.linalg.norm(
        ga - gb, ord=2
    ) / (2 * sqrt(smallest))
    print('Gram overlap bound and triple-overlap composition passed.')


if __name__ == '__main__':
    check_arrivals()
    check_gram_estimate()
