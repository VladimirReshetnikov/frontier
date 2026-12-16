"""Evaluate the limiting negative-count constant and limiting outermost offset."""
from math import acos, cos, exp, log, pi, sin, sqrt

central = 2 + sqrt(2)
side = 2 * sqrt(2)
amplitude = 2 * sqrt(central / side)
decay = (1 / side - 1 / central) / 2
edge = sqrt(log(amplitude) / decay)


def integrand(angle):
    # Substitute x = edge sin(angle) on the positive half of the integral.
    x = edge * sin(angle)
    return acos(min(1.0, exp(decay*x*x) / amplitude)) * edge * cos(angle)


def quadrature(intervals):
    step = pi / (2 * intervals)
    weighted_sum = integrand(0) + integrand(pi / 2)
    weighted_sum += sum((4 if i % 2 else 2) * integrand(i*step)
                        for i in range(1, intervals))
    return 2 * step * weighted_sum / (3*pi)


if __name__ == "__main__":
    value = quadrature(2048)
    assert abs(value - quadrature(1024)) < 1e-11
    print(f"Negative-count constant = {value:.10f}")
    print(f"Outermost offset constant = {edge:.10f}")
