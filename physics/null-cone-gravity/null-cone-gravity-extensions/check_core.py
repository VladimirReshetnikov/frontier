"""Reproduce arithmetic checks in the spherical-core companion using Python 3."""
from fractions import Fraction as Q
from math import isclose, pi, sqrt


def dimensionless_curvature(z):
    """Return alpha^2 K in terms of z=(r/r_c)^6."""
    return 3 * (4*z**4 - 28*z**3 + 183*z**2 - 20*z + 8) / (1+z)**5


def check_curvature_identity():
    # After multiplying by (1+z)^5, both identities have degree at most five.
    # Agreement at six different rational arguments proves polynomial equality.
    for z in map(Q, range(6)):
        from_metric = ((2 - 23*z + 2*z*z)**2
                       + 4*(2-z)**2*(1+z)**2 + 4*(1+z)**4) / (1+z)**5
        deficit = 3*z*(8*z**4+36*z**3+108*z*z-103*z+60)/(1+z)**5
        assert from_metric == dimensionless_curvature(z)
        assert 24 - from_metric == deficit
    assert 103**2 < 4*108*60  # strictly positive quadratic
    assert dimensionless_curvature(Q(0)) == 24


def horizon_data(radius):
    # Units alpha=G=hbar=1. These values pertain to the outer branch.
    factor = 1 - radius**-4
    mass = radius/(2*sqrt(factor))
    temperature = (1-3*radius**-4)/(4*pi*radius)
    entropy = pi*(radius**4-2)/sqrt(radius**4-1)
    return mass, temperature, entropy


def check_horizon_first_law():
    for radius in [1.4, 1.7, 2.5, 8, 23]:
        mass, temperature, _ = horizon_data(radius)
        f_h = 1 - 2*mass*radius**2/sqrt(radius**6+(2*mass)**2)
        assert abs(f_h) < 1e-13
        step = 1e-5*radius
        mass_up, _, entropy_up = horizon_data(radius+step)
        mass_down, _, entropy_down = horizon_data(radius-step)
        assert isclose(mass_up-mass_down, temperature*(entropy_up-entropy_down),
                       rel_tol=5e-9)


def main():
    check_curvature_identity()
    check_horizon_first_law()
    print("Polynomial identities for curvature and the upper bound verified exactly.")
    print("Horizon mass and stationary first law verified numerically.")
    print("r/r_c      alpha^2 K_core     alpha^2 K_Schwarzschild")
    for ratio in [Q(1, 2), Q(1), Q(2)]:
        z = ratio**6
        print(f"{float(ratio):5.2f} {float(dimensionless_curvature(z)):18.6f}"
              f" {float(12/z):25.6f}")


if __name__ == "__main__":
    main()
