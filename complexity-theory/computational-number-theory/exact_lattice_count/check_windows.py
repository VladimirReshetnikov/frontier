"""Numerical checks for the paper's Gaussian and Fourier identities.

Requirements
    Python 3.9 or newer and mpmath 1.3.0 (tested with this version).
    Install the dependency with python3 -m pip install mpmath==1.3.0
    Run with python3 check_windows.py

The small grids below test the normalizations, signs, negative frequencies,
removable singularities and extrapolation of a product with shared nodes.
These checks do not certify the analytic bounds or the counting algorithm.
All reported errors are absolute. The script uses only local computation.
"""

from mpmath import mp


def e(x):
    """Return exp(2 pi i x)."""
    return mp.expjpi(2 * x)


def report(label, errors, tolerance):
    worst = max(errors)
    if not mp.isfinite(worst) or worst > mp.mpf(tolerance):
        raise ArithmeticError(f"{label} failed with maximum error {worst}")
    print(f"{label:<38} {mp.nstr(worst, 5):>12}")


def ewald(u, R, cutoff):
    """Periodize the Gaussian times a constant and a simple pole."""
    def term(x):
        return mp.exp(-mp.pi * x**2 / R) * (
            1 / (2 * mp.sqrt(R)) + mp.j / (2 * mp.pi * x)
        )

    return mp.fsum(term(u + k) for k in range(-cutoff, cutoff + 1))


def window(x, K):
    """Gaussian smoothing of the interval [-1,1]."""
    a = K * mp.sqrt(mp.pi)
    return (mp.erf(a * (x + 1)) - mp.erf(a * (x - 1))) / 2


def mask(x, K):
    return window(x, K) - window(2 * x, K)


def coefficients(x, K, D, J):
    """Half-frequency expansion, omitting the reciprocal 1/(2 pi i h)."""
    for j in range(-J, J):
        h = j + mp.mpf("0.5")
        v = h / D
        c = mp.exp(-mp.pi * (v / K) ** 2) * (e(v) - e(-v))
        yield h, c * (e(v * x) - e(2 * v * x))


def inverse_difference(h, tau):
    """Continuation of tau/(e(h tau)-1) to tau=0 for nonzero h."""
    if tau == 0:
        return 1 / (2 * mp.pi * mp.j * h)
    return tau / mp.expm1(2 * mp.pi * mp.j * h * tau)


def geometric_checks():
    half_errors, signed_errors = [], []
    D = 3
    for P in (5, 11):
        tau = mp.mpf(1) / P
        for j in range(-P, P):
            h = j + mp.mpf("0.5")
            rhs = -mp.fsum(e(h * k / P) for k in range(P)) / (2 * P)
            half_errors.append(abs(inverse_difference(h, tau) - rhs))

            r = (2 * j + 1) * P
            for x in (mp.mpf("-0.71"), mp.mpf("0.32"), mp.mpf(0)):
                z = e(x / (2 * D * P))
                # (z^r - z^(2r))/(z - 1) continues to -r at z=1.
                lhs = -r if x == 0 else (e(h * x / D) - e(2 * h * x / D)) / (z - 1)
                rhs = -mp.sign(r) * mp.fsum(
                    z**k for k in range(min(r, 2 * r), max(r, 2 * r))
                )
                signed_errors.append(abs(lhs - rhs))
    report("Half-integer geometric sum", half_errors, "1e-95")
    report("Signed geometric sum", signed_errors, "1e-95")


def extrapolate_zero(nodes, values):
    """Evaluate the interpolating polynomial at zero by the Lagrange formula."""
    weights = [
        mp.fprod(b / (b - a) for b in nodes if b != a)
        for a in nodes
    ]
    return mp.fsum(w * v for w, v in zip(weights, values))


def extrapolation_checks(K, D, J, R):
    # The scales and normalized coordinates differ in the two factors.
    pairs = [(mp.mpf("0.49"), mp.mpf("0.125")),
             (mp.mpf("-0.57"), mp.mpf("2"))]
    rows = [(x, sigma, list(coefficients(x, K, D, J))) for x, sigma in pairs]
    constant = 1 / (2 * mp.sqrt(R))

    def product(tau):
        # At nonzero nodes use the compact quotients. Their expanded finite
        # sums are tested separately above, with smaller denominators.
        terms = []
        for x, sigma, row in rows:
            fourier = mp.fsum(c * inverse_difference(h, tau) for h, c in row)
            bracket = constant - inverse_difference(x, tau / (2 * D)) / sigma
            terms.append(fourier * bracket)
        return mp.fprod(terms)

    target = mp.fprod(
        mask(x, K) * (constant + mp.j / (2 * mp.pi * sigma * x))
        for x, sigma in pairs
    )
    nodes = [mp.mpf(1) / (4096 + j) for j in range(13)]
    estimate = extrapolate_zero(nodes, [product(t) for t in nodes])
    report("Shared reciprocal extrapolation", [abs(estimate - target)], "1e-25")

    # Extrapolate the combined damped product on an independent grid.
    norm2 = mp.fsum(x**2 for x, _ in pairs)
    nodes = [2 + mp.mpf(j) / 32 for j in range(65)]
    values = [estimate * mp.exp(-mp.pi * lam * norm2) for lam in nodes]
    restored = extrapolate_zero(nodes, values)
    report("Damping extrapolation", [abs(restored - estimate)], "1e-25")
    report("Both extrapolations combined", [abs(restored - target)], "1e-25")


def main():
    # Guard digits are needed for extrapolation from closely spaced nodes.
    mp.dps = 130
    K, D, J, R = 3, 12, 240, 32
    print("Check                                    Max error")
    us = [mp.mpf(s) for s in ("-1.37", "-0.5", "0.000001", "0.17", "0.999")]
    report("Periodized reciprocal", [
        abs(ewald(u, R, 60) - 1 / (1 - e(u))) for u in us
    ], "1e-40")
    xs = [mp.mpf(s) for s in ("-1.12", "-0.49", "0", "0.0001", "0.69", "2.25")]
    report("Half-frequency mask", [
        abs(mp.fsum(c / (2 * mp.pi * mp.j * h)
                    for h, c in coefficients(x, K, D, J)) - mask(x, K))
        for x in xs
    ], "1e-50")
    geometric_checks()
    extrapolation_checks(K, D, J, R)
    print("All numerical checks passed.")


if __name__ == "__main__":
    main()
