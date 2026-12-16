"""Rational certificate for the decimal inequalities in the three-coordinate paper."""
from fractions import Fraction as F


def reduced_log(x, n=28):
    """Enclose ln(x) on [1,2] using twice the atanh series."""
    if not 1 <= x <= 2:
        raise ValueError("expected a reduced argument")
    z = (x - 1) / (x + 1)
    lo = 2 * sum(z ** (2 * i + 1) / (2 * i + 1) for i in range(n))
    return lo, lo + 2 * z ** (2 * n + 1) / ((2 * n + 1) * (1 - z**2))


def log_interval(x):
    x = F(x)
    if x <= 0:
        raise ValueError("logarithm requires a positive argument")
    if x < 1:
        low, high = log_interval(1 / x)
        return -high, -low
    power = 0
    while x > 2:
        power += 1
        x /= 2
    return tuple(a + power * b for a, b in zip(reduced_log(x), reduced_log(F(2))))


def check():
    if not __debug__:
        raise RuntimeError("Run without -O")
    s0, s1, s2, q = map(F, (".53", ".61", ".619", ".39"))
    t0, t1, t2 = map(F, (".61", ".9821", "2.56"))
    l0, l1, l2 = map(F, ("-.49430", "-.01807", ".94000"))
    for t, lower in zip((t0, t1, t2), (l0, l1, l2)):
        assert log_interval(t)[0] >= lower
    assert (l2 - t2 + 1, t2 - t0, t2 - t1, l0 - l2, l1 - l2) == tuple(
        map(F, ("-.62", "1.95", "1.5779", "-1.43430", "-.95807"))
    )
    assert t2 - t1 > (l2 - l1) * (1 + s2)
    for s, bound in zip((s0, s1, s2), (".03348", ".00022", ".00408")):
        a = s * q
        g = (s*s*l0 + a*(2*s-a)*(l1-l2) + (1-s*s)*l2
             - s*t0 - a*t1 - (1-s-a)*t2 + 1)
        f = F(".298") + min(0, s - s1)
        assert g + s*s*(F(".688") - q) - f > F(bound)
        assert s * (t2 - t1 - (1 + 2*(l2-l1)*(1-q))*s) > F(".14")
    tau_hi = F(".618034")
    assert tau_hi*tau_hi + tau_hi > 1 and tau_hi < s2
    assert (1 - s1 / tau_hi) * log_interval(20_000_000_000)[1] < F(".30834")
    error = F(3, 9_000_000_000)
    base = F(".298") + F(".00022") - error
    assert base + F(".14") * (1 - s0 - q) > F(".30834")
    k = F(".2")
    for x, y, a, b, tangent, slope in (
        (t1, t2, l1, l2, F("1.29768"), ".087"),
        (t2, t1, l2, l1, F("2.24442"), ".060"),
    ):
        assert (1-k)*x + k*y == tangent
        assert log_interval(tangent)[0] - (1-k)*a - k*b > F(slope)
    assert F(".087") + F(".060") == F(".147")
    assert F(".087") > F(".147") * q
    assert k*(t2-t1)/s1 + (1-k)*(l2-l1)*(1+s1**2) < t2-t1
    gain = 2 * F(".147") * (s1*q)**2
    assert gain < F(".14")
    assert base + s1*gain > F(".30834")
    print("All rational bounds passed for N <= 20,000,000,000.")


if __name__ == "__main__":
    check()
