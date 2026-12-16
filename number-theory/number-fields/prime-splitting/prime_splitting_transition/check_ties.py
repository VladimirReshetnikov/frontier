"""Tied minimum checks. Exact coupling arithmetic, then numerical gamma tails."""
from fractions import Fraction as F
from math import log


def check_sandwich():
    cases = 0
    for d in (F(1, 2), F(1, 9), F(1, 100)):
        weights = [F(1, 4), F(1, 4), F(1, 2)]
        law = [weights[0] * (1 - d), weights[1] * (1 + d),
               weights[2] * (1 - d / 2)]
        accepted = [p / ((1 + d) * w) for p, w in zip(law, weights)]
        assert all((1 - d) / (1 + d) <= q <= 1 for q in accepted)
        residual = 1 - sum(law)
        extra = residual / ((1 + d) - sum(law))
        assert 0 <= extra <= 1
        color = [(1 + d) * w * q for w, q in zip(weights, accepted)]
        erased = ((1 + d) - sum(color)) * extra
        assert color == law and erased == residual and sum(color) + erased == 1
        cases += 1
    return cases


def log_tail(a, t):
    # S_{a+1}(t). Sum downward from the largest term, in the outer tail.
    from math import lgamma
    assert t > a
    term = series = 1.0
    for j in range(a, 0, -1):
        term *= j / t
        series += term
        if term < 1e-18:
            break
    return -t + a * log(t) - lgamma(a + 1) + log(series)


def quantile(a, r):
    lo, hi = float(a), 2.0 * (a + r)
    assert log_tail(a, hi) < -r * log(2)
    for _ in range(65):
        mid = (lo + hi) / 2
        if log_tail(a, mid) < -r * log(2):
            hi = mid
        else:
            lo = mid
    return hi


def check_tails():
    worst = 0.0
    for r in (128, 512, 2048):
        for m in (1, 7, r, r * r):
            a = m - 1
            u = quantile(a, r)
            h = 1 - a / u
            assert u >= r * log(2) - 1e-8
            assert 0 < u * h * h <= 2 * r * log(2) + 1e-7
            for x in (-2, -1, 0, 1, 2):
                t = u + x / h
                err = abs(log_tail(a, t) + r * log(2) + x)
                worst = max(worst, err)
                assert err < 5 / r
                for k in (1, 2, 4):
                    assert log_tail(a, 2**k * t) - log_tail(a, t) <= -k * t * (1 - log(2)) + 1e-7
    return worst


if __name__ == "__main__":
    print("Exact thinning checks:", check_sandwich())
    print("Largest numerical log-tail error:", check_tails())
