"""Independently verify the C3 and D6 inductions on ambient classes of PSL2(p)."""
from fractions import Fraction
from functools import lru_cache
from math import gcd, isqrt


@lru_cache(maxsize=None)
def ramanujan_mean(d):
    """Mean of the primitive d-th roots, mu(d)/phi(d)."""
    n, phi, mu = d, d, 1
    for prime in range(2, isqrt(d)+1):
        if n % prime:
            continue
        n //= prime
        phi -= phi // prime
        mu = -mu
        if n % prime == 0:
            return Fraction(0)
    if n > 1:
        phi -= phi // n
        mu = -mu
    return Fraction(mu, phi)


def harmonic_trace(d):
    return (1 + 2*ramanujan_mean(d) + 2*ramanujan_mean(d // gcd(d, 2))) / 5


def induction(centralizer, group_order, class_sum):
    return Fraction(centralizer * class_sum, group_order)


def profile_L(d):
    return (ramanujan_mean(d//gcd(d, 2)) + ramanujan_mean(d//gcd(d, 3))) / 2


def profile_M(d):
    return sum(ramanujan_mean(d//gcd(d, j)) for j in (2, 3, 4, 5)) / 4


def profile_J(d):
    return (1 + 2 * ramanujan_mean(d)) / 3


def inner_products(profile):
    # The two order-5 classes have the same value in our profiles,
    # so the pair of conjugate degree-3 characters has the same pairing.
    f2, f3, f4, f5 = (profile(d) for d in (2, 3, 4, 5))
    a4 = (
        (1+3*f2+8*f3)/12, (1+3*f2-4*f3)/12, (3-3*f2)/12,
    )
    s4 = (
        (1+9*f2+8*f3+6*f4)/24, (1-3*f2+8*f3-6*f4)/24,
        (2+6*f2-8*f3)/24, (3+3*f2-6*f4)/24, (3-9*f2+6*f4)/24,
    )
    a5 = (
        (1+15*f2+20*f3+24*f5)/60, (3-15*f2+12*f5)/60,
        (4+20*f3-24*f5)/60, (5+15*f2-20*f3)/60,
    )
    return a4, s4, a5


def check_profiles():
    for profile in (profile_L, profile_M, profile_J, harmonic_trace):
        for rows in inner_products(profile):
            assert min(rows) >= 0
            if profile in (profile_M, profile_J):
                assert rows[0] == 0
    assert [profile_L(d) for d in (2, 3, 4, 5)] == [0, Fraction(1,4), Fraction(-1,2), Fraction(-1,4)]


def check_prime(p):
    a, b = (p - 1) // 2, (p + 1) // 2
    order = 2 * a * b * p
    # semisimple classes indexed by a torus element up to inversion.
    classes = [("identity", 1, order), ("unipotent+", p, p), ("unipotent-", p, p)]
    for kind, n in (("split", a), ("nonsplit", b)):
        for j in range(1, n // 2 + 1):
            d = n // gcd(n, j)
            centralizer = n * (2 if d == 2 else 1)
            classes.append((kind, d, centralizer))
    assert sum(order // cent for _, _, cent in classes) == order
    means = {profile: Fraction(0) for profile in (profile_L, profile_M, profile_J, harmonic_trace)}
    for kind, d, cent in classes:
        for profile in means:
            trace = profile(d) if kind in ("split", "nonsplit") else Fraction(1)
            means[profile] += trace / cent
        one = int(d == 1)
        reg = one * order
        c3 = one + 2 * (d == 3)
        reflections = 3 * (d == 2)
        tetra = one + reflections + 8 * (d == 3)
        pi_c = induction(cent, 3, c3)
        pi_d = induction(cent, 6, c3 + reflections)
        sign_d = induction(cent, 6, c3 - reflections)
        pi_a = induction(cent, 12, tetra)
        pi_u = induction(cent, p, one + a * kind.startswith("unipotent"))
        pi_tori = []
        pi_normalizers = []
        for torus_kind, n in (("split", a), ("nonsplit", b)):
            torus_count = one + (kind == torus_kind) * (1 if d == 2 else 2)
            pi_tori.append(induction(cent, n, torus_count))
            pi_normalizers.append(induction(cent, 2*n, torus_count + n*(d == 2)))
        assert 5*pi_c - reg == 4*pi_a + 2*sign_d, (p, kind, d, "C3")
        assert sum(pi_tori)/2 == 1 + Fraction(2, p-1)*(reg-pi_u), (p, kind, d, "tori")
        assert (
            8*(p-1)*pi_d + 3*(p-1) - (p-7)*reg
            == 4*(p-1)*pi_a + 3*(p-1)*sum(pi_normalizers) + 6*pi_u
        ), (p, kind, d, "D6")
    assert means[harmonic_trace] == Fraction(1, 5)
    assert means[profile_J] == Fraction(1, 3)
    if p >= 11:
        assert means[profile_L] == 0
    if p >= 13:
        assert means[profile_M] == 0
    assert (1 + 2*harmonic_trace(3))/3 == Fraction(1, 5)
    return len(classes)


if __name__ == "__main__":
    check_profiles()
    primes = [p for p in range(7, 1001, 2) if all(p % k for k in range(3, isqrt(p)+1, 2))]
    count = sum(check_prime(p) for p in primes)
    print(f"Three identities, the three obstruction profiles and the sharpness witness checked on {count} distinct conjugacy classes across {len(primes)} primes.")
