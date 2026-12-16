"""Finite examples for joint orders in Section 4 and dual tests in Section 5.

Run with Python 3.10+ and assertions enabled. Field elements use their binary
polynomial coefficients. None denotes the point at infinity.
"""

from math import gcd, lcm


def check_orders():
    for a in range(1, 130):
        for b in range(1, 130):
            exponent = (1 + a + b).bit_length()
            d = gcd(a, pow(a // gcd(a, b), exponent, a))
            e = lcm(a, b) // d
            assert a % d == b % e == 0
            assert gcd(d, e) == 1
    print("Order decomposition passed for 16,641 pairs")


def check_curve(k, modulus, expected_full):
    """Check y^2+y=x^3 over F_(4^k) for two even values of k."""
    q = 4**k
    t = 2**k - 1

    def multiply(x, y):
        z = 0
        while y:
            if y & 1:
                z ^= x
            x <<= 1
            if x >= q:
                x ^= modulus
            y >>= 1
        return z

    table = [[multiply(x, y) for y in range(q)] for x in range(q)]
    inverse = [None] + [table[x].index(1) for x in range(1, q)]

    def square(x):
        return table[x][x]

    omega = next(x for x in range(q) if square(x) ^ x == 1)
    points = {(x, y) for x in range(q) for y in range(q)
              if square(y) ^ y == table[square(x)][x]}
    points.add(None)
    assert len(points) == t*t

    def neg(point):
        return None if point is None else (point[0], point[1] ^ 1)

    def add(p, r):
        if p is None:
            return r
        if r is None:
            return p
        if p == neg(r):
            return None
        x, y = p
        u, v = r
        slope = square(x) if x == u else table[y ^ v][inverse[x ^ u]]
        z = square(slope) ^ x ^ u
        return z, y ^ 1 ^ table[slope][x ^ z]

    def theta(a, p):
        if p is None:
            return None
        x, y = p
        return x ^ a, y ^ table[square(a)][x] ^ omega

    full = 0
    for p in points:
        if p is not None:
            x, y = p
            assert neg(add(p, p)) == (square(square(x)), square(square(y)))
        assert theta(1, theta(omega, p)) == neg(theta(omega, theta(1, p)))
        for a in (1, omega):
            assert theta(a, p) in points and theta(a, theta(a, p)) == neg(p)
        multiple = None
        for order in range(1, t+1):
            multiple = add(p, multiple)
            if multiple is None:
                break
        assert multiple is None and t % order == 0
        if order != t:
            continue
        full += 1
        generators = (p, theta(1, p), theta(omega, p), theta(1, theta(omega, p)))
        span, stack = {None}, [None]
        while stack:
            current = stack.pop()
            for g in generators:
                new = add(g, current)
                if new not in span:
                    span.add(new)
                    stack.append(new)
        assert span == points
    assert full == expected_full
    print(f"F_{q} passed for {len(points)} points including {full} of order {t}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Re-run with assertions enabled")
    check_orders()
    check_curve(2, 0x13, 8)
    check_curve(4, 0x11B, 192)
