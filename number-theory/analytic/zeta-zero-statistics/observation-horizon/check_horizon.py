"""Check the two-bit character example using only exact integer arithmetic."""
from fractions import Fraction
from itertools import combinations, product
from math import gcd, isqrt


def is_prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def discrete_logs(q):
    """Return a primitive root and its complete discrete-log table."""
    for g in range(2, q):
        table = {pow(g, k, q): k for k in range(q - 1)}
        if len(table) == q - 1:
            return g, table
    raise ValueError("No generator")


def main():
    moduli = [281, 241]
    test_primes = [2, 3, 5, 7]
    assert all(is_prime(q) for q in moduli)
    tables = [discrete_logs(q) for q in moduli]
    signs = [[(-1) ** (logs[p] % 2) for p in test_primes] for _, logs in tables]
    assert signs == [[1, -1, 1, 1], [1, 1, 1, -1]]
    for q, (root, _), row in zip(moduli, tables, signs):
        print(f"q={q}  generator={root}  Legendre symbols at 2,3,5,7: {row}")
    bits = list(product(range(2), repeat=2))

    def phase(b, n):
        if gcd(n, 281 * 241) > 1:
            return None  # character zero
        total = Fraction(0)
        for bit, q, (_, logs) in zip(b, moduli, tables):
            k = 1 + bit * ((q - 1) // 2)
            assert k % (q - 1) != 0  # primitive at the prime q
            total += Fraction(k * logs[n % q], q - 1)
        return total % 1  # exact argument of chi divided by 2 pi

    assert len({phase(b, -1) for b in bits}) == 1
    for b, c in combinations(bits, 2):
        p = next(p for p in test_primes if phase(b, p) != phase(c, p))
        assert p == (3 if b[0] != c[0] else 7)
        print(f"{b} versus {c}: first differing prime {p}")
    for primes, count in [([2], 1), ([2, 3, 5], 2), ([2, 3, 5, 7], 4)]:
        assert len({tuple(phase(b, p) for p in primes) for b in bits}) == count
    print("Common primitive conductor 67721. Numbers of path-law classes: 1, 2, 4.")


if __name__ == "__main__":
    main()
