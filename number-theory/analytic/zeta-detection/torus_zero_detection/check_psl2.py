#!/usr/bin/env python3
"""Exact certificate for the small-field spectral bounds and permutation identities.

Run with Python 3.8 or later. Uses only the standard library.
Rows "E" report the equal fixed dimensions of the two conjugate exceptional
characters. A table entry (series, i) uses the i-th power of a faithful parameter.
"""
from fractions import Fraction
from math import gcd, isqrt


def divisors(n):
    return [i for i in range(1, n + 1) if n % i == 0]


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def characteristic(n):
    for p in range(2, n + 1):
        if n % p == 0:
            value = n
            while value % p == 0:
                value //= p
            return p if value == 1 else None
    return None


def phi(n):
    return sum(gcd(i, n) == 1 for i in range(1, n + 1))


def mu(n):
    factors = [d for d in divisors(n) if prime(d)]
    if any(n % (p * p) == 0 for p in factors):
        return 0
    return (-1) ** len(factors)


def cyclic_counts(n):
    return {d: phi(d) for d in divisors(n)}


def subgroups(q):
    """Histogram by element order for T_n and all Dickson candidates above |T_n|."""
    p = characteristic(q)
    assert p is not None and q % 4 == 3
    a = (q - 1) // 2
    b = a + 1
    hist = {'Tn': cyclic_counts(b)}
    for name, order in [('Ns', a), ('Nn', b)]:
        counts = cyclic_counts(order)
        counts[2] = counts.get(2, 0) + order
        hist[name] = counts
    hist['A4'] = {1: 1, 2: 3, 3: 8}
    if q % 8 in (1, 7):
        hist['S4'] = {1: 1, 2: 9, 3: 8, 4: 6}
    if q % 5 in (0, 1, 4):
        hist['A5'] = {1: 1, 2: 15, 3: 20, 5: 24}
    for d in divisors(a):
        counts = {r: q * phi(r) for r in divisors(d) if r > 1}
        counts[1] = 1
        counts[p] = q - 1
        hist['U' + str(d)] = counts
    return hist


def characters(q):
    a = (q - 1) // 2
    b = a + 1
    return ([('1', 0), ('St', 0)]
            + [('P', i) for i in range(1, (a + 1) // 2)]
            + [('C', i) for i in range(1, b // 2)]
            + [('E', b // 2)])


def mean_value(q, row, d):
    """Character averaged over generators of a fixed cyclic group of order d.

    For the exceptional conjugate pair the real part can replace each trace
    under subgroup averaging since each subgroup is closed under inversion.
    """
    a = (q - 1) // 2
    series, i = row
    if d == 1:
        return {'1': 1, 'St': q, 'P': q + 1, 'C': q - 1, 'E': a}[series]
    if series == '1':
        return 1
    if d == characteristic(q):
        return {'St': 0, 'P': 1, 'C': -1, 'E': Fraction(-1, 2)}[series]
    assert a % d == 0 or (a + 1) % d == 0
    split = a % d == 0
    m = d // gcd(d, i)
    r = Fraction(mu(m), phi(m))
    if series == 'St':
        return 1 if split else -1
    if series == 'P':
        return 2 * r if split else 0
    if series == 'C':
        return 0 if split else -2 * r
    return 0 if split else -r


def fixed_dimension(q, row, histogram):
    trace_sum = sum(n * mean_value(q, row, d) for d, n in histogram.items())
    value = Fraction(trace_sum, sum(histogram.values()))
    assert value.denominator == 1 and value >= 0
    return int(value)


def check_small_optima():
    print('q  |Tn|  optimum_h  witness_row  attaining_subgroups')
    # In A4 the action on four points is 1+3, and the regular quotient by V4
    # consists of the three linear characters. Only V4 and G have order >3.
    print('3     2          3  degree 3     C3,V4')
    for q in range(7, 119, 4):
        if characteristic(q) is None:
            continue
        hists = subgroups(q)
        order = {h: sum(c.values()) for h, c in hists.items()}
        rows = characters(q)
        fixed = {row: {h: fixed_dimension(q, row, c) for h, c in hists.items()}
                 for row in rows}
        assert all(counts['Tn'] > 0 for counts in fixed.values())
        # The largest order of an individual subgroup detecting a row.
        best = {row: max(order[h] for h, v in counts.items() if v)
                for row, counts in fixed.items()}
        h = min(best.values())
        b = (q + 1) // 2
        assert h == (12 if q in (11, 19) else b)
        family = (['Nn', 'A4', 'U5'] if q == 11
                  else ['A4'] if q == 19 else ['Tn'])
        assert min(order[name] for name in family) == h
        assert all(any(counts[name] for name in family) for counts in fixed.values())
        row = next(r for r in rows if best[r] == h)
        print(f'{q:<3} {b:>3} {h:>10}  {row[0]}({row[1]})'
              f'         {",".join(family)}')


def whole_group_histogram(q):
    """Each semisimple element lies in a unique maximal torus."""
    a = (q - 1) // 2
    b = a + 1
    p = characteristic(q)
    n = q * a * (q + 1)
    counts = {1: 1, p: q * q - 1}
    for order in [a, b]:
        torus_count = n // (2 * order)
        for r in divisors(order):
            if r != 1:
                counts[r] = torus_count * phi(r)
    assert sum(counts.values()) == n
    return counts


def check_identity(q, coeff, reg_coeff):
    """Test the class sums of the proposed rational permutation identity."""
    if q == 3:
        hist = {'C3': {1: 1, 3: 2}, 'V4': {1: 1, 2: 3}}
    else:
        hist = subgroups(q)
    hist['G'] = whole_group_histogram(q)
    hist['e'] = {1: 1}
    coeff = dict(coeff)
    coeff['e'] = -reg_coeff
    # Dividing the sum of a permutation character on an order-class by |G|
    # gives #{elements of that order in H}/|H|. Cyclic subgroups of each
    # fixed order are conjugate for q=3,11,19. Rational class sums suffice.
    for d in sorted(hist['G']):
        balance = sum(Fraction(c * hist[h].get(d, 0), sum(hist[h].values()))
                      for h, c in coeff.items())
        assert not balance, (q, d, balance)
    print(f'q={q}: identity verified at all element orders '
          + ', '.join(map(str, sorted(hist['G']))))


if __name__ == '__main__':
    check_small_optima()
    print()
    check_identity(3, {'C3': 3, 'V4': 1, 'G': -3}, 1)
    check_identity(11, {'Nn': 10, 'A4': 20, 'U5': 25, 'A5': -40,
                        'U1': -3, 'G': -10}, 2)
    check_identity(19, {'A4': 36, 'U1': 11, 'U9': 9, 'Ns': -18,
                        'U3': -36}, 2)
