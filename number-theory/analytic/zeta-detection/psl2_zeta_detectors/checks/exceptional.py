"""Compute exact spectral-coverage thresholds in the finite exceptional range.

Run with Python 3.10 or later. The input is the ordinary character table of
PSL(2,q) for q = 3 mod 4 and Dickson's subgroup list. The order averages below
also work in characteristic three, because the unipotent classes are interchanged
by inversion. Every subgroup contains as many elements of one class as the other.

Only subgroups of order greater than (q+1)/2 can improve on the rich torus Tn.
For q = 19 the only order-12 subgroup type is A4. There is no proper subfield,
12 divides none of 18, 20, 171 (the normalizers and Borel orders), and every
order-12 subgroup of A5 is A4.
"""
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations
from math import gcd


def divisors(n):
    return [d for d in range(1, n + 1) if n % d == 0]


def phi(n):
    return sum(gcd(n, i) == 1 for i in range(n))


def mobius(n):
    if n == 1:
        return 1
    return -sum(mobius(d) for d in divisors(n) if d < n)


def ramanujan_mean(n, i):
    """Average of exp(2*pi*sqrt(-1)*i*j/n) over j coprime to n."""
    total = sum(d * mobius(n // d) for d in divisors(gcd(i, n)))
    return Fraction(total, phi(n))


def cyclic_counts(n):
    return Counter(n // gcd(i, n) for i in range(n))


@dataclass(frozen=True)
class Character:
    kind: str
    degree: int
    parameter: int = 0


def character_table(q):
    split_order = (q - 1) // 2
    nonsplit_order = (q + 1) // 2
    rows = {"1": Character("1", 1), "St": Character("St", q)}
    for i in range(1, (split_order + 1) // 2):
        rows[f"P{i}"] = Character("P", q + 1, i)
    for i in range(1, nonsplit_order // 2):
        rows[f"C{i}"] = Character("C", q - 1, i)
    rows["E+"] = rows["E-"] = Character("E", split_order, nonsplit_order // 2)
    return rows


def order_average(q, p, row, n):
    """Character mean on generators of a cyclic subgroup of order n."""
    if n == 1:
        return Fraction(row.degree)
    if row.kind == "1":
        return Fraction(1)
    if n == p:
        return {"P": 1, "C": -1, "E": Fraction(-1, 2), "St": 0}[row.kind]

    split = ((q - 1) // 2) % n == 0
    assert split or ((q + 1) // 2) % n == 0
    if row.kind == "St":
        return 1 if split else -1
    if split != (row.kind == "P"):
        return 0
    factor = {"P": 2, "C": -2, "E": -1}[row.kind]
    return factor * ramanujan_mean(n, row.parameter)


def candidate_counts(q, p):
    """Element-order counts for the rich torus and all potentially better types."""
    a, b = (q - 1) // 2, (q + 1) // 2
    groups = {"Tn": cyclic_counts(b)}
    if q == 3:
        groups["V4"] = {1: 1, 2: 3}
        groups["U"] = {1: 1, 3: 2}
        return groups

    for c in divisors(a):
        counts = Counter({1: 1, p: q - 1})
        for n, count in cyclic_counts(c).items():
            if n != 1:
                counts[n] += q * count
        groups[f"U:{c}"] = counts

    for name, n in [("Ns", a), ("Nn", b)]:
        counts = cyclic_counts(n)
        counts[2] += n
        groups[name] = counts

    exceptions = [
        ("A4", True, {1: 1, 2: 3, 3: 8}),
        ("S4", q % 8 in (1, 7), {1: 1, 2: 9, 3: 8, 4: 6}),
        ("A5", q % 5 in (0, 1, 4), {1: 1, 2: 15, 3: 20, 5: 24}),
    ]
    for name, exists, counts in exceptions:
        if exists and sum(counts.values()) > b:
            groups[name] = counts
    return groups


def shortest_cover(eligible, rows):
    for size in range(1, len(eligible) + 1):
        for family in combinations(sorted(eligible), size):
            coverage = set.union(*(eligible[name] for name in family))
            if coverage == set(rows):
                return family
    raise AssertionError("The candidate family misses a character")


def calculate(q, p):
    rows = character_table(q)
    sizes = {}
    fixed = {}
    for group, counts in candidate_counts(q, p).items():
        sizes[group] = sum(counts.values())
        fixed[group] = set()
        for name, character in rows.items():
            total = sum(count * order_average(q, p, character, n)
                        for n, count in counts.items())
            dimension = Fraction(total, sizes[group])
            assert dimension.denominator == 1 and dimension >= 0
            if dimension:
                fixed[group].add(name)

    best = {
        row: max(size for group, size in sizes.items() if row in fixed[group])
        for row in rows
    }
    threshold = min(best.values())
    eligible = {group: fixed[group] for group in sizes if sizes[group] >= threshold}
    family = shortest_cover(eligible, rows)
    witnesses = [row for row in rows if best[row] == threshold]
    degree = q * (q*q - 1) // (2 * threshold)
    return threshold, degree, family, witnesses


def prime_power_base(q):
    p = min(d for d in divisors(q) if d > 1)
    remainder = q
    while remainder % p == 0:
        remainder //= p
    return p if remainder == 1 else None


if __name__ == "__main__":
    print("q  threshold  maximum-degree  smallest-family  limiting-rows")
    for q in range(3, 120, 4):
        p = prime_power_base(q)
        if p is None:
            continue
        threshold, degree, family, witnesses = calculate(q, p)
        expected = {3: 3, 11: 12, 19: 12}.get(q, (q + 1) // 2)
        assert threshold == expected
        print(q, threshold, degree, ",".join(family), ",".join(witnesses))
