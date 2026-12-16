"""Verify the finite prime graph code in prime_graph_states.tex (Python 3.10+)."""

from collections import Counter
from math import isqrt

OUTPUTS = 15
PRIMES = (1009, 1409, 1721, 1453, 1657, 1373, 1201, 1049, 1033,
          1873, 1601, 1933, 1493, 1301, 1621, 1489, 1061)


def main():
    assert len(set(PRIMES)) == len(PRIMES)
    for p in PRIMES:
        assert p % 4 == 1 and all(p % j for j in range(2, isqrt(p) + 1))
    rows = [sum((pow(q, (p - 1) // 2, p) == p - 1) << j
                for j, q in enumerate(PRIMES)) for p in PRIMES]
    for i, row in enumerate(rows):
        assert not (row >> i & 1)
        for j, other in enumerate(rows):
            assert row >> j & 1 == other >> i & 1
    output_mask = (1 << OUTPUTS) - 1
    histogram = Counter()
    image = 0
    logical_minimum = OUTPUTS + 1
    for step in range(1, 1 << len(PRIMES)):
        # Successive Gray words differ at the index of the lowest set bit.
        vector = step ^ (step >> 1)
        image ^= rows[(step & -step).bit_length() - 1]
        support = vector | image
        weight = (support & output_mask).bit_count()
        histogram[weight] += 1
        if support >> OUTPUTS:
            logical_minimum = min(logical_minimum, weight)
    assert sum(histogram.values()) == 131071
    assert min(histogram) == logical_minimum == 4
    assert rows[4] == sum(1 << j for j in (8, 10, 12, 15, 16))
    print("Nonidentity graph stabilizers:", sum(histogram.values()))
    print("Output weight histogram:", dict(sorted(histogram.items())))
    print("Minimum pure weight:", min(histogram))
    print("Minimum weight with nonidentity reference part:", logical_minimum)
    print("Exact code parameters: [[15, 2, 4]]")


if __name__ == "__main__":
    main()
