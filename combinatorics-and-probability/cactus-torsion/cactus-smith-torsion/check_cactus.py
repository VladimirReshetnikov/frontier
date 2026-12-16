#!/usr/bin/env python3
"""Exact Smith forms, small enumerations, and cofactor tests for cactus_phase.tex.
Requires Python 3.9+ and SymPy. Run with python check_cactus.py.
"""
from collections import Counter
from itertools import product
from math import gcd

from sympy import Matrix, ZZ, diag, zeros
from sympy.matrices.normalforms import smith_normal_form


def cyclic_chain(exponent):
    """Variables in block i are the input, y_i, z_i, in that order."""
    size = 3 * exponent
    matrix = zeros(size)
    for offset in range(0, size, 3):
        for row, col in ((0, 0), (0, 1), (1, 0), (1, 2), (2, 1), (2, 2)):
            matrix[offset + row, offset + col] = 1
        if offset + 3 < size:
            matrix[offset + 2, offset + 3] = 1
    return matrix


def realize(parts):
    """Build the optimal connected presentation for the nonempty partition."""
    exponents = sorted(parts, reverse=True)
    matrix = diag(*(cyclic_chain(k) for k in exponents))
    if len(exponents) == 1:
        return matrix
    if exponents[0] == 1:
        matrix = diag(matrix, 1)
        for offset in range(0, 3 * len(exponents), 3):
            matrix[offset, -1] = 1
    else:
        stop = 3 * exponents[0]
        for exponent in exponents[1:]:
            stop += 3 * exponent
            matrix[0, stop - 2] = 1
    return matrix


def parts_of(total, largest=None):
    if total == 0:
        yield ()
        return
    for head in range(min(total, largest or total), 0, -1):
        for tail in parts_of(total - head, head):
            yield (head,) + tail


def smith_factors(matrix):
    smith = smith_normal_form(matrix, domain=ZZ)
    return [abs(int(smith[i, i])) for i in range(min(smith.shape))]


def check_presentations():
    count = 0
    for log_order in range(1, 9):
        for parts in parts_of(log_order):
            matrix = realize(parts)
            factors = smith_factors(matrix)
            assert all(factors)
            assert [n for n in factors if n > 1] == sorted(2**i for i in parts)
            extra = int(len(parts) > 1 and max(parts) == 1)
            assert matrix.rows + matrix.cols == 6 * log_order + 2 * extra
            count += 1
    return count


def check_three_hexagons():
    """Connect the three C6s in a path; vary two bridge ports in the middle."""
    blocks = diag(*(cyclic_chain(1) for _ in range(3)))
    for first_side, second_side in product((0, 1), repeat=2):
        for port1, port2 in product(range(3), repeat=2):
            matrix = blocks.copy()
            if first_side == 0:
                matrix[3 + port1, 0] = 1
            else:
                matrix[0, 3 + port1] = 1
            if second_side == 0:
                matrix[3 + port2, 6] = 1
            else:
                matrix[6, 3 + port2] = 1
            factors = smith_factors(matrix)
            assert (factors[-1] == 8) == (first_side != second_side)
    print('Validated 36 attachment choices for the cyclic equality criterion.')


def check_phases():
    # Enumerate all coordinates on C6; at m=4 the 4096 pairs remain small.
    matrix = cyclic_chain(1)
    for modulus in (2, 3, 4):
        vectors = list(product(range(modulus), repeat=matrix.cols))
        histogram = Counter()
        for vector in vectors:
            image = tuple(int(t) for t in matrix * Matrix(vector))
            for left in vectors:
                residue = sum(x * y for x, y in zip(left, image)) % modulus
                histogram[residue] += 1
        # Integer Fourier inversion grouped by character order, using
        # Ramanujan sums r_d(n) = sum_{j | gcd(n,d)} j mu(d/j).
        from sympy import divisors, mobius
        total = len(vectors) ** 2
        for residue in range(modulus):
            predicted = 0
            for order in divisors(modulus):
                ramanujan = sum(j * mobius(order // j)
                                for j in divisors(gcd(order, residue)))
                predicted += ramanujan * gcd(order, 2) * (total // order**3)
            assert predicted == histogram[residue] * modulus
        print(f'C6 modulo {modulus}: {sorted(histogram.items())}')

    # Both 24-vertex examples have all ordinary Smith factors 1 except
    # their final two. Count kernels from the actual matrices' Smith forms.
    factors_a = smith_factors(realize([2, 2]))
    factors_b = smith_factors(realize([3, 1]))
    from math import prod
    for order in (2, 3, 5, 6, 10, 14, 4):
        orders = [prod(gcd(s, order) for s in factors) for factors in (factors_a, factors_b)]
        if order == 4:
            assert orders == [16, 8]
        else:
            assert orders[0] == orders[1]
    print('24-vertex examples: 16 and 8 primitive kernel numerators mod 4.')


if __name__ == '__main__':
    print(f'Validated exact Smith forms for {check_presentations()} partitions.')
    check_three_hexagons()
    check_phases()
