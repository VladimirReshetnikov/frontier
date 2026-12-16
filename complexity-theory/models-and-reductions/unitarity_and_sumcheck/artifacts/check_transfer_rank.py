#!/usr/bin/env python3
"""Check the cut matrices of the reversible parity circuits in the paper.

No third-party packages are required. All verification uses integer or
rational arithmetic. Small sizes illustrate the general proof.
"""

from fractions import Fraction


def execute_circuit(width, x, y):
    """Execute each X and CNOT in order on a classical basis assignment."""
    data = [0] * width
    output = 0
    for wire in range(width):
        if (x >> wire) & 1:
            data[wire] ^= 1
    for wire in range(width):
        if (y >> wire) & 1:
            output ^= data[wire]
    return output


def rational_rank(matrix):
    rows = [[Fraction(value) for value in row] for row in matrix]
    pivot = 0
    for col in range(len(rows[0])):
        chosen = next((i for i in range(pivot, len(rows)) if rows[i][col]), None)
        if chosen is None:
            continue
        rows[pivot], rows[chosen] = rows[chosen], rows[pivot]
        for i in range(pivot + 1, len(rows)):
            factor = rows[i][col] / rows[pivot][col]
            if factor:
                for j in range(col, len(rows[i])):
                    rows[i][j] -= factor * rows[pivot][j]
        pivot += 1
        if pivot == len(rows):
            break
    return pivot


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def ceiling(q):
    return -(-q.numerator // q.denominator)


def main():
    epsilon = Fraction(1, 6)
    print("bits  cut size  exact rank  rank lower bound at error 1/6")
    for width in range(1, 6):
        size = 2**width
        values = [[execute_circuit(width, x, y) for y in range(size)]
                  for x in range(size)]
        signs = [[1 - 2 * value for value in row] for row in values]
        for x in range(size):
            for y in range(size):
                assert values[x][y] == (x & y).bit_count() % 2
                assert dot(signs[x], signs[y]) == (size if x == y else 0)
        rank = rational_rank(values)
        assert rank == size - 1
        lower = ceiling((1 - 4 * epsilon**2) * size - 1)
        print(f"{width:4}  {size:8}  {rank:10}  {lower:29}")


if __name__ == "__main__":
    main()
