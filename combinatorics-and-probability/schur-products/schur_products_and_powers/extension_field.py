"""Exact small extension-field checks for the Schur-power theorem.

Elements of F4 are polynomials of degree below two encoded in two bits.
The defining relation is alpha^2 + alpha + 1 = 0.
"""
from itertools import product


def multiply(left, right):
    value = 0
    while right:
        if right & 1:
            value ^= left
        right >>= 1
        left <<= 1
        if left & 4:
            left ^= 7
    return value


def power(value, degree):
    result = 1
    for _ in range(degree):
        result = multiply(result, value)
    return result


def trace(value):
    result = value ^ multiply(value, value)
    assert result in (0, 1)
    return result


def check_degree(degree, expected):
    inputs = list(product(range(4), repeat=2))
    evaluations = [
        tuple(multiply(power(x, j), power(y, degree - j)) for x, y in inputs)
        for j in range(degree + 1)
    ]
    words = set()
    for coefficients in product(range(4), repeat=degree + 1):
        word = [0] * len(inputs)
        for coefficient, monomial in zip(coefficients, evaluations):
            for index, value in enumerate(monomial):
                word[index] ^= multiply(coefficient, value)
        words.add(tuple(word))
    traces = {tuple(map(trace, word)) for word in words}
    minimum_weight = min(sum(x != 0 for x in word) for word in words if any(word))
    actual = len(words), len(traces), minimum_weight
    assert actual == expected, (degree, actual, expected)
    print(f"degree {degree}: {len(words)} evaluation words, {len(traces)} trace words,"
          f" minimum weight {minimum_weight}/16")


if __name__ == "__main__":
    for degree, expected in [(2, (64, 64, 9)), (3, (256, 16, 6)), (4, (1024, 1024, 3))]:
        check_degree(degree, expected)

