#!/usr/bin/env python3
"""Exact finite checks accompanying the paper. Run with Python 3.8 or newer."""

from fractions import Fraction
from itertools import product


def check(condition, message):
    if not condition:
        raise AssertionError(message)


def flipped(index, target, controls=()):
    """Basis index after X, CNOT, or a multiple-control X."""
    if all((index >> bit) & 1 for bit in controls):
        return index ^ (1 << target)
    return index


class ExactState:
    """Real amplitude vector stored as integers times 2^(-hadamards/2)."""

    def __init__(self, qubits):
        self.amplitudes = [1] + [0] * ((1 << qubits) - 1)
        self.hadamards = 0

    def h(self, target):
        mask = 1 << target
        for i in range(len(self.amplitudes)):
            if not i & mask:
                a, b = self.amplitudes[i], self.amplitudes[i | mask]
                self.amplitudes[i] = a + b
                self.amplitudes[i | mask] = a - b
        self.hadamards += 1

    def x(self, target, controls=()):
        check(target not in controls, "target also appears as control")
        old = self.amplitudes[:]
        for i, value in enumerate(old):
            self.amplitudes[flipped(i, target, controls)] = value

    def accepted_table(self, labels, output):
        """Joint mass of final label bits and acceptance (output = 1)."""
        denominator = 1 << self.hadamards
        check(sum(a * a for a in self.amplitudes) == denominator,
              "circuit did not preserve total probability")
        table = {bits: Fraction(0) for bits in product((0, 1), repeat=len(labels))}
        for index, amplitude in enumerate(self.amplitudes):
            if (index >> output) & 1:
                key = tuple((index >> bit) & 1 for bit in labels)
                table[key] += Fraction(amplitude * amplitude, denominator)
        return table


def reduce_to_field(value, prime):
    value = Fraction(value)
    if prime is None:
        return value
    return value.numerator * pow(value.denominator, -1, prime) % prime


def multilinear_value(table, point, prime):
    """Evaluate the unique multilinear extension from its Boolean truth table."""
    total = 0
    for bits, value in table.items():
        term = reduce_to_field(value, prime)
        for bit, coordinate in zip(bits, point):
            term *= coordinate if bit else 1 - coordinate
        total += term
    return reduce_to_field(total, prime)


def coefficients(table, history=(), prime=None):
    """Coefficients (constant, linear) of the next honest sum-check message."""
    remaining = len(next(iter(table))) - len(history) - 1
    check(remaining >= 0, "no sum-check round remains")
    endpoint_sums = []
    for endpoint in (0, 1):
        total = 0
        for tail in product((0, 1), repeat=remaining):
            total += multilinear_value(table, history + (endpoint,) + tail, prime)
        endpoint_sums.append(reduce_to_field(total, prime))
    left, right = endpoint_sums
    return left, reduce_to_field(right - left, prime)


def check_and():
    state = ExactState(3)
    state.h(0)
    state.h(1)
    state.x(2, controls=(0, 1))
    table = state.accepted_table((0, 1), 2)
    check(all(value == Fraction(x * y, 4) for (x, y), value in table.items()),
          "AND circuit path table mismatch")
    for prime in (None, 101):
        def change_field(value):
            return reduce_to_field(value, prime)

        first = coefficients(table, prime=prime)
        check(first == (0, change_field(Fraction(1, 4))), "incorrect first AND message")
        challenges = (Fraction(-2, 3), 0, 1, 2, 3) if prime is None else range(prime)
        for r in challenges:
            second = coefficients(table, (r,), prime)
            check(second == (0, change_field(Fraction(r, 4))), "incorrect second AND message")
        check(coefficients(table, (0,), prime) == (0, 0) and first != (0, 0),
              "expected zero child and nonzero parent")
    print("AND: exact mass = 1/4; Q1(t) = t/4, Q2(t; r) = r*t/4.")
    print("     Checked over the rationals and at every r in F_101.")


def check_xor_and():
    state = ExactState(4)
    for wire in range(3):
        state.h(wire)
    state.x(1, controls=(0,))
    state.x(3, controls=(1, 2))
    state.x(1, controls=(0,))  # Restore the original history labels x, y, z.
    table = state.accepted_table((0, 1, 2), 3)
    check(all(value == Fraction((x ^ y) * z, 8) for (x, y, z), value in table.items()),
          "XOR-AND circuit path table mismatch")
    prime = 101
    half = pow(2, -1, prime)
    parents = [coefficients(table, (a,), prime) for a in (2, 3)]
    children = [coefficients(table, (a, half), prime) for a in (2, 3)]
    for a, parent in zip((2, 3), parents):
        expected = (Fraction(a, 8), Fraction(1 - 2 * a, 8))
        check(parent == tuple(reduce_to_field(c, prime) for c in expected), "bad parent")
    check(parents[0] != parents[1], "expected distinct parents")
    check(children[0] == children[1] == (0, pow(16, -1, prime)), "expected child collision")
    print(f"XOR-AND over F_101: histories (2,{half}) and (3,{half}); "
          f"parents {parents[0]}, {parents[1]}; common child {children[0]}.")


def check_walsh_and_equality():
    for width in range(1, 7):
        count = 1 << width
        rows = []
        for x in range(count):
            prefix = 0
            for i in range(width):
                if (x >> i) & 1:
                    prefix = flipped(prefix, i)
            row = []
            for y in range(count):
                index = prefix
                equality_index = prefix
                for i in range(width):
                    if (y >> i) & 1:
                        index = flipped(index, width, controls=(i,))
                    else:
                        equality_index = flipped(equality_index, i)
                # Equality: X on the zero bits of y, then an all-ones test.
                equality_index = flipped(equality_index, width, controls=range(width))
                equality_output = (equality_index >> width) & 1
                check(equality_output == int(x == y), "equality circuit mismatch")
                measured = (index >> width) & 1
                expected = bin(x & y).count("1") % 2
                check(measured == expected, "parity circuit mismatch")
                row.append(1 - 2 * measured)
            rows.append(row)
        for i, row in enumerate(rows):
            for j, other in enumerate(rows):
                dot = sum(a * b for a, b in zip(row, other))
                check(dot == (count if i == j else 0), "Walsh rows not orthogonal")
    print("Inner-product and equality circuits: all input pairs for n = 1,...,6 passed.")
    print("Walsh matrices: exact H H^T = 2^n I through dimension 64.")


def check_majority():
    def majority(p):
        return p ** 3 + 3 * p ** 2 * (1 - p)

    low, high = map(majority, (Fraction(1, 3), Fraction(2, 3)))
    error = Fraction(1, 6)
    check((low, high) == (Fraction(7, 27), Fraction(20, 27)), "incorrect majority probabilities")
    check((low + error, high - error) == (Fraction(23, 54), Fraction(31, 54)), "incorrect margins")
    check(low + error < Fraction(1, 2) < high - error, "threshold ambiguous")
    print(f"Majority of three: no <= {low}, yes >= {high}; estimates split at "
          f"{low + error} < 1/2 < {high - error}.")


def check_fixed_challenge():
    # One-variable sum-check, public deterministic challenge r. Choose a
    # degree-one perturbation h(t) = t-r. It passes the final check at r.
    # The endpoint sum changes by 1-2r unless r=1/2; handle that exception
    # explicitly, since midpoint quadrature integrates every affine polynomial.
    prime = 101
    exposed = 0
    for r in range(prime):
        def honest(t):
            return t % prime

        def forged(t):
            return (honest(t) + t - r) % prime

        claimed = (forged(0) + forged(1)) % prime
        check(forged(r) == honest(r), "fixed point failed")
        check((claimed != 1) == ((2 * r) % prime != 1), "incorrect exceptional midpoint")
        exposed += int(claimed != 1)
    print(f"Public fixed challenge, affine one-round example: false endpoint sum passes "
          f"at {exposed}/101 challenge choices (each has its own forged message).")
    half = pow(2, -1, prime)
    for a, b in product(range(prime), repeat=2):
        endpoint_sum = (a + a + b) % prime   # (a + b*t) at 0 and 1.
        check(endpoint_sum == 2 * (a + b * half) % prime, "affine midpoint identity failed")

    def forged_quadratic(t):
        return (t + t * (t - half)) % prime

    check(forged_quadratic(half) == half, "quadratic midpoint test failed")
    check((forged_quadratic(0) + forged_quadratic(1)) % prime != 1, "expected false sum")
    print("Midpoint: exact for every affine message over F_101; a quadratic forgery passes.")


def check_interference():
    state = ExactState(1)
    state.h(0)
    state.h(0)
    check(state.accepted_table((), 0)[()] == 0, "H squared should never output one")
    # Both Hadamard choices lead to final bit one with amplitude (-1)^x/2.
    signs = {bits: Fraction((-1) ** sum(bits), 4)
             for bits in product((0, 1), repeat=2)}
    check(sum(signs.values()) == 0, "doubled path sum failed to cancel")
    for r in range(101):
        scale = reduce_to_field(Fraction(1 - 2 * r, 4), 101)
        check(coefficients(signs, (r,), 101) == (scale, -2 * scale % 101),
              "interfering Hadamard paths have incorrect honest coefficients")
    print("Two Hadamards: zero output-one probability and challenge-dependent path messages.")


def check_adjoint_copy():
    # All gates in this alphabet are their own inverses.
    def apply(state, gate):
        if gate == "H0":
            state.h(0)
        elif gate == "H1":
            state.h(1)
        elif gate == "X1":
            state.x(1)
        else:
            state.x(1, controls=(0,))

    alphabet = ("H0", "H1", "X1", "CNOT")
    count = 0
    for length in range(5):
        for gates in product(alphabet, repeat=length):
            data = ExactState(2)
            copied = ExactState(3)
            for gate in gates:
                apply(data, gate)
                apply(copied, gate)
            probability = data.accepted_table((), 0)[()]
            copied.x(2, controls=(0,))
            for gate in reversed(gates):
                apply(copied, gate)
            copied.x(2)
            check(copied.hadamards == 2 * data.hadamards, "unexpected amplitude scaling")
            amplitude = Fraction(copied.amplitudes[0], 1 << data.hadamards)
            check(amplitude == probability, "adjoint-and-copy identity failed")
            count += 1
    print(f"Adjoint-and-copy identity: exact agreement on {count} two-qubit gate sequences.")


if __name__ == "__main__":
    check_and()
    check_xor_and()
    check_interference()
    check_adjoint_copy()
    check_walsh_and_equality()
    check_majority()
    check_fixed_challenge()
    print("All exact checks passed.")
