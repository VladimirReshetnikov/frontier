"""Deterministic finite regression checks; no asymptotic-rank computation."""

from copy import deepcopy
from fractions import Fraction
from itertools import product
from pathlib import Path
import random

from certificate_eval import (
    Automaton, Certificate, PrimePowerRing, carry_machine,
    compile_boundary_plan, decode, direct_automaton, direct_product,
    evaluate_automaton_blocked, evaluate_product, permute_axes,
)


ROOT = Path(__file__).resolve().parent


def main():
    rng = random.Random(20261213)
    certificates = [Certificate.load(ROOT / name) for name in
                    ("truncated_rank3.json", "truncated_rank3_rational.json",
                     "xor_rank2.json")]
    counts = {"valid_certificates": len(certificates),
              "exhaustive_rank3_vector_pairs": 0,
              "random_product_cases": 0, "modular_product_cases": 0,
              "automaton_transform_cases": 0,
              "supplied_block_certificate_cases": 0,
              "rational_automaton_cases": 0,
              "prime_power_inverse_cases": 0,
              "axis_permutation_cases": 0, "rejected_invalid_inputs": 0}
    peak_ratio = Fraction(0)

    # A corrupted coefficient must fail exact validation.
    damaged = deepcopy(certificates[0].to_dict())
    damaged["terms"][0]["output"][0] = 2
    try:
        Certificate.from_dict(damaged)
        raise AssertionError("Invalid certificate was accepted.")
    except ValueError:
        counts["rejected_invalid_inputs"] += 1

    # Exhaust every pair of length-two vectors with entries -1,0,1.
    vectors = list(product((-1, 0, 1), repeat=2))
    for left, right in product(vectors, repeat=2):
        expected = [left[0] * right[0],
                    left[0] * right[1] + left[1] * right[0]]
        for cert in certificates[:2]:
            actual, _ = evaluate_product([cert], left, right)
            assert actual == expected
        counts["exhaustive_rank3_vector_pairs"] += 1

    # Mixed tensor types, signed data, empty products and rational rescalings.
    for _ in range(160):
        length = rng.randrange(5)
        factors = [rng.choice(certificates) for _ in range(length)]
        size = 2 ** length
        left = [rng.randrange(-9, 10) for _ in range(size)]
        right = [rng.randrange(-9, 10) for _ in range(size)]
        expected = direct_product(factors, left, right)
        actual, metrics = evaluate_product(factors, left, right)
        assert actual == expected
        assert metrics.peak_array_entries < 6 * size
        peak_ratio = max(peak_ratio, Fraction(metrics.peak_array_entries, size))
        counts["random_product_cases"] += 1

        ring = PrimePowerRing(7, 24)
        residues, modular_metrics = evaluate_product(factors, left, right, ring)
        assert all(abs(value) * 2 < ring.modulus for value in expected)
        assert [ring.centered(value) for value in residues] == expected
        assert modular_metrics.peak_array_entries == metrics.peak_array_entries
        counts["modular_product_cases"] += 1

    # Moduli vary over many precision-doubling chains. Large denominators
    # check that descending residues, rather than their initial residues,
    # are used during Newton lifting.
    for prime in (3, 7, 11):
        for bits in (1, 4, 9, 33, 129):
            ring = PrimePowerRing(prime, bits)
            for _ in range(8):
                denominator = rng.randrange(1, 1 << 150)
                while denominator % prime == 0:
                    denominator += 1
                inverse = ring.inverse(denominator)
                assert denominator * inverse % ring.modulus == 1
                assert inverse == pow(denominator, -1, ring.modulus)
                counts["prime_power_inverse_cases"] += 1

    for action in (lambda: PrimePowerRing(9, 20),
                   lambda: PrimePowerRing(2, 20).convert(Fraction(1, 2)),
                   lambda: evaluate_product([certificates[0]], [1], [2])):
        try:
            action()
            raise AssertionError("Invalid input was accepted.")
        except ValueError:
            counts["rejected_invalid_inputs"] += 1

    for dims, order in (((2, 3, 2), (2, 0, 1)), ((4, 2), (1, 0)),
                        ((), ()), ((2, 2, 2, 2), (3, 1, 0, 2))):
        size = 1
        for d in dims:
            size *= d
        vector = list(range(size))
        moved = permute_axes(vector, dims, order)
        inverse = tuple(order.index(i) for i in range(len(order)))
        restored = permute_axes(moved, tuple(dims[i] for i in order), inverse)
        assert restored == vector
        counts["axis_permutation_cases"] += 1

    # Check ordinary carry semantics independently by actual integer addition.
    machine = carry_machine()
    constrained_machine = carry_machine(True)
    for length in range(4):
        words = [decode(i, (2,) * length) for i in range(2 ** length)]
        numeric = [sum(bit << i for i, bit in enumerate(word)) for word in words]
        for x, y, z in product(range(2 ** length), repeat=3):
            correct_sum = (numeric[x] + numeric[y]) % (2 ** length) == numeric[z]
            assert machine.kernel(words[x], words[y], words[z]) == int(correct_sum)
            carry_bits = [((numeric[x] % (1 << (i + 1))) +
                           (numeric[y] % (1 << (i + 1)))) // (1 << (i + 1))
                          for i in range(length)]
            adjacent = any(a and b for a, b in zip(carry_bits, carry_bits[1:]))
            assert constrained_machine.kernel(words[x], words[y], words[z]) == int(
                correct_sum and not adjacent)

    # Compare whole blocked transforms with direct automaton contraction,
    # both with and without grouping equal block types. Include a remainder
    # block, signed transition matrices and a nontrivial initial/final sum.
    random_matrices = {
        letters: tuple(tuple(rng.randrange(-2, 3) for _ in range(2))
                       for _ in range(2))
        for letters in product(range(2), repeat=3)
    }
    machines = (carry_machine(), carry_machine(True),
                Automaton(2, 2, (1, -1), (2, 1), random_matrices))
    for current in machines:
        for length in range(4):
            size = 2 ** length
            for _ in range(3):
                left = [rng.randrange(-3, 4) for _ in range(size)]
                right = [rng.randrange(-3, 4) for _ in range(size)]
                expected = direct_automaton(current, length, left, right)
                for block_length in (1, 2):
                    plan = compile_boundary_plan(current, length, block_length)
                    actual, _ = evaluate_automaton_blocked(current, plan, left, right)
                    ungrouped, _ = evaluate_automaton_blocked(
                        current, plan, left, right, group_equal=False)
                    assert actual == expected == ungrouped
                    ring = PrimePowerRing(7, 24)
                    residues, _ = evaluate_automaton_blocked(
                        current, plan, left, right, ring=ring)
                    assert all(abs(value) * 2 < ring.modulus for value in expected)
                    assert [ring.centered(value) for value in residues] == expected
                    counts["automaton_transform_cases"] += 1

    plan = compile_boundary_plan(machine, 3, 1)
    left = [2, -1, 3, 0, -2, 4, 1, -3]
    right = [-1, 2, 0, 3, 1, -2, 5, 1]
    supplied, _ = evaluate_automaton_blocked(
        machine, plan, left, right, certificates={(1, 0, 0): certificates[1]})
    assert supplied == direct_automaton(machine, 3, left, right)
    counts["supplied_block_certificate_cases"] += 1
    try:
        evaluate_automaton_blocked(
            machine, plan, left, right, certificates={(1, 0, 0): certificates[2]})
        raise AssertionError("Wrong block target was accepted.")
    except ValueError:
        counts["rejected_invalid_inputs"] += 1

    rational_matrices = {
        letters: tuple(tuple(Fraction(value, 2) for value in row) for row in matrix)
        for letters, matrix in machine.matrices.items()
    }
    rational_machine = Automaton(2, 2, (1, 0), (1, 1), rational_matrices)
    rational_plan = compile_boundary_plan(rational_machine, 3, 2)
    expected = direct_automaton(rational_machine, 3, left, right)
    actual, _ = evaluate_automaton_blocked(rational_machine, rational_plan, left, right)
    assert actual == expected
    ring = PrimePowerRing(7, 24)
    residues, _ = evaluate_automaton_blocked(
        rational_machine, rational_plan, left, right, ring=ring)
    # Transition denominators contribute the known common denominator 2^3.
    assert [ring.centered(8 * value) for value in residues] == [8 * value for value in expected]
    counts["rational_automaton_cases"] += 1

    print("All exact finite checks passed.")
    print("Seed: 20261213")
    for key, value in counts.items():
        print(f"{key}: {value}")
    print(f"maximum logical recursive array entries / N: {peak_ratio} "
          f"= {float(peak_ratio):.6f}")
    print("The <6N metric includes two inputs and the returned output; "
          "it excludes coefficient tables and Python overhead.")
    print("No universal-rank search, asymptotic compiler or runtime benchmark is claimed.")


if __name__ == "__main__":
    main()

