"""Verify finite-ring density gap certificates with exact rational arithmetic.

The input constants are the integrated losses and the cutoff weights in the proof.
No floating-point arithmetic is used in either certificate.
"""
from fractions import Fraction

def irreducible_counts(q, cutoff):
    """Counts of monic irreducibles of degree 1 through cutoff over F_q."""
    counts = {}
    for degree in range(1, cutoff + 1):
        lower_terms = sum(d * count for d, count in counts.items() if degree % d == 0)
        count, remainder = divmod(q ** degree - lower_terms, degree)
        assert remainder == 0
        counts[degree] = count
    return counts

def rough_probability(q, cutoff):
    probability = Fraction(1)
    for degree, count in irreducible_counts(q, cutoff).items():
        probability *= (1 - Fraction(1, q ** degree)) ** count
    return probability

def density_gap(residue_orders, cutoff, witness_weight):
    core_probability = Fraction(1)
    error = Fraction(0)
    for q in residue_orders:
        core_probability *= rough_probability(q, cutoff)
        error += Fraction(1, (cutoff + 1) * (q - 1) * q ** cutoff)
    return witness_weight * core_probability - error

def main():
    examples = [
        ("Z/9Z", (3,), 4, Fraction(36, 729), "0.00484131"),
        ("F2 x F2", (2, 2), 13, Fraction(1, 16), "0.00009038"),
    ]
    for name, orders, cutoff, weight, certified in examples:
        value = density_gap(orders, cutoff, weight)
        assert value > Fraction(certified)
        places = 12
        lower = (value.numerator * 10 ** places) // value.denominator
        print(f"{name}, T={cutoff}: gap > {certified}; "
              f"certificate value rounded down is {lower // 10 ** places}."
              f"{lower % 10 ** places:0{places}d}")

if __name__ == "__main__":
    main()
