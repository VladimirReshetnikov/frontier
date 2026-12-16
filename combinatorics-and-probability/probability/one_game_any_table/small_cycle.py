"""Compute the exact three-player cycle for the fair die (-1, -1, -1, 3)."""

from fractions import Fraction
from itertools import product
from math import comb


def score_counts(rolls):
    """Map total scores to the number of ordered throws yielding each score."""
    return {
        4 * successes - rolls: comb(rolls, successes) * 3 ** (rolls - successes)
        for successes in range(rolls + 1)
    }


def head_to_head(left, right):
    """Return exact probabilities that left wins, ties, or loses."""
    counts = dict(win=0, tie=0, loss=0)
    for (a, multiplicity_a), (b, multiplicity_b) in product(
        score_counts(left).items(), score_counts(right).items()
    ):
        outcome = "win" if a > b else "loss" if a < b else "tie"
        counts[outcome] += multiplicity_a * multiplicity_b
    total = 4 ** (left + right)
    assert sum(counts.values()) == total
    return {key: Fraction(value, total) for key, value in counts.items()}


if __name__ == "__main__":
    matches = [(1, 2, Fraction(21, 32)), (2, 4, Fraction(1053, 2048)),
               (4, 1, Fraction(37, 64))]
    for left, right, expected in matches:
        probabilities = head_to_head(left, right)
        assert probabilities["win"] == expected > Fraction(1, 2)
        assert probabilities["tie"] == 0
        print(f"{left} rolls versus {right} rolls: win probability {expected}")
