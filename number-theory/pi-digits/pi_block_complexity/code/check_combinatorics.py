#!/usr/bin/env python3
"""Exact finite checks for repetition and predictor-state deductions.

Python 3.10+, no third-party dependencies. Run without -O.
The checks do not verify any Diophantine or infinite asymptotic theorem.
"""
from itertools import product


def longest_repeat(word):
    """Longest repeated substring, allowing overlapping occurrences."""
    n = len(word)
    best = 0
    for shift in range(1, n):
        run = 0
        for i in range(n - shift):
            run = run + 1 if word[i] == word[i + shift] else 0
            best = max(best, run)
    return best


def word_checks():
    words = blocks = 0
    for size in range(1, 12):
        for word in product(range(2), repeat=size):
            words += 1
            ell = longest_repeat(word)
            t = ell + 1
            for i in range(size):
                for j in range(i + 1, size):
                    distance = 0
                    for length in range(1, size - j + 1):
                        distance += word[i + length - 1] != word[j + length - 1]
                        assert distance >= length // t
                        blocks += 1
            for length in range(1, size + 1):
                first = {}
                second_start = None
                for i in range(size - length + 1):
                    block = word[i:i + length]
                    if block in first:
                        second_start = i + 1  # one-based start
                        break
                    first[block] = i + 1
                assert (ell >= length) == (second_start is not None)
                if second_start is not None:
                    assert second_start <= size - length + 1
    print(f"Binary words of lengths 1..11: {words} words, {blocks} aligned block pairs")
    print("  Hamming lower bound and first-repeat/longest-repeat identities passed")


def machine_checks():
    samples = []
    for size in range(1, 8):
        for word in product(range(2), repeat=size):
            samples.append((word, longest_repeat(word) + 1))
    machines = runs = 0
    for states in range(1, 4):
        for outputs in product(range(2), repeat=states):
            for flat in product(range(states), repeat=2 * states):
                machines += 1
                for word, t in samples:
                    state = 0
                    before = []
                    errors = []
                    for digit in word:
                        before.append(state)
                        errors.append(outputs[state] != digit)
                        state = flat[2 * state + digit]
                    n = len(word)
                    e = sum(errors)
                    lower = n - (e + 1) * t + 1
                    assert len(set(before)) >= lower
                    good_states = [
                        before[i] for i in range(n - t + 1)
                        if not any(errors[i:i + t])
                    ]
                    assert len(good_states) == len(set(good_states))
                    assert len(good_states) >= lower
                    assert states >= lower
                    runs += 1
    print(f"Binary predictors with 1..3 states: {machines} machines, {runs} runs")
    print("  Distinct good-start states and S >= N - (E+1)(ell+1) + 1 passed")


def cylinder_checks():
    trials = 0
    for base in (2, 3, 4):
        for size in range(1, 7):
            denominator = base ** size
            for numerator in range(denominator):
                digits = []
                remainder = numerator
                residues = []
                for _ in range(size):
                    residues.append(remainder)
                    digit, remainder = divmod(base * remainder, denominator)
                    digits.append(digit)
                for i in range(size):
                    for j in range(i + 1, size):
                        length = 0
                        while j + length < size and digits[i + length] == digits[j + length]:
                            length += 1
                        difference = abs(residues[j] - residues[i])
                        circle_numerator = min(difference, denominator - difference)
                        assert circle_numerator * base ** length < denominator
                        trials += 1
    print(f"Exact base-2, base-3, and base-4 cylinder/orbit checks: {trials} pairs")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so assertions remain enabled")
    word_checks()
    machine_checks()
    cylinder_checks()
    print("All finite checks passed.")
