#!/usr/bin/env python3
"""Exact checks of finite noisy interpolation bounds; standard library only.

Enumerate full affine polynomial spaces over F_2 and F_4, all designs of
length <=3, all transcripts, and all messages. No floating-point checks.
"""
from fractions import Fraction as F
from itertools import product
from math import prod
from pathlib import Path
import json


def mul(a, b, q):
    if q == 2:
        return a & b
    result = 0
    while b:
        if b & 1:
            result ^= a
        b >>= 1
        a <<= 1
        if a & 4:
            a ^= 7  # x^2+x+1
    return result


def frac(x):
    return str(x.numerator) + '/' + str(x.denominator)


def case(q, roots, m, periodic=False):
    normalizer = sum(a*a for a in roots)
    nu = tuple(F(a*a, normalizer) for a in roots)
    overlap = tuple(sum(F(roots[z]*roots[z ^ a], normalizer)
                        for z in range(q)) for a in range(q))
    periods = tuple(a for a in range(q)
                    if all(nu[z ^ a] == nu[z] for z in range(q)))
    messages = list(product(range(q), repeat=2))
    words = list(product(range(q), repeat=m))
    noise_mass = {z: prod((nu[a] for a in z), start=F(1)) for z in words}
    sorted_masses = sorted(noise_mass.values(), reverse=True)
    volume = F(q**m, q**2)
    integer_volume = volume.numerator // volume.denominator
    packing = sum(sorted_masses[:integer_volume], F(0))
    if volume > integer_volume:
        packing += (volume-integer_volume)*sorted_masses[integer_volume]

    # Constants are the exceptional competitors; nonconstant affine maps
    # are exactly uniform, so their pointwise domination constant is 1.
    low = sum((overlap[a]**m for a in range(1, q)), F(0))
    high_count = q*(q-1)
    high = F(0)
    change_of_measure_checks = 0
    for z, mass in noise_mass.items():
        volume_z = F(sum(p >= mass for p in noise_mass.values()), q**m)
        tilted = sum((p*F(1, q**m)/p for p in noise_mass.values() if p >= mass), F(0))
        assert volume_z == tilted
        high += mass*min(F(1), high_count*volume_z)
        change_of_measure_checks += 1
    ensemble_error_upper = min(F(1), low+high)

    successes = []
    threshold_checks = 0
    for xs in words:
        encoded = [tuple(mul(a, x, q) ^ b for x in xs) for a, b in messages]
        success_by_message = [F(0) for _ in messages]
        for y in words:
            likelihoods = [noise_mass[tuple(u ^ v for u, v in zip(y, w))]
                           for w in encoded]
            top = max(likelihoods)
            winners = [i for i, p in enumerate(likelihoods) if p == top]
            for i in winners:
                success_by_message[i] += top / len(winners)
            if periodic:
                for i, (a, b) in enumerate(messages):
                    for h in periods:
                        j = messages.index((a, b ^ h))
                        assert likelihoods[i] == likelihoods[j]
        assert len(set(success_by_message)) == 1, 'uniform tie-breaking symmetry'
        success = success_by_message[0]
        assert success <= packing, 'packing converse for every fixed design'
        if periodic:
            assert success <= F(1, len(periods)), 'constant-shift obstruction'
        # q^I=q^m nu^m(Z); exact integer gamma values avoid logarithms.
        error = 1-success
        for gamma in range(1, 5):
            threshold = F(q**2, q**gamma)
            event_probability = sum((p for p in noise_mass.values()
                                     if q**m*p <= threshold), F(0))
            assert error >= event_probability-F(1, q**gamma)
            threshold_checks += 1
        successes.append(success)
    mean_error = 1-sum(successes, F(0))/len(successes)
    assert mean_error <= ensemble_error_upper, 'finite low/high likelihood bound'
    return {
        'q': q, 'degree': 1, 'variables': 1, 'message_dimension': 2,
        'm': m, 'noise': list(map(frac, nu)),
        'periods': list(periods), 'designs': len(words),
        'messages_per_design': len(messages), 'transcripts_per_design': len(words),
        'mean_ML_error': frac(mean_error),
        'likelihood_error_upper': frac(ensemble_error_upper),
        'packing_success_upper': frac(packing),
        'min_design_success': frac(min(successes)),
        'max_design_success': frac(max(successes)),
        'threshold_converse_checks': threshold_checks,
        'change_of_measure_checks': change_of_measure_checks,
        'all_checks': 'PASS',
    }


def main():
    records = []
    for q, roots, periodic in [(2, (3, 1), False),
                                (4, (1, 2, 3, 4), False),
                                (4, (1, 1, 2, 2), True)]:
        for m in (1, 2, 3):
            records.append(case(q, roots, m, periodic))
    result = {'status': 'PASS', 'arithmetic': 'exact fractions', 'cases': records}
    path = Path(__file__).with_name('likelihood_bounds_validation.json')
    path.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({'status': 'PASS', 'cases': len(records),
                      'designs': sum(r['designs'] for r in records),
                      'threshold_converse_checks': sum(r['threshold_converse_checks'] for r in records),
                      'output': str(path)}))


if __name__ == '__main__':
    main()
