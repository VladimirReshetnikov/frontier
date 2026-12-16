#!/usr/bin/env python3
"""Exact finite checks of the joint converse and adaptive noise queues.

These are finite verification examples, not a proof of the asymptotic theorem.
All probabilities use Fraction. The noise is BSC(1/4) after the F4 trace.
"""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb
from pathlib import Path
import argparse
import json


def mul(a, b):
    ans = 0
    while b:
        if b & 1:
            ans ^= a
        b >>= 1
        a <<= 1
        if a & 4:
            a ^= 7
    return ans


def trace(a):
    return a ^ mul(a, a)


def evaluate(coefficients, x):
    out = 0
    for a in reversed(coefficients):
        out = mul(out, x) ^ a
    return out


def transcript(coefficients, y, quota, adaptive):
    marked = 0
    prefix = 0
    er = eu = 0
    m = len(y)
    for i, bit in enumerate(y):
        outstanding = quota - marked
        forced = outstanding == m - i
        requested = ((prefix + 2*i) % 3 == 0) if adaptive else i < quota
        flag = outstanding > 0 and (forced or requested)
        scalar = (2 + (prefix & 1)) if flag else 1
        x = (i + prefix) % 4 if adaptive else i % 4
        residual = bit ^ trace(mul(scalar, evaluate(coefficients, x)))
        if flag:
            marked += 1
            er += residual
        else:
            eu += residual
        prefix = 2*prefix + bit
    assert marked == quota
    return er, eu


def check(degree, m, r, adaptive):
    messages = list(product(range(4), repeat=degree+1))
    ys = list(product(range(2), repeat=m))
    B = 2*(degree+1)
    w = 1 if degree == 1 else 4
    records = []
    for coeffs in messages:
        row = []
        counts = Counter()
        for y in ys:
            er, eu = transcript(coeffs, y, r, adaptive)
            row.append((3**(m-er-eu), er, eu))
            counts[er, eu] += 1
        for er in range(r+1):
            for eu in range(m-r+1):
                assert counts[er, eu] == comb(r, er)*comb(m-r, eu)
        records.append(row)
    denom = 4**m * 2**B
    maxima = [max(row[j][0] for row in records) for j in range(len(ys))]
    ties = [sum(row[j][0] == maxima[j] for row in records) for j in range(len(ys))]
    success = Fraction(sum(maxima), denom)
    checks = 0
    for gamma in (1, 2, 3):
        for gammap in (1, 2, 3):
            union_mass = Fraction(0)
            correct_on_union = Fraction(0)
            for row in records:
                for j, (num, er, eu) in enumerate(row):
                    fullbad = Fraction(num, 2**m) <= Fraction(2**B, 2**gamma)
                    hiddenbad = Fraction(3**(r-er), 2**r) <= Fraction(2**w, 2**gammap)
                    if fullbad or hiddenbad:
                        union_mass += Fraction(num, denom)
                        if num == maxima[j]:
                            correct_on_union += Fraction(num, denom*ties[j])
            allowance = Fraction(1, 2**gamma) + Fraction(1, 2**gammap)
            assert correct_on_union <= allowance
            assert 1-success >= union_mass-allowance
            checks += 1
    return {
        'degree': degree, 'm': m, 'r': r, 'adaptive': adaptive,
        'messages': len(messages), 'transcripts_per_message': len(ys),
        'queue_distributions_checked': len(messages),
        'joint_converse_threshold_pairs': checks,
        'optimal_success_exact': str(success), 'passed': True,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path,
        default=Path(__file__).resolve().parents[1]/'evidence'/'joint_converse_checks.json')
    args = parser.parse_args()
    cases = [check(d, m, r, adaptive)
             for d, m, r in [(1, 5, 1), (1, 7, 2), (3, 6, 2), (3, 8, 4)]
             for adaptive in (False, True)]
    result = {'noise': 'BSC(1/4)', 'arithmetic': 'exact rational', 'cases': cases,
              'total_threshold_pairs': sum(x['joint_converse_threshold_pairs'] for x in cases),
              'total_queue_distributions': sum(x['queue_distributions_checked'] for x in cases),
              'all_passed': all(x['passed'] for x in cases)}
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k != 'cases'}))


if __name__ == '__main__':
    main()
