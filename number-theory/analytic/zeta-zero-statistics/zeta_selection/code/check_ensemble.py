#!/usr/bin/env python3
"""Reproducible, non-interval numerical checks for the xi zero-subset ensemble.

This is not a proof of RH or of any limit theorem. Exact rational finite checks
verify the conditioning identity; numerical CDFs use full xi Taylor coefficients
as normalizers, so there is no omitted-zero tail in the denominator.

Requires Python 3 and mpmath. Typical use:
  python check_ensemble.py --zeros odlyzko_zeros1.txt --output-dir data

The zero table is approximate input. No random simulation is performed.
"""

from __future__ import annotations

import argparse
import bisect
import csv
import hashlib
import itertools
import json
import math
from fractions import Fraction
from pathlib import Path

import mpmath as mp


def xi(s):
    if s == 0 or s == 1:
        return mp.mpf('0.5')
    return s * (s - 1) * mp.power(mp.pi, -s / 2) * mp.gamma(s / 2) * mp.zeta(s) / 2


def mean_variance(radius):
    s = radius + mp.mpf('0.5')
    z = mp.zeta(s)
    z1 = mp.zeta(s, derivative=1)
    z2 = mp.zeta(s, derivative=2)
    d1 = 1/s + 1/(s-1) - mp.log(mp.pi)/2 + mp.digamma(s/2)/2 + z1/z
    d2 = -1/s**2 - 1/(s-1)**2 + mp.polygamma(1, s/2)/4 + z2/z - (z1/z)**2
    mean = radius*d1/2
    variance = mean/2 + radius**2*d2/4
    return mean, variance


def saddle(n):
    high = mp.mpf(8)
    while mean_variance(high)[0] < n:
        high *= 2
    return mp.findroot(lambda r: mean_variance(r)[0]-n, (high/2, high))


def cauchy_coefficients(degree, radius, nodes, orders=None):
    """Recover e_0,...,e_degree from a saddle-normalized even xi contour.

    The discrete transform returns P(K=k mod nodes). nodes>degree ensures
    its only alias terms are k+nodes, k+2*nodes,... . The recorded positive
    Chernoff bound controls their total, apart from numerical rounding.
    """
    assert nodes % 2 == 0 and nodes > degree
    normalizer = xi(mp.mpf('0.5')+radius)
    f_radius = normalizer/xi(mp.mpf('0.5'))
    values = [xi(mp.mpf('0.5')+radius*mp.exp(mp.pi*1j*k/nodes))/normalizer
              for k in range(nodes//2+1)]
    coefficients = []
    for j in (range(degree+1) if orders is None else orders):
        transformed = values[0].real + (-1)**j*values[nodes//2].real
        transformed += 2*mp.fsum((values[k]*mp.exp(-2j*mp.pi*j*k/nodes)).real
                                for k in range(1, nodes//2))
        transformed /= nodes
        coefficients.append(transformed*f_radius/radius**(2*j))
    # Any alias is in K>=nodes. Markov with 4^K gives a common bound.
    alias_probability_bound = xi(mp.mpf('0.5')+2*radius)/normalizer/mp.mpf(4)**nodes
    return coefficients, alias_probability_bound


def elementary(weights, degree):
    result = [mp.mpf(1)] + [mp.mpf(0)]*degree
    for number, w in enumerate(weights, 1):
        for k in range(min(number, degree), 0, -1):
            result[k] += w*result[k-1]
    return result


def delete_weight(coefficients, weight):
    """Coefficients of F(t)/(1+weight*t), through the supplied order."""
    result = [coefficients[0]]
    for k in range(1, len(coefficients)):
        result.append(coefficients[k]-weight*result[k-1])
    return result


def rational_conditioning_check():
    gammas = [2, 3, 5, 7, 11, 13]
    weights = [Fraction(1, g*g) for g in gammas]
    radius_squared = Fraction(9, 4)
    p = [radius_squared*w/(1+radius_squared*w) for w in weights]
    by_size = [Fraction(0) for _ in range(len(weights)+1)]
    elementary_sums = [Fraction(0) for _ in range(len(weights)+1)]
    records = []
    for mask in itertools.product((0, 1), repeat=len(weights)):
        size = sum(mask)
        probability = math.prod(p[j] if bit else 1-p[j] for j, bit in enumerate(mask))
        weight = math.prod(weights[j] for j, bit in enumerate(mask) if bit)
        by_size[size] += probability
        elementary_sums[size] += weight
        records.append((size, probability, weight))
    assert sum(by_size) == 1
    for size, probability, weight in records:
        assert probability/by_size[size] == weight/elementary_sums[size]
    return {'arithmetic': 'fractions.Fraction (exact)', 'subset_identities_checked': len(records),
            'ground_set_size': len(weights), 'all_passed': True}


def write_csv(path, rows):
    with path.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def string(x, digits=24):
    return mp.nstr(x, digits)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--zeros', type=Path)
    parser.add_argument('--output-dir', type=Path, default=Path(__file__).parent/'data')
    parser.add_argument('--n', default='1,2,4,8,12,16')
    parser.add_argument('--precision', type=int, default=70)
    args = parser.parse_args()
    n_values = sorted({int(n) for n in args.n.split(',')})
    assert n_values and min(n_values)>0
    assert args.precision >= 40
    max_n = max(n_values)
    mp.mp.dps = args.precision
    if args.zeros is None:
        possibilities = [Path(__file__).parent/'odlyzko_zeros1.txt',
                         Path(__file__).parent.parent/'odlyzko_zeros1.txt',
                         Path(__file__).parent/'zeros_approx.txt']
        args.zeros = next((p for p in possibilities if p.exists()), None)
    if args.zeros is None:
        raise SystemExit('Supply --zeros with the included approximate zero-ordinate table.')
    input_bytes = args.zeros.read_bytes()
    zero_strings = [line.strip() for line in input_bytes.decode().splitlines() if line.strip()]
    zeros = [mp.mpf(line) for line in zero_strings]
    assert zeros and all(0 < a <= b for a, b in zip(zeros, zeros[1:]))
    weights = [1/g**2 for g in zeros]
    radii = {n: saddle(n) for n in n_values}
    coeff_radius = radii[max_n]
    nodes = 4*max_n+128
    coeffs, alias_bound = cauchy_coefficients(max_n, coeff_radius, nodes)
    with mp.workdps(args.precision+20):
        second, second_alias = cauchy_coefficients(max_n, coeff_radius, 2*nodes)
        differences = [abs((a-b)/b) for a,b in zip(coeffs,second)]
        stability = max(differences)
    assert stability < mp.mpf(10)**(-min(35, args.precision//2)), string(stability)
    assert abs(coeffs[0]-1) < mp.mpf('1e-35')
    coeffs[0] = mp.mpf(1)
    assert all(c > 0 for c in coeffs)
    # Low-order independent finite-difference derivative cross-check.
    low_derivatives = []
    for n in (1, 2):
        if n>max_n:
            continue
        direct = mp.diff(xi, mp.mpf('0.5'), 2*n)/mp.factorial(2*n)/xi(mp.mpf('0.5'))
        rel = abs((coeffs[n]-direct)/direct)
        assert rel < mp.mpf('1e-35')
        low_derivatives.append({'n': n, 'relative_difference': string(rel)})
    rows, joints, bulk_rows, radius_rows = [], [], [], []
    max_cutoff = mp.mpf(0)
    for n in n_values:
        radius = radii[n]
        mean, variance = mean_variance(radius)
        a = (9*mp.pi*radius**2/mp.log(radius))**(mp.mpf(1)/3)
        b = radius**2*mp.log(radius)/mp.pi
        zero_count_at_radius = bisect.bisect_right(zeros, radius)
        radius_rows.append({'n':n,'R':string(radius),'A':string(a),'B':string(b),
                            'mean':string(mean),'variance':string(variance),
                            'variance_over_n':string(variance/n),
                            'zeros_at_or_below_R':zero_count_at_radius,
                            'Z_n':string(coeffs[n]),
                            'conditioning_probability':string(coeffs[n]*radius**(2*n)
                                                               *xi(mp.mpf('.5'))/xi(mp.mpf('.5')+radius)),
                            'asymptotic_conditioning_probability':string(1/mp.sqrt(mp.pi*n))})
        for y in (mp.mpf('.5'), mp.mpf(1), mp.mpf(2)):
            cutoff = b*y
            max_cutoff = max(max_cutoff, cutoff)
            if cutoff >= zeros[-1]:
                raise ValueError(f'Zero table ends too early for n={n}, y={y}; need beyond {cutoff}')
            high_index = bisect.bisect_right(zeros, cutoff)
            numerator = elementary(weights[:high_index], n)[n]
            probability = numerator/coeffs[n]
            assert -mp.mpf('1e-8') <= probability <= 1+mp.mpf('1e-8')
            rows.append({'n':n,'y':string(y),'cutoff':string(cutoff),
                         'included_zero_labels':high_index,
                         'probability_max_le_cutoff':string(probability),
                         'limit_exp_minus_inverse_y':string(mp.exp(-1/y)),
                         'difference':string(probability-mp.exp(-1/y))})
            for x in (mp.mpf('.5'),mp.mpf(1),mp.mpf(2)):
                low_cutoff = a*x
                low_index = bisect.bisect_right(zeros, low_cutoff)
                if low_index > n or low_index > high_index:
                    joint = mp.mpf(0)
                else:
                    lower_weight = mp.fprod(weights[:low_index])
                    middle_coefficient = elementary(weights[low_index:high_index], n-low_index)[n-low_index]
                    joint = lower_weight*middle_coefficient/coeffs[n]
                assert -mp.mpf('1e-8') <= joint <= 1+mp.mpf('1e-8')
                joints.append({'n':n,'x':string(x),'y':string(y),
                               'omission_cutoff':string(low_cutoff),'maximum_cutoff':string(cutoff),
                               'forced_selected_labels':low_index,
                               'joint_probability':string(joint),
                               'joint_limit':string(mp.exp(-x**3-1/y))})
        for x in (mp.mpf('.5'),mp.mpf(1),mp.mpf(2),mp.mpf(4)):
            cutoff = radius*x
            max_cutoff = max(max_cutoff, cutoff)
            if cutoff >= zeros[-1]:
                raise ValueError('Zero table too short for bulk statistic')
            prefix = bisect.bisect_right(zeros,cutoff)
            inclusion_probabilities=[]
            for w in weights[:prefix]:
                remaining = delete_weight(coeffs[:n],w)
                inclusion_probabilities.append(w*remaining[n-1]/coeffs[n])
            expected_fraction = mp.fsum(inclusion_probabilities)/n
            assert -mp.mpf('1e-8') <= expected_fraction <= 1+mp.mpf('1e-8')
            bulk_rows.append({'n':n,'x':string(x),'cutoff':string(cutoff),
                              'zero_labels_in_prefix':prefix,
                              'expected_selected_fraction':string(expected_fraction),
                              'half_cauchy_cdf':string(2*mp.atan(x)/mp.pi)})
    args.output_dir.mkdir(parents=True,exist_ok=True)
    used_count = bisect.bisect_right(zeros,max_cutoff)+1
    used_path = args.output_dir/'zeros_approx.txt'
    used_path.write_text('\n'.join(zero_strings[:used_count])+'\n')
    write_csv(args.output_dir/'saddles_and_normalizers.csv',radius_rows)
    write_csv(args.output_dir/'maximum_cdf.csv',rows)
    write_csv(args.output_dir/'joint_edge_cdf.csv',joints)
    write_csv(args.output_dir/'bulk_expected_cdf.csv',bulk_rows)
    result = {
        'status':'All exact finite identity checks and non-certified numerical consistency checks passed.',
        'scope':'Numerical illustrations; no interval arithmetic, no simulation, no proof of RH.',
        'normalization':'Full xi Taylor coefficient, not a finite-zero approximation.',
        'zero_input':{'file':args.zeros.name,'sha256':hashlib.sha256(input_bytes).hexdigest(),
                      'input_ordinates':len(zeros),'used_ordinates_including_coverage_witness':used_count,
                      'input_decimal_resolution':'9 places for the supplied Odlyzko table; not a certified enclosure.',
                      'source':'https://www-users.cse.umn.edu/~odlyzko/zeta_tables/zeros1'},
        'precision_decimal_digits':args.precision,
        'mpmath_version':mp.__version__,
        'n_values':n_values,
        'exact_finite_check':rational_conditioning_check(),
        'coefficient_verification':{
            'method':'Cauchy discrete Fourier coefficient at the exact-mean saddle radius.',
            'nodes':nodes,'comparison_nodes':2*nodes,
            'comparison_precision':args.precision+20,
            'max_relative_change':string(stability),
            'common_alias_probability_chernoff_bound':string(alias_bound),
            'alias_note':'Exact formula bounds nonnegative alias mass; its displayed numerical evaluation is not interval-certified.',
            'independent_derivative_checks':low_derivatives,
            'coefficients':[{'n':k,'Z_n':string(c)} for k,c in enumerate(coeffs)]},
        'probability_checks':'All computed CDFs and expected fractions lie in [0,1] to a 1e-8 tolerance.',
        'files':['saddles_and_normalizers.csv','maximum_cdf.csv','joint_edge_cdf.csv','bulk_expected_cdf.csv','zeros_approx.txt']
    }
    (args.output_dir/'checks.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:result[k] for k in ('status','precision_decimal_digits','n_values','exact_finite_check')},indent=2))
    print('Coefficient relative stability:',string(stability))
    print('Maximum cutoff:',string(max_cutoff),'used zero ordinates:',used_count)


if __name__=='__main__':
    main()
