#!/usr/bin/env python3
"""Exact finite checks for BBP lookahead and the square-position example.

Every comparison uses integers or fractions.  The enclosure of pi comes
from Machin's formula, independently of the BBP formula being checked.
These checks establish only the finite assertions recorded in the JSON;
they do not prove any asymptotic digit-distribution assertion.
"""
from fractions import Fraction
from hashlib import sha256
from math import isqrt
from pathlib import Path
import json

from certify_pi_edits import atan_interval

ROOT = Path(__file__).resolve().parents[1]
PRECISION_BITS = 4096


def bbp_r(n):
    return (Fraction(4, 8*n+1) - Fraction(2, 8*n+4)
            - Fraction(1, 8*n+5) - Fraction(1, 8*n+6))


def positive_r(n):
    return (Fraction(6, (8*n+1)*(8*n+4))
            + Fraction(4, (8*n+1)*(8*n+5))
            + Fraction(5, (8*n+1)*(8*n+6)))


def floor_fraction(x):
    return x.numerator // x.denominator


def machin_interval(bits):
    scale = 1 << bits
    a, A, terms_5 = atan_interval(5, scale)
    b, B, terms_239 = atan_interval(239, scale)
    lo, hi = 16*a - 4*B, 16*A - 4*b
    assert lo < hi
    # Preserve a compact identity for the exact enclosure being used.
    encoded = f'{lo}\n{hi}\n{scale}\n'.encode('ascii')
    metadata = dict(
        method='Machin formula; outward integer rounding; independent of BBP',
        precision_bits=bits,
        terms_5=terms_5,
        terms_239=terms_239,
        width_in_scale_units=hi-lo,
        enclosure_sha256=sha256(encoded).hexdigest(),
    )
    return Fraction(lo, scale), Fraction(hi, scale), metadata


def certified_hex_block(pi_lo, pi_hi, n, r):
    if r == 0:
        return 0, ''
    factor = 16 ** (n+r)
    left = floor_fraction(factor*pi_lo)
    right = floor_fraction(factor*pi_hi)
    assert left == right, ('Machin enclosure does not decide this block', n, r)
    value = left % (16**r)
    return value, format(value, f'0{r}x')


def square_example_count(N):
    # Positions n are orbit offsets 0,...,N-1.  If d is the distance to
    # the next strictly larger square, then
    #   y_n <= (16/15)*16^(-d).
    # The inequality below certifies y_n < 1/[64(n+1)^2], hence the true
    # first digit is 0 and the downward-perturbed first digit is 15.
    witnesses = []
    for n in range(N):
        d = (isqrt(n)+1)**2 - n
        if 15*(16**d) > 1024*(n+1)**2:
            witnesses.append(n)
    return dict(
        N=N,
        offset_range=[0, N],
        right_endpoint_excluded=True,
        certified_mismatch_count=len(witnesses),
        uncertified_count=N-len(witnesses),
        certified_fraction=f'{len(witnesses)}/{N}',
        witness_offsets_sha256=sha256(
            (','.join(map(str, witnesses))+'\n').encode('ascii')
        ).hexdigest(),
    )


def main():
    pi_lo, pi_hi, machin = machin_interval(PRECISION_BITS)

    for n in range(129):
        r = bbp_r(n)
        assert r == positive_r(n)
        assert r > 0
        if n:
            assert r < Fraction(15, 64*n*n)

    # All the requested finite partial sums share one exact prefix table.
    max_index = 64 + 8*64
    partial = []
    total = Fraction(0)
    for j in range(max_index+1):
        total += bbp_r(j) / (16**j)
        partial.append(total)

    tail_rows = []
    labels = []
    for n in range(65):
        for label, ell in (('zero', 0), ('n', n), ('8n', 8*n)):
            Z = (16**n)*partial[n+ell]
            lower = (16**n)*pi_lo - Z
            upper = (16**n)*pi_hi - Z
            bound = Fraction(1, (16**ell)*64*(n+ell+1)**2)
            assert 0 < lower <= upper < bound, ('tail check', n, ell)
            tail_rows.append(dict(n=n, lookahead=ell, lookahead_rule=label,
                                  positive_tail=True, below_stated_bound=True))

        r = n//8
        value, digits = certified_hex_block(pi_lo, pi_hi, n, r)
        Z = (16**n)*partial[9*n]
        actual = floor_fraction((16**r)*Z) % (16**r)
        assert actual == value, ('lookahead digit labels', n, r)
        labels.append(dict(n=n, lookahead=8*n, block_length=r,
                           hexadecimal_digits=digits, labels_agree=True))

    square_rows = [square_example_count(N) for N in (1024, 4096, 16384, 65536)]
    report = dict(
        finite_only=True,
        arithmetic='integers and fractions only; no floating-point comparisons',
        pi_enclosure=machin,
        rational_identity_checks=dict(
            n_range_inclusive=[0, 128],
            positive_decomposition_checks=129,
            positivity_checks=129,
            upper_bound_checks=128,
            upper_bound='R(n)<15/(64*n^2), for n>=1',
            all_passed=True,
        ),
        bbp_tail_checks=dict(
            n_range_inclusive=[0, 64],
            lookahead_rules=['0', 'n', '8n'],
            number_of_checks=len(tail_rows),
            asserted_bound='16^(-ell)/(64*(n+ell+1)^2)',
            independent_enclosure_strictly_inside_tail_interval=True,
            rows=tail_rows,
        ),
        growing_block_checks=dict(
            n_range_inclusive=[0, 64],
            lookahead_rule='8*n',
            block_length_rule='floor(n/8)',
            nonempty_blocks_checked=sum(row['block_length'] > 0 for row in labels),
            empty_blocks_checked=sum(row['block_length'] == 0 for row in labels),
            all_passed=True,
            rows=labels,
        ),
        square_position_example=dict(
            number='xi=sum_{j>=1}16^(-j^2)',
            perturbation='z_n={16^n*xi - 1/(64*(n+1)^2)}',
            sufficient_inequality='15*16^d > 1024*(n+1)^2; d=next_square-n',
            certified_labels=[0, 15],
            counts_are_lower_bounds=True,
            rows=square_rows,
        ),
        limitations=[
            'The finite checks do not prove normality or simple normality.',
            'The checks do not prove an asymptotic irrationality estimate.',
            'Finite symbolic agreement does not determine an eventual threshold.',
            'The square-example counts use a sufficient test and may undercount.',
        ],
    )
    output = ROOT/'checks'/'bbp_checks.json'
    output.parent.mkdir(exist_ok=True)
    output.write_text(json.dumps(report, indent=2)+'\n')
    print(json.dumps(dict(
        identity_checks=129,
        tail_checks=len(tail_rows),
        nonempty_digit_blocks_checked=report['growing_block_checks']['nonempty_blocks_checked'],
        machin=machin,
        square_example=square_rows,
        output=str(output),
    ), indent=2))


if __name__ == '__main__':
    main()
