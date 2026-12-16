#!/usr/bin/env python3
"""Exact certificates for a cyclic sixteen-group contraction schedule.

Python 3 standard library only.  All acceptance decisions use integers or
fractions.  Printed decimal approximations never decide an inequality.
This verifies finite support inequalities and schedule arithmetic, not the
imported tensor-contraction or matrix-multiplication theorems.

Usage: python3 verify_cyclic16.py [--control] [--alternate] [--output FILE]
The main certificate is always checked.  The two flags add optional rows.
"""

from fractions import Fraction as Q
from itertools import combinations, permutations
from math import isqrt
from operator import add
from pathlib import Path
import argparse
import json
import time

SEED = ((10, 14, 2, 12, 15, 3), (5, 13, 4, 8, 7), (11, 6, 9, 1, 0))
AFFINE9 = (
    ((0, 1, 2), (3, 4, 5), (6, 7, 8)),
    ((0, 3, 6), (1, 4, 7), (2, 5, 8)),
    ((0, 5, 7), (1, 3, 8), (2, 4, 6)),
    ((0, 4, 8), (2, 3, 7), (1, 5, 6)),
)
HALF = (200000, ((200001, 200001, 0), (200000, 150002, 100000)))
CONTROL = (21400000, ((21400107, 21400107, 0),
                    (21400000, 16750214, 10000000)))
EXPECTED = {
    'main': Q(5692282485857, 20480000000000),
    'control': Q(65460791164426793, 234475520000000000),
    'alternate': Q(17219449428529, 61440000000000),
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def translated(seed, d, r):
    return tuple(tuple((x + d) % r for x in block) for block in seed)


def operations_and_boundaries(r, plan):
    require(len(plan) == 3 and all(plan), 'three nonempty blocks required')
    require(sorted(x for block in plan for x in block) == list(range(r)),
            'plan must partition the labels')
    universe = frozenset(range(r))
    operations, boundaries = [], []

    def build(block):
        boundaries.append(frozenset(block))
        if len(block) > 1:
            p = len(block) // 2
            a, b = block[:p], block[p:]
            build(a)
            build(b)
            aa, bb = frozenset(a), frozenset(b)
            operations.append((aa, bb, universe - aa - bb))

    for block in plan:
        build(block)
    operations.append(tuple(frozenset(block) for block in plan))
    require(len(operations) == r - 2, 'operation count')
    require(len(boundaries) == 2 * r - 3, 'boundary count')
    require(len(set(boundaries)) == len(boundaries), 'duplicate boundary')
    for parts in operations:
        require(all(parts), 'empty operation part')
        require(parts[0] | parts[1] | parts[2] == universe, 'missing labels')
        require(not (parts[0] & parts[1] or parts[0] & parts[2]
                     or parts[1] & parts[2]), 'overlapping parts')
    return operations, boundaries


def supports(r, plan, backend, rho=None):
    """If rho is given, return scaled time plus scaled boundary supports."""
    scale, triples = backend
    coefficients = sorted(set(p for t in triples for p in permutations(t)))
    require(len(coefficients) == 9, 'nine backend supports required')
    edges = tuple(combinations(range(r), 2))
    pair_id = {(0, 1): 0, (0, 2): 1, (1, 2): 2}
    operations, boundaries = operations_and_boundaries(r, plan)
    den = 1 if rho is None else rho.denominator
    vectors = []
    for parts in operations:
        owner = [next(i for i, p in enumerate(parts) if x in p)
                 for x in range(r)]
        classes = [None if owner[a] == owner[b] else
                   pair_id[tuple(sorted((owner[a], owner[b])))]
                   for a, b in edges]
        for c in coefficients:
            vectors.append(tuple(0 if j is None else den * c[j]
                                 for j in classes))
    if rho is not None:
        for b in boundaries:
            vectors.append(tuple(rho.numerator * scale * int((x in b) != (y in b))
                                 for x, y in edges))
    return vectors, scale * den


def pair_menu(r, plans, backend):
    families = [supports(r, plan, backend)[0] for plan in plans]
    norms = [[dot(v, v) for v in family] for family in families]
    scale = backend[0]
    q = len(plans)
    if q == 1:
        return Q(2 * max(norms[0]), scale * scale * r * r), []
    records = []
    for i, j in combinations(range(q), 2):
        maximum = max(norms[i][a] + norms[j][b] + 2 * (q - 1) * dot(v, w)
                      for a, v in enumerate(families[i])
                      for b, w in enumerate(families[j]))
        records.append({'plans': [i, j], 'maximum': maximum})
    beta = Q(2 * sum(x['maximum'] for x in records),
             (q - 1) * q * q * scale * scale * r * r)
    return beta, records


def cyclic_triple(backend, rho):
    """Exhaust every support triple; use exact cyclic orbit multiplicities."""
    r = 16
    vectors, scale = supports(r, SEED, backend, rho)
    n = len(vectors)
    require(n == 155, '126 time and 29 boundary supports required')
    norms = [dot(v, v) for v in vectors]
    edges = tuple(combinations(range(r), 2))
    index = {edge: i for i, edge in enumerate(edges)}
    grams = {}
    for d in range(1, r):
        permutation = [index[tuple(sorted(((a - d) % r, (b - d) % r)))]
                       for a, b in edges]
        shifted = [tuple(v[i] for i in permutation) for v in vectors]
        direct, direct_scale = supports(r, translated(SEED, d, r), backend, rho)
        require(direct_scale == scale and direct == shifted,
                'support ordering is not translation equivariant')
        grams[d] = [[15 * dot(v, w) for w in shifted] for v in vectors]

    orbits = {}
    for triple in combinations(range(r), 3):
        key = min(tuple(sorted((x + d) % r for x in triple)) for d in range(r))
        orbits[key] = orbits.get(key, 0) + 1
    require(len(orbits) == 35 and set(orbits.values()) == {16},
            'incorrect triple orbit decomposition')
    records = []
    for (i, j, k), multiplicity in sorted(orbits.items()):
        require(i == 0, 'orbit representative must start at zero')
        ij, ik, jk = grams[j], grams[k], grams[k - j]
        maximum, witness = -1, None
        for a in range(n):
            row = [norms[c] + ik[a][c] for c in range(n)]
            fixed = norms[a]
            for b in range(n):
                value = fixed + norms[b] + ij[a][b] + max(map(add, row, jk[b]))
                if value > maximum:
                    maximum = value
                    c = max(range(n), key=lambda z: row[z] + jk[b][z])
                    witness = [a, b, c]
        records.append({'plans': [i, j, k], 'multiplicity': multiplicity,
                        'maximum': maximum, 'witness': witness})
    weighted_sum = sum(x['multiplicity'] * x['maximum'] for x in records)
    beta = Q(2 * weighted_sum, 105 * 16**4 * scale * scale)
    return beta, {'support_count': n, 'operation_count': 14,
                  'boundary_count': 29, 'orbits': records,
                  'triples_in_orbit_checks': 35 * n**3,
                  'all_plan_support_triples_covered': 560 * n**3,
                  'integer_scale': scale}


# Rational interval arithmetic.  Only nonnegative intervals occur below.
def point(x):
    return Q(x), Q(x)


def iadd(x, y):
    return x[0] + y[0], x[1] + y[1]


def imul(x, y):
    require(x[0] >= 0 and y[0] >= 0, 'nonnegative interval factors required')
    return x[0] * y[0], x[1] * y[1]


def idiv(x, y):
    require(x[0] >= 0 and y[0] > 0, 'positive denominator required')
    return x[0] / y[1], x[1] / y[0]


def isqrt_q(x):
    x = Q(x)
    require(x >= 0, 'nonnegative square root required')
    den = 10**32
    num = isqrt(x.numerator * den * den // x.denominator)
    lower, upper = Q(num, den), Q(num + 1, den)
    require(lower * lower <= x < upper * upper, 'square root enclosure')
    return lower, upper


def constants():
    def atan_reciprocal(a):
        z = Q(1, a)
        s = sum(((-1)**j * z**(2*j+1) / (2*j+1) for j in range(50)), Q(0))
        return s, s + z**101 / 101
    a, b = atan_reciprocal(5), atan_reciprocal(239)
    pi = 16*a[0] - 4*b[1], 16*a[1] - 4*b[0]
    n = 70
    lo = 2 * sum((Q(1, 3)**(2*j+1)/(2*j+1) for j in range(n)), Q(0))
    hi = lo + 2 * Q(1, 3)**(2*n+1) / ((2*n+1)*Q(8, 9))
    ln2 = lo, hi
    return idiv(imul(pi, isqrt_q(2)), ln2)


def interval_record(x):
    return {'lower': str(x[0]), 'upper': str(x[1]),
            'decimal_for_display_only': [float(x[0]), float(x[1])]}


def schedule(beta_root, rho, backend, name):
    groups = [16, 9, 7, 6, 4]
    etas = [Q(1, 9), Q(1, 40), Q(3, 200), Q(109, 10000),
            Q(126503, 9000000)]
    q = Q(63, 100)
    require(sum(etas[:-1]) + etas[-1] / (1-q) == Q(1, 5), 'total taper cap')
    punctured = tuple(tuple(tuple(x for x in block if x < 7) for block in plan)
                     for plan in AFFINE9)
    sixseed = ((0, 1), (2, 5), (3, 4))
    menus = [AFFINE9, punctured,
             tuple(translated(sixseed, d, 6) for d in range(6)),
             (((0, 1), (2,), (3,)),)]
    small = [pair_menu(r, plans, backend) for r, plans in zip(groups[1:], menus)]
    beta_squared = [beta_root] + [b for b, _ in small]
    kappa = constants()
    masses, mass = [], Q(1)
    for r in groups:
        masses.append(mass)
        mass *= Q(2, r)
    ks = [idiv(imul(kappa, point(m)), isqrt_q(eta))
          for m, eta in zip(masses, etas)]
    alphas = [isqrt_q(Q(2*(r-1), r*r)) for r in groups]
    local = [imul(isqrt_q(b), k) for b, k in zip(beta_squared, ks)]
    prefix, branches = point(0), []
    for i in range(len(groups)-1):
        branches.append(iadd(prefix, local[i]))
        prefix = iadd(prefix, imul(alphas[i], ks[i]))
    gamma = idiv(point(Q(1, 2)), isqrt_q(q))
    denominator = 1 - gamma[1], 1 - gamma[0]
    tail_factor = idiv(alphas[-1], denominator)
    require(tail_factor[0] > isqrt_q(beta_squared[-1])[1], 'terminal tail dominance')
    first_tail = iadd(prefix, local[-1])
    terminal = iadd(prefix, imul(tail_factor, ks[-1]))
    root_time = branches[0]
    root_space = idiv(root_time, point(rho))
    for route in branches[1:] + [first_tail, terminal]:
        require(root_time[0] > route[1], 'root time is not dominant')
    for storage in local[1:]:
        require(root_space[0] > storage[1], 'root storage is not dominant')
    if name == 'main':
        require(root_time[1] < Q(5069, 500), '10.138 time bound')
        require(root_space[1] < Q(9811, 1000), '9.811 space bound')
        require(root_time[1] < Q(10336, 1000), 'strict improvement on 10.3367 incumbent')
        require(root_space[1] < Q(9977, 1000), 'strict improvement on 9.9773 incumbent')

    # Exact rational upper bounds for logarithms.  Boundary equalities are
    # handled analytically by Lambda=lambda-ceil(sqrt(lambda)), not ignored.
    log_upper = [Q(4), Q(317, 100), Q(14037, 5000), Q(517, 200), Q(2)]
    for r, bound in zip(groups, log_upper):
        if r in (4, 16):
            require(2**bound.numerator == r**bound.denominator, 'exact log')
        else:
            require(r**bound.denominator < 2**bound.numerator, 'log upper bound')
    gates, previous = [], Q(0)
    delta = Q(1, 12)
    for i, (r, eta, log_r) in enumerate(zip(groups[:-1], etas[:-1], log_upper[:-1])):
        current = previous + eta
        retained = delta if i == 0 else max(delta, previous)
        fresh = delta if i == 0 else previous
        row = [retained + current*log_r,
               fresh + 2*current*log_r, current*(1+2*log_r)]
        for j, exponent in enumerate(row):
            if i == 0 and j == 2:
                require(exponent == 1, 'root boundary gate')
            else:
                require(exponent < 1, 'strict prefix packing gate')
        gates.append({'group_count': r, 'cumulative_taper': str(current),
                      'log2_upper': str(log_r),
                      'QR_Q2C_LQ2_exponents': [str(x) for x in row]})
        previous = current
    tail_gates = [Q(3, 5), Q(1), Q(1)]
    require(q > Q(11, 20), 'positive uniform tail taper exponent')
    return {'groups': groups, 'etas': [str(x) for x in etas],
            'tail_ratio': str(q), 'total_taper': '1/5',
            'masses': [str(x) for x in masses],
            'beta_squared_by_stage': [str(x) for x in beta_squared],
            'root_time': interval_record(root_time),
            'root_space': interval_record(root_space),
            'local_routes': [interval_record(x) for x in branches],
            'first_tail_route': interval_record(first_tail),
            'terminal_route': interval_record(terminal),
            'local_storage': [interval_record(root_space)] +
                             [interval_record(x) for x in local[1:]],
            'prefix_gates': gates, 'tail_gate_exponents': [str(x) for x in tail_gates],
            'boundary_gate_reason': 'Lambda=lambda-ceil(sqrt(lambda)); '
                                    'negative sqrt(lambda) exceeds O((log lambda)^2)',
            'small_menu_certificates': [{'r': r, 'beta_squared': str(b), 'maxima': rec}
                                        for r, (b, rec) in zip(groups[1:], small)]}


def run(name, backend, rho):
    start = time.time()
    beta, finite = cyclic_triple(backend, rho)
    require(beta == EXPECTED[name], 'root certificate differs from frozen rational value')
    result = {'name': name, 'rho': str(rho), 'backend_scale': backend[0],
              'backend_triples': backend[1], 'seed': SEED,
              'root_beta_squared': str(beta), 'finite_certificate': finite,
              'schedule': schedule(beta, rho, backend, name),
              'elapsed_seconds_for_replay_only': time.time() - start,
              'passed': True}
    print(name, 'PASS', 'beta_squared='+str(beta),
          'time='+str(result['schedule']['root_time']['decimal_for_display_only']),
          'space='+str(result['schedule']['root_space']['decimal_for_display_only']),
          flush=True)
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--control', action='store_true')
    parser.add_argument('--alternate', action='store_true')
    parser.add_argument('--output', default='cyclic16_checks.json')
    args = parser.parse_args()
    rows = [run('main', HALF, Q(31, 30))]
    if args.control:
        rows.append(run('control', CONTROL, Q(31, 30)))
    if args.alternate:
        rows.append(run('alternate', HALF, Q(107, 100)))
    out = {'scope': 'Finite support and schedule certificate, not an end-to-end SAT implementation',
           'arithmetic': 'Python unbounded integers and fractions only for all decisions',
           'rows': rows}
    Path(args.output).write_text(json.dumps(out, indent=2) + '\n')


if __name__ == '__main__':
    main()
