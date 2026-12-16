#!/usr/bin/env python3
"""Exact polynomial checks of shared clocks. Run with python3 check_clocks.py.

Each variable is encoded by a distinct prime. Products of prime codes identify
monomials uniquely, with no bound on individual degrees. Coefficients use
separate finite-field arithmetic. No substitution of numerical inputs is made.
Only the Python standard library is required.
"""
from itertools import combinations, product
from math import prod


def gf16_mul(a, b):
    """Four low bits give coefficients in F_2[w]/(w^4+w+1)."""
    c = 0
    while b:
        if b & 1:
            c ^= a
        a <<= 1
        if a & 16:
            a ^= 0b10011
        b >>= 1
    return c


def tables(q):
    # In both encodings, the element labelled 2 generates the units.
    assert q in (13, 16)
    add = [[(a+b) % q if q == 13 else a ^ b
            for b in range(q)] for a in range(q)]
    mul = [[a*b % q if q == 13 else gf16_mul(a, b)
            for b in range(q)] for a in range(q)]
    units = [1]
    for _ in range(q-2):
        units.append(mul[2][units[-1]])
    assert set(units) == set(range(1, q)) and mul[2][units[-1]] == 1
    return add, mul, units


def circuit(q):
    # Each word is one term. The constructor repeats each symbol h for d_h
    # ticks and fills any remaining ticks with the unit. A is e_1(x,y).
    # Q = xy + zA, L = xyz + tQ, R = xyz + uQ.
    # In F_13, E = uL + tR - tuQ. All three terms reuse the same Q clocks.
    # In F_16, use a shorter expression so that every clock order is odd.
    if q == 13:
        return [('Q', 2, ('xy', 'zA')), ('L', 3, ('xyz', 'tQ')),
                ('R', 3, ('xyz', 'uQ')), ('E', 4, ('uL', 'tR', 'buQ'))]
    return [('Q', 3, ('xy', 'zA')), ('L', 5, ('xyz', 'tQ')),
            ('R', 5, ('xyz', 'uQ')), ('E', 5, ('xyzt', 'xyzu', 'tuQ'))]


def verify(q):
    add, mul, units = tables(q)
    neg = next(a for a in range(q) if add[1][a] == 0)
    code = dict(zip('xyztu', (2, 3, 5, 7, 11)))
    # An affine leaf is a tuple of (monomial code, coefficient).
    leaves = {x: ((m, 1),) for x, m in code.items()}
    leaves.update({'A': leaves['x']+leaves['y'], 'b': ((code['t'], neg),),
                   '1': ((1, 1),)})
    target = {'A': ('xy', 1), 'Q': ('xyz', 2), 'L': ('xyzt', 3),
              'R': ('xyzu', 3), 'E': ('xyztu', 4)}
    order = {x: 1 for x in leaves}
    cones = {x: set() for x in leaves}
    stride, size, words, phase = {}, {}, {}, {}
    dim = 1
    for g, d, terms in circuit(q):
        assert (q-1) % d == 0
        # Powers of a primitive d-th root, independently checked for order.
        phase[g] = [units[j*((q-1)//d)] for j in range(d)]
        assert len(set(phase[g])) == d
        for j in range(d):
            assert mul[phase[g][j]][phase[g][1]] == phase[g][(j+1) % d]
        # An integer encodes the state in mixed radix. Each gate owns a
        # single block of digits, regardless of its number of parents.
        stride[g], size[g] = dim, d**len(terms)
        dim *= size[g]
        cones[g] = {g}
        words[g] = []
        for term in terms:
            schedule = ''.join(h * order[h] for h in term)
            assert len(schedule) <= d
            words[g].append(schedule.ljust(d, '1'))
            for h in term:
                cones[g].update(cones[h])
        order[g] = d

    def states(gates):
        # No other digits are read or modified, so this covers every column
        # of the joint matrices up to a tensor factor of the identity.
        active = set().union(*(cones[g] for g in gates))
        axes = [h for h in stride if h in active]
        for values in product(*(range(size[h]) for h in axes)):
            yield sum(stride[h]*a for h, a in zip(axes, values))

    def tick(g, state):
        """Yield all monomial transitions from one basis column."""
        if g in leaves:
            for m, c in leaves[g]:
                yield state, m, c
            return
        d = order[g]
        step = stride[g]
        preceding = 0
        for schedule in words[g]:
            digit = (state // step) % d
            weight = phase[g][preceding % d]
            updated = state + step*(1 if digit+1 < d else 1-d)
            for out, m, c in tick(schedule[digit], updated):
                yield out, m, mul[weight][c]
            preceding += digit
            step *= d

    # Cache the columns of the tested generators, not powers or products.
    columns = {g: {} for g in target}

    def apply(sequence, start):
        vector = {(start, 1): 1}
        for g in sequence:
            result = {}
            cache = columns[g]
            for (state, mon), coeff in vector.items():
                if state not in cache:
                    cache[state] = tuple(tick(g, state))
                for out, m, c in cache[state]:
                    key = out, mon*m
                    total = add[result.get(key, 0)][mul[coeff][c]]
                    if total:
                        result[key] = total
                    else:
                        result.pop(key, None)
            vector = result
        return vector

    power_cols, comm_cols = {}, {}
    for g, (variables, degree) in target.items():
        # Independent ground truth by enumerating the degree-element subsets.
        expected = [prod(code[x] for x in group)
                    for group in combinations(variables, degree)]
        power_cols[g] = 0
        for state in states(g):
            got = apply(g * order[g], state)
            assert got == {(state, m): 1 for m in expected}, (q, g, state, got)
            power_cols[g] += 1
    for g, h in combinations(target, 2):
        comm_cols[g+h] = 0
        for state in states(g+h):
            assert apply(g+h, state) == apply(h+g, state), (q, g, h, state)
            comm_cols[g+h] += 1
    print(f'F_{q}  joint dimension {dim}  root orders', {g: order[g] for g in target})
    print('  power columns', power_cols, 'total', sum(power_cols.values()))
    print('  commutator columns', comm_cols, 'total', sum(comm_cols.values()))


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Please run without -O to enable all assertions.')
    for field in (13, 16):
        verify(field)
    print('PASS  All symbolic power and commutation identities hold.')
