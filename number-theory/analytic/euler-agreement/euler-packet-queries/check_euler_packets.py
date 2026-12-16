#!/usr/bin/env python3
"""Finite checks for Euler-packet comparison and reconstruction (standard library)."""
from collections import Counter, defaultdict
from math import isqrt
from itertools import combinations, combinations_with_replacement, product


def vectors(q, rank):
    return list(product(range(q), repeat=rank))


def dot(x, v, q):
    return sum(a * b for a, b in zip(x, v)) % q


def reps(q, rank):
    return [v for v in vectors(q, rank) if next((x for x in v if x), 0) == 1]


def histogram(packet, v, q):
    answer = [0] * q
    for x in packet:
        answer[dot(x, v, q)] += 1
    return tuple(answer)


def standard_basis(r):
    return [tuple(int(i == j) for i in range(r)) for j in range(r)]


def check_hidden(q, r):
    universe = vectors(q, r)
    lines = reps(q, r)
    basis = standard_basis(r)
    zero = (0,) * r
    known_packet = [zero] * r
    for line in lines:
        pivot = line.index(1)
        orthogonal = []
        for i, e in enumerate(basis):
            if i == pivot:
                continue
            x = list(e)
            x[pivot] = -line[i] % q
            orthogonal.append(tuple(x))
        alternative = orthogonal + [orthogonal[0]]
        changes = set()
        for v in universe:
            known = histogram(known_packet, v, q)
            generic = known == histogram(basis, v, q)
            hidden = known == histogram(alternative, v, q)
            assert generic == (v == zero)
            if generic != hidden:
                changes.add(v)
        assert changes == {tuple(a*b % q for b in line) for a in range(1, q)}
        if q >= 5:
            # Scale each sparse basis vector before a common twist by (1,...,1).
            def primitive_twist(x):
                c = next(c for c in range(1, q) if all((1 + c*a) % q for a in x))
                return tuple((1 + c*a) % q for a in x)
            prim_A = [(1,)*r] * r
            prim_B = [primitive_twist(x) for x in basis]
            prim_L = [primitive_twist(x) for x in alternative]
            for v in universe:
                known = histogram(prim_A, v, q)
                assert (known == histogram(prim_B, v, q)) == (v == zero)
                assert (known == histogram(prim_L, v, q)) == (v == zero or v in changes)
    assert len(lines) == (q**r - 1) // (q - 1)
    return len(lines)


def check_prime_example():
    moduli, generators = (11, 31, 41), (2, 3, 6)
    log_tables = []
    for prime, generator in zip(moduli, generators):
        table = {pow(generator, t, prime): t % 5 for t in range(prime - 1)}
        assert len(table) == prime - 1
        log_tables.append(table)
    packet = [(1, 1, 1)] * 3
    generic = [(2, 1, 1), (1, 2, 1), (1, 1, 2)]
    hidden = [(2, 1, 1), (2, 1, 1), (1, 4, 2)]
    for prime in range(2, 1034):
        if prime in moduli or any(prime % i == 0 for i in range(2, isqrt(prime) + 1)):
            continue
        direction = tuple(t[prime % m] for t, m in zip(log_tables, moduli))
        known = histogram(packet, direction, 5)
        first = histogram(generic, direction, 5) != known
        second = histogram(hidden, direction, 5) != known
        assert (first != second) == (prime == 1033)
        if prime == 1033:
            assert direction == (0, 4, 3) and first and not second
    densities = [sum(histogram(packet, v, 5) != histogram(other, v, 5)
                     for v in vectors(5, 3)) for other in (generic, hidden)]
    assert densities == [124, 120]
    print("Conductor 13981: densities 124/125 and 120/125; first different comparison at p=1033.")


def point_counts(q, d, mass, record):
    """Exact anchored inversion from a dictionary of projective histograms."""
    order = q**d
    counts = {}
    for x in vectors(q, d):
        total = mass + (q - 1) * sum(h[dot(x, v, q)] for v, h in record.items())
        numerator = q * total - order * mass
        count, residual = divmod(numerator, order * (q - 1))
        assert residual == 0 and count >= 0
        if count:
            counts[x] = count
    assert sum(counts.values()) == mass
    return counts


def separating_hash(q, prefixes, rows_needed):
    """Conditional expectation, one row at a time, then one entry at a time."""
    j = len(prefixes[0])
    collisions = [tuple((a - b) % q for a, b in zip(x, y))
                  for x, y in combinations(prefixes, 2)]
    rows = []
    for _ in range(rows_needed):
        row = []
        for i in range(j):
            def conditional_score(value):
                prefix = row + [value]
                # q times the expected count after this row.
                return sum(1 if any(z[i+1:]) else q * (dot(z, prefix, q) == 0)
                           for z in collisions)
            row.append(min(range(q), key=conditional_score))
        collisions = [z for z in collisions if dot(z, row, q) == 0]
        rows.append(row)
    assert not collisions
    return rows


def sparse_decode(q, r, k, ask):
    prefixes = {(): k}
    for j in range(r):
        s = len(prefixes)
        pair_count = s * (s - 1) // 2
        t = 0
        while q**t <= pair_count:
            t += 1
        rows = separating_hash(q, list(prefixes), t)
        by_hash = {tuple(dot(x, row, q) for row in rows): x for x in prefixes}
        record = {}
        for w in reps(q, t + 1):
            pullback = [sum(w[i] * rows[i][h] for i in range(t)) % q for h in range(j)]
            pullback += [w[-1]] + [0] * (r-j-1)
            record[w] = ask(tuple(pullback))
        prefixes = {by_hash[y[:-1]] + (y[-1],): n
                    for y, n in point_counts(q, t + 1, k, record).items()}
    return prefixes


def check_sparse(q, r, k):
    count = 0
    for packet in combinations_with_replacement(vectors(q, r), k):
        actual = sparse_decode(q, r, k, lambda v: histogram(packet, v, q))
        assert actual == dict(Counter(packet))
        count += 1
    return count


def decode_unit_weight(q, r, k, positions, records):
    """Apply the two short-window decoders to a uniform finite evaluation sample."""
    mass = len(positions)
    if k <= q**(r-1):
        answer = {}
        for x in vectors(q, r):
            # Twice the sum of scores, including k/2 on an erasure.
            total = sum(k if h is None else 2*h[dot(x, v, q)]
                        for v, h in zip(positions, records))
            numerator = q * total - 2*k*mass
            denominator = 2*mass*(q-1)
            n = (2*numerator + denominator) // (2*denominator)
            if n:
                answer[x] = n
        return answer

    buckets = defaultdict(Counter)
    for v, hist in zip(positions, records):
        first = next((a for a in v if a), 0)
        if not first or hist is None:
            continue
        rep = tuple((a * pow(first, -1, q)) % q for a in v)
        canonical = tuple(hist[first * b % q] for b in range(q))
        buckets[rep][canonical] += 1
    clean = {v: votes.most_common(1)[0][0] for v, votes in buckets.items()}
    return point_counts(q, r, k, clean)


def check_corruption(k):
    q, r = 2, 2
    positions = vectors(q, r) * 4
    # One corrupted and one erased position give 2e+u=3/16 < 1/4.
    count = 0
    for packet in combinations_with_replacement(vectors(q, r), k):
        expected = dict(Counter(packet))
        clean = [histogram(packet, v, q) for v in positions]
        for error, erase in product(range(len(positions)), repeat=2):
            if error == erase:
                continue
            for b in range(k+1):
                replacement = (b, k-b)
                if replacement == clean[error]:
                    continue
                test = clean.copy()
                test[error], test[erase] = replacement, None
                assert decode_unit_weight(q, r, k, positions, test) == expected
                count += 1
    return count


def main():
    for q, r in ((2, 3), (3, 3), (3, 4), (5, 3)):
        total = check_hidden(q, r)
        print(f"hidden lines F_{q}^{r}: {total} alternatives")
        if q >= 5:
            print(f"common primitive twist F_{q}^{r}: {total} alternatives, {total*q**r} evaluations")
    for q, r, k in ((2, 3, 2), (2, 3, 3), (3, 2, 2), (3, 2, 3)):
        print(f"prefix recovery F_{q}^{r}, size {k}: {check_sparse(q, r, k)} packets")
    for k in (2, 3):
        print(f"one error + one erasure F_2^2, size {k}: {check_corruption(k)} records")
    print("All checks passed.")


if __name__ == "__main__":
    check_prime_example()
    main()
