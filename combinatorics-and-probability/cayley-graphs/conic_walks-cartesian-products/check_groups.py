#!/usr/bin/env python3
"""Exact checks of the connected spacing p*i*sqrt(p) on two abelian hosts.

For p=3 every labelled simple oriented Cayley symbol is covered.  Meet in the
middle solves the simultaneous cyclotomic divisibility equations, without
assuming the structural classification of minimizers.  The larger examples
use one character per generator orbit of the dual, since Galois conjugation
preserves the divisibility condition and the absolute value of an integer
multiple of the Gauss sum.
"""
from collections import defaultdict
from itertools import product
from math import gcd


def legendre(a, p):
    r = pow(a % p, (p - 1) // 2, p)
    return -1 if r == p - 1 else r


def group(moduli):
    return list(product(*(range(n) for n in moduli)))


def negative(x, moduli):
    return tuple(-a % n for a, n in zip(x, moduli))


def dual_representatives(moduli, p):
    n = max(moduli)
    units = [u for u in range(n) if u % p]
    seen = set()
    reps = []
    for y in group(moduli):
        if y not in seen:
            reps.append(y)
            seen.update(tuple(u * a % d for a, d in zip(y, moduli)) for u in units)
    return reps


def reduced(coeff, p):
    # Phi_(p^e)(X) = 1 + X^q + ... + X^((p-1)q), with q=p^(e-1).
    q = len(coeff) // p
    return [coeff[j] - coeff[(p - 1) * q + j % q]
            for j in range((p - 1) * q)]


def gauss(n, p):
    q = n // p
    coeff = [0] * n
    for u in range(1, p):
        coeff[u * q] = legendre(u, p)
    tau = reduced(coeff, p)
    assert tau[0] == 1
    return tau


def eigenvalue(moduli, y, symbol, p):
    n = max(moduli)
    coeff = [0] * n
    for x, b in symbol.items():
        j = sum(a * u * (n // d) for a, u, d in zip(x, y, moduli)) % n
        coeff[j] += b
    return reduced(coeff, p)


def connected(support, moduli, p):
    # The image of the generators spans G/pG iff they generate the p-group.
    if len(moduli) == 1:
        return any(x[0] % p for x in support)
    return any((a[0] * b[1] - a[1] * b[0]) % p
               for i, a in enumerate(support) for b in support[i + 1:])


def half_sums(columns, residues):
    """Enumerate every assignment of -1, 0, 1 on one half of the step pairs."""
    for signs in product((-1, 0, 1), repeat=len(columns)):
        v = [sum(a * b for a, b in zip(row, signs)) for row in zip(*columns)]
        for j in residues:
            v[j] %= 3
        yield tuple(v), signs


def exhaustive_p3(moduli):
    p = 3
    points = group(moduli)
    pairs = [x for x in points if x < negative(x, moduli)]
    tau = gauss(max(moduli), p)
    # All characters are used here, even Galois-conjugate ones.
    columns = []
    evals = []
    for x in pairs:
        col = []
        values = []
        symbol = {x: 1, negative(x, moduli): -1}
        for y in points:
            h = eigenvalue(moduli, y, symbol, p)
            # h is in p*tau*Z iff h[0]=0 mod p and h[j]=h[0]*tau[j].
            col.extend([h[0]] + [a - h[0] * b for a, b in zip(h[1:], tau[1:])])
            values.append(h[0])
        columns.append(col)
        evals.append(values)

    active_rows = [i for i, row in enumerate(zip(*columns)) if any(row)]
    residues = [j for j, i in enumerate(active_rows) if i % len(tau) == 0]
    columns = [[v[i] for i in active_rows] for v in columns]
    split = len(pairs) // 2
    by_vector = defaultdict(list)
    for v, signs in half_sums(columns[:split], residues):
        by_vector[v].append(signs)

    counts = defaultdict(int)
    divisible = 0
    for v, right in half_sums(columns[split:], residues):
        w = [-a for a in v]
        for j in residues:
            w[j] %= p
        for left in by_vector.get(tuple(w), ()):
            divisible += 1
            signs = left + right
            support = [x for x, s in zip(pairs, signs) if s]
            if not connected(support, moduli, p):
                continue
            common = gcd(*(sum(s * u for s, u in zip(signs, row))
                           for row in zip(*evals)))
            if common == p:
                counts[len(support)] += 1
    degree = min(counts)
    print(f"G={moduli}, p=3, labelled symbols covered={3**len(pairs)}")
    print(f"  spectra in 3*tau*Z (zero included)={divisible}")
    print(f"  connected, exact divisor 3: degree:count={dict(sorted(counts.items()))}")
    expected = {12: 4} if len(moduli) == 1 else {6: 60, 9: 96, 12: 64}
    assert counts == expected and degree == min(expected)


def example(moduli, p, family):
    n = max(moduli)
    symbol = {}
    if family == "cyclic":
        for m in (p**2, p**3):
            for u in range(m):
                if u % p:
                    symbol[(u * (n // m),)] = legendre(u, p)
        expected_degree = (p**2 + p) * (p - 1) // 2
    else:
        slopes = (0, 1) if family == "two high" else (0,)
        for t in slopes:
            for u in range(n):
                if u % p:
                    symbol[(u, u * t % p)] = legendre(u, p)
        if family.startswith("one high"):
            for a in range(p):
                for b in range(p):
                    ell = b if family.endswith(" vertical") else a
                    if ell:
                        symbol[(p * a, b)] = legendre(ell, p)
        expected_degree = p * (p - 1)
    tau = gauss(n, p)
    values = []
    for y in dual_representatives(moduli, p):
        h = eigenvalue(moduli, y, symbol, p)
        assert h == [h[0] * a for a in tau]
        values.append(h[0])
    assert all(symbol.get(negative(x, moduli)) == -v for x, v in symbol.items())
    assert connected(list(symbol), moduli, p)
    degree = len(symbol) // 2
    assert degree == expected_degree and gcd(*values) == p
    print(f"G={moduli}, p={p}, {family}: degree={degree}, exact divisor={gcd(*values)}")


if __name__ == "__main__":
    for moduli in ((27,), (9, 3)):
        exhaustive_p3(moduli)
    for prime in (7, 11):
        example((prime**3,), prime, "cyclic")
        for kind in ("two high", "one high + small vertical", "one high + small nonvertical"):
            example((prime**2, prime), prime, kind)
