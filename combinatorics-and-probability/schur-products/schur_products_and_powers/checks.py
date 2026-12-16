"""Exact small finite-field checks and a numerical limiting example. Python 3.9+."""
from collections import Counter
from decimal import Decimal, getcontext
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product
from math import comb, prod

getcontext().prec = 62


@lru_cache(maxsize=None)
def extend(basis, value):
    """Canonical reduced binary basis as a descending tuple of nonzero rows."""
    for row in basis:
        value = min(value, value ^ row)
    if value == 0:
        return basis
    return tuple(sorted([min(row, row ^ value) for row in basis] + [value], reverse=True))


def column_types(k, ell, overlap):
    """All adapted-frame columns (generator column, monomial evaluation)."""
    small = list(range(k))
    large = list(range(overlap)) + list(range(k, k + ell - overlap))
    monomials = sorted({tuple(sorted((a, b))) for a in small for b in large})
    assert len(monomials) == k * ell - comb(overlap, 2)
    for point in range(1 << (k + ell - overlap)):
        value = sum((((point >> a) & (point >> b)) & 1) << i
                    for i, (a, b) in enumerate(monomials))
        yield point, value


def rank_laws(columns, steps):
    """At each sample length, count spans exactly and normalize by the sample space."""
    weights = Counter(columns)
    states = {(): 1}
    laws = []
    for n in range(steps + 1):
        totals = Counter()
        for basis, count in states.items():
            totals[len(basis)] += count
        laws.append({r: Fraction(t, len(columns)**n) for r, t in totals.items()})
        if n == steps:
            break
        nxt = Counter()
        for basis, count in states.items():
            for col, multiplicity in weights.items():
                nxt[extend(basis, col)] += count * multiplicity
        states = nxt
    return laws


def thinning_check(k, ell, overlap, n):
    cols = [c for _, c in column_types(k, ell, overlap)]
    p = Fraction(cols.count(0), len(cols))
    expected = Fraction(1, 2**k) + Fraction(1, 2**ell) - Fraction(1, 2**(k+ell-overlap))
    assert p == expected
    raw = rank_laws(cols, n)[n]
    kept = rank_laws([c for c in cols if c], n)
    mixed = Counter()
    for m in range(n + 1):
        prob = comb(n, m) * (1-p)**m * p**(n-m)
        for rank, mass in kept[m].items():
            mixed[rank] += prob * mass
    assert raw == mixed
    assert sum(raw.values()) == 1
    ordered = ' '.join(str(raw[r]) for r in sorted(raw))
    print(f'k={k}, ell={ell}, i={overlap}, N={n}: zero mass={p}, rank probabilities (ascending)={ordered}')


def code_pair_check():
    """Exhaust both uniform framed pairs and ordered pairs of actual codes."""
    k = ell = 2
    overlap, n = 1, 4
    points = list(column_types(k, ell, overlap))
    framed = Counter()
    for sample in product(points, repeat=n):
        h, evaluations = (), ()
        for point, value in sample:
            h = extend(h, point)
            evaluations = extend(evaluations, value)
        if len(h) == k + ell - overlap:
            framed[len(evaluations)] += 1
    planes = set()
    for a, b in combinations(range(1, 1 << n), 2):
        planes.add(extend(extend((), a), b))
    direct = Counter()
    for first, second in product(planes, repeat=2):
        joint = first
        for row in second:
            joint = extend(joint, row)
        if len(joint) != 3:
            continue
        star = ()
        for a, b in product(first, second):
            star = extend(star, a & b)
        direct[len(star)] += 1
    assert all(framed[r] == 4 * direct[r] for r in set(framed) | set(direct))
    print('Prescribed intersection i=1, k=ell=2, N=4; unframed pair counts by rank:',
          dict(sorted(direct.items())), '(exactly four adapted frames per pair)')


def distance_check():
    """Exhaust all adapted quadratics for several small prime-field examples."""
    for q, k, ell, overlap in [(2, 2, 3, 0), (2, 3, 3, 3),
                                (3, 2, 2, 1), (3, 2, 2, 2), (5, 2, 2, 2)]:
        b = k + ell - overlap
        block = list(range(overlap)) + list(range(k, b))
        monomials = sorted({tuple(sorted((a, c))) for a in range(k) for c in block})
        values = [tuple(x[a] * x[c] % q for a, c in monomials)
                  for x in product(range(q), repeat=b)]
        minimum = len(values)
        for coeff in product(range(q), repeat=len(monomials)):
            if any(coeff):
                weight = sum(sum(a*v for a, v in zip(coeff, y)) % q != 0 for y in values)
                minimum = min(minimum, weight)
        relative = Fraction(minimum, len(values))
        assert relative == Fraction((q-1)**2, q**2)
        print(f'Quadratic population distance: q={q}, k={k}, ell={ell}, i={overlap}, min={relative}')


def dense_finite(d, n, rank):
    if not 0 <= rank <= min(d, n):
        return Fraction(0)
    numerator = prod((2**d-2**j) * (2**n-2**j) for j in range(rank))
    denominator = 2**(d*n) * prod(2**rank-2**j for j in range(rank))
    return Fraction(numerator, denominator)


def dense_check():
    for d, n in [(0, 3), (2, 3), (3, 2), (4, 4), (4, 5)]:
        law = rank_laws(list(range(1 << d)), n)[n]
        assert all(law.get(r, 0) == dense_finite(d, n, r) for r in range(d+1))
    print('Dense q=2 checks passed for (D,N)=(0,3),(2,3),(3,2),(4,4),(4,5).')


@lru_cache(maxsize=None)
def gamma(t):
    return prod((1 - Decimal(2)**(-j) for j in range(1, t+1)), start=Decimal(1))


def example():
    # Truncating gamma_infinity at J=210 changes it by less than 2**(-210).
    # At nominal offset u=0, Poisson erasure counts z>j cannot contribute to j.
    constant = gamma(210)
    def dense_limit(j, u):
        if j < max(0, -u):
            return Decimal(0)
        return constant * Decimal(2)**(-j*(j+u)) / (gamma(j)*gamma(j+u))
    print('Binary limit, u=0, Poisson mean 1')
    print('deficiency    dense probability    mixture probability')
    results = []
    for j in range(9):
        mass = (-Decimal(1)).exp()
        mixture = Decimal(0)
        for z in range(j+1):
            mixture += mass * dense_limit(j, -z)
            mass /= z+1
        results.append(mixture)
        print(f'{j:10}    {dense_limit(j,0):.12f}       {mixture:.12f}')
    assert abs(results[1] - 4*results[0]) < Decimal('1e-60')


if __name__ == '__main__':
    for case in [(1, 3, 0, 3), (2, 2, 0, 4), (2, 2, 1, 4), (2, 2, 2, 3), (2, 3, 1, 6)]:
        thinning_check(*case)
    code_pair_check()
    distance_check()
    dense_check()
    example()
