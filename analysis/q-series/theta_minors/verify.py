"""Independent exact checks for Minors of the Andrews--Gordon products.

Python 3.9+, standard library. All polynomials are tuples in ascending order.
The checks exercise products, finite chains, kernel minors and the positive
expansion by different computations. None of the tests is an infinite proof.
"""
from functools import lru_cache
from itertools import combinations
from math import comb

N = 270
one = (1,)
zero = ()


def trim(a):
    while a and not a[-1]:
        a.pop()
    return tuple(a)


def plus(a, b, sign=1):
    out = list(a) + [0]*max(0, len(b)-len(a))
    for i, x in enumerate(b):
        out[i] += sign*x
    return trim(out)


def shift(a, k):
    assert k >= 0
    if not a or k > N:
        return zero
    return (0,)*k + a[:N+1-k]


def times(a, b):
    if not a or not b:
        return zero
    c = [0]*min(N+1, len(a)+len(b)-1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b[:len(c)-i]):
                c[i+j] += x*y
    return trim(c)


def divide(a, m):  # divide by 1-q^m
    assert m > 0
    c = list(a) + [0]*(N+1-len(a))
    for n in range(m, N+1):
        c[n] += c[n-m]
    return trim(c)


def at(a, n):
    return a[n] if 0 <= n < len(a) else 0


def det(a):
    # Leibniz expansion with a subset recurrence
    d = len(a)
    sums = {0: one}
    for row in a:
        new = {}
        for mask, value in sums.items():
            for j in range(d):
                if mask & (1 << j):
                    continue
                key = mask | (1 << j)
                sign = (-1)**bin(mask >> (j+1)).count('1')
                new[key] = plus(new.get(key, zero), times(value, row[j]), sign)
        sums = new
    return sums[(1 << d)-1]


cache = lru_cache(maxsize=None)


@cache
def A(m, i):  # compute from the product, including a double numerator
    a = one
    for n in range(1, N+1):
        power = sum((n-x) % m == 0 for x in (0, i, -i))-1
        if power == -1:
            a = divide(a, n)
        elif power == 1:
            a = plus(a, shift(a, n), -1)
        else:
            assert power == 0
    return a


def flags(moduli, b):
    return det([[A(m, h+1 if b else m//2-h) for m in moduli]
                for h in range(len(moduli))])


def check(a, v, holes):
    assert v+2 <= N and at(a, v) == 1
    for n in range(N+1):
        if n < v or n-v in holes:
            assert at(a, n) == 0, (n, v, holes)
        else:
            assert at(a, n) > 0, (n, v, holes, at(a, n))


def support():
    odd = mixed = 0
    for d in range(2, 6):
        for ks in combinations(range(d, d+6), d):
            for b in [0, 1]:
                v = sum((k-1)*r*(r+b)+comb(r, 2)+b*r
                        for r, k in enumerate(ks[::-1]))
                holes = {1} if b else set()
                if ks[-1] == ks[-2]+1:
                    holes.add(1+b)
                a = flags(tuple(2*k+1 for k in ks), b)
                check(a, v, holes)
                odd += 1
        for ms in combinations(range(2*d, 2*d+7), d):
            a = flags(ms, 1)
            v = sum((m-2)*comb(r+1, 2) for r, m in enumerate(ms[::-1]))
            assert at(a, v) == 1 and at(a, v+1) == -int(ms[-1] == ms[-2]+1)
            assert all(at(a, i) == 0 for i in range(v))
            for _ in range(d-1):
                for i in range(1, N+1):
                    a = plus(a, shift(a, i))
            holes = {1} if d == 2 and ms[-1] == ms[-2]+1 else set()
            check(a, v, holes)
            mixed += 1
    print(f'Product determinants through degree {N}: {odd} odd, {mixed} mixed')
    for b in [0, 1]:
        print('d=2, moduli 5 and 7, b =', b, flags((5, 7), b)[:15])
    for ms in [(4, 5), (5, 6), (6, 7, 8)]:
        print('Uncorrected', ms, flags(ms, 1)[:24])


@cache
def gaussian(n, r):
    if not 0 <= r <= n:
        return zero
    if r == 0:
        return one
    return plus(gaussian(n-1, r-1), shift(gaussian(n-1, r), r))


def central():
    count = 0
    for c in range(4):
        for d in range(1, 5):
            for I in combinations(range(6), d):
                for J in combinations(range(6), d):
                    degree = sum(i*(i+c)-j*(j+c) for i, j in zip(I, J))
                    assert degree <= N
                    a = det([[gaussian(2*i+c, i-j) for j in J] for i in I])
                    if any(i < j for i, j in zip(I, J)):
                        assert not a
                    else:
                        w = sum(max(0, I[i]-J[j]+j-i)
                                for i, j in combinations(range(d), 2))
                        assert a and min(a) >= 0 and len(a) == degree-w+1
                        assert at(a, w) == a[-1] == 1
                        assert (a+(0,)*w) == (a+(0,)*w)[::-1]
                    count += 1
    print('Central Gaussian minors, all coefficients:', count)


@cache
def inv(n, base=1):
    a = one
    for m in range(1, n+1):
        a = divide(a, m*base)
    return a


def finite():
    count = 0
    for k in range(2, 8):
        for eps in (0, 1):
            M = 2*k+eps
            for i in range(1, k+1):
                beta = [inv(n, 2-eps) for n in range(7)]
                for step in range(k-1, 0, -1):
                    nxt = []
                    for n in range(7):
                        a = zero
                        for r in range(n+1):
                            a = plus(a, shift(times(beta[r], inv(n-r)),
                                              r*r+int(step >= i)*r))
                        nxt.append(a)
                    beta = nxt
                for n in range(7):
                    a = zero
                    for m in range(-n, n+1):
                        a = plus(a, shift(times(inv(n-m), inv(n+m)),
                                          M*m*(m-1)//2+i*m), 1-2*(m % 2))
                    assert a == beta[n], (n, k, i, eps)
                    count += 1
    print(f'Balanced finite sums through degree {N}, including modulus 14:', count)


@cache
def P(b, n, k):
    if k == 0:
        return one if n == 0 else zero
    a = zero
    for r in range(n+1):
        a = plus(a, shift(times(gaussian(n, r), P(b, r, k-1)), r*(r+b)))
    return a


def expansion():
    count = 0
    for ks in [(2, 3), (3, 6), (3, 4, 5), (3, 5, 6), (4, 5, 6, 7)]:
        d = len(ks)
        for b in (0, 1):
            # r_d >= 19 forces W >= 19*(19-3) > N
            total = zero
            for R in combinations(range(19), d):
                w = sum(r*(r+b-j) for j, r in enumerate(R))
                if w > N:
                    continue
                a = det([[P(b, r, k-1) for k in ks] for r in R])
                assert all(x >= 0 for x in a)
                a = shift(a, w)
                for j, r in enumerate(R):
                    missing = {r-i for i in R[:j]}
                    for m in range(1, r+1):
                        if m not in missing:
                            a = divide(a, m)
                total = plus(total, a)
            assert total == flags(tuple(2*k+1 for k in ks), b), (ks, b)
            count += 1
    print('Hook expansions compared with direct products:', count)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    support()
    central()
    finite()
    expansion()
    print('All checks passed.')
