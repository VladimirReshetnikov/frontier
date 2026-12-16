#!/usr/bin/env python3
"""Independent exact checks of the coefficient factorization.

The left side is computed by fixed-point substitution in truncated multivariate
power series. The right side uses a finite determinant and univariate powers.
Only the Python standard library is needed. These checks supplement the proofs.
"""
from fractions import Fraction as Q
from itertools import product, permutations
from math import factorial
import json
import random


class Series:
    def __init__(self, bounds):
        self.bounds = tuple(bounds)
        self.d = len(bounds)
        self.zero = (0,) * self.d
        self.order = sum(bounds)

    def constant(self, q):
        return {self.zero: Q(q)} if q else {}

    def add(self, a, b):
        out = dict(a)
        for k, v in b.items():
            out[k] = out.get(k, Q(0)) + v
            if not out[k]:
                del out[k]
        return out

    def scale(self, a, q):
        return {k: v * q for k, v in a.items() if v * q}

    def mul(self, a, b):
        out = {}
        for k, u in a.items():
            for l, v in b.items():
                m = tuple(x + y for x, y in zip(k, l))
                if all(x <= n for x, n in zip(m, self.bounds)):
                    out[m] = out.get(m, Q(0)) + u * v
        return {k: v for k, v in out.items() if v}

    def shift(self, a, i):
        out = {}
        for k, v in a.items():
            m = list(k)
            m[i] += 1
            if m[i] <= self.bounds[i]:
                out[tuple(m)] = v
        return out

    def exp(self, a):
        assert not a.get(self.zero, 0)
        result = term = self.constant(1)
        for k in range(1, self.order + 1):
            term = self.scale(self.mul(term, a), Q(1, k))
            result = self.add(result, term)
            if not term:
                break
        return result

    def compose(self, coefficients, a):
        result, term = {}, self.constant(1)
        for k in range(1, len(coefficients)):
            term = self.mul(term, a)
            result = self.add(result, self.scale(term, coefficients[k]))
        return result


def direct_coefficient(A, c, profiles, n):
    ring = Series(n)
    w = [{} for _ in n]
    for _ in range(sum(n) + 1):
        gw = [ring.compose(g, v) for g, v in zip(profiles, w)]
        new = []
        for i in range(len(n)):
            h = {}
            for j in range(len(n)):
                h = ring.add(h, ring.scale(gw[j], A[i][j]))
            new.append(ring.shift(ring.exp(h), i))
        if new == w:
            break
        w = new
    gw = [ring.compose(g, v) for g, v in zip(profiles, w)]
    h = {}
    for j in range(len(n)):
        h = ring.add(h, ring.scale(gw[j], c[j]))
    return ring.exp(h).get(tuple(n), Q(0))


def det(a):
    n = len(a)
    if not n:
        return Q(1)
    out = Q(0)
    for perm in permutations(range(n)):
        inv = sum(perm[i] > perm[j] for i in range(n) for j in range(i + 1, n))
        term = Q((-1) ** inv)
        for i in range(n):
            term *= a[i][perm[i]]
        out += term
    return out


def scalar_P(g, n, beta):
    # [u^n] sum_{k=1}^n beta^(k-1) G(u)^k/k!, including beta=0.
    power = [Q(1)] + [Q(0)] * n
    answer = Q(0)
    for k in range(1, n + 1):
        power = [sum((power[r] * g[m-r] for r in range(m)
                      if m-r < len(g)), Q(0)) for m in range(n + 1)]
        answer += power[n] * beta ** (k - 1) / factorial(k)
    return answer


def factorized_coefficient(A, c, profiles, n):
    active = [j for j, v in enumerate(n) if v]
    if not active:
        return Q(1)
    beta = {j: c[j] + sum(n[i] * A[i][j] for i in active) for j in active}
    mat = [[(beta[j] if i == j else 0) - n[i] * A[i][j]
            for j in active] for i in active]
    out = det(mat)
    for j in active:
        out *= scalar_P(profiles[j], n[j], beta[j])
    return out


def forest_sum(A, c, n):
    d = len(n)
    total = Q(0)
    # parent[j]=-1 denotes a root, otherwise j -> parent[j].
    options = [[-1] + [i for i in range(d) if i != j and A[i][j]] for j in range(d)]
    for parents in product(*options):
        valid = True
        for j in range(d):
            seen, cur = set(), j
            while cur != -1:
                if cur in seen:
                    valid = False
                    break
                seen.add(cur)
                cur = parents[cur]
            if not valid:
                break
        if valid:
            weight = Q(1)
            for j, i in enumerate(parents):
                weight *= c[j] if i == -1 else n[i] * A[i][j]
            total += weight
    return total


def main():
    rng = random.Random(20261214)
    checks = 0
    degenerate = 0
    for d, cases in [(1, 25), (2, 50), (3, 30)]:
        for case in range(cases):
            n = [rng.randint(0, 3 if d < 3 else 2) for _ in range(d)]
            A = [[Q(rng.randint(-2, 2)) for _ in range(d)] for _ in range(d)]
            c = [Q(rng.randint(-2, 2)) for _ in range(d)]
            profiles = [[Q(0)] + [Q(rng.randint(-2, 2), factorial(k))
                                  for k in range(1, max(n + [1]) + 1)]
                        for _ in range(d)]
            if case % 4 == 0:
                profiles[0][1] = Q(0)
                degenerate += 1
            if case % 5 == 0:
                # Force a beta to vanish, exercising the polynomial formula.
                c[0] = -sum(n[i] * A[i][0] for i in range(d))
            lhs = direct_coefficient(A, c, profiles, n)
            rhs = factorized_coefficient(A, c, profiles, n)
            assert lhs == rhs, (A, c, profiles, n, lhs, rhs)
            checks += 1
    forest_checks = 0
    for d in range(1, 5):
        for _ in range(12):
            A = [[rng.randint(0, 3) for _ in range(d)] for _ in range(d)]
            c = [rng.randint(0, 3) for _ in range(d)]
            n = [rng.randint(1, 4) for _ in range(d)]
            beta = [c[j] + sum(n[i] * A[i][j] for i in range(d)) for j in range(d)]
            M = [[(beta[j] if i == j else 0) - n[i] * A[i][j]
                  for j in range(d)] for i in range(d)]
            assert det(M) == forest_sum(A, c, n)
            forest_checks += 1
    # Mixed Touchard/rising-factorial example: n=(3,2), A is the all-one matrix.
    example = []
    for t in range(6):
        A = [[1, 1], [1, 1]]
        profiles = [[Q(0), Q(1), Q(1,2), Q(1,6)],
                    [Q(0), Q(1), Q(1,2), Q(1,3)]]
        direct = direct_coefficient(A, [t, t], profiles, [3, 2])
        predicted = Q(t * (t+5) * (t+6) * (t*t+13*t+41), 12)
        assert direct == predicted
        example.append({"t": t, "coefficient": str(direct)})
    print(json.dumps({"status": "PASS", "fixed_point_comparisons": checks,
                      "forced_degenerate_profiles": degenerate,
                      "forest_enumerations": forest_checks,
                      "mixed_profile_example": example,
                      "arithmetic": "exact fractions; no floating-point comparisons"}, indent=2))


if __name__ == "__main__":
    main()
