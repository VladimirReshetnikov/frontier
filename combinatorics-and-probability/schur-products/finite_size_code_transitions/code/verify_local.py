#!/usr/bin/env python3
"""Exact finite checks for the rank-two extreme theorem; no Monte Carlo.

Uses only the Python standard library. GF(4)=GF(2)[x]/(x^2+x+1).
The theorem's asymptotic assertion is proved analytically, not by these checks.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb
from pathlib import Path
import json


class Field:
    def __init__(self, q):
        assert q in (2, 3, 4)
        self.q = q
        if q == 4:
            self.add = [[a ^ b for b in range(q)] for a in range(q)]
            def multiply(a, b):
                c = 0
                for i in range(2):
                    if (b >> i) & 1:
                        c ^= a << i
                if c & 4:
                    c ^= 7
                return c
            self.mul = [[multiply(a, b) for b in range(q)] for a in range(q)]
        else:
            self.add = [[(a + b) % q for b in range(q)] for a in range(q)]
            self.mul = [[a * b % q for b in range(q)] for a in range(q)]
        self.neg = [next(b for b in range(q) if self.add[a][b] == 0) for a in range(q)]
        self.inv = [0] + [next(b for b in range(q) if self.mul[a][b] == 1) for a in range(1, q)]

    def minus(self, a, b):
        return self.add[a][self.neg[b]]

    def wedge(self, x, y):
        return tuple(self.minus(self.mul[x[i]][y[j]], self.mul[x[j]][y[i]])
                     for i, j in combinations(range(len(x)), 2))

    def normalize(self, x):
        a = next((a for a in x if a), 0)
        return tuple(self.mul[self.inv[a]][b] for b in x) if a else None

    def dot(self, x, y):
        out = 0
        for a, b in zip(x, y):
            out = self.add[out][self.mul[a][b]]
        return out

    def rank(self, rows):
        rows = [list(x) for x in rows]
        r = 0
        for c in range(len(rows[0])):
            s = next((s for s in range(r, len(rows)) if rows[s][c]), None)
            if s is None:
                continue
            rows[r], rows[s] = rows[s], rows[r]
            v = self.inv[rows[r][c]]
            rows[r] = [self.mul[v][a] for a in rows[r]]
            for s in range(len(rows)):
                if s != r and rows[s][c]:
                    v = rows[s][c]
                    rows[s] = [self.minus(a, self.mul[v][b]) for a, b in zip(rows[s], rows[r])]
            r += 1
            if r == len(rows):
                break
        return r


def gaussian(n, k, q):
    if not 0 <= k <= n:
        return 0
    out = F(1)
    for j in range(k):
        out *= F(q**n-q**j, q**k-q**j)
    assert out.denominator == 1
    return out.numerator


def rank_two_representatives(q, n):
    field = Field(q)
    vectors = list(product(range(q), repeat=n))
    reps = {}
    for x in vectors:
        for y in vectors:
            wedge = field.normalize(field.wedge(x, y))
            if wedge is not None and wedge not in reps:
                reps[wedge] = (x, y)
    assert len(reps) == gaussian(n, 2, q)
    return field, vectors, reps


def check_geometry(q, n):
    field, vectors, reps = rank_two_representatives(q, n)
    e0 = (1,) + (0,) * (n-1)
    e1 = (0, 1) + (0,) * (n-2)
    base = field.normalize(field.wedge(e0, e1))
    overlap = sum(field.rank((e0, e1, *basis)) == 3 for rep, basis in reps.items() if rep != base)
    predicted = (q+1) * (gaussian(n-1, 1, q)-1)
    assert overlap == predicted
    return {"q": q, "n": n, "rank_two_projective_forms": len(reps),
            "overlap_neighbors": overlap, "predicted_neighbors": predicted}


def check_pair_laws(q):
    field = Field(q)
    vectors = list(product(range(q), repeat=4))
    # A=e0 wedge e1, B=e0 wedge e2, C=e2 wedge e3.
    overlap, disjoint, single = Counter(), Counter(), Counter()
    for x in vectors:
        for y in vectors:
            a = field.minus(field.mul[x[0]][y[1]], field.mul[x[1]][y[0]])
            b = field.minus(field.mul[x[0]][y[2]], field.mul[x[2]][y[0]])
            c = field.minus(field.mul[x[2]][y[3]], field.mul[x[3]][y[2]])
            overlap[a, b] += 1
            disjoint[a, c] += 1
            single[a] += 1
    denominator = q**8
    bias = F(1, q*q)
    mu = {a: (bias if a == 0 else 0) + (1-bias)/q for a in range(q)}
    for a in range(q):
        assert F(single[a], denominator) == mu[a]
        for b in range(q):
            predicted = (bias if (a, b) == (0, 0) else 0) + (1-bias)/(q*q)
            assert F(overlap[a, b], denominator) == predicted
            assert F(disjoint[a, b], denominator) == mu[a] * mu[b]
    p = (1-F(1,q)) * (1-F(1,q*q))
    both = sum(F(c, denominator) for (a,b),c in overlap.items() if a and b)
    rho = (both-p*p)/(p*(1-p))
    assert rho == F(q-1, q*q+q-1)
    assert 3*rho < 1
    return {"q": q, "latent_pairs_enumerated": denominator,
            "single_probability_nonzero": str(p), "overlap_correlation": str(rho),
            "all_joint_cells_checked": 2*q*q,
            "overlap_counts": {f"{a},{b}": overlap[a,b] for a in range(q) for b in range(q)},
            "disjoint_counts": {f"{a},{b}": disjoint[a,b] for a in range(q) for b in range(q)}}


def binomial_cdf(n, p, k):
    return sum((F(comb(n,j))*p**j*(1-p)**(n-j) for j in range(min(k,n)+1)), F(0))


def check_finite_cdf():
    q, n, N = 2, 3, 3
    field, vectors, reps = rank_two_representatives(q,n)
    reps = list(reps)
    patterns = Counter()
    for x in vectors:
        for y in vectors:
            sample = field.wedge(x,y)
            patterns[tuple(int(field.dot(rep,sample) != 0) for rep in reps)] += 1
    states = {tuple([0]*len(reps)): 1}
    for _ in range(N):
        updated = Counter()
        for state, count in states.items():
            for pattern, multiplicity in patterns.items():
                updated[tuple(a+b for a,b in zip(state,pattern))] += count*multiplicity
        states = updated
    denominator = q**(2*n*N)
    assert sum(states.values()) == denominator
    M = gaussian(n,2,q)
    B = (q+1)*(gaussian(n-1,1,q)-1)
    p = (1-F(1,q))*(1-F(1,q*q))
    result = []
    for k in range(N+1):
        a = binomial_cdf(N,p,k)
        b = sum((F(comb(N,j))*(1-F(1,q*q))**j*F(1,q*q)**(N-j)
                 *binomial_cdf(j,1-F(1,q),k)**2 for j in range(N+1)), F(0))
        mean = sum((F(count,denominator)*sum(w<=k for w in state) for state,count in states.items()), F(0))
        second = sum((F(count,denominator)*sum(w<=k for w in state)**2 for state,count in states.items()), F(0))
        assert mean == M*a
        assert second == M*a+M*B*b+M*(M-1-B)*a*a
        actual = sum((F(count,denominator) for state,count in states.items() if min(state)<=k), F(0))
        lower = M*a*a/(a+B*b+(M-1-B)*a*a)
        upper = min(F(1),M*a)
        assert lower <= actual <= upper
        result.append({"k": k, "cdf_exact": str(actual), "lower_bound": str(lower),
                       "upper_bound": str(upper), "first_moment": str(mean), "second_moment": str(second)})
    return {"q": q, "n": n, "N": N, "latent_designs_counted": denominator,
            "distinct_weight_states": len(states), "rows": result}


def main():
    result = {"status": "all exact assertions passed", "method": "exhaustive enumeration with integer counts and Fraction arithmetic",
              "field_four": "GF(2)[x]/(x^2+x+1)",
              "geometry": [check_geometry(q,n) for q,n in ((2,3),(2,4),(3,3),(3,4),(4,3),(4,4))],
              "pair_laws": [check_pair_laws(q) for q in (2,3,4)],
              "finite_minimum_cdf": check_finite_cdf()}
    output = Path(__file__).resolve().parents[1] / "evidence" / "local_exact.json"
    output.write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps({"status": result["status"], "geometry_cases": len(result["geometry"]),
                      "pair_law_queries": sum(r["latent_pairs_enumerated"] for r in result["pair_laws"]),
                      "latent_designs_for_cdf": result["finite_minimum_cdf"]["latent_designs_counted"],
                      "output": str(output)}, indent=2))


if __name__ == "__main__":
    main()
