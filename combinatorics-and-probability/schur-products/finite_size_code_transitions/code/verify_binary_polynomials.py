#!/usr/bin/env python3
"""Exact population-weight checks for the binary Schur-power model.

These finite checks validate model conventions and the classical weight inputs.
They do not prove the asymptotic crossover theorem.
"""
from collections import Counter
from itertools import combinations
from math import comb
from pathlib import Path
import json


def gaussian_binary(n, d):
    num = den = 1
    for j in range(d):
        num *= 2**n-2**j
        den *= 2**d-2**j
    assert num % den == 0
    return num//den


def census(n, d):
    monomials = [sum(1<<i for i in inds)
                 for degree in range(1,d+1)
                 for inds in combinations(range(n),degree)]
    truths = [sum(1<<x for x in range(1<<n) if x & monomial == monomial)
              for monomial in monomials]
    D = len(truths)
    assert D == sum(comb(n,j) for j in range(1,d+1))
    table = 0
    weights = Counter({0:1})
    observed = {0}
    delta = 1<<(n-d)
    minimum_tables = []
    # Consecutive Gray-code polynomials differ in the bit indexed by v_2(i).
    for i in range(1,1<<D):
        column = (i & -i).bit_length()-1
        table ^= truths[column]
        assert table & 1 == 0  # The zero-constant convention.
        assert table not in observed
        observed.add(table)
        weight = table.bit_count()
        weights[weight] += 1
        if weight == delta:
            minimum_tables.append(table)
    positive = sorted(w for w in weights if w)
    assert positive[0] == delta
    if n >= d+2:
        assert positive[1] >= 3*delta//2
    expected_minima = ((1<<d)-1)*gaussian_binary(n,d)
    assert len(minimum_tables) == expected_minima
    for table in minimum_tables:
        support = [x for x in range(1<<n) if (table>>x)&1]
        x = support[0]
        stabilizer = {y^x for y in support}
        assert len(stabilizer) == delta and 0 in stabilizer
        assert all(a^b in stabilizer for a in stabilizer for b in stabilizer)
        assert 0 not in support
    return {"n":n,"d":d,"dimension":D,"functions_enumerated":1<<D,
            "nonzero_functions":(1<<D)-1,"minimum_population_weight":delta,
            "next_population_weight":positive[1],"minimum_flat_indicators":len(minimum_tables),
            "second_weight_gap_applicable":n>=d+2,
            "weight_distribution":{str(k):weights[k] for k in sorted(weights)}}


def main():
    cases = [census(n,d) for n,d in ((3,2),(4,2),(5,2),(4,3))]
    result = {"status":"all exact assertions passed","method":"complete truth-table enumeration by Gray code",
              "cases":cases,"functions_enumerated":sum(c["functions_enumerated"] for c in cases)}
    path = Path(__file__).resolve().parents[1] / "evidence" / "binary_polynomial_results.json"
    path.write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps({"status":result["status"],"functions_enumerated":result["functions_enumerated"],
                      "minimum_functions_checked_as_affine_flats":sum(c["minimum_flat_indicators"] for c in cases),
                      "output":str(path)},indent=2))


if __name__ == "__main__":
    main()
