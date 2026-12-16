#!/usr/bin/env python3
"""Exact arithmetic checks for the integral-Gram phase theorem.

This does not run the full (very large) quantifier-elimination program and does
not establish global optimality of the five-direction secular example.
Python 3.10+ and SymPy are required. No network access is used.
"""
from __future__ import annotations
from decimal import Decimal, localcontext, ROUND_FLOOR
from fractions import Fraction as F
from functools import reduce
from itertools import combinations
from math import gcd, isqrt
from pathlib import Path
import csv
import json
import random
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "checks"
OUT.mkdir(exist_ok=True)


def det(v, w):
    return v[0] * w[1] - v[1] * w[0]


def energy(weights, kernel):
    return sum(weights[i] * weights[j] * kernel[i][j]
               for i in range(len(weights)) for j in range(i + 1, len(weights)))


def fraction_string(x):
    x = F(x)
    return str(x.numerator) if x.denominator == 1 else f"{x.numerator}/{x.denominator}"


def symbolic_concentration():
    a = sp.symbols("a")
    w0, w1, w2 = sp.symbols("w0 w1 w2")
    k01, k02, k12 = sp.symbols("k01 k02 k12")
    w = [w0, w1, w2]
    m = sum(w)
    t = m*m - sum(x*x for x in w)
    beta = 1-a*m
    u = [a*w0+beta, a*w1, a*w2]
    old = w0*w1*k01+w0*w2*k02+w1*w2*k12
    new = u[0]*u[1]*k01+u[0]*u[2]*k02+u[1]*u[2]*k12
    identities = {
        "total_mass": sp.expand(sum(u)-1),
        "collision_complement": sp.expand(1-sum(x*x for x in u)
            - a*a*t - 2*a*beta*(m-w0)),
        "energy": sp.expand(new-a*a*old-a*beta*(w1*k01+w2*k02)),
    }
    assert all(v == 0 for v in identities.values())
    rng = random.Random(20261128)
    checked = 0
    for _ in range(150):
        size = rng.randrange(2, 9)
        nums = [rng.randrange(1, 30) for _ in range(size)]
        denominator = sum(nums) + rng.randrange(0, 30)
        weights = [F(v, denominator) for v in nums]
        m = sum(weights)
        k = [[0]*size for _ in range(size)]
        for i in range(size):
            for j in range(i):
                k[i][j] = k[j][i] = rng.randrange(1, 20)
        t = m*m-sum(v*v for v in weights)
        e = energy(weights, k)
        ai = [m-v for v in weights]
        di = [sum(weights[j]*k[i][j] for j in range(size)) for i in range(size)]
        index = min(range(size), key=lambda i: di[i]/ai[i])
        assert di[index]/ai[index] <= 2*e/t
        assert sum(weights[i]*ai[i] for i in range(size)) == t
        assert sum(weights[i]*di[i] for i in range(size)) == 2*e
        for alpha in [F(0), F(1, 7), F(1, 2), F(6, 7), F(1)]:
            beta = 1-alpha*m
            u = [alpha*v for v in weights]
            u[index] += beta
            tu = 1-sum(v*v for v in u)
            eu = energy(u, k)
            assert sum(u) == 1 and min(u) >= 0
            assert tu == alpha*alpha*t + 2*alpha*beta*ai[index]
            assert eu == alpha*alpha*e + alpha*beta*di[index]
            assert eu*t <= e*tu
            checked += 1
        endpoint = t + 2*(1-m)*ai[index]
        assert endpoint >= t > 0
    return {"symbolic_identities": {k: str(v) for k,v in identities.items()},
            "exact_rational_cases": checked, "passed": True}


def secular_check():
    vectors = [(1,0),(0,1),(1,1),(1,3),(2,5)]
    k = sp.Matrix([[det(u,v)**2 for v in vectors] for u in vectors])
    x = sp.Matrix([v[0]**2 for v in vectors])
    y = sp.Matrix([v[1]**2 for v in vectors])
    z = sp.Matrix([v[0]*v[1] for v in vectors])
    assert k == x*y.T+y*x.T-2*z*z.T
    assert k.rank() == 3
    t, s = sp.symbols("t s")
    one = sp.ones(len(vectors), 1)
    f = sp.factor((one.T*(k+t*sp.eye(len(vectors))).inv()*one)[0])
    p,q = sp.fraction(f)
    p,q = sp.expand(p),sp.expand(q)
    secular = sp.expand(s*p*p+sp.diff(p,t)*q-p*sp.diff(q,t))
    assert sp.degree(p,t) == 3 and sp.degree(q,t) == 4
    assert sp.gcd(p,q) == 1 and sp.degree(secular,t) == 6
    t0 = 1000
    assert t0 > max(sum(abs(v) for v in k.row(i)) for i in range(k.rows))
    w = (k+t0*sp.eye(k.rows)).inv()*one
    w /= sum(w)
    s0 = sum(v*v for v in w)
    e = (w.T*k*w)[0]/2
    alpha = 1/f.subs(t,t0)
    assert all(v>0 for v in w) and sum(w)==1
    assert (k+t0*sp.eye(k.rows))*w == alpha*one
    assert sp.simplify(s0 + sp.diff(f,t).subs(t,t0)/f.subs(t,t0)**2) == 0
    assert secular.subs({t:t0,s:s0}) == 0
    assert e == (alpha-t0*s0)/2
    data = {
        "directions": vectors, "kernel": k.tolist(), "rank": 3,
        "P": str(p), "Q": str(q), "secular_polynomial": str(secular),
        "secular_degree": 6, "coprime": True,
        "t": t0, "weights": [str(v) for v in w],
        "s": str(s0), "energy": str(e),
        "positive_definite_by_strict_diagonal_dominance": True,
        "scope": "Exact optimum for this fixed support at the listed s; not a claimed global lattice optimum.",
        "passed": True,
    }
    return data


def sign_surd(a: F, b: F, q: F) -> int:
    """Exact sign of a+b*sqrt(q), for q>=0."""
    if q == 0 or b == 0:
        return (a>0)-(a<0)
    if b > 0:
        if a >= 0:
            return 1
        value = b*b*q-a*a
    else:
        if a <= 0:
            return -1
        value = a*a-b*b*q
    return (value>0)-(value<0)


def floor_surd(a: F, b: F, q: F) -> int:
    with localcontext() as ctx:
        ctx.prec = 100
        dec = Decimal(a.numerator)/Decimal(a.denominator)
        dec += (Decimal(b.numerator)/Decimal(b.denominator)
                * (Decimal(q.numerator)/Decimal(q.denominator)).sqrt())
        result = int(dec.to_integral_value(rounding=ROUND_FLOOR))
    # The decimal approximation proposes a floor; these exact inequalities certify it.
    while sign_surd(a-result,b,q) < 0:
        result -= 1
    while sign_surd(a-result-1,b,q) >= 0:
        result += 1
    assert sign_surd(a-result,b,q) >= 0
    assert sign_surd(a-result-1,b,q) < 0
    return result


def four_squares(value: int):
    assert value >= 0
    for a in range(isqrt(value),-1,-1):
        remainder = value-a*a
        reduced = remainder
        while reduced and reduced%4 == 0:
            reduced //= 4
        if reduced%8 == 7:
            continue
        for b in range(isqrt(remainder),-1,-1):
            r2 = remainder-b*b
            for c in range(isqrt(r2),-1,-1):
                d2 = r2-c*c
                d = isqrt(d2)
                if d*d == d2:
                    result = [a,b,c,d]
                    assert sum(x*x for x in result) == value
                    return result
    raise AssertionError("Lagrange four-square search failed")


def exact_count_witness(n: int):
    z_target = n*n//5
    M = isqrt(4*n)
    if M*M < 4*n:
        M += 1
    N = n-8*M
    Z = z_target-4*M*(M-1)
    sb = F(2*Z-3*N,N*N)
    sn = F(n+2*z_target,n*n)
    assert F(1,3) <= sb < 1
    q = 6*sb-2
    # a=(1+sqrt(q))/3, b=(2-sqrt(q))/6; a+2b=1 and a²+2b²=sb.
    base = [(1,0),(0,1),(1,1)]
    surds = [(F(N,3),F(N,3)),(F(N,3),F(-N,6)),(F(N,3),F(-N,6))]
    counts = [floor_surd(a,b,q) for a,b in surds]
    needed = N-sum(counts)
    assert 0 <= needed < len(counts)
    for i,(a,b) in enumerate(surds):
        if needed and sign_surd(a-counts[i],b,q) > 0:
            counts[i] += 1
            needed -= 1
    assert needed == 0 and sum(counts)==N
    Zbase = sum(v*(v-1)//2 for v in counts)
    deficit = Z-Zbase
    assert 0 <= deficit <= M*M
    xs = four_squares(deficit)
    reserve = [(j,1) for j in range(2,10)]
    rcounts = [value for x in xs for value in (M+x,M-x)]
    vectors, mults = base+reserve, counts+rcounts
    assert sum(mults) == n and all(m>=0 for m in mults)
    z_actual = sum(m*(m-1)//2 for m in mults)
    assert z_actual == z_target
    aa = sum(m*v[0]**2 for m,v in zip(mults,vectors))
    ab = sum(m*v[0]*v[1] for m,v in zip(mults,vectors))
    bb = sum(m*v[1]**2 for m,v in zip(mults,vectors))
    gram = aa*bb-ab*ab
    cb = sum(mults[i]*mults[j]*det(vectors[i],vectors[j])**2
             for i,j in combinations(range(len(vectors)),2))
    assert gram==cb > 0
    divisor = reduce(gcd,(abs(det(vectors[i],vectors[j]))
                         for i,j in combinations(range(len(vectors)),2)
                         if mults[i] and mults[j]),0)
    assert divisor==1
    assert abs(sb-sn)**2*n <= 250**2
    csv_path = OUT/f"exact_witness_{n}.csv"
    with csv_path.open("w",newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["x","y","multiplicity"])
        writer.writerows((v[0],v[1],m) for v,m in zip(vectors,mults))
    return {
        "n": n, "z": z_target, "s_n": fraction_string(sn),
        "reserve_M": M, "base_N": N, "s_b": fraction_string(sb),
        "base_counts": counts, "base_zeros": Zbase,
        "correction_deficit": deficit, "four_squares": xs,
        "reserve_counts": rcounts, "gram_matrix": [[aa,ab],[ab,bb]],
        "gram_determinant": gram, "cauchy_binet_sum": cb, "minor_gcd": divisor,
        "normalized_energy": fraction_string(F(gram,n*n)),
        "asymptotic_value": "3/10", "csv": csv_path.name, "passed": True,
    }


def constants_check():
    s0,s1 = F(1,5),F(4,5)
    K = (F(2)/s0).__ceil__()
    C0 = K*K+1
    D0 = 2*C0/(1-s1)+3
    R = (2*D0*K).__ceil__()
    phi = list(range(R+1))
    for p in range(2,R+1):
        if phi[p] == p:
            for j in range(p,R+1,p):
                phi[j] -= phi[j]//p
    phi[1] = 1
    cardinality = 4*sum(phi[1:])
    constant_check = F(192)+F(2608,48)+F(384,2304)
    assert constant_check <= 250
    return {
        "interval_s": [fraction_string(s0),fraction_string(s1)],
        "K": K, "C0": C0, "D0": fraction_string(D0), "R": R,
        "number_of_primitive_directions": cardinality,
        "radius_bound_is_not_a_practical_enumeration_claim": True,
        "error_coefficient_for_n_at_least_2304": fraction_string(constant_check),
        "error_coefficient_upper_bound": 250, "passed": True,
    }


def main():
    result = {
        "concentration": symbolic_concentration(),
        "sextic": secular_check(),
        "exact_count_witnesses": [exact_count_witness(n) for n in [10000,1000000,100000003]],
        "finite_bound": constants_check(),
        "all_checks_passed": True,
    }
    def convert(obj):
        if isinstance(obj,sp.Integer):
            return int(obj)
        raise TypeError(type(obj).__name__)
    (OUT/"verification.json").write_text(json.dumps(result,indent=2,default=convert)+"\n")
    print(json.dumps({
        "all_checks_passed": True,
        "rational_concentration_cases": result["concentration"]["exact_rational_cases"],
        "secular_degree": result["sextic"]["secular_degree"],
        "exact_count_witness_n": [v["n"] for v in result["exact_count_witnesses"]],
        "report": str(OUT/"verification.json")},indent=2))

if __name__ == "__main__":
    main()
