#!/usr/bin/env python3
"""Exact rational certificate for the 64 -> 16 -> 8 -> 4 streamed schedule.

No floating point arithmetic is used in the proved comparisons.  This checks
finite constants and packing exponents; the unbounded recurrence is proved in
polynomial_space_schedule.tex, conditional on the cited contraction interface.
"""
from fractions import Fraction as F
from math import isqrt, prod
from decimal import Decimal, localcontext
import json
from pathlib import Path


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def sub(a, b):
    return a[0] - b[1], a[1] - b[0]


def mul(a, b):
    assert a[0] >= 0 and b[0] >= 0
    return a[0] * b[0], a[1] * b[1]


def div(a, b):
    assert a[0] >= 0 and b[0] > 0
    return a[0] / b[1], a[1] / b[0]


def rat(a):
    a = F(a)
    return a, a


def sqrt_interval(a):
    assert a[0] >= 0
    scale = 10**70
    low = isqrt(a[0].numerator * scale**2 // a[0].denominator)
    high = isqrt(a[1].numerator * scale**2 // a[1].denominator)
    return F(low, scale), F(high + 1, scale)


def atan_interval(inv, terms=100):
    x = F(1, inv)
    total = sum(((-1)**j * x**(2*j + 1) / (2*j + 1)
                 for j in range(terms)), F(0))
    nxt = x**(2*terms + 1) / (2*terms + 1)
    if terms % 2 == 0:
        return total, total + nxt
    return total - nxt, total


def ln2_interval(terms=180):
    x = F(1, 3)
    total = 2 * sum((x**(2*j + 1) / (2*j + 1)
                     for j in range(terms)), F(0))
    tail = 2 * x**(2*terms + 1) / ((2*terms + 1) * (1-x*x))
    return total, total + tail


PI = sub(mul(rat(16), atan_interval(5)),
         mul(rat(4), atan_interval(239)))
LN2 = ln2_interval()
KAPPA = div(mul(PI, sqrt_interval(rat(2))), LN2)
Q = F(63, 100)


def b(r):
    return sqrt_interval(rat(F((r-1)*(4*r+10), 9*r*r)))


def schedule_constant(prefix, eta, tail=F(2,35)):
    mu = F(1)
    total = rat(0)
    route = []
    for r, taper in zip(prefix, eta):
        term = div(mul(rat(mu), b(r)), sqrt_interval(rat(taper)))
        total = add(total, term)
        route.append(mul(KAPPA, term))
        mu *= F(2,r)
    denominator = mul(sqrt_interval(rat(tail*(1-Q))),
                      sub(rat(1), div(rat(F(1,2)), sqrt_interval(rat(Q)))))
    tailterm = div(mul(rat(mu), b(4)), denominator)
    route.append(mul(KAPPA, tailterm))
    return mul(KAPPA, add(total, tailterm)), route


def gates(delta, prefix, eta):
    a = F(0)
    out = []
    for depth, (r, taper) in enumerate(zip(prefix, eta)):
        k = r.bit_length()-1
        assert r == 2**k
        prev = a
        a += taper
        if depth == 0:
            qr = delta + k*a
            q2c = delta + 2*k*a
        else:
            qr = max(delta, prev) + k*a
            q2c = prev + 2*k*a
        lq2 = (1 + 2*k)*a
        assert qr <= 1 and q2c <= 1 and lq2 <= 1
        out.append({"depth":depth,"r":r,"eta":str(taper),"cumulative":str(a),
                    "QR":str(qr),"Q2C":str(q2c),"LQ2":str(lq2)})
    assert a == F(1,7)
    assert a + F(2,35) == F(1,5)
    # Tail: prior packet exponent <= 1/5, with the same Lambda margin.
    assert max(delta,F(1,5))+2*F(1,5) < 1
    assert F(1,5)+4*F(1,5) == 1
    assert 5*F(1,5) == 1
    assert Q > F(11,20)
    assert Q > F(1,4)
    return out


def allocation_marginals(eta):
    """KKT certificate: decreasing marginals certify all prefix caps tight."""
    coeff = [b(64), div(b(16),rat(32)), div(b(8),rat(256))]
    tailden = mul(rat(1024),mul(sqrt_interval(rat(1-Q)),
                  sub(rat(1),div(rat(F(1,2)),sqrt_interval(rat(Q))))))
    coeff.append(div(b(4),tailden))
    tapers = list(eta)+[F(2,35)]
    marg = [div(c,mul(rat(t),sqrt_interval(rat(t))))
            for c,t in zip(coeff,tapers)]
    assert all(marg[j][0] > marg[j+1][1] for j in range(3))
    return marg


def dec(x):
    with localcontext() as ctx:
        ctx.prec = 45
        return str(Decimal(x.numerator) / Decimal(x.denominator))


def record(interval):
    return {"lower_rational":str(interval[0]),"upper_rational":str(interval[1]),
            "lower_decimal":dec(interval[0]),"upper_decimal":dec(interval[1])}


def main():
    prefix = (64,16,8)
    eta14 = (F(1,13),F(4,117),F(2,63))
    eta12 = (F(11,144),F(5,144),F(2,63))
    c14, stages14 = schedule_constant(prefix, eta14)
    c12, stages12 = schedule_constant(prefix, eta12)
    old, _ = schedule_constant((32,16,8),(F(1,11),F(2,99),F(2,63)))
    assert c14[1] < F(413,25)  # 16.52
    assert c12[1] < F(16569,1000)
    assert c12[1] < old[0]
    assert c14[1] < c12[0]
    # Catch the tempting but invalid unmodified 1/12-degree composition.
    invalid_root = F(1,12)+12*F(1,13)
    assert invalid_root == F(157,156) and invalid_root > 1
    # The number of flags is fixed, but explicitly greater than the old one.
    nflags64 = prod(2**i-1 for i in range(1,7))
    nflags32 = prod(2**i-1 for i in range(1,6))
    assert nflags64 == 615195 and nflags32 == 9765
    result = {"status":"all exact assertions passed","q":str(Q),
              "C_degree_1_14":record(c14),"C_degree_1_12":record(c12),
              "prior_degree_1_12":record(old),
              "improvement_same_premise_percent":record(
                  mul(rat(100),div(sub(old,c12),old))),
              "improvement_direct_sat_percent":record(
                  mul(rat(100),div(sub(old,c14),old))),
              "stage_coefficients_degree_1_14":[record(x) for x in stages14],
              "stage_coefficients_degree_1_12":[record(x) for x in stages12],
              "gates_degree_1_14":gates(F(1,14),prefix,eta14),
              "gates_degree_1_12":gates(F(1,12),prefix,eta12),
              "allocation_marginals_degree_1_14":[record(x) for x in allocation_marginals(eta14)],
              "allocation_marginals_degree_1_12":[record(x) for x in allocation_marginals(eta12)],
              "negative_control_invalid_root":str(invalid_root),
              "flags64":nflags64,"flags32":nflags32,
              "proof_scope":"Finite coefficient and packing certificate; no end-to-end solver or formal verification."}
    output = Path(__file__).resolve().parent.parent / "results/polynomial_space_certificate.json"
    output.write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps({"status":result["status"],
          "C_degree_1_14":dec(c14[1]),"C_degree_1_12":dec(c12[1]),
          "prior":dec(old[0]),"output":str(output)},indent=2))


if __name__ == "__main__":
    main()
