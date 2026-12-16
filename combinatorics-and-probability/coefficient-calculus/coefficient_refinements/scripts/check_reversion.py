#!/usr/bin/env python3
"""Exact finite consistency checks for the coefficient-budget reversion section.

Fraction checks are not substitutes for the all-order proofs.  mpmath, if
present, supplies a separately labelled illustrative decimal table.  The
exact suite uses only the standard library.
"""
from fractions import Fraction as F
from math import comb
from pathlib import Path
import json


def mul(a, b, n):
    out = [F(0)] * (n + 1)
    for i, ai in enumerate(a[:n+1]):
        for j, bj in enumerate(b[:n+1-i]):
            out[i+j] += ai*bj
    return out


def positive_reversion(b, n):
    """Use T=w+sum b_m T^m, independently of Lagrange extraction."""
    t = [F(0)] * (n+1)
    t[1] = F(1)
    for j in range(2, n+1):
        power = t[:]
        for m in range(2, j+1):
            power = mul(power, t, j)
            t[j] += b.get(m, F(0))*power[j]
    return t


def lagrange_coefficient(b, n):
    c = [F(0)] * n
    for m, bm in b.items():
        if m-1 < n:
            c[m-1] = bm
    power = [F(1)] + [F(0)] * (n-1)
    out = power[n-1]
    for k in range(1, n):
        power = mul(power, c, n-1)
        out += comb(n+k-1, k)*power[n-1]
    return out/n


def exact_checks():
    cases = 0
    for b in [
        {2:F(1,5),3:F(1,5)},
        {2:F(3,7),4:F(2,9),7:F(1,11)},
        {3:F(5,13),6:F(1,4)},
        {m:F(2,5) for m in range(2,15)},
    ]:
        t = positive_reversion(b, 14)
        for n in range(1,15):
            assert t[n] == lagrange_coefficient(b,n)
            cases += 1

    schroeder = 0
    for M in [F(1,7),F(1,2),F(1),F(7,3)]:
        t = positive_reversion({m:M for m in range(2,15)},14)
        for n in range(2,15):
            formula = sum(F(comb(n+k-1,k)*comb(n-2,k-1), n)*M**k
                          for k in range(1,n))
            assert t[n] == formula
            schroeder += 1

    phases = 0
    for r in range(2,7):
        for s in range(r+1,10):
            # Three regimes at exact rational critical points.
            for tau in [F(1,3),F(2,3)]:
                M = 1/(r*tau**(r-1))
                assert M >= F(1,r)
                assert r*M*tau**(r-1) == 1
                assert tau-M*tau**r == F(r-1,r)*tau
                phases += 1
            for tau in [F(3,2),F(2)]:
                M = 1/(s*tau**(s-1))
                assert M <= F(1,s)
                assert s*M*tau**(s-1) == 1
                assert tau-M*tau**s == F(s-1,s)*tau
                phases += 1
            for lam in [F(0),F(1,3),F(1,2),F(1)]:
                M = (1-lam)*F(1,s)+lam*F(1,r)
                br = (s*M-1)/(s-r)
                bs = (1-r*M)/(s-r)
                assert br >= 0 and bs >= 0
                assert br+bs == M
                assert r*br+s*bs == 1
                assert 1-br-bs == 1-M
                phases += 1

    # Exact infinite l2 extremizer at a Pythagorean critical point.
    tau = F(3,5)
    norm_complement = F(4,5)
    assert tau*tau+norm_complement*norm_complement == 1
    M = norm_complement**3/(tau*(2-tau*tau))
    amplitude = M*norm_complement
    ratio = tau
    H = amplitude*tau*tau/(1-ratio*tau)
    Hp = amplitude*tau*(2-ratio*tau)/(1-ratio*tau)**2
    assert M == F(64,123)
    assert amplitude == F(256,615)
    assert amplitude**2/(1-ratio**2) == M*M
    assert Hp == 1
    assert tau-H == F(15,41)

    # Infinite l1 endpoint attainers for small positive budgets.
    endpoints = 0
    for r in range(2,9):
        for M in [F(1,1000),F(2,101),F(1,2*r),F(1,r)]:
            if M >= F(1,r):
                continue
            s = max(r+1,(M.denominator+M.numerator-1)//M.numerator)
            br = (s*M-1)/(s-r)
            bs = (1-r*M)/(s-r)
            assert br >= 0 and bs >= 0
            assert br+bs == M
            assert r*br+s*bs == 1
            endpoints += 1

    # Rank-one Hessian and exact affine critical-point fibers.
    b2,b3 = F(1,5),F(1,5)
    denominator = 2*b2+6*b3
    hessian = [[F(j*k)/denominator for k in [2,3]] for j in [2,3]]
    assert hessian == [[F(5,2),F(15,4)],[F(15,4),F(45,8)]]
    assert hessian[0][0]*hessian[1][1]-hessian[0][1]**2 == 0
    assert hessian[0][0]-2*hessian[0][1]+hessian[1][1] == F(5,8)
    delta = [F(3),F(-2)]
    assert 2*delta[0]+3*delta[1] == 0
    for shift in [F(-1,100),F(0),F(1,100)]:
        a2,a3=b2+shift*delta[0],b3+shift*delta[1]
        assert a2>0 and a3>0
        assert 2*a2+3*a3 == 1
        assert 1-a2-a3 == F(3,5)-shift

    return {
        "status":"PASS",
        "exact_arithmetic":"Python fractions.Fraction",
        "positive_reversion_vs_lagrange_coefficients":cases,
        "geometric_majorant_coefficients":schroeder,
        "finite_l1_phase_checks":phases,
        "infinite_l1_endpoint_attainers":endpoints,
        "rational_l2_extremizer":{
            "tau":"3/5","budget":"64/123","radius":"15/41",
            "amplitude":"256/615","geometric_ratio":"3/5"},
        "hessian_and_affine_fibers":"PASS",
        "proof_status":"Finite consistency checks; the paper gives all-order proofs."
    }


def numerical_table():
    try:
        import mpmath as mp
    except ImportError:
        return {"status":"SKIPPED", "reason":"Optional mpmath is unavailable."}
    mp.mp.dps=80
    rows=[]
    for p in [1,2,3,5,mp.inf]:
        M=mp.mpf(1);r=2
        if p==1:
            tau=mp.mpf(1)/2;rho=mp.mpf(1)/4
            norm_residual=mp.mpf(0);critical_residual=mp.mpf(0)
        else:
            q=mp.mpf(1) if p==mp.inf else mp.mpf(p)/(p-1)
            fun=lambda t:M*t**(r-1)*(r-(r-1)*t**q)/(1-t**q)**(1+1/q)-1
            lo=mp.mpf(0);hi=mp.mpf(1)
            for _ in range(280):
                mid=(lo+hi)/2
                if fun(mid)>0:hi=mid
                else:lo=mid
            tau=(lo+hi)/2
            rho=tau-M*tau**r/(1-tau**q)**(1/q)
            C=M*(1-tau**q)**(1-1/q)
            alpha=tau**(q-1)
            Hp=C*tau**(r-1)*(r-(r-1)*alpha*tau)/(1-alpha*tau)**2
            critical_residual=abs(Hp-1)
            norm_residual=mp.mpf(0) if p==mp.inf else abs(C**p/(1-alpha**p)-M**p)
            assert abs(rho-tau/(2-tau**q)) < mp.mpf('1e-70')
            assert critical_residual < mp.mpf('1e-70')
            assert norm_residual < mp.mpf('1e-70')
        rows.append({"p":"infinity" if p==mp.inf else p,
                     "tau":mp.nstr(tau,40),"radius":mp.nstr(rho,40),
                     "critical_residual":mp.nstr(critical_residual,5),
                     "norm_residual":mp.nstr(norm_residual,5)})
    return {"status":"PASS", "role":"Illustrative, not rigorous interval certification.",
            "working_precision_decimal_digits":80,"rows":rows}


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O: exact consistency checks use assertions.")
    report={"exact_checks":exact_checks(),"numerical_table":numerical_table()}
    print(json.dumps(report,indent=2))
