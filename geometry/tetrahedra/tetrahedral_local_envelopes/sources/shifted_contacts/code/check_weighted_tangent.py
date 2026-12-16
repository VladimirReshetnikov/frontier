#!/usr/bin/env python3
"""Exact scalar certificate for weighted_tangent_depth.tex; standard library."""
from fractions import Fraction as F
import json

def mul(p, q):
    r = [F(0)] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            r[i+j] += x*y
    return r

def add(p, q):
    r = [F(0)] * max(len(p), len(q))
    for i, x in enumerate(p): r[i] += x
    for i, x in enumerate(q): r[i] += x
    return r

def scale(p, x): return [v*x for v in p]
def evaluate(p, x):
    value = F(0)
    for c in reversed(p): value = value*x+c
    return value

T, J, M, k, a = F(7,100), F(19,300), F(111,50), F(1,5), F(53,100)
e_min = F(321,5000)
assert M*M/3 == F(4107,2500)
assert M < 3 and 3+T < 2*M
assert e_min-e_min*e_min/5-J == F(15877,375000000) > 0
assert k*T < a

# A coordinate outside (1-at,1+at) has product <1.
fplus = scale(mul([F(1), a], mul([F(2),-a,k], [F(2),-a,k])), F(1,4))
fplus[0] -= 1
assert fplus[:2] == [0,0]
q = fplus[2:]
assert q == [-F(427,40000),F(360877,4000000),-F(1809,100000),F(53,10000)]
q_upper = q[0]+sum(max(F(0),v)*T**i for i,v in enumerate(q) if i)
assert q_upper == -F(21789173,5000000000) < 0
fminus = scale(mul([F(1),-a], mul([F(2),a,k],[F(2),a,k])),F(1,4))
fminus[0] -= 1
assert all(x-y >= 0 for x,y in zip(fplus,fminus))

# Capped-contact centered variance, exact as a polynomial in t.
V = add([M*M], add(mul([3-M,1],[3-M,1]),scale(mul([3,1],[3,1]),-F(1,3))))
left = scale(mul(mul([3,1],[3,1]), mul(mul([1,-k],[1,-k]),[1,-a/3])),F(1,9))
right = scale(mul(V,[2,0,k]),k)
P = add(left,scale(right,-1))
assert P == [-F(46,3125),F(133,500),-F(49763,93750),F(683,33750),-F(322,16875),-F(53,67500)]
P_at_J = evaluate(P,J)
assert P_at_J == F(390486272353,164025000000000000) > 0
derivative = [i*c for i,c in enumerate(P) if i]
derivative_lower = derivative[0]+sum(min(F(0),v)*T**i for i,v in enumerate(derivative) if i)
assert derivative_lower == F(258742322027,1350000000000) > 0

Q = scale(add(add([1],scale(mul([0,1,-k],mul([3,0,k],[3,0,k])),-F(1,3))), add(mul(mul([0,1,-k],[0,1,-k]),[3,0,k]),scale(mul(mul([0,1,-k],[0,1,-k]),[0,1,-k]),-1))),2)
# Improved shifted-row product bound, independently of the weighted tangent.
cubic_margin = F(4,25)**2-(2+T)**3*T/27
assert cubic_margin == F(260437,100000000) > 0
assert (1-T)**3-F(29,25)*T*T == F(798673,1000000) > F(7,10)
assert F(29,25)*T < F(1,10)
assert 1+3*F(49,100)*T < F(6,5)
assert 3*F(63,100)**2*F(7,10)-F(1,10)*F(6,5) > 0
d = [F(0),F(1),-k]
q = [F(0),F(0),k]
one_minus_d = [F(1),-F(1),k]
b = mul(d,[F(29,25),-F(1),k])
Qnew = scale(add(mul(mul(one_minus_d,one_minus_d),one_minus_d),scale(mul(b,q),-1)),2)
assert Qnew == [F(2),-F(6),F(36,5),-F(608,125),F(1208,625),-F(2,5),F(4,125)]
improvement = scale(mul([0,0,0,1],mul([5,-1],[63,0,5])),F(2,1875))
assert add(Qnew,scale(Q,-1)) == improvement
result = {
    "status":"PASS",
    "theta_max":str(M*M/3),
    "e_range":[str(e_min),str(T)],
    "diagonal_coefficient":str(k),
    "coordinate_polynomial_upper":str(q_upper),
    "variance_polynomial_coefficients":[str(x) for x in P],
    "P_at_19_over_300":str(P_at_J),
    "P_derivative_lower":str(derivative_lower),
    "old_shifted_row_gap_polynomial_coefficients":[str(x) for x in Q],
    "new_shifted_row_cubic_margin":str(cubic_margin),
    "depth_gap_polynomial_coefficients":[str(x) for x in Qnew],
}
print(json.dumps(result,indent=2))
