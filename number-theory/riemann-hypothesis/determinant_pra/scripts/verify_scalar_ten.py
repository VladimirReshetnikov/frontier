#!/usr/bin/env python3
"""Exact polynomial checks for TerminalScalarTen.lean.

Standard-library only. This checks the arithmetic certificates, not Lean
elaboration or the availability of the hypotheses at prime-remainder data.
Every polynomial coefficient is an exact Python integer. A monomial is an
ordered tuple of variable names, with repetition for powers.
"""

from collections import defaultdict
import json


class P:
    def __init__(self, terms=0):
        if isinstance(terms, int):
            terms = {(): terms} if terms else {}
        self.t = {m: c for m, c in terms.items() if c}

    @staticmethod
    def coerce(x):
        return x if isinstance(x, P) else P(x)

    def __add__(self, other):
        other = self.coerce(other)
        out = defaultdict(int, self.t)
        for m, c in other.t.items():
            out[m] += c
        return P(out)

    __radd__ = __add__

    def __neg__(self):
        return P({m: -c for m, c in self.t.items()})

    def __sub__(self, other):
        return self + -self.coerce(other)

    def __rsub__(self, other):
        return self.coerce(other) + -self

    def __mul__(self, other):
        other = self.coerce(other)
        out = defaultdict(int)
        for m, c in self.t.items():
            for n, d in other.t.items():
                out[tuple(sorted(m + n))] += c * d
        return P(out)

    __rmul__ = __mul__

    def evaluate(self, values):
        total = 0
        for m, c in self.t.items():
            for name in m:
                c *= values[name]
            total += c
        return total


def var(name):
    return P({(name,): 1})


names = "r v H U T W vp vm gp gm eu el idx ell C E".split()
r, v, H, U, T, W, vp, vm, gp, gm, eu, el, idx, ell, C, E = map(var, names)
checks = []


def identity(name, lhs, rhs):
    delta = P.coerce(lhs) - rhs
    if delta.t:
        raise AssertionError((name, delta.t))
    checks.append({"name": name, "status": "PASS", "method": "exact polynomial identity"})


# A slack is right-hand side minus left-hand side of an assumed inequality.
upper = vm + r*H + r*W + r*U + 2*r*gp + eu - (vp + r*T + 2*r*gm)
lower8 = vp + 8*v*U + 2*r*gm + el - (v*H + 2*r*gp + vm)
lower9 = vp + 9*v*U + 2*r*gm + el - (v*H + 2*r*gp + vm)
height = vp + 2*idx + C + v*(ell + U) + 2*r*gm + el - (v*H + 2*r*gp + vm)
complete = v*ell - C
level_pay = U - 2*ell
index_pay = 3*v*U - idx
rank = 11*r - 10*v
rank_upper = v-r
reserve = r*U - 10*(eu+el)

identity("eight-unit lower row", lower8,
         height + complete + v*level_pay + 2*index_pay)
identity("ten-unit scalar row", 10*r*(W+10*U)-10*r*T,
         10*upper + 10*lower8 + 10*H*rank_upper + 8*U*rank + reserve + r*U)
identity("positivity of ten times rank", 10*r-1, (r-1)+9*r)

retained_slack = v*H + 9*r*U - (r*H + 9*v*U + eu + el)
identity("retained-slack alternative", r*(W+10*U)-r*T,
         upper + lower9 + retained_slack)

# Symbolic counterexample family to generic nine-unit rows implying scalar10.
# Let any E=2*N^2*level >= 10. Choose r=E, v=E+1, U=E,
# T=10*E+9, W=H=gp=gm=eu=el=0, vp=E^2, vm=E*(10E+9).
# The rank-fraction and both rows hold exactly; T-(W+10U)=9.
identity("counterexample family rank fraction", E*(E+1), (E+1)*E)
identity("counterexample family upper row", E*E+E*(10*E+9), E*(10*E+9)+E*E)
identity("counterexample family lower row", E*(10*E+9), E*E+9*(E+1)*E)
identity("counterexample family scalar gap", (10*E+9)-10*E, 9)

values = dict(r=10,v=11,H=0,U=10,T=109,W=0,vp=100,vm=1090,gp=0,gm=0,eu=0,el=0)
for name, expr in [("upper", upper), ("lower9", lower9), ("reserve", reserve),
                   ("rank_upper", rank_upper), ("rank", rank)]:
    assert expr.evaluate(values) >= 0, (name, expr.evaluate(values))
assert (T-W-10*U).evaluate(values) == 9
checks.append({"name": "numeric counterexample", "status": "PASS", "values": values,
               "violated_conclusion": "109 <= 100"})

# Full rank alone is insufficient in the presence of allowed rounding errors.
values2 = dict(r=1,v=1,H=0,U=10,T=101,W=0,vp=11,vm=101,gp=0,gm=0,eu=1,el=0)
for expr in [upper, lower9, reserve, rank_upper, rank]:
    assert expr.evaluate(values2) >= 0
assert (T-W-10*U).evaluate(values2) == 1
checks.append({"name": "full-rank rounding counterexample", "status": "PASS", "values": values2,
               "violated_conclusion": "101 <= 100"})

print(json.dumps({"checks": checks,
                  "scope": "Exact arithmetic certificates only; no Lean kernel check; no prime-remainder instantiation."},
                 indent=2))
