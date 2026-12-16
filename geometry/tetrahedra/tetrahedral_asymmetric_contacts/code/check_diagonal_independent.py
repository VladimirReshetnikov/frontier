#!/usr/bin/env python3
"""Independent exact replay of the two frozen diagonal certificates.
Does not import the discovery/primary implementation.
"""
import json
from fractions import Fraction as Q
from pathlib import Path

def val(x):return Q(x['rational'])

def check_row(rec):
    beta=val(rec['beta']);e=val(rec['e']);d=val(rec['d'])
    lower=val(rec['ell']);upper=val(rec['u']);L=Q(3)+e
    p=[val(x) for x in rec['p0']];w=[val(x) for x in rec['weights']]
    mu=val(rec['mu']);nu=val(rec['nu'])
    assert 0<mu<lower and nu>0 and sum(w)==L and min(w)>=0
    assert 0<d<e and lower>0 and lower<L/3<upper<L
    def barrier(t):
        other=(L-t)/2
        return (1+beta*L/3)**3*t*other**2 < (1+beta*t)*(1+beta*other)**2
    assert barrier(lower) and barrier(upper)
    derivatives=[Q(1)-mu*wi/pi**2-nu/(pi*(1+beta*pi)) for wi,pi in zip(w,p)]
    correction=Q(0)
    for pi,der in zip(p,derivatives):
        correction += min(der*(lower-pi),der*(upper-pi))
    primal_linear=sum(p)+mu*sum(wi/pi for wi,pi in zip(w,p))+correction
    dual_linear=L-d+mu*(3-beta*d)
    quotient=Q(1)
    for pi in p:quotient*=(1+beta*pi)/pi
    quotient/=(1+beta*(L-d)/3)**3
    margin=primal_linear-dual_linear+nu*(1-1/quotient)
    assert margin>0 and margin==val(rec['margin'])
    assert derivatives==[val(x) for x in rec['eps']]
    assert quotient==val(rec['T'])
    z=(quotient-1)/(quotient+1)
    assert abs(z)<1
    logarithm_lower=2*sum(z**(2*k+1)/Q(2*k+1) for k in range(3))
    if z<0:logarithm_lower-=2*abs(z)**7/(7*(1-z*z))
    alternative=primal_linear-dual_linear+nu*logarithm_lower
    assert alternative>0
    return {'margin':str(margin),'display_margin':float(margin),
            'independent_logarithm_margin':str(alternative),
            'display_independent_margin':float(alternative),
            'all_checks_passed':True}

root=Path(__file__).resolve().parent.parent/'verification'
source=json.loads((root/'diagonal_candidate.json').read_text())
theta=val(source['theta'])
e=val(source['uniform']['e']);D=2+e;L=3+e
M=val(source['uniform']['M']);Ms=D/2+theta/(1+D/2);me=D/3-(theta-1)
assert M*M>3*theta and theta<Q(5,3)
assert val(source['special']['M'])==Ms
assert [val(x) for x in source['special']['weights']]==[Ms,L-Ms-me,me]
# The capped-simplex minimum has its first and third bounds active for every L' in [3,L].
assert 2*theta-Ms-Q(1,3)>0
assert 2*Ms-L+me>0
result={name:check_row(source[name]) for name in ['uniform','special']}
(root/'diagonal_independent_checked.json').write_text(json.dumps(result,indent=2)+'\n')
for name,r in result.items():print(name,'PASS',r['display_margin'],r['display_independent_margin'])
