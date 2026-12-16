#!/usr/bin/env python3
"""Exact symbolic checks of the expansion coefficients, not a formal proof."""
import json
from pathlib import Path
import sympy as s


def main():
    x, delta, eps = s.symbols('x delta eps', positive=True)
    a, h, r, ell = s.symbols('a h r ell', positive=True)
    b, h2, mu = s.symbols('b h2 mu', real=True)
    v = delta * (1-delta)
    kl = x*s.log(x/delta)+(1-x)*s.log((1-x)/(1-delta))
    assert s.simplify(s.diff(kl,x,2).subs(x,delta)-1/v)==0
    assert s.simplify(s.diff(kl,x,3).subs(x,delta)-(2*delta-1)/v**2)==0
    beta = s.Rational(2,3)*(2*delta-1)*ell
    cubic_coefficient = a*b/v+(1-2*delta)*a**3/(6*v**2)
    assert s.simplify((cubic_coefficient-a*(b-beta)/v).subs(a**2,4*v*ell))==0

    lam = a*h*s.sqrt(2*r)
    nscale = (1-eps**2)/(2*(r+lam*eps+mu*eps**2))
    inverse_term = lam/h+eps*(mu/h+h2*lam**2/(2*h**3))
    scaled_difference = nscale*inverse_term-a*s.sqrt(nscale)
    assert s.simplify(scaled_difference.subs(eps,0))==0
    gamma = mu/(2*r*h)-a**2*h/(2*r)+h2*a**2/(2*h)
    assert s.simplify(s.diff(scaled_difference,eps).subs(eps,0)-gamma)==0
    mustar = a**2*h**2-r*h2*a**2+2*r*h*b
    assert s.simplify(gamma.subs(mu,mustar)-b)==0
    assert s.simplify(mustar.subs(h2,-4/a**2)-(a**2*h**2+4*r+2*r*h*b))==0

    theta, u, p = s.symbols('theta u p', real=True)
    explicit = (1+theta)*(1+u**2)/4+(1-theta)*u/2
    channel = theta*(1+u**2)/2+(1-theta)*((1+u)/2)**2
    assert s.expand(explicit-channel)==0
    assert s.expand((1-p+p*u**2)-(1-p+p*u)**2-p*(1-p)*(1-u)**2)==0
    q = s.symbols('q', positive=True)
    rho = (q-1)/(q*q+q-1)
    assert s.simplify((1-3*rho)*(q*q+q-1)-((q-1)**2+1))==0

    result = {
        'status': 'all symbolic assertions passed',
        'system': 'SymPy '+s.__version__,
        'checks': [
            'KL second and third derivatives',
            'rank-two cubic correction beta',
            'first critical-window cancellation',
            'second-window gamma including sample-size variation',
            'mu_star solves gamma(mu)=beta',
            'simplified mu_star using a^2 H_q_second=-4',
            'binary pair-channel exponential moment',
            'strict Cauchy-Schwarz moment gap',
            'alternating overlap correlation strictly below one third',
        ],
        'scope': 'Exact algebraic identities only; no Lean or other formal verification.'
    }
    path = Path(__file__).resolve().parents[1]/'evidence'/'symbolic_checks.json'
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))


if __name__=='__main__':
    main()
