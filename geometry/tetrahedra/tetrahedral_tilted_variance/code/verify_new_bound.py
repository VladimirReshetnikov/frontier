#!/usr/bin/env python3
"""Exact rational joint-variance shift proof and reflected-hull transfer.

The finite contact theorem is a separate inherited premise.
All new scalar ingredients of the analytic improvement are checked here. All proof decisions use fractions.Fraction.
"""
from fractions import Fraction as F
from math import comb
from decimal import Decimal, localcontext
import json


def trim(p):
    p=list(p)
    while len(p)>1 and p[-1]==0:p.pop()
    return p

def add(p,q):
    r=[F(0)]*max(len(p),len(q))
    for i,v in enumerate(p):r[i]+=v
    for i,v in enumerate(q):r[i]+=v
    return trim(r)

def scale(p,a):return trim([a*x for x in p])

def mul(p,q):
    r=[F(0)]*(len(p)+len(q)-1)
    for i,x in enumerate(p):
        for j,y in enumerate(q):r[i+j]+=x*y
    return trim(r)

def power(p,n):
    out=[F(1)]
    for _ in range(n):out=mul(out,p)
    return out

def derivative(p):return trim([i*p[i] for i in range(1,len(p))] or [F(0)])

def value(p,x):
    out=F(0)
    for a in reversed(p):out=out*x+a
    return out

def bernstein(p,low,high):
    # Translate to [0,1], then power basis -> Bernstein basis of same degree.
    n=len(p)-1
    t=[F(0)]*(n+1)
    for j,a in enumerate(p):
        for i in range(j+1):t[i]+=a*comb(j,i)*low**(j-i)*(high-low)**i
    return [sum(t[i]*F(comb(j,i),comb(n,i)) for i in range(j+1)) for j in range(n+1)]

def variance_bound(beta,M,H):
    den=3*((1+beta)*(1+2*beta)-((1+beta*M)**3-beta**3)*H/3)
    assert beta>0 and M>=1 and H>=0 and den>0
    return 2*(1+beta*M)**3*(M*M+M+1)/den

def joint_function(beta,W,d):
    C=add(power([1,beta/3],3),[-beta**3])
    Q=[3*W/2,-W/2,F(1,3)]
    N=add([1,beta],mul(add([beta*beta],scale(C,-d)),Q))
    N=add(N,mul([-d**3,d*d],C))
    return N,C

def derivative_certificate(N,C,low,high,b):
    dc=add(mul(derivative(N),C),scale(mul(N,derivative(C)),-1))
    csquared=mul(C,C)
    positive_down=bernstein(scale(dc,-1),low,high)
    positive_up=bernstein(add(dc,scale(csquared,b)),low,high)
    assert min(positive_down)>0
    assert min(positive_up)>0
    return {'negative_derivative':list(map(str,positive_down)),
            'derivative_above_minus_b':list(map(str,positive_up)),
            'interval':[str(low),str(high)],'slope':str(b)}

def audit():
    beta=F(12,5);E=F(69,1000);S=3+E
    lo=F(635357,10**6);hi=F(1486719,10**6)
    W0=F(27639,5000);loss=F(59,50);k=F(4713,5000)
    cut=F(3,500);H=F(149,1000);WL=F(429,100)
    b=F(7,5)
    theta=F(81791,50000);e=F(13487,200000)
    q=k*e*e;d=e-q;s0=3+q
    assert beta>0 and 0<e<=E and 0<d<lo<1 and S/3<hi<S
    assert 0<q<cut<=E and W0>0 and WL>0 and loss>0 and k>0
    assert 1-loss*E>0
    N0,C=joint_function(beta,W0,d)
    NL,CL=joint_function(beta,WL,d)
    assert C==CL and value(C,F(3))>0
    fj=lambda ss:value(N0,ss)/value(C,ss)
    fl=lambda ss:value(NL,ss)/value(C,ss)
    A=fl(s0)
    c=(1-loss*E)/hi-d*(S-hi)+d*d
    B=A-b*d
    U=F(277,125);V=2*U*U-6*U+6;M=S/3
    H1=F(12861,10**5);W1=F(42409,10**4)
    diagonal_square=1+beta-(beta+M)*k*E
    def tf(p):
        q=(S-p)/2
        return (1+beta*M)**3*p*q*q/((1+beta*p)*(1+beta*q)**2)
    margins={
      'low_coordinate':1-tf(lo),
      'high_coordinate':1-tf(hi),
      'global_variance':W0-variance_bound(beta,M,hi-1),
      'product_loss':loss-(beta**3*(M*M+M+1)/3+beta*beta*W0/2)/((1+beta)**3-beta**3),
      'diagonal_centered_bootstrap':H1*H1-2*W0*k*E*E/3,
      'diagonal_variance':W1-variance_bound(beta,1+k*E*E/3,H1),
      'diagonal_square_positive':diagonal_square,
      'diagonal_contradiction':diagonal_square**2-V*W1*k,
      'theta_below_cap':U*U/3-theta,
      'cap_below_total':3-U,
      'cap_vertex_range':2*U-S,
      'variance_decreasing':2*U-4*S/3,
      'diagonal_gap_monotone':1-2*k*E,
      'e_below_E':E-e,
      'positive_shifted_entries':lo-d,
      'two_gap_minimization':1-loss*E-d*hi*hi,
      'local_variance_centered_bootstrap':H*H-2*W0*cut/3,
      'local_variance_coefficient':WL-variance_bound(beta,1+cut/3,H),
      'beta_coefficient_positive':beta*beta/value(C,S)-d,
      'cut_above_q':cut-q,
      'joint_splice':fj(3+cut)-(A-b*(cut-q)),
      'shifted_base_positive':B,
      'two_gap_positive':c,
      'depth_gap':2*A-theta,
    }
    assert all(x>0 for x in margins.values())
    coeffs={'local':derivative_certificate(NL,C,3,3+cut,b),
            'global':derivative_certificate(N0,C,3+cut,S,b)}
    derivative_floor_table={'local':{'negative_derivative':658,'derivative_above_minus_b':250},
                            'global':{'negative_derivative':725,'derivative_above_minus_b':195}}
    for region,checks in derivative_floor_table.items():
        for name,floor in checks.items():
            assert min(map(F,coeffs[region][name]))>floor
    vertex={n:(A+((n-1)*c-b)*d)**n*(A+n*c*d)**(4-n)-A**4 for n in range(1,5)}
    assert all(x>0 for x in vertex.values())
    vertex_floor_table={1:F(18,10**4),2:F(65,10**4),3:F(138,10**4),4:F(233,10**4)}
    assert all(vertex[n]>floor for n,floor in vertex_floor_table.items())
    theta0=F(327,200);D0=F(8461,4096);R0=F(35343,10000)
    kap=D0/(2+e)
    assert theta>theta0 and 0<kap<1 and D0<2+e
    R=F(3535,1000);G=F(2116,1000)
    assert R>G>0
    # Reflected-hull transfer with fixed rational ceilings.
    margins.update({
      'paired_excursion_transfer':theta0-(F(2,3)+kap*(theta-F(2,3))),
      'row_cap_transfer':theta0-theta*(1+2*kap)/3,
      'volume_ceiling':R**3-27*theta,
      'reflected_ceiling':((G+3)/4)**2-theta,
      'R_minus_G':R-G,
      'corner_transfer':27*theta0-(kap*R+(1-kap)*G)**3,
      'defect_transfer':R0-1-D0-(kap*kap*(R-1)+D0*(1-2*kap)),
    })
    margin_floor_table={
      'diagonal_contradiction':F(8,10**4),
      'beta_coefficient_positive':F(146,1000),
      'joint_splice':F(77,10**6),
      'two_gap_minimization':F(779,1000),
      'shifted_base_positive':F(729,1000),
      'depth_gap':F(49,10**6),
      'paired_excursion_transfer':F(5,10**6),
      'row_cap_transfer':F(1,10**4),
      'corner_transfer':F(16,10**3),
      'defect_transfer':F(97,10**6),
    }
    assert all(margins[name]>floor for name,floor in margin_floor_table.items())
    assert all(x>0 for x in margins.values()),{n:float(v) for n,v in margins.items() if v<=0}
    with localcontext() as ctx:
      ctx.prec=60
      uf=(Decimal(729*theta.denominator)/Decimal(theta.numerator))**(Decimal(1)/3)
    return {'status':'PASS','proof_decisions':'exact rational arithmetic',
            'constants':{n:str(v) for n,v in locals().items() if isinstance(v,F)},
            'strict_margins':{n:{'fraction':str(v),'display':float(v)} for n,v in margins.items()},
            'vertex_margins':{n:{'fraction':str(v),'display':float(v)} for n,v in vertex.items()},
            'vertex_strict_lower_bounds':{n:str(f) for n,f in vertex_floor_table.items()},
            'margin_strict_lower_bounds':{n:str(f) for n,f in margin_floor_table.items()},
            'derivative_bernstein_coefficients':coeffs,'bernstein_coefficient_strict_lower_bounds':derivative_floor_table,'upper_endpoint_display':str(uf)}

if __name__=='__main__':
    print(json.dumps(audit(),indent=2))
