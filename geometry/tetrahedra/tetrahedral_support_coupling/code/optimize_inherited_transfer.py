#!/usr/bin/env python3
"""Exact one-dimensional optimization of the old-certificate transfer.

All proof decisions use Fraction. Decimal computations format results only.
The finite premise remains the supplied retained-depth certificate.
"""
from fractions import Fraction as F
from decimal import Decimal, getcontext
from pathlib import Path
import json
getcontext().prec=70
D0=F(16939,8192); T0=F(81,50); R0=F(881,250); GAMMA=F(3,20)

def decimal(x): return str(Decimal(x.numerator)/Decimal(x.denominator))
def data(x): return {'exact':str(x),'decimal':decimal(x)}
def A2(e):
    d=e-GAMMA*e*e; h=e-d; s=3+h
    return 2*(1-d*s*s/3+d*d*s-d**3)
def P(e): return 1+(T0-1)*(2+e)/D0

def ceil_fraction(x): return (x.numerator+x.denominator-1)//x.denominator

def ceiling_cube(theta,den=10**6):
    lo,hi=0,4*den
    while lo<hi:
        mid=(lo+hi)//2
        if F(mid,den)**3>=27*theta:hi=mid
        else:lo=mid+1
    return F(lo,den)

def G(theta):return theta+2*(theta-1)/(theta+1)

def check_rational(theta,e):
    assert T0<theta<=F(83,50) and D0<2+e and 0<e<=F(7,100)
    d=e-GAMMA*e*e;s=3+e-d
    A=A2(e)/2;B=1-d*(3+e)**2/3+d*d*(3+e)-d**3
    b=2*d+F(2,3)*d*(e-2*d);c=(F(7,10)-d)**2
    assert A-b*d==B
    assert B>F(7,10) and 3*c*B-b*(A+3*c*d)>0
    k=D0/(2+e);h=(1-k)/3;R=ceiling_cube(theta);g=G(theta)
    M=k*R+(1-k)*g;C=k*k*(R-1)+D0*(1-2*k)
    margins={
        'depth_authorization':2*A-theta,
        'pair_transfer':T0-(1+k*(theta-1)),
        'elementary_transfer':2*h-(theta-T0),
        'corner_cube':27*T0-M**3,
        'defect_transfer':R0-1-D0-C,
        'volume_ceiling':R**3-27*theta,
        'G_less_R':R-g,
    }
    assert all(v>0 for v in margins.values()),margins
    U=(Decimal(729*theta.denominator)/Decimal(theta.numerator))**(Decimal(1)/3)
    return {'parameters':{key:data(value)for key,value in {'theta':theta,'e':e,'d':d,'Gamma':2+e,'kappa':k,'h':h,'R':R,'G':g,'M':M,'C':C}.items()},'margins':{key:data(value)for key,value in margins.items()},'upper_endpoint_decimal':str(U)}

# Polynomial identity, checked through exact polynomial arithmetic.
def add(a,b):
    c=[F(0)]*max(len(a),len(b))
    for i,v in enumerate(a):c[i]+=v
    for i,v in enumerate(b):c[i]+=v
    return c

def mul(a,b):
    c=[F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):c[i+j]+=x*y
    return c

def scale(a,t):return [t*x for x in a]
dpoly=[F(0),F(1),-GAMMA];spoly=[F(3),F(0),GAMMA]
poly=scale(add(add(add([F(1)],scale(mul(dpoly,mul(spoly,spoly)),F(-1,3))),mul(mul(dpoly,dpoly),spoly)),scale(mul(mul(dpoly,dpoly),dpoly),F(-1))),F(2))
expected=[F(2),F(-6),F(69,10),F(-22,5),F(57,40),F(-6,25),F(63,4000)]
assert poly==expected
# A2 is strictly decreasing for 0<=e<=7/100: drop negative derivative terms.
E=F(7,100)
derivative_upper=-6+F(69,5)*E+F(57,10)*E**3+F(189,2000)*E**5
assert derivative_upper<-5
assert (T0-1)/D0==F(126976,423475)>0
# These exact rational endpoints enclose the unique crossing.
el=F(68457177680981604,10**18);eh=F(68457177680981605,10**18)
assert D0-2<el<eh<E
assert A2(D0-2)>P(D0-2) and A2(E)<P(E)
assert A2(el)>P(el) and A2(eh)<P(eh)
# Narrow further without ever making a floating-point decision.
lo,hi=el,eh
for _ in range(80):
    mid=(lo+hi)/2
    if A2(mid)>P(mid):lo=mid
    else:hi=mid
# The remaining transfer inequalities also hold at the algebraic optimum.
# theta_*<=P(eh), kappa_*<=D0/(2+el); R and g are rational outward ceilings.
th=P(eh);kh=D0/(2+el);kl=D0/(2+eh);R=ceiling_cube(th)
g=F(ceil_fraction(G(th)*10**9),10**9)
assert g>G(th) and R>g and kh>=kl>D0/(R-1)
assert th<=F(83,50)
optimal_margins={
    'elementary_transfer':2*(1-kh)/3-(th-T0),
    'corner_cube':27*T0-(kh*R+(1-kh)*g)**3,
    'defect_transfer':R0-1-D0-(kh*kh*(R-1)+D0*(1-2*kh)),
    'volume_ceiling':R**3-27*th,
    'G_less_R':R-g,
}
assert all(v>0 for v in optimal_margins.values())
# Explicit rational choices: concise and close to the algebraic optimum.
simple=check_rational(F(405053,250000),F(68457,10**6))
fine=check_rational(F(162021233,10**8),F(68457177,10**9))
assert F(fine['margins']['depth_authorization']['exact'])>F(85,10**10)
assert F(fine['margins']['pair_transfer']['exact'])>F(48,10**10)
root_theta_lo,root_theta_hi=P(lo),P(hi)
endpoint_lo=(Decimal(729*root_theta_hi.denominator)/Decimal(root_theta_hi.numerator))**(Decimal(1)/3)
endpoint_hi=(Decimal(729*root_theta_lo.denominator)/Decimal(root_theta_lo.numerator))**(Decimal(1)/3)
output={
    'finite_premise':{'theta':data(T0),'D':data(D0),'R0':data(R0)},
    'A2_polynomial_coefficients_low_to_high':[str(x)for x in poly],
    'derivative_upper_bound':data(derivative_upper),
    'coarse_isolating_e_interval':[data(el),data(eh)],
    'refined_e_interval':[data(lo),data(hi)],
    'theta_optimum_interval':[data(root_theta_lo),data(root_theta_hi)],
    'optimal_endpoint_decimal_interval':[str(endpoint_lo),str(endpoint_hi)],
    'algebraic_optimum_budget_parameters':{'R':data(R),'G':data(g)},
    'algebraic_optimum_budget_margins':{k:data(v)for k,v in optimal_margins.items()},
    'simple_rational_choice':simple,
    'near_optimal_rational_choice':fine,
    'status':'all exact optimization and transfer comparisons passed',
}
(Path(__file__).resolve().parent.parent / 'verification' / 'optimized_transfer_constants.json').write_text(json.dumps(output,indent=2)+'\n')
print('e optimum:',decimal(lo),decimal(hi))
print('theta optimum:',decimal(root_theta_lo),decimal(root_theta_hi))
print('upper endpoint at optimum:',endpoint_lo,endpoint_hi)
for name,item in [('simple',simple),('near-optimal',fine)]:
    print(name,'theta',item['parameters']['theta']['exact'],'e',item['parameters']['e']['exact'],'upper',item['upper_endpoint_decimal'])
    print('  margins:',{key:value['decimal']for key,value in item['margins'].items()})
print('PASS all exact optimization and transfer comparisons')
