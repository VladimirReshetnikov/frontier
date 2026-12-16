#!/usr/bin/env python3
"""Exact rational checks for the tilted-support and certificate-transfer proof.
No external dependencies. Decimal arithmetic is used only for display.
The finite premise is the supplied contact alternative, not a new traversal.
"""
from fractions import Fraction as F
from decimal import Decimal, getcontext
from pathlib import Path
import json

beta=F(9,5); E=F(7,100); S=3+E; M=S/3
lo=F(657,1000); hi=F(727,500); W0=F(457,100); loss=F(21,25)
k=F(77,100); H=F(27,250); W1=F(448,125); U=F(111,50)
V=2*U*U-6*U+6
checks={}
def pos(name,v):
    assert v>0, (name,v)
    checks[name]=v

def var_bound(m,H):
    A=(1+beta*m)**3
    den=(1+beta)*(1+2*beta)-(A-beta**3)*H/3
    assert den>0
    return 2*A*(m*m+m+1)/(3*den)

for name,p in [('lower',lo),('upper',hi)]:
    q=(S-p)/2
    pos('coordinate_'+name,1-(1+beta*M)**3*p*q*q/((1+beta*p)*(1+beta*q)**2))
assert 0<lo<1<M<hi<S
pos('global_variance', W0-var_bound(M,hi-1))
pos('product_loss',loss-(beta**3*(M*M+M+1)/3+beta**2*W0/2)/((1+beta)**3-beta**3))
pos('bootstrap_centered_coordinate',H*H-F(2,3)*W0*k*E*E)
pos('bootstrap_variance',W1-var_bound(1+k*E*E/3,H))
assert V==F(3171,1250) and U<S<2*U and 4*S/3<2*U
A0=1+beta-(beta+M)*k*E
pos('diagonal_linear',A0)
pos('diagonal_squared',A0*A0-V*W1*k)
# Target and gap authorization.
theta=F(16307,10000); e=F(68032,1000000); q=k*e*e; d=e-q
assert 0<d<e<E and 2*k*E<1 and d<lo
pos('original_contact_cap', U*U-3*theta)
s=3+q
A=1-loss*q-d*s*s/3+d*d*s-d**3
B=1-loss*e-d*(3+e)**2/3+d*d*(3+e)-d**3
b=loss+2*d+F(2,3)*d*(e-2*d)
c=(1-loss*E)/hi-d*(S-lo)+d*d
assert A-b*d==B
pos('shifted_product_B',B); pos('chord_slope',b); pos('two_gap_lower',c)
pos('log_product_monotonicity',3*c*B-b*(A+3*c*d))
pos('depth_authorization',2*A-theta)
# Inherited finite premise, with exact outward thresholds.
D=F(16929,8192); theta0=F(163,100); Rbase=F(35307,10000); Q=2**20
ceil=lambda f: -(-f.numerator//f.denominator)
Rhat=F(ceil(Q*Rbase),Q); C0=F(ceil(10**6*(Rbase-1-D)),10**6)
assert Rhat==F(57847,16384) and C0==F(116043,250000)
assert Rhat**3>27*theta0
# Verify cover independently, including its central square and orientations.
rect=[(630000,506263),(506263,630000),(591750,553359),(553359,591750),(553500,553500)]
assert F(rect[0][0],10**6)==theta0-1
for s0,c1,w in [(591750,506263,F(643,1000)),(553500,553359,F(1,2))]:
    pos('rectangle_'+str(s0),(1+w*F(s0,10**6))*(1+(1-w)*F(c1,10**6))-theta0)
# Contraction and exact transfer checks.
kap=D/(2+e); h=(1-kap)/3; R=F(3531122,1000000); G=F(211,100)
assert 0<kap<1 and theta>theta0 and G<R and G+3>0
pos('volume_ceiling',R**3-27*theta)
pos('reflected_ceiling',(G+3)**2-16*theta)
pos('lambda_lower',D/(R-1)-F(4,5))
pos('effective_excursion_transfer',theta0-(1+kap*(theta-1)-h))
K=theta0*(1+F(4,5)*(theta0-1)/(F(4,5)+theta0-1))-U/3
pos('coordinate_cap_coefficient',K)
pos('coordinate_cap_transfer',(1-kap)*K-(theta-theta0))
pos('corner_budget_transfer',Rhat**3-(kap*R+(1-kap)*G)**3)
pos('defect_budget_transfer',C0-(kap*kap*(R-1)+D*(1-2*kap)))
# Decimal displays, not proof decisions.
getcontext().prec=60
def dec(x): return Decimal(x.numerator)/Decimal(x.denominator)
oldtheta=F(326001,200000)
old=9/dec(oldtheta)**(Decimal(1)/3); new=9/dec(theta)**(Decimal(1)/3)
result={'checks':{n:{'exact':str(v),'decimal':str(dec(v))} for n,v in checks.items()},
'parameters':{n:str(v) for n,v in [('beta',beta),('theta',theta),('e',e),('d',d),('A',A),('B',B),('b',b),('c',c),('kappa',kap),('R',R),('G',G),('Rhat',Rhat),('C0',C0)]},
'old_upper':str(old),'new_upper':str(new),'decrease':str(old-new),'percent_interval_reduction':str(100*(old-new)/(old-Decimal('4.5')))}
for n,v in checks.items(): print(f'{n:34s} {float(v):.12g}')
print('old upper:',old,'\nnew upper:',new,'\ndecrease:',old-new,'\ninterval reduction (%):',result['percent_interval_reduction'])
print('PASS: all exact scalar inequalities')
path=Path(__file__).resolve().parent.parent/'verification'/'transfer.json'
path.write_text(json.dumps(result,indent=2)+'\n')
